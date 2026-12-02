"""Canonical-form normalisers for cross-file identifiers.

- ``tumour_id`` canonical form: ``LTX0001-Tumour1``  (hyphen, capital T).
- ``clone`` canonical form: ``clone1`` (string with 'clone' prefix; NaN → None).
- ``chr`` canonical form: no ``chr`` prefix (``"17"``, ``"X"``, ``"MT"``),
  always String. Applies to muttable.chr, alphamissense.chr,
  alpaca.segment_chr, driver_list.chr_hg19/hg38.

Rationale documented in ``catalog/wgd_calls.yml`` under ``id_normalisation``.
"""

from __future__ import annotations

import math
import re
from typing import Iterable

import polars as pl

_MUTTABLE_TUMOUR_RE = re.compile(r"^(LTX\d+)_tumour(\d+)$", re.IGNORECASE)
_WGD_TUMOUR_RE = re.compile(r"^(LTX\d+)-Tumour(\d+)$")


def canonical_tumour_id(value: str | None) -> str | None:
    """Coerce any known tumour_id spelling into canonical `LTX0001-Tumour1`."""
    if value is None:
        return None
    if _WGD_TUMOUR_RE.match(value):
        return value
    m = _MUTTABLE_TUMOUR_RE.match(value)
    if m:
        return f"{m.group(1)}-Tumour{int(m.group(2))}"
    raise ValueError(f"Unrecognised tumour_id form: {value!r}")


def canonical_tumour_id_expr(col: str) -> pl.Expr:
    """Polars expression version — vectorised coercion."""
    return (
        pl.when(pl.col(col).str.contains(r"^LTX\d+-Tumour\d+$"))
        .then(pl.col(col))
        .otherwise(
            pl.col(col).str.replace(r"^(LTX\d+)_tumour(\d+)$", r"${1}-Tumour${2}")
        )
        .alias(col)
    )


def canonical_clone(value: float | int | str | None) -> str | None:
    """Coerce a mutation_cluster/clone value to canonical `clone{N}` or None.

    NaN and None → None (mutation was excluded from clustering).
    """
    if value is None:
        return None
    if isinstance(value, float) and math.isnan(value):
        return None
    if isinstance(value, str):
        if value.startswith("clone"):
            return value
        try:
            n = int(float(value))
        except ValueError as exc:
            raise ValueError(f"Cannot coerce clone value {value!r}") from exc
        return f"clone{n}"
    if isinstance(value, (int, float)):
        return f"clone{int(value)}"
    raise TypeError(f"Unsupported clone type: {type(value).__name__}")


def canonical_clone_expr(col: str) -> pl.Expr:
    """Polars expression version — vectorised coercion.

    Assumes ``col`` is a numeric mutation_cluster column (Float or Int) that
    may contain nulls / NaNs.
    """
    return (
        pl.when(pl.col(col).is_null() | pl.col(col).is_nan())
        .then(None)
        .otherwise(pl.format("clone{}", pl.col(col).cast(pl.Int64)))
        .alias(col)
    )


# Canonical chromosome names in every tx_data table (Piotr, 2026-12-02: sanitising chromosome names is
# tx_data's job; sex chromosomes included): 1-22, X, Y, MT. No `chr` prefix, upper case, no leading zeros.
# Numeric sex-chromosome codes (PLINK / some CN callers) map 23 -> X, 24 -> Y; M -> MT.
CANONICAL_CHR_RE = r"^(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT)$"
_CHR_ALIASES = {"23": "X", "24": "Y", "M": "MT"}
# Sort order for canonical names (1..22, X, Y, MT).
CHR_ORDER = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24, "MT": 25}


def canonical_chr(value) -> str | None:
    """Canonical chromosome name: strip a ``chr`` prefix (any case), upper-case, drop leading zeros,
    23 -> X, 24 -> Y, M -> MT. Accepts int (``17``), float (``17.0``), string (``"chr17"``, ``"x"``)
    or None. Returns None for null. Other names (e.g. ``GL000192.1``) are returned cleaned but are not
    canonical; `is_canonical_chr` tells them apart."""
    if value is None:
        return None
    if isinstance(value, float):
        if math.isnan(value):
            return None
        if value.is_integer():
            value = int(value)
    s = str(value).strip()
    if s[:3].lower() == "chr":
        s = s[3:]
    s = s.upper()
    if s.isdigit():
        s = str(int(s))
    return _CHR_ALIASES.get(s, s)


def is_canonical_chr(value) -> bool:
    import re

    return value is not None and re.match(CANONICAL_CHR_RE, str(value)) is not None


def canonical_chr_expr(col: str | pl.Expr) -> pl.Expr:
    """Polars expression version of `canonical_chr` (keeps the column name when given a name)."""
    e = pl.col(col) if isinstance(col, str) else col
    out = (e.cast(pl.Utf8).str.strip_chars().str.replace(r"^(?i)chr", "").str.to_uppercase()
           .str.replace(r"^0+(\d)", "$1").replace(_CHR_ALIASES))
    return out.alias(col) if isinstance(col, str) else out


def canonical_segment_expr(col: str = "segment") -> pl.Expr:
    """`<chr>_<start>_<end>` with the chromosome part made canonical (`chrX_1_10` -> `X_1_10`)."""
    parts = pl.col(col).cast(pl.Utf8).str.splitn("_", 2)
    return pl.concat_str([canonical_chr_expr(parts.struct.field("field_0")), parts.struct.field("field_1")],
                         separator="_").alias(col)


def patient_from_tumour_id(tumour_id: str) -> str:
    """`LTX0001-Tumour1` → `LTX0001`. Assumes canonical form."""
    m = _WGD_TUMOUR_RE.match(tumour_id)
    if not m:
        raise ValueError(f"Not canonical tumour_id: {tumour_id!r}")
    return m.group(1)


def tumour_ordinal_from_tumour_id(tumour_id: str) -> int:
    """`LTX0001-Tumour2` → 2. Assumes canonical form."""
    m = _WGD_TUMOUR_RE.match(tumour_id)
    if not m:
        raise ValueError(f"Not canonical tumour_id: {tumour_id!r}")
    return int(m.group(2))


def build_tumour_id(patient_id: str, ordinal: int) -> str:
    """`LTX0001`, 2 → `LTX0001-Tumour2`."""
    return f"{patient_id}-Tumour{ordinal}"


def assert_all_canonical(tumour_ids: Iterable[str]) -> None:
    """Guard: fail loudly if any tumour_id isn't in canonical form."""
    bad = [t for t in tumour_ids if not _WGD_TUMOUR_RE.match(t)]
    if bad:
        raise ValueError(
            f"Non-canonical tumour_ids: {bad[:5]!r} (showing first 5 of {len(bad)})"
        )
