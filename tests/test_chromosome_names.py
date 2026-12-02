"""Chromosome names are sanitised by tx_data (Piotr, 2026-12-02): 1-22, X, Y, MT, no `chr` prefix."""

from __future__ import annotations

import polars as pl
import pytest

from tx_data.builds._base import DATA_DIR
from tx_data.normalize import (CANONICAL_CHR_RE, canonical_chr, canonical_chr_expr, canonical_segment_expr,
                               is_canonical_chr)

CASES = [("chr1", "1"), ("Chr17", "17"), ("CHRX", "X"), ("x", "X"), ("chry", "Y"), ("23", "X"), ("24", "Y"),
         ("chrM", "MT"), ("M", "MT"), ("MT", "MT"), ("01", "1"), (7, "7"), (7.0, "7"), (" chr2 ", "2"),
         ("22", "22"), (None, None)]


@pytest.mark.parametrize("raw,want", CASES)
def test_canonical_chr(raw, want):
    assert canonical_chr(raw) == want


def test_expr_matches_scalar():
    raw = [r for r, _ in CASES if not isinstance(r, float)]
    got = pl.DataFrame({"c": [None if r is None else str(r) for r in raw]}).select(canonical_chr_expr("c"))["c"]
    assert got.to_list() == [canonical_chr(r) for r in raw]


def test_segment_expr():
    df = pl.DataFrame({"segment": ["chrX_100_200", "1_5_6", "chr23_1_2", "y_10_20"]})
    assert df.select(canonical_segment_expr())["segment"].to_list() == ["X_100_200", "1_5_6", "X_1_2", "Y_10_20"]


def test_non_primary_not_canonical():
    assert not is_canonical_chr(canonical_chr("chrUn_gl000220")) and not is_canonical_chr("25")
    assert all(is_canonical_chr(c) for c in [*map(str, range(1, 23)), "X", "Y", "MT"])


def test_every_built_table_is_canonical():
    cols = ("chr", "chromosome", "segment_chr", "chr_hg19", "chr_hg38", "segment")
    for p in sorted(DATA_DIR.glob("*.parquet")):
        for c in [c for c in pl.read_parquet_schema(p) if c in cols]:
            e = pl.col(c).cast(pl.Utf8)
            if c == "segment":
                e = e.str.split("_").list.first()
            bad = pl.read_parquet(p, columns=[c]).select(e.alias("v")).drop_nulls().filter(
                ~pl.col("v").str.contains(CANONICAL_CHR_RE))
            assert bad.height == 0, f"{p.stem}.{c}: {bad['v'].unique().to_list()[:5]}"


def test_alpaca_builder_sanitises_segments():
    from tx_data.builds.alpaca import derive

    df = pl.DataFrame({"segment": ["chrX_1_10", "chr1_5_9"], "pred_CN_A": [1, 1], "pred_CN_B": [0, 1]})
    out = derive(df)
    assert out["segment"].to_list() == ["X_1_10", "1_5_9"] and out["segment_chr"].to_list() == ["X", "1"]
