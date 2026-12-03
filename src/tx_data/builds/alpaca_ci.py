"""Build alpaca_ci (WES) → canonical Parquet.

Per-sample confidence intervals of the allele-specific copy number on each ALPACA segment, from the ALPACA
input `<alpaca_wes_input>/<tumour_id>/ci_table.csv` (columns segment, sample, lower_CI_A, upper_CI_A,
lower_CI_B, upper_CI_B, tumour_id, ci_value). ALPACA fits clone copy numbers inside these intervals; the TX
viewer's Segment view draws them next to the observed (msai_segments) and reconstructed copy number
(plan txviewer-tx_data T8b, 2026-12-03).

Same per-tumour layout and folder discovery as msai_segments (`ALPACA_input_table.csv` in the same folder).
`segment` is kept verbatim (it is the join key with `alpaca` and the ALPACA input) and also split into
chr / start / end; `sample` is converted to the dash form exactly as in msai_segments, so the two tables join.
"""

from __future__ import annotations

from pathlib import Path

import polars as pl

from tx_data.builds._base import Issues, canonical_output_path, log
from tx_data.builds._wes_release_files import dash_sample
from tx_data.builds._wgs_tumour_files import r_int
from tx_data.normalize import canonical_chr_expr
from tx_data.sources import resolve_source

TABLE = "alpaca_ci"
CI_COLS = ("lower_CI_A", "upper_CI_A", "lower_CI_B", "upper_CI_B")
SOURCE_COLS = ("segment", "sample", *CI_COLS)
SCHEMA = {
    "tumour_id": pl.String, "patient_id": pl.String, "sample": pl.String, "segment": pl.String,
    "chr": pl.String, "start": pl.Int64, "end": pl.Int64,
    "lower_CI_A": pl.Float64, "upper_CI_A": pl.Float64, "lower_CI_B": pl.Float64, "upper_CI_B": pl.Float64,
    "ci_value": pl.Float64,
}


def discover(issues: Issues | None = None) -> list[tuple[str, Path]]:
    probe = resolve_source(TABLE, tumour_id="__probe__")
    root = probe.parent.parent                          # <alpaca_wes_input>/
    if not root.is_dir():
        log(f"{TABLE}: ALPACA input root does not exist: {root}")
        return []
    found, missing = [], []
    for d in sorted(root.iterdir()):
        if not d.is_dir():
            continue
        (found if (d / probe.name).is_file() else missing).append(d)
    for d in missing:
        if issues is not None:
            issues.add(d.name, "skipped", f"ALPACA input folder has no {probe.name}", d / probe.name)
    return [(d.name, d / probe.name) for d in found]


def read_one(tumour_id: str, path: Path) -> pl.DataFrame:
    df = pl.read_csv(path, infer_schema_length=0, null_values=["NA", "NaN", ""])
    missing = [c for c in SOURCE_COLS if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing required columns {missing} (has {df.columns})")
    if "tumour_id" in df.columns:
        bad = set(df["tumour_id"].drop_nulls()) - {tumour_id}
        if bad:
            raise ValueError(f"{path}: tumour_id {sorted(bad)} does not match the folder ({tumour_id})")
    if "ci_value" not in df.columns:
        df = df.with_columns(pl.lit(None, dtype=pl.String).alias("ci_value"))
    df = df.with_columns(pl.col("segment").str.split("_").list.to_struct(fields=["_chr", "_start", "_end"])
                           .alias("_seg")).unnest("_seg")
    df = r_int(df, ("_start", "_end"), path)
    out = df.select(
        pl.lit(tumour_id).alias("tumour_id"), pl.lit(tumour_id.split("-")[0]).alias("patient_id"),
        pl.col("sample"), pl.col("segment"), pl.col("_chr").alias("chr"),
        pl.col("_start").alias("start"), pl.col("_end").alias("end"),
        *(pl.col(c).cast(pl.Float64) for c in CI_COLS),
        pl.col("ci_value").cast(pl.Float64),
    ).with_columns(dash_sample(), canonical_chr_expr("chr"))
    for allele in ("A", "B"):
        bad = out.filter(pl.col(f"lower_CI_{allele}") > pl.col(f"upper_CI_{allele}"))
        if bad.height:
            raise ValueError(f"{path}: lower_CI_{allele} > upper_CI_{allele} in {bad.height} rows")
    return out


def build() -> pl.DataFrame:
    issues = Issues(TABLE)
    files = discover(issues)
    frames = []
    for t, f in files:
        try:
            frames.append(read_one(t, f))
        except Exception as e:
            issues.add(t, "skipped", f"unreadable: {type(e).__name__}: {e}", f)
    log(f"{TABLE}: read {len(frames)} WES tumours")
    df = (pl.concat(frames, how="diagonal_relaxed").select([pl.col(c).cast(t) for c, t in SCHEMA.items()])
          if frames else pl.DataFrame(schema=SCHEMA))
    dup = df.filter(pl.struct("tumour_id", "sample", "segment").is_duplicated())
    if dup.height:
        raise ValueError(f"{TABLE}: duplicate (tumour_id, sample, segment):\n{dup.head()}")
    df = df.sort("tumour_id", "sample", "chr", "start", nulls_last=True)
    out = canonical_output_path(TABLE)
    df.write_parquet(out)
    log(f"wrote {out} ({df.height} rows × {df.width} cols)")
    issues.write()
    return df


if __name__ == "__main__":
    build()
