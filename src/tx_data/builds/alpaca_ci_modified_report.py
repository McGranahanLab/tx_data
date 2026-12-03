"""Build alpaca_ci_modified_report (WES) → canonical Parquet.

ALPACA's cohort-wide `reports/ci_modified_report.csv` in the output run folder: one row per (tumour, segment,
sample, allele) whose confidence interval ALPACA widened to a minimum width (`min_ci`) before fitting. The TX
viewer's Segment view applies these widenings when it draws the intervals (plan txviewer-tx_data T8c, 2026-12-03).

A tumour absent from the report had no interval widened; that is normal, so the coverage check does not
report it. A missing report file is logged and gives an empty table (the run may not write one when nothing
was widened): TO CONFIRM with the ALPACA authors.
"""

from __future__ import annotations

import polars as pl

from tx_data.builds._base import Issues, canonical_output_path, log
from tx_data.builds._wes_release_files import dash_sample
from tx_data.sources import resolve_source

TABLE = "alpaca_ci_modified_report"
SOURCE_COLS = ("tumour_id", "segment", "affected_sample", "affected_allele", "min_ci")
SCHEMA = {
    "tumour_id": pl.String, "segment": pl.String, "affected_sample": pl.String,
    "affected_allele": pl.String, "min_ci": pl.Float64, "timestamp": pl.String, "source_file": pl.String,
}


def build() -> pl.DataFrame:
    issues = Issues(TABLE)
    path = resolve_source(TABLE)
    if not path.is_file():
        log(f"{TABLE}: no report at {path}; writing an empty table")
        df = pl.DataFrame(schema=SCHEMA)
    else:
        df = pl.read_csv(path, infer_schema_length=0, null_values=["NA", "NaN", ""])
        missing = [c for c in SOURCE_COLS if c not in df.columns]
        if missing:
            raise ValueError(f"{path}: missing required columns {missing} (has {df.columns})")
        for c in SCHEMA:
            if c not in df.columns:
                df = df.with_columns(pl.lit(None, dtype=pl.String).alias(c))
        df = df.select([pl.col(c).cast(t) for c, t in SCHEMA.items()])
        df = df.with_columns(
            dash_sample("affected_sample"),
            pl.col("affected_allele").str.strip_chars().str.to_uppercase(),
        )
        bad = df.filter(~pl.col("affected_allele").is_in(["A", "B"]) & pl.col("affected_allele").is_not_null())
        if bad.height:
            raise ValueError(f"{path}: affected_allele must be A or B, got {sorted(set(bad['affected_allele']))}")
        if df.filter(pl.col("min_ci") < 0).height:
            raise ValueError(f"{path}: negative min_ci")
        df = df.sort("tumour_id", "segment", "affected_sample", nulls_last=True)
    out = canonical_output_path(TABLE)
    df.write_parquet(out)
    log(f"wrote {out} ({df.height} rows × {df.width} cols)")
    issues.write()
    return df


if __name__ == "__main__":
    build()
