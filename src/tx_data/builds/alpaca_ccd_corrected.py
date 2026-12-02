"""Build alpaca_ccd_corrected → canonical Parquet.

ALPACA's clone copy number diversity (CCD) per tumour, computed by darwins_analysis
`alpaca_post_hoc_correction` on the corrected copy number (`ccd_corrected.tsv` in the correction's
--out dir; Piotr, 2026-12-02). Read from the same location as `alpaca_corrected`: `--source-dir`,
TX_ALPACA_CORRECTED_DIR, else the mock layout. A correction run older than 2026-12-02 has no
ccd_corrected.tsv: this table then fails in the build report and the other tables are unaffected.
"""

from __future__ import annotations

import os
from pathlib import Path

import polars as pl

from tx_data.builds._base import canonical_output_path, log
from tx_data.builds.alpaca_corrected import ENV_DIR
from tx_data.sources import resolve_source

TABLE = "alpaca_ccd_corrected"
FILE = "ccd_corrected.tsv"
SCHEMA = {"tumour_id": pl.String, "n_clones": pl.Int64, "ccd": pl.Float64, "ccd_original": pl.Float64,
          "ccd_delta": pl.Float64, "tumour_corrected": pl.Boolean,
          "most_different_clone_1": pl.String, "most_different_clone_2": pl.String}


def read_ccd(path) -> pl.DataFrame:
    df = pl.read_csv(path, separator="\t", null_values=["NA", ""], infer_schema_length=0)
    missing = [c for c in SCHEMA if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing columns {missing} (has {df.columns})")
    df = df.select(pl.col(c).str.to_lowercase().replace_strict({"true": True, "false": False}, return_dtype=pl.Boolean)
                   if t == pl.Boolean else pl.col(c).cast(t, strict=True) for c, t in SCHEMA.items())
    dup = df.filter(pl.col("tumour_id").is_duplicated())
    if dup.height:
        raise ValueError(f"{TABLE}: duplicate tumour_id:\n{dup.head()}")
    if df.filter(pl.col("ccd") < 0).height:
        raise ValueError(f"{TABLE}: negative ccd")
    return df


def source(source_dir: Path | None = None) -> Path:
    d = source_dir or (Path(os.environ[ENV_DIR]) if os.environ.get(ENV_DIR) else None)
    return Path(d) / FILE if d is not None else resolve_source(TABLE)


def build(source_dir: Path | None = None) -> pl.DataFrame:
    src = source(source_dir)
    log(f"read {src}")
    df = read_ccd(src)
    out = canonical_output_path(TABLE)
    df.write_parquet(out)
    log(f"wrote {out} ({df.height} tumours; {int((df['ccd_delta'] != 0).sum())} with a CCD change)")
    return df


if __name__ == "__main__":
    build()
