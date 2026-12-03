"""Build alpaca_all_solutions and alpaca_elbow (WES) → canonical Parquet.

ALPACA keeps, per tumour, every candidate solution it fitted at each allowed complexity, and the elbow
table it chose the final complexity from (plan txviewer-tx_data T8d, 2026-12-03):

  <alpaca_wes_output>/all_solutions/<tumour_id>/all_solutions/all_<tumour_id>.csv
      clone, pred_CN_A, pred_CN_B, allowed_complexity, tumour_id, segment   -> alpaca_all_solutions
  <alpaca_wes_output>/all_solutions/<tumour_id>/all_solutions/<tumour_id>_elbow_table.csv
      segment, allowed_complexity, D_score, selected_by_s_type               -> alpaca_elbow

Both are genome-wide per tumour (every segment). The TX viewer's Segment view plots the elbow curve and lets
the user switch the segment fit to another complexity. Tumour folders are discovered under `all_solutions/`;
a tumour with one file but not the other is recorded in that table's _issues.
"""

from __future__ import annotations

from pathlib import Path

import polars as pl

from tx_data.builds._base import Issues, canonical_output_path, log
from tx_data.sources import resolve_source

TABLE = "alpaca_all_solutions"
ELBOW_TABLE = "alpaca_elbow"
SCHEMA = {
    "tumour_id": pl.String, "segment": pl.String, "allowed_complexity": pl.Int64, "clone": pl.String,
    "pred_CN_A": pl.Int64, "pred_CN_B": pl.Int64,
}
ELBOW_SCHEMA = {
    "tumour_id": pl.String, "segment": pl.String, "allowed_complexity": pl.Int64, "D_score": pl.Float64,
    "selected_by_s_type": pl.Int64,
}


def _discover(table: str, issues: Issues) -> list[tuple[str, Path]]:
    probe = resolve_source(table, tumour_id="__probe__")
    root = probe.parent.parent.parent                   # <alpaca_wes_output>/all_solutions/
    if not root.is_dir():
        log(f"{table}: all_solutions root does not exist: {root}")
        return []
    found = []
    for d in sorted(root.iterdir()):
        if not d.is_dir():
            continue
        f = resolve_source(table, tumour_id=d.name)
        if f.is_file():
            found.append((d.name, f))
        else:
            issues.add(d.name, "skipped", f"all_solutions folder has no {f.name}", f)
    return found


def _check_tumour(df: pl.DataFrame, tumour_id: str, path: Path) -> None:
    if "tumour_id" in df.columns:
        bad = set(df["tumour_id"].drop_nulls()) - {tumour_id}
        if bad:
            raise ValueError(f"{path}: tumour_id {sorted(bad)} does not match the folder ({tumour_id})")


def read_solutions(tumour_id: str, path: Path) -> pl.DataFrame:
    df = pl.read_csv(path, infer_schema_length=0, null_values=["NA", "NaN", ""])
    missing = [c for c in SCHEMA if c != "tumour_id" and c not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing required columns {missing} (has {df.columns})")
    _check_tumour(df, tumour_id, path)
    return df.with_columns(pl.lit(tumour_id).alias("tumour_id")).select(
        [pl.col(c).cast(t, strict=True) for c, t in SCHEMA.items()])


def read_elbow(tumour_id: str, path: Path) -> pl.DataFrame:
    df = pl.read_csv(path, infer_schema_length=0, null_values=["NA", "NaN", ""])
    missing = [c for c in ("segment", "allowed_complexity", "D_score") if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing required columns {missing} (has {df.columns})")
    _check_tumour(df, tumour_id, path)
    if "selected_by_s_type" not in df.columns:
        df = df.with_columns(pl.lit(None, dtype=pl.String).alias("selected_by_s_type"))
    # selected_by_s_type may be written as a float string ("6.0") by pandas
    df = df.with_columns(pl.col("selected_by_s_type").cast(pl.Float64).cast(pl.Int64))
    return df.with_columns(pl.lit(tumour_id).alias("tumour_id")).select(
        [pl.col(c).cast(t, strict=True) for c, t in ELBOW_SCHEMA.items()])


def _build(table: str, schema: dict, reader, key: tuple[str, ...]) -> pl.DataFrame:
    issues = Issues(table)
    frames = []
    for t, f in _discover(table, issues):
        try:
            frames.append(reader(t, f))
        except Exception as e:
            issues.add(t, "skipped", f"unreadable: {type(e).__name__}: {e}", f)
    log(f"{table}: read {len(frames)} WES tumours")
    df = pl.concat(frames, how="vertical") if frames else pl.DataFrame(schema=schema)
    dup = df.filter(pl.struct(*key).is_duplicated())
    if dup.height:
        raise ValueError(f"{table}: duplicate {key}:\n{dup.head()}")
    df = df.sort(*key)
    out = canonical_output_path(table)
    df.write_parquet(out)
    log(f"wrote {out} ({df.height} rows × {df.width} cols)")
    issues.write()
    return df


def build() -> pl.DataFrame:
    return _build(TABLE, SCHEMA, read_solutions, ("tumour_id", "segment", "allowed_complexity", "clone"))


def build_elbow() -> pl.DataFrame:
    return _build(ELBOW_TABLE, ELBOW_SCHEMA, read_elbow, ("tumour_id", "segment", "allowed_complexity"))


if __name__ == "__main__":
    build()
    build_elbow()
