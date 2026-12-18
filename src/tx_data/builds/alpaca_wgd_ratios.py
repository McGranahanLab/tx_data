"""Build alpaca_wgd_ratios → canonical Parquet, computed inside tx_data.

ALPACA's per-clone WGD ratios (`alpaca wgd`, `analysis.calculate_wgd_ratios`), computed here from
two tx_data tables instead of read from per-tumour `wgd_ratio_scores.csv` files (Piotr,
2026-12-18: the WES ALPACA Nextflow run doesn't run `alpaca wgd`, so the files don't exist; the
ratios belong in tx_data and everything downstream reads them from here):

  * `alpaca`        per-(tumour × segment × clone) pred_CN_A / pred_CN_B
  * `alpaca_trees`  the tree ALPACA was given (its input `tree_paths.json`), child -> parent

Port of `calculate_wgd_ratios` (McGranahanLab/ALPACA-model 79cf12d, alpaca/analysis.py:120).
For each clone, parent = its parent in the tree; the MRCA's parent is `diploid` (CN 1|1 at every
segment). Segment length = end - start, from the segment name. Per allele X ∈ {A, B, total}, over
the segments where the parent's CN_X > 0:

    ratio_X = Σ len · CN_child,X / CN_parent,X  /  Σ len
    segments_used_X = number of those segments,  weight_sum_X = Σ len

No such segment -> ratio_X null (ALPACA: NaN), segments_used_X 0, weight_sum_X 0.
Where ALPACA raises for a tumour (clone without a parent in the tree, parent CN missing for a
segment, non-positive segment length) the tumour is left out and listed in the build issues.
`tests/test_alpaca_wgd_ratios_compute.py` checks the port against real ALPACA output.
"""

from __future__ import annotations

from pathlib import Path

import polars as pl

from tx_data.builds._base import Issues, canonical_output_path, log

TABLE = "alpaca_wgd_ratios"
INPUTS = ("alpaca", "alpaca_trees")

SCHEMA = {
    "tumour_id": pl.String,
    "clone": pl.String,
    "parent": pl.String,
    "ratio_A": pl.Float64,
    "ratio_B": pl.Float64,
    "ratio_total": pl.Float64,
    "segments_used_A": pl.Int64,
    "segments_used_B": pl.Int64,
    "segments_used_total": pl.Int64,
    "weight_sum_A": pl.Float64,
    "weight_sum_B": pl.Float64,
    "weight_sum_total": pl.Float64,
}
ALLELES = {"A": ("pred_CN_A", "parent_A"), "B": ("pred_CN_B", "parent_B"), "total": ("child_total", "parent_total")}


def compute(cn: pl.DataFrame, tree: pl.DataFrame, issues: Issues | None = None) -> pl.DataFrame:
    """ALPACA WGD ratios for every tumour in `cn` (tumour_id, segment, clone, pred_CN_A, pred_CN_B)
    with a tree in `tree` (tumour_id, child, parent). Returns SCHEMA + is_mrca."""
    issues = issues or Issues(TABLE)
    cn = cn.select(
        pl.col("tumour_id").cast(pl.String), pl.col("segment").cast(pl.String), pl.col("clone").cast(pl.String),
        pl.col("pred_CN_A").cast(pl.Int64), pl.col("pred_CN_B").cast(pl.Int64),
    )
    parts = pl.col("segment").str.split("_")
    cn = cn.with_columns(
        (parts.list.get(-1, null_on_oob=True).cast(pl.Int64, strict=False)
         - parts.list.get(-2, null_on_oob=True).cast(pl.Int64, strict=False)).cast(pl.Float64).alias("seg_len"))
    tree = tree.select(pl.col("tumour_id").cast(pl.String), pl.col("child").cast(pl.String).alias("clone"),
                       pl.col("parent").cast(pl.String)).unique()

    bad: dict[str, str] = {}

    def drop(frame: pl.DataFrame, reason: str) -> None:
        for t in frame["tumour_id"].unique().sort().to_list():
            bad.setdefault(t, reason)

    tumours_with_tree = set(tree["tumour_id"].to_list())
    drop(cn.filter(~pl.col("tumour_id").is_in(list(tumours_with_tree))), "no tree in alpaca_trees")
    nulls = cn.filter(pl.any_horizontal(pl.col("pred_CN_A", "pred_CN_B", "segment", "clone").is_null()))
    drop(nulls, "null CN, segment or clone in alpaca")
    drop(cn.filter(pl.col("seg_len").is_null() | (pl.col("seg_len") <= 0)),
         "segment name without a positive length (expected <chr>_<start>_<end>)")

    df = cn.join(tree, on=["tumour_id", "clone"], how="left")
    orphan = df.filter(pl.col("parent").is_null() & pl.col("tumour_id").is_in(list(tumours_with_tree)))
    for (t,), g in orphan.group_by("tumour_id"):
        bad.setdefault(t, f"clone(s) not in alpaca_trees: {', '.join(sorted(set(g['clone'].to_list())))}")

    parent_cn = pl.concat([
        cn.select("tumour_id", pl.col("clone").alias("parent"), "segment",
                  pl.col("pred_CN_A").alias("parent_A"), pl.col("pred_CN_B").alias("parent_B")),
        cn.select("tumour_id", "segment").unique().select(
            "tumour_id", pl.lit("diploid").alias("parent"), "segment",
            pl.lit(1, pl.Int64).alias("parent_A"), pl.lit(1, pl.Int64).alias("parent_B")),
    ])
    df = df.filter(pl.col("parent").is_not_null()).join(parent_cn, on=["tumour_id", "parent", "segment"], how="left")
    drop(df.filter(pl.col("parent_A").is_null() | pl.col("parent_B").is_null()),
         "parent clone has no copy number for some of the child's segments")

    if bad:
        df = df.filter(~pl.col("tumour_id").is_in(list(bad)))
        for t, reason in sorted(bad.items()):
            issues.add(t, "skipped", reason)
        log(f"warning: {TABLE}: {len(bad)} tumour(s) skipped (see build issues)")

    df = df.with_columns((pl.col("pred_CN_A") + pl.col("pred_CN_B")).alias("child_total"),
                         (pl.col("parent_A") + pl.col("parent_B")).alias("parent_total"))
    aggs = []
    for k, (child, par) in ALLELES.items():
        valid = pl.col(par) > 0
        w = pl.when(valid).then(pl.col("seg_len")).otherwise(0.0)
        num = pl.when(valid).then(pl.col(child) / pl.col(par) * pl.col("seg_len")).otherwise(0.0)
        aggs += [num.sum().alias(f"_num_{k}"), w.sum().alias(f"weight_sum_{k}"),
                 valid.sum().cast(pl.Int64).alias(f"segments_used_{k}")]
    out = df.group_by("tumour_id", "clone", "parent").agg(aggs)
    out = out.with_columns(
        pl.when(pl.col(f"weight_sum_{k}") > 0).then(pl.col(f"_num_{k}") / pl.col(f"weight_sum_{k}"))
        .otherwise(None).cast(pl.Float64).alias(f"ratio_{k}") for k in ALLELES)
    out = (out.select(pl.col(c).cast(t) for c, t in SCHEMA.items())
              .with_columns((pl.col("parent") == "diploid").alias("is_mrca"))
              .sort("tumour_id", "clone"))
    return out


def read_wgd_ratio_file(path: Path, tumour_dir: str) -> pl.DataFrame:
    """Read one ALPACA `wgd_ratio_scores.csv` (all 12 columns required).

    Not used by the build any more (the ratios are computed, see `compute`); kept to compare the
    port with real `alpaca wgd` output."""
    df = pl.read_csv(
        path,
        null_values=["NA", "", "nan", "NaN"],
        infer_schema_length=10000,
        schema_overrides={c: t for c, t in SCHEMA.items() if t == pl.String},
    )
    missing = [c for c in SCHEMA if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing required columns {missing} "
                         "(expected the 12-column release format)")
    df = df.select(pl.col(c).cast(t, strict=True) for c, t in SCHEMA.items())
    df = df.with_columns(pl.col(pl.Float64).fill_nan(None))
    ids = set(df["tumour_id"].unique())
    if ids != {tumour_dir}:
        raise ValueError(f"{path}: tumour_id {sorted(ids)} != directory {tumour_dir!r}")
    return df


def build(data_dir: Path | None = None) -> pl.DataFrame:
    """Compute from the built `alpaca` and `alpaca_trees` parquets (build those first)."""
    paths = {t: (Path(data_dir) / f"{t}.parquet" if data_dir else canonical_output_path(t)) for t in INPUTS}
    for t, p in paths.items():
        if not p.is_file():
            raise FileNotFoundError(f"{TABLE}: {p} not found; build {t} first")
    cn = pl.read_parquet(paths["alpaca"], columns=["tumour_id", "segment", "clone", "pred_CN_A", "pred_CN_B"])
    tree = pl.read_parquet(paths["alpaca_trees"])
    log(f"{TABLE}: computing from alpaca ({cn['tumour_id'].n_unique()} tumours) "
        f"+ alpaca_trees ({tree['tumour_id'].n_unique()} tumours)")
    issues = Issues(TABLE)
    df = compute(cn, tree, issues)
    if cn.height and not df.height:
        raise ValueError(f"{TABLE}: 0 ratios from {cn['tumour_id'].n_unique()} ALPACA tumours "
                         f"(alpaca_trees has {tree['tumour_id'].n_unique()}); check alpaca_trees and the issues")
    out = canonical_output_path(TABLE)
    df.write_parquet(out)
    log(f"wrote {out} ({df.height} rows × {df.width} cols; {df['tumour_id'].n_unique()} tumours)")
    issues.write()
    return df


if __name__ == "__main__":
    build()
