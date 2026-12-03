"""WES ALPACA coverage check: every tumour with CONIPHER output should have ALPACA results.

Run by `scripts/build_all.py` after all builders (Piotr, 2026-12-02: "the tx_data report should report all the
missing tumours; the source of truth are the ones which have CONIPHER output"). The CONIPHER tumours are the union
of `conipher_mutations`, `conipher_tree_edges` and `conipher_cluster_info`. For each WES ALPACA-derived table, every
CONIPHER tumour absent from it is added to that table's `data/_issues/<table>.tsv` with severity `missing` and a
reason saying where it is missing (ALPACA input or output run folder). Tumours the builder already recorded (e.g.
`skipped` for an unreadable file) are not repeated. The build never stops here.

Typical causes: the tumour is on the multi-tumour blacklist in the ALPACA pipeline's
`alpaca_input_generation/nextflow.config`, input generation failed, or the ALPACA run failed for it.
"""

from __future__ import annotations

from pathlib import Path

import polars as pl

from tx_data.builds._base import ISSUE_COLS, ISSUES_DIR, log

CONIPHER_TABLES = ("conipher_mutations", "conipher_tree_edges", "conipher_cluster_info")
# table -> side of the ALPACA run it comes from
ALPACA_TABLES = {
    "clone_proportions": "input",
    "msai_segments": "input",
    "alpaca_ci": "input",
    "alpaca_trees": "input",
    "alpaca": "output",
    "alpaca_wgd_ratios": "output",
    "alpaca_all_solutions": "output",
    "alpaca_elbow": "output",
}


def _tumours(data_dir: Path, table: str) -> set[str] | None:
    p = data_dir / f"{table}.parquet"
    if not p.is_file():
        return None
    return set(pl.read_parquet(p, columns=["tumour_id"])["tumour_id"].drop_nulls().unique().to_list())


def _reason(tumour_id: str, side: str, in_input: set[str], in_output: set[str], input_root: Path) -> str:
    if tumour_id not in in_input:
        return ("has CONIPHER output but no ALPACA input folder (blacklisted in "
                "alpaca_input_generation/nextflow.config, or input generation failed)")
    if side == "output" and tumour_id not in in_output:
        return "has CONIPHER output and ALPACA input, but no ALPACA output (ALPACA run failed or not run for it)"
    return f"has CONIPHER output but is missing from this table (ALPACA {side} file absent or unreadable)"


def check(data_dir: Path, failed: set[str] = frozenset()) -> dict[str, int]:
    """Append `missing` rows to the ALPACA tables' issue files. Returns {table: n_missing}."""
    from tx_data.sources import alt_root

    conipher: set[str] = set()
    for t in CONIPHER_TABLES:
        conipher |= (_tumours(data_dir, t) or set()) if t not in failed else set()
    if not conipher:
        log("alpaca_coverage: no CONIPHER tumours built; check skipped")
        return {}

    input_root = alt_root("alpaca_wes_input")
    in_input = {d.name for d in input_root.iterdir() if d.is_dir()} if input_root.is_dir() else set()
    in_output = (_tumours(data_dir, "alpaca") or set()) if "alpaca" not in failed else set()

    counts: dict[str, int] = {}
    ISSUES_DIR.mkdir(parents=True, exist_ok=True)
    for table, side in ALPACA_TABLES.items():
        if table in failed:
            continue
        have = _tumours(data_dir, table) or set()
        path = ISSUES_DIR / f"{table}.tsv"
        old = (pl.read_csv(path, separator="\t", infer_schema_length=0) if path.is_file()
               else pl.DataFrame(schema={c: pl.String for c in ISSUE_COLS}))
        old = old.filter(pl.col("severity") != "missing")          # idempotent if run twice
        already = set(old["tumour_id"].to_list())
        rows = [{"table": table, "tumour_id": t, "severity": "missing",
                 "reason": _reason(t, side, in_input, in_output, input_root),
                 "path": str(input_root / t) if side == "input" else str(alt_root("alpaca_wes_output"))}
                for t in sorted(conipher - have - already)]
        new = pl.concat([old, pl.DataFrame(rows, schema={c: pl.String for c in ISSUE_COLS})], how="diagonal_relaxed")
        new.write_csv(path, separator="\t")
        counts[table] = len(rows)
    log(f"alpaca_coverage: {len(conipher)} CONIPHER tumours; missing per ALPACA table: "
        + ", ".join(f"{t}={n}" for t, n in counts.items()))
    return counts
