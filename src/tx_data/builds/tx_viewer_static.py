"""Opt-in build step: copy the TX viewer's PDFs into data/tx_viewer_static/ and index them.

Run by `scripts/build_all.py --with-viewer-static` (pixi task `build-full-static`; the daily Nemo cron passes it).
Default builds skip it, and an earlier copy stays in place (Piotr, 2026-12-02: the viewer derives everything from
the tx_data location; PDFs are COPIED, not referenced, so the viewer never reads the release tree directly).

Files (per tumour; per sample for the ASCAT solutions):
  kind                 WES (tx842_release)                                                          WGS (conipher_wgs_pdfs)
  mutation_copynumber  <p>/mutation_clusters/tumour_<n>/<p>_<n>_pyclone_cluster_assignment_copynumber_clean.pdf  <t>/<t>_pyclone_cluster_assignment_copynumber_clean.pdf
  tree_plot            <p>/mutation_trees/tumour_<n>/pytree_and_bar.pdf                             <t>/pytree_and_bar.pdf
  ascat_all_solutions  <p>/ascat/combined_qc/<s>/<s>.subclonal.mutcpn.AllSolutions.pdf              (no WGS source yet)

Tumours: those with CONIPHER output (conipher_* / wgs_conipher_* tables of this build, the same source of truth
as the ALPACA coverage check). ASCAT samples: the tumour's samples in clone_proportions and purity_ploidy.
A tumour or sample without a file is recorded in data/_issues/<table>.tsv (severity `missing`).

Copies go to data/tx_viewer_static/<cohort>/<tumour_id>/<kind>[/<sample>]/<source file name>, with the source
mtime. A file whose size and mtime are unchanged since the last run is not copied again and keeps its checksum,
so the daily run only reads new or changed PDFs. Files whose source disappeared are left on disk (not listed).

Tables (one per cohort, like every tx_data table): tx_viewer_static (WES), wgs_tx_viewer_static (WGS), columns
tumour_id, sample_name_hash, kind, static_path (relative to data/tx_viewer_static/), source_path, mtime_utc,
size_bytes, sha256.
"""

from __future__ import annotations

import hashlib
import shutil
from datetime import datetime, timezone
from pathlib import Path

import polars as pl

from tx_data.builds._base import DATA_DIR, Issues, canonical_output_path, log
from tx_data.sources import resolve_source

STATIC_DIR = DATA_DIR / "tx_viewer_static"
SCHEMA = {
    "tumour_id": pl.String, "sample_name_hash": pl.String, "kind": pl.String, "static_path": pl.String,
    "source_path": pl.String, "mtime_utc": pl.String, "size_bytes": pl.Int64, "sha256": pl.String,
}
TUMOUR_KINDS = ("mutation_copynumber", "tree_plot")
SAMPLE_KIND = "ascat_all_solutions"
COHORTS = {
    # cohort -> (table, sources entry, CONIPHER tables, sample tables (table, sample column))
    "wes": ("tx_viewer_static", "tx_viewer_static",
            ("conipher_mutations", "conipher_tree_edges", "conipher_cluster_info"),
            (("clone_proportions", "sample_id"), ("purity_ploidy", "sample_name_hash"))),
    "wgs": ("wgs_tx_viewer_static", "wgs_tx_viewer_static",
            ("wgs_conipher_mutations", "wgs_conipher_tree_edges", "wgs_conipher_cluster_info"),
            (("wgs_clone_proportions", "sample_name_hash"),)),
}


def _ids(data_dir: Path, table: str, col: str = "tumour_id") -> pl.DataFrame | None:
    p = data_dir / f"{table}.parquet"
    if not p.is_file():
        return None
    cols = ["tumour_id"] + ([col] if col != "tumour_id" else [])
    return pl.read_parquet(p, columns=cols).drop_nulls().unique()


def _tokens(tumour_id: str) -> dict[str, str]:
    patient, _, n = tumour_id.partition("-Tumour")
    return {"tumour_id": tumour_id, "patient_id": patient, "tumour_n": n or "1"}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _previous(table: str) -> dict[str, dict]:
    p = canonical_output_path(table)
    if not p.is_file():
        return {}
    try:
        return {r["static_path"]: r for r in pl.read_parquet(p).to_dicts()}
    except Exception:  # noqa: BLE001 - a broken old index just means re-hashing
        return {}


def _copy(src: Path, rel: Path, prev: dict[str, dict]) -> dict:
    st = src.stat()
    mtime = datetime.fromtimestamp(st.st_mtime, tz=timezone.utc).isoformat(timespec="seconds")
    dest = STATIC_DIR / rel
    old = prev.get(str(rel))
    unchanged = (dest.is_file() and old is not None and old["size_bytes"] == st.st_size
                 and old["mtime_utc"] == mtime and dest.stat().st_size == st.st_size)
    if not unchanged:
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dest)
    return {"static_path": str(rel), "source_path": str(src), "mtime_utc": mtime, "size_bytes": st.st_size,
            "sha256": old["sha256"] if unchanged else _sha256(dest), "_copied": not unchanged}


def build_cohort(cohort: str, data_dir: Path = DATA_DIR) -> tuple[pl.DataFrame, int]:
    table, source, conipher_tables, sample_tables = COHORTS[cohort]
    issues = Issues(table)
    tumours: set[str] = set()
    for t in conipher_tables:
        df = _ids(data_dir, t)
        if df is not None:
            tumours |= set(df["tumour_id"])
    samples: dict[str, set[str]] = {}
    for t, col in sample_tables:
        df = _ids(data_dir, t, col)
        if df is not None:
            for tid, s in df.select("tumour_id", col).iter_rows():
                samples.setdefault(tid, set()).add(s)
    if not tumours:
        log(f"{table}: no CONIPHER tumours in {data_dir}; build the tables first")

    prev = _previous(table)
    rows, copied = [], 0
    for tid in sorted(tumours):
        tok = _tokens(tid)
        jobs = [(k, None) for k in TUMOUR_KINDS] + [(SAMPLE_KIND, s) for s in sorted(samples.get(tid, ()))]
        for kind, sample in jobs:
            try:
                src = resolve_source(source, pattern_key=f"relative_path_pattern_{kind}",
                                     sample_name_hash=sample or "", **tok)
            except ValueError:
                continue                                  # no source pattern for this kind in this cohort
            if not src.is_file():
                what = f"{kind} PDF" + (f" for {sample}" if sample else "")
                issues.add(tid, "missing", f"no {what} on the source", src)
                continue
            rel = Path(cohort, tid, kind, *( [sample] if sample else [] ), src.name)
            try:
                rec = _copy(src, rel, prev)
            except OSError as e:
                issues.add(tid, "skipped", f"copy failed: {type(e).__name__}: {e}", src)
                continue
            copied += rec.pop("_copied")
            rows.append({"tumour_id": tid, "sample_name_hash": sample, "kind": kind, **rec})
    df = pl.DataFrame(rows, schema=SCHEMA) if rows else pl.DataFrame(schema=SCHEMA)
    df = df.sort("tumour_id", "kind", "sample_name_hash", nulls_last=True)
    out = canonical_output_path(table)
    df.write_parquet(out)
    log(f"wrote {out} ({df.height} files indexed, {copied} copied into {STATIC_DIR / cohort})")
    issues.write()
    return df, copied


def build(data_dir: Path = DATA_DIR) -> dict:
    """Both cohorts. Returns the summary build_all records in the manifest (`viewer_static`)."""
    summary: dict = {"ran": True, "static_dir": str(STATIC_DIR), "tables": {}}
    for cohort in COHORTS:
        df, copied = build_cohort(cohort, data_dir)
        summary["tables"][COHORTS[cohort][0]] = {"files": df.height, "copied": copied}
    return summary


if __name__ == "__main__":
    build()
