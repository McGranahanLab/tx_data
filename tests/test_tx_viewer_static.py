"""Opt-in tx_viewer_static step: PDFs copied into data/tx_viewer_static/ and indexed (2026-12-03)."""

from __future__ import annotations

import os

import polars as pl
import pytest

from tx_data import catalog


@pytest.fixture
def static(tmp_path, monkeypatch):
    """Build the prerequisite tables on the committed mock, then run the step into a temp static dir."""
    monkeypatch.delenv("TX_NEMO_ROOT", raising=False)
    from tx_data.builds import BUILDERS, tx_viewer_static as m

    for t in ("clone_proportions", "purity_ploidy", "conipher_mutations", "conipher_tree_edges",
              "conipher_cluster_info", "wgs_battenberg_inventory", "wgs_clone_proportions",
              "wgs_conipher_mutations", "wgs_conipher_tree_edges", "wgs_conipher_cluster_info"):
        BUILDERS[t]()
    monkeypatch.setattr(m, "STATIC_DIR", tmp_path / "tx_viewer_static")
    monkeypatch.setattr(m, "canonical_output_path", lambda name: tmp_path / f"{name}.parquet")
    return m, tmp_path


def test_copies_index_and_issues(static):
    m, tmp = static
    summary = m.build()
    wes = pl.read_parquet(tmp / "tx_viewer_static.parquet")
    wgs = pl.read_parquet(tmp / "wgs_tx_viewer_static.parquet")
    assert [c["name"] for c in catalog.load_catalog("tx_viewer_static")["columns"]] == wes.columns
    assert [c["name"] for c in catalog.load_catalog("wgs_tx_viewer_static")["columns"]] == wgs.columns
    assert set(wes["kind"]) == {"mutation_copynumber", "tree_plot", "ascat_all_solutions"}
    assert set(wgs["kind"]) == {"mutation_copynumber", "tree_plot"}
    assert summary["ran"] and summary["tables"]["tx_viewer_static"]["copied"] == wes.height
    for r in wes.iter_rows(named=True):
        copy = m.STATIC_DIR / r["static_path"]
        assert copy.read_bytes().startswith(b"%PDF") and copy.stat().st_size == r["size_bytes"]
        assert r["static_path"].startswith(f"wes/{r['tumour_id']}/{r['kind']}/")
        assert (r["sample_name_hash"] is None) == (r["kind"] != "ascat_all_solutions")
    # the mock's deliberate gaps are reported, not fatal
    from tx_data.builds._base import ISSUES_DIR

    issues = pl.read_csv(ISSUES_DIR / "tx_viewer_static.tsv", separator="\t")
    reasons = " ".join(issues["reason"])
    assert "no tree_plot PDF" in reasons and "no ascat_all_solutions PDF for" in reasons


def test_second_run_copies_only_changed_files(static):
    m, tmp = static
    m.build()
    again = m.build()
    assert again["tables"]["tx_viewer_static"]["copied"] == 0
    wes = pl.read_parquet(tmp / "tx_viewer_static.parquet")
    src = wes.filter(pl.col("kind") == "tree_plot").row(0, named=True)["source_path"]
    st = os.stat(src)
    os.utime(src, (st.st_atime, st.st_mtime + 60))
    try:
        third = m.build()
        assert third["tables"]["tx_viewer_static"]["copied"] == 1
    finally:
        os.utime(src, (st.st_atime, st.st_mtime))


def test_build_all_records_whether_the_step_ran():
    import json
    from pathlib import Path

    repo = Path(__file__).resolve().parents[1]
    src = (repo / "scripts" / "build_all.py").read_text()
    assert "--with-viewer-static" in src and '"viewer_static"' in src
    manifest = repo / "data" / "_build_manifest.json"
    if manifest.is_file():   # a build ran in this checkout: the field must be present
        assert "viewer_static" in json.loads(manifest.read_text())
