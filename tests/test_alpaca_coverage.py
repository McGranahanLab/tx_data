"""alpaca_coverage: every CONIPHER tumour missing from a WES ALPACA table is reported (Piotr, 2026-12-02)."""

from __future__ import annotations

import polars as pl

from tx_data.builds import _base, alpaca_coverage as cov


def _write(d, table, tumours):
    pl.DataFrame({"tumour_id": tumours}).write_parquet(d / f"{table}.parquet")


def test_missing_tumours_reported_with_side(tmp_path, monkeypatch):
    issues = tmp_path / "_issues"
    monkeypatch.setattr(cov, "ISSUES_DIR", issues)
    inp = tmp_path / "alpaca_input"
    (inp / "T1").mkdir(parents=True)
    (inp / "T2").mkdir()
    import tx_data.sources as src
    monkeypatch.setattr(src, "alt_root", lambda alias, root=None: inp if alias.endswith("input") else tmp_path / "out")

    _write(tmp_path, "conipher_mutations", ["T1", "T2", "T3"])          # T3: no ALPACA input at all
    for t in ("clone_proportions", "msai_segments", "alpaca_ci", "alpaca_trees"):
        _write(tmp_path, t, ["T1", "T2"])
    _write(tmp_path, "alpaca", ["T1"])                                   # T2: input but no output
    _write(tmp_path, "alpaca_wgd_ratios", ["T1"])
    _write(tmp_path, "alpaca_all_solutions", ["T1"])
    _write(tmp_path, "alpaca_elbow", ["T1"])
    issues.mkdir()
    pl.DataFrame({"table": ["alpaca"], "tumour_id": ["T2"], "severity": ["skipped"], "reason": ["unreadable"],
                  "path": [""]}).write_csv(issues / "alpaca.tsv", separator="\t")

    counts = cov.check(tmp_path)
    assert counts == {"clone_proportions": 1, "msai_segments": 1, "alpaca_ci": 1, "alpaca_trees": 1, "alpaca": 1,
                      "alpaca_wgd_ratios": 2, "alpaca_all_solutions": 2, "alpaca_elbow": 2}
    a = pl.read_csv(issues / "alpaca.tsv", separator="\t")
    assert a.filter(pl.col("severity") == "missing")["tumour_id"].to_list() == ["T3"]   # T2 already skipped
    w = pl.read_csv(issues / "alpaca_wgd_ratios.tsv", separator="\t").sort("tumour_id")
    assert w["tumour_id"].to_list() == ["T2", "T3"]
    assert "no ALPACA output" in w["reason"][0] and "no ALPACA input" in w["reason"][1]

    cov.check(tmp_path)                                                  # idempotent
    assert pl.read_csv(issues / "alpaca_wgd_ratios.tsv", separator="\t").height == 2


def test_sandbox_build_reports_mock_tumours_without_alpaca():
    """The WES mock has LTX0009/LTX0010 with CONIPHER output and no ALPACA run folders."""
    df = pl.read_csv(_base.DATA_DIR / "build_issues.tsv", separator="\t", infer_schema_length=0)
    miss = df.filter(pl.col("severity") == "missing")
    for t in cov.ALPACA_TABLES:
        assert set(miss.filter(pl.col("table") == t)["tumour_id"]) == {"LTX0009-Tumour1", "LTX0010-Tumour1"}, t
