"""alpaca_wgd_ratios is computed in tx_data from alpaca + alpaca_trees (Piotr, 2026-12-18).

The mock `wgd_ratio_scores.csv` files were written by the real ALPACA `calculate_wgd_ratios`
(scripts/generate_mock_alpaca_wgd.py), so they are the reference for the port.
"""

from __future__ import annotations

import polars as pl
import pytest
from polars.testing import assert_frame_equal

from tx_data.builds._base import Issues
from tx_data.builds.alpaca_wgd_ratios import SCHEMA, compute, read_wgd_ratio_file
from tx_data.paths import REPO_ROOT

ALPACA_RESULTS = (REPO_ROOT / "nemo_mock/project/proj-tracerx-lung/tctProjects/CN-CCF/tracerx800/hg19/"
                  "alpaca_output/tx842/default_run/tumour_results")


@pytest.fixture(scope="module")
def inputs():
    from tx_data.builds import BUILDERS

    return BUILDERS["alpaca"](), BUILDERS["alpaca_trees"]()


def test_matches_real_alpaca_output(inputs):
    cn, tree = inputs
    files = sorted(ALPACA_RESULTS.glob("*/wgd_ratio_scores.csv"))
    assert files, ALPACA_RESULTS
    ref = pl.concat([read_wgd_ratio_file(f, f.parent.name) for f in files]).sort("tumour_id", "clone")
    got = compute(cn, tree)
    assert got.columns == [*SCHEMA, "is_mrca"]
    assert_frame_equal(got.drop("is_mrca"), ref, check_exact=False, rel_tol=1e-12)
    assert (got.filter(pl.col("is_mrca"))["parent"] == "diploid").all()


def _cn(rows):
    return pl.DataFrame(rows, schema=["tumour_id", "segment", "clone", "pred_CN_A", "pred_CN_B"], orient="row")


def _tree(rows):
    return pl.DataFrame(rows, schema=["tumour_id", "child", "parent"], orient="row")


def test_by_hand_weights_zero_parent_and_skips():
    cn = _cn([
        # T1: clone1 (MRCA) and clone2 (child), two segments of 100 and 300 bp
        ("T1", "1_0_100", "clone1", 2, 0), ("T1", "1_100_400", "clone1", 2, 2),
        ("T1", "1_0_100", "clone2", 4, 0), ("T1", "1_100_400", "clone2", 2, 4),
        ("T2", "1_0_100", "clone1", 1, 1),                    # no tree
        ("T3", "1_0_100", "clone1", 1, 1), ("T3", "1_0_100", "clone9", 1, 1),   # clone9 not in tree
    ])
    tree = _tree([("T1", "clone1", "diploid"), ("T1", "clone2", "clone1"), ("T3", "clone1", "diploid")])
    issues = Issues("alpaca_wgd_ratios")
    got = compute(cn, tree, issues)
    assert got["tumour_id"].unique().to_list() == ["T1"]
    c1, c2 = got.row(0, named=True), got.row(1, named=True)
    assert c1["parent"] == "diploid" and c1["is_mrca"]
    assert c1["ratio_A"] == pytest.approx(2.0)                       # 2/1 on both
    assert c1["ratio_B"] == pytest.approx((0 * 100 + 2 * 300) / 400)
    assert c2["parent"] == "clone1"
    assert c2["ratio_A"] == pytest.approx((2 * 100 + 1 * 300) / 400)
    assert c2["segments_used_B"] == 1 and c2["weight_sum_B"] == 300.0  # parent B = 0 on 1_0_100: dropped
    assert c2["ratio_B"] == pytest.approx(2.0)
    assert c2["ratio_total"] == pytest.approx((4 / 2 * 100 + 6 / 4 * 300) / 400)
    reasons = {r["tumour_id"]: r["reason"] for r in issues.rows}
    assert set(reasons) == {"T2", "T3"}
    assert "no tree" in reasons["T2"] and "clone9" in reasons["T3"]


def test_parent_zero_everywhere_is_null():
    cn = _cn([("T1", "1_0_100", "clone1", 0, 1), ("T1", "1_0_100", "clone2", 1, 1)])
    got = compute(cn, _tree([("T1", "clone1", "diploid"), ("T1", "clone2", "clone1")]))
    c2 = got.filter(pl.col("clone") == "clone2").row(0, named=True)
    assert c2["ratio_A"] is None and c2["segments_used_A"] == 0 and c2["weight_sum_A"] == 0.0
    assert c2["ratio_B"] == pytest.approx(1.0)


def test_build_fails_loudly_without_trees(tmp_path, monkeypatch):
    """0 ratios from a non-empty alpaca must fail the build, not write an empty table (2026-12-18)."""
    from tx_data.builds import alpaca_wgd_ratios as mod

    _cn([("T1", "1_0_100", "clone1", 2, 2)]).write_parquet(tmp_path / "alpaca.parquet")
    _tree([]).cast(pl.String).write_parquet(tmp_path / "alpaca_trees.parquet")
    monkeypatch.setattr(mod, "canonical_output_path", lambda t: tmp_path / f"{t}.parquet")
    with pytest.raises(ValueError, match="0 ratios"):
        mod.build(tmp_path)
