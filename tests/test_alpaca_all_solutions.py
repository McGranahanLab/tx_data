"""alpaca_all_solutions + alpaca_elbow (WES ALPACA all_solutions folders) on the committed mock (2026-12-03)."""

from __future__ import annotations

import polars as pl
import pytest

from tx_data import catalog


@pytest.fixture(scope="module")
def built():
    mp = pytest.MonkeyPatch()
    mp.delenv("TX_NEMO_ROOT", raising=False)
    from tx_data.builds import BUILDERS

    yield BUILDERS["alpaca_all_solutions"](), BUILDERS["alpaca_elbow"](), BUILDERS["alpaca"]()
    mp.undo()


def test_catalog_columns(built):
    sol, elbow, _ = built
    assert [c["name"] for c in catalog.load_catalog("alpaca_all_solutions")["columns"]] == sol.columns
    assert [c["name"] for c in catalog.load_catalog("alpaca_elbow")["columns"]] == elbow.columns


def test_selected_solution_is_the_alpaca_output(built):
    sol, elbow, alpaca = built
    sel = elbow.filter(pl.col("selected_by_s_type").is_not_null()).select(
        "tumour_id", "segment", pl.col("selected_by_s_type").alias("allowed_complexity"))
    chosen = sol.join(sel, on=["tumour_id", "segment", "allowed_complexity"])
    a = alpaca.select("tumour_id", "segment", "clone", "pred_CN_A", "pred_CN_B").sort(
        "tumour_id", "segment", "clone")
    b = chosen.select("tumour_id", "segment", "clone", "pred_CN_A", "pred_CN_B").sort(
        "tumour_id", "segment", "clone")
    assert a.equals(b)
    assert set(elbow["tumour_id"]) == set(alpaca["tumour_id"])


def test_readers_reject_bad_files(tmp_path):
    from tx_data.builds import alpaca_all_solutions as m

    f = tmp_path / "all_T.csv"
    f.write_text("clone,pred_CN_A,pred_CN_B,allowed_complexity,tumour_id,segment\nclone1,1,1,4,X,1_1_2\n")
    with pytest.raises(ValueError, match="does not match the folder"):
        m.read_solutions("T", f)
    f.write_text("clone,pred_CN_A,allowed_complexity,segment\nclone1,1,4,1_1_2\n")
    with pytest.raises(ValueError, match="missing required columns"):
        m.read_solutions("T", f)
    e = tmp_path / "T_elbow_table.csv"
    e.write_text("segment,allowed_complexity,D_score,selected_by_s_type\n1_1_2,4,1.5,\n1_1_2,6,0.5,6.0\n")
    df = m.read_elbow("T", e)
    assert df["selected_by_s_type"].to_list() == [None, 6]
    assert df["tumour_id"].to_list() == ["T", "T"]
