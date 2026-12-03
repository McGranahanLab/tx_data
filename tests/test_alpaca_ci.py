"""alpaca_ci (WES ALPACA input ci_table.csv) on the committed mock (TX viewer Segment view, 2026-12-03)."""

from __future__ import annotations

import polars as pl
import pytest

from tx_data import catalog


@pytest.fixture(scope="module")
def built():
    mp = pytest.MonkeyPatch()
    mp.delenv("TX_NEMO_ROOT", raising=False)
    from tx_data.builds import BUILDERS

    yield BUILDERS["alpaca_ci"](), BUILDERS["msai_segments"]()
    mp.undo()


def test_catalog_columns_and_join_with_msai_segments(built):
    ci, seg = built
    assert [c["name"] for c in catalog.load_catalog("alpaca_ci")["columns"]] == ci.columns
    assert ci.height == seg.height
    keys = ["tumour_id", "sample", "chr", "start", "end"]
    joined = seg.join(ci, on=keys, how="inner")
    assert joined.height == seg.height
    # the mock interval contains the observed copy number
    assert ((joined["lower_CI_A"] <= joined["cn_a"]) & (joined["cn_a"] <= joined["upper_CI_A"])).all()
    assert ci["chr"].str.starts_with("chr").sum() == 0


def test_rejects_bad_files(tmp_path):
    from tx_data.builds import alpaca_ci

    f = tmp_path / "ci_table.csv"
    f.write_text("segment,sample,lower_CI_A,upper_CI_A,lower_CI_B,upper_CI_B,tumour_id\n"
                 "1_10_20,S.R1..h,1,2,0,1,LTX0002-Tumour1\n")
    with pytest.raises(ValueError, match="does not match the folder"):
        alpaca_ci.read_one("LTX0001-Tumour1", f)
    f.write_text("segment,sample,lower_CI_A,upper_CI_A\n1_10_20,S,1,2\n")
    with pytest.raises(ValueError, match="missing required columns"):
        alpaca_ci.read_one("LTX0001-Tumour1", f)
    f.write_text("segment,sample,lower_CI_A,upper_CI_A,lower_CI_B,upper_CI_B\n1_10_20,S.R1..h,3,2,0,1\n")
    with pytest.raises(ValueError, match="lower_CI_A > upper_CI_A"):
        alpaca_ci.read_one("LTX0001-Tumour1", f)


def test_reads_r_style_samples_without_ci_value(tmp_path):
    from tx_data.builds import alpaca_ci

    f = tmp_path / "ci_table.csv"
    f.write_text("segment,sample,lower_CI_A,upper_CI_A,lower_CI_B,upper_CI_B\n1_10_20,S.R1..h,1,2,0,1\n")
    df = alpaca_ci.read_one("LTX0001-Tumour1", f)
    assert df["sample"].to_list() == ["S-R1--h"]
    assert df["ci_value"].to_list() == [None]
    assert (df["start"].to_list(), df["end"].to_list()) == ([10], [20])
