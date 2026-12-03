"""alpaca_ci_modified_report (WES ALPACA reports/ci_modified_report.csv) on the committed mock (2026-12-03)."""

from __future__ import annotations

import polars as pl
import pytest

from tx_data import catalog


@pytest.fixture
def no_env(monkeypatch):
    monkeypatch.delenv("TX_NEMO_ROOT", raising=False)


def test_mock_report_joins_alpaca_ci(no_env):
    from tx_data.builds import BUILDERS

    rep = BUILDERS["alpaca_ci_modified_report"]()
    ci = BUILDERS["alpaca_ci"]()
    assert [c["name"] for c in catalog.load_catalog("alpaca_ci_modified_report")["columns"]] == rep.columns
    assert rep.height > 0
    hit = rep.join(ci, left_on=["tumour_id", "segment", "affected_sample"],
                   right_on=["tumour_id", "segment", "sample"], how="inner")
    assert hit.height == rep.height


def test_missing_report_gives_empty_table(no_env, monkeypatch, tmp_path):
    from tx_data.builds import alpaca_ci_modified_report as m

    monkeypatch.setattr(m, "resolve_source", lambda name: tmp_path / "nope.csv")
    monkeypatch.setattr(m, "canonical_output_path", lambda name: tmp_path / f"{name}.parquet")
    df = m.build()
    assert df.height == 0 and df.columns == list(m.SCHEMA)


def test_bad_allele_rejected(no_env, monkeypatch, tmp_path):
    from tx_data.builds import alpaca_ci_modified_report as m

    f = tmp_path / "r.csv"
    f.write_text("tumour_id,segment,affected_sample,affected_allele,min_ci\nT,1_1_2,S.R1..h,C,1.2\n")
    monkeypatch.setattr(m, "resolve_source", lambda name: f)
    monkeypatch.setattr(m, "canonical_output_path", lambda name: tmp_path / f"{name}.parquet")
    with pytest.raises(ValueError, match="A or B"):
        m.build()
    f.write_text("tumour_id,segment,affected_sample,affected_allele,min_ci\nT,1_1_2,S.R1..h,a,1.2\n")
    df = m.build()
    assert df["affected_allele"].to_list() == ["A"] and df["affected_sample"].to_list() == ["S-R1--h"]
