"""alpaca_ccd_corrected: reads the correction's ccd_corrected.tsv (Piotr, 2026-12-02)."""

from __future__ import annotations

import polars as pl
import pytest

from tx_data.builds import alpaca_ccd_corrected as m
from tx_data.builds._base import DATA_DIR

HEADER = "\t".join(m.SCHEMA)


def test_reads_and_types(tmp_path):
    f = tmp_path / m.FILE
    f.write_text(HEADER + "\nT1\t3\t2.0\t4.0\t-2.0\ttrue\tclone1\tclone2\nT2\t1\t0.0\t0.0\t0.0\tfalse\tNA\tNA\n")
    df = m.read_ccd(f)
    assert df.schema == m.SCHEMA
    assert df["tumour_corrected"].to_list() == [True, False] and df["most_different_clone_1"][1] is None


def test_source_dir_and_missing_columns(tmp_path, monkeypatch):
    monkeypatch.delenv(m.ENV_DIR, raising=False)
    assert m.source(tmp_path) == tmp_path / m.FILE
    monkeypatch.setenv(m.ENV_DIR, str(tmp_path))
    assert m.source() == tmp_path / m.FILE
    (tmp_path / m.FILE).write_text("tumour_id\tccd\nT1\t1.0\n")
    with pytest.raises(ValueError, match="missing columns"):
        m.read_ccd(tmp_path / m.FILE)


def test_sandbox_build_covers_corrected_tumours():
    ccd = pl.read_parquet(DATA_DIR / "alpaca_ccd_corrected.parquet")
    cn = pl.read_parquet(DATA_DIR / "alpaca_corrected.parquet")
    assert set(ccd["tumour_id"]) == set(cn["tumour_id"])
    single = cn.group_by("tumour_id").agg(pl.col("clone").n_unique().alias("n")).filter(pl.col("n") == 1)
    assert (ccd.filter(pl.col("tumour_id").is_in(single["tumour_id"].to_list()))["ccd"] == 0).all()


def test_wgs_table_from_its_own_dir(tmp_path, monkeypatch):
    monkeypatch.delenv(m.ENV_DIR, raising=False)
    monkeypatch.setenv(m.WGS_ENV_DIR, str(tmp_path))
    assert m.source(None, m.WGS_TABLE, m.WGS_ENV_DIR) == tmp_path / m.FILE
    wgs = pl.read_parquet(DATA_DIR / "wgs_alpaca_ccd_corrected.parquet")
    assert set(wgs["tumour_id"]) == set(pl.read_parquet(DATA_DIR / "wgs_alpaca_corrected.parquet")["tumour_id"])
