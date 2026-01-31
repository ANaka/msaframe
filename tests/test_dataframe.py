"""Tests for DataFrame conversions - pandas and polars.

These tests are skipped if the respective library is not installed,
consistent with MSAFrame's zero-required-deps philosophy.
"""

import pytest


class TestToPandas:
    """Tests for to_pandas() conversion."""

    def test_basic_conversion(self, simple_msa):
        pd = pytest.importorskip("pandas")

        df = simple_msa.to_pandas()

        assert len(df) == 3
        assert "seq_id" in df.columns
        assert list(df["seq_id"]) == ["human", "mouse", "fish"]

    def test_columns_are_positions(self, simple_msa):
        pd = pytest.importorskip("pandas")

        df = simple_msa.to_pandas()

        # Columns should be seq_id plus 0-9 for each alignment column
        expected_cols = ["seq_id"] + list(range(10))
        assert list(df.columns) == expected_cols

    def test_residues_correct(self, simple_msa):
        pd = pytest.importorskip("pandas")

        df = simple_msa.to_pandas()

        # Check first row (human: MALW--KTGV)
        human_row = df[df["seq_id"] == "human"].iloc[0]
        assert human_row[0] == "M"
        assert human_row[3] == "W"
        assert human_row[4] == "-"
        assert human_row[5] == "-"
        assert human_row[6] == "K"

    def test_single_sequence(self, single_seq_msa):
        pd = pytest.importorskip("pandas")

        df = single_seq_msa.to_pandas()

        assert len(df) == 1
        assert df.iloc[0]["seq_id"] == "only"


class TestToPolars:
    """Tests for to_polars() conversion."""

    def test_basic_conversion(self, simple_msa):
        pl = pytest.importorskip("polars")

        df = simple_msa.to_polars()

        assert len(df) == 3
        assert "seq_id" in df.columns
        assert df["seq_id"].to_list() == ["human", "mouse", "fish"]

    def test_columns_are_positions(self, simple_msa):
        pl = pytest.importorskip("polars")

        df = simple_msa.to_polars()

        # Columns should be seq_id plus 0-9 for each alignment column
        expected_cols = ["seq_id"] + list(range(10))
        assert list(df.columns) == expected_cols

    def test_residues_correct(self, simple_msa):
        pl = pytest.importorskip("polars")

        df = simple_msa.to_polars()

        # Check first row (human: MALW--KTGV)
        human_row = df.filter(pl.col("seq_id") == "human")
        assert human_row[0][0] == "M"
        assert human_row[3][0] == "W"
        assert human_row[4][0] == "-"
        assert human_row[6][0] == "K"

    def test_single_sequence(self, single_seq_msa):
        pl = pytest.importorskip("polars")

        df = single_seq_msa.to_polars()

        assert len(df) == 1
        assert df["seq_id"][0] == "only"
