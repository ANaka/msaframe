"""Tests for position/column mapping and slicing - the core MSAFrame logic."""

import pytest
from msaframe import MSAFrame


class TestMSAFrameConstruction:
    """Tests for MSAFrame initialization and validation."""

    def test_basic_construction(self, simple_msa):
        assert len(simple_msa) == 3
        assert simple_msa.width == 10
        assert simple_msa.ids == ["human", "mouse", "fish"]

    def test_empty_msa_raises(self):
        with pytest.raises(ValueError, match="Empty MSA"):
            MSAFrame({})

    def test_unequal_lengths_raises(self):
        with pytest.raises(ValueError, match="same length"):
            MSAFrame({"a": "ACDEF", "b": "ACD"})

    def test_single_sequence(self, single_seq_msa):
        assert len(single_seq_msa) == 1
        assert single_seq_msa.width == 5

    def test_custom_gap_char(self, custom_gap_char):
        # '.' should be treated as gap
        assert custom_gap_char.length("seq1") == 4  # MA.EF -> 4 residues
        assert custom_gap_char.length("seq2") == 5  # MACEF -> 5 residues


class TestLength:
    """Tests for ungapped sequence length."""

    def test_length_no_gaps(self, simple_msa):
        assert simple_msa.length("mouse") == 10

    def test_length_with_gaps(self, simple_msa):
        assert simple_msa.length("human") == 8  # MALW--KTGV -> 8 residues
        assert simple_msa.length("fish") == 8   # M-LWGA-TGV -> 8 residues


class TestPositionColumnMapping:
    """Tests for col() and pos() - the bidirectional mapping."""

    def test_col_ungapped_sequence(self, simple_msa):
        # mouse has no gaps, so position == column
        assert simple_msa.col("mouse", 0) == 0
        assert simple_msa.col("mouse", 5) == 5
        assert simple_msa.col("mouse", 9) == 9

    def test_col_with_gaps(self, simple_msa):
        # human: "MALW--KTGV"
        # pos:    0123  4567
        # col:    0123  6789
        assert simple_msa.col("human", 0) == 0  # M
        assert simple_msa.col("human", 3) == 3  # W
        assert simple_msa.col("human", 4) == 6  # K (skips gap cols 4-5)
        assert simple_msa.col("human", 7) == 9  # V

    def test_col_out_of_range(self, simple_msa):
        with pytest.raises(IndexError, match="out of range"):
            simple_msa.col("human", 8)  # human only has 8 residues (0-7)
        with pytest.raises(IndexError, match="out of range"):
            simple_msa.col("human", -1)

    def test_pos_ungapped_sequence(self, simple_msa):
        # mouse has no gaps
        assert simple_msa.pos("mouse", 0) == 0
        assert simple_msa.pos("mouse", 5) == 5

    def test_pos_returns_none_for_gaps(self, simple_msa):
        # human has gaps at columns 4 and 5
        assert simple_msa.pos("human", 4) is None
        assert simple_msa.pos("human", 5) is None
        # fish has gaps at columns 1 and 6
        assert simple_msa.pos("fish", 1) is None
        assert simple_msa.pos("fish", 6) is None

    def test_pos_non_gap_columns(self, simple_msa):
        # human: "MALW--KTGV"
        assert simple_msa.pos("human", 0) == 0  # M
        assert simple_msa.pos("human", 3) == 3  # W
        assert simple_msa.pos("human", 6) == 4  # K
        assert simple_msa.pos("human", 9) == 7  # V

    def test_pos_out_of_range(self, simple_msa):
        with pytest.raises(IndexError, match="out of range"):
            simple_msa.pos("human", 10)  # width is 10, max col is 9
        with pytest.raises(IndexError, match="out of range"):
            simple_msa.pos("human", -1)

    def test_pos_col_roundtrip(self, simple_msa):
        """For non-gap positions: pos(ref, col(ref, p)) == p"""
        for seq_id in simple_msa.ids:
            for p in range(simple_msa.length(seq_id)):
                col = simple_msa.col(seq_id, p)
                assert simple_msa.pos(seq_id, col) == p


class TestAt:
    """Tests for at() - getting residues at a reference position."""

    def test_at_returns_all_sequences(self, simple_msa):
        result = simple_msa.at("human", 3)  # W in human at col 3
        assert result == {"human": "W", "mouse": "W", "fish": "W"}

    def test_at_position_zero(self, simple_msa):
        result = simple_msa.at("human", 0)
        assert result == {"human": "M", "mouse": "M", "fish": "M"}

    def test_at_with_gaps_in_other_seqs(self, simple_msa):
        # mouse position 5 is column 5, where human has a gap
        result = simple_msa.at("mouse", 5)
        assert result["mouse"] == "A"
        assert result["human"] == "-"

    def test_at_last_position(self, simple_msa):
        result = simple_msa.at("human", 7)  # last residue V
        assert result["human"] == "V"
        assert result["mouse"] == "V"
        assert result["fish"] == "V"

    def test_at_out_of_range(self, simple_msa):
        with pytest.raises(IndexError):
            simple_msa.at("human", 8)


class TestSlice:
    """Tests for slice() - extracting ranges by reference position."""

    def test_slice_basic(self, simple_msa):
        result = simple_msa.slice("human", 0, 4)  # MALW
        assert result["human"] == "MALW"
        assert result["mouse"] == "MSLW"
        assert result["fish"] == "M-LW"

    def test_slice_spans_gaps(self, simple_msa):
        # human positions 3-7 spans the gap columns
        result = simple_msa.slice("human", 3, 7)
        assert result["human"] == "W--KTG"  # includes gap columns
        assert result["mouse"] == "WGAKTG"
        assert result["fish"] == "WGA-TG"

    def test_slice_single_position(self, simple_msa):
        result = simple_msa.slice("human", 3, 4)
        assert result["human"] == "W"

    def test_slice_full_sequence(self, simple_msa):
        result = simple_msa.slice("human", 0, 8)
        assert result["human"] == "MALW--KTGV"

    def test_slice_after_gaps(self, simple_msa):
        # Slice starting after the gap region
        result = simple_msa.slice("human", 4, 8)  # KTGV
        assert result["human"] == "KTGV"

    def test_slice_invalid_range_start_negative(self, simple_msa):
        with pytest.raises(IndexError):
            simple_msa.slice("human", -1, 4)

    def test_slice_invalid_range_end_past_length(self, simple_msa):
        with pytest.raises(IndexError):
            simple_msa.slice("human", 0, 9)  # human only has 8 residues

    def test_slice_invalid_range_start_ge_end(self, simple_msa):
        with pytest.raises(IndexError):
            simple_msa.slice("human", 4, 4)
        with pytest.raises(IndexError):
            simple_msa.slice("human", 5, 4)


class TestColumn:
    """Tests for column() - getting a raw alignment column."""

    def test_column_basic(self, simple_msa):
        result = simple_msa.column(0)
        assert result == {"human": "M", "mouse": "M", "fish": "M"}

    def test_column_with_gaps(self, simple_msa):
        # Column 4 has gaps in human
        result = simple_msa.column(4)
        assert result["human"] == "-"
        assert result["mouse"] == "G"
        assert result["fish"] == "G"

    def test_column_out_of_range(self, simple_msa):
        with pytest.raises(IndexError, match="out of range"):
            simple_msa.column(10)
        with pytest.raises(IndexError, match="out of range"):
            simple_msa.column(-1)


class TestSeq:
    """Tests for seq() - getting sequences by ID."""

    def test_seq_gapped(self, simple_msa):
        assert simple_msa.seq("human") == "MALW--KTGV"
        assert simple_msa.seq("human", ungapped=False) == "MALW--KTGV"

    def test_seq_ungapped(self, simple_msa):
        assert simple_msa.seq("human", ungapped=True) == "MALWKTGV"
        assert simple_msa.seq("mouse", ungapped=True) == "MSLWGAKTGV"

    def test_getitem(self, simple_msa):
        assert simple_msa["human"] == "MALW--KTGV"


class TestDunderMethods:
    """Tests for __len__, __repr__, __getitem__."""

    def test_len(self, simple_msa):
        assert len(simple_msa) == 3

    def test_repr(self, simple_msa):
        r = repr(simple_msa)
        assert "3 seqs" in r
        assert "10 cols" in r

    def test_getitem(self, simple_msa):
        assert simple_msa["human"] == "MALW--KTGV"
