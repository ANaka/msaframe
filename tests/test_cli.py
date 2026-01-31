"""Tests for the CLI module - MSAExplorer and helpers."""

import pytest
from pathlib import Path
from msaframe.cli import (
    MSAExplorer,
    load_msa,
    fuzzy_match,
    colorize,
    colorize_seq,
    vertical_pos_labels,
    is_contiguous,
    parse_query,
    parse_position_part,
)


FIXTURES_DIR = Path(__file__).parent / "fixtures"


class TestFuzzyMatch:
    """Tests for sequence ID fuzzy matching."""

    def test_exact_match(self):
        ids = ["human", "mouse", "fish"]
        assert fuzzy_match("human", ids) == ["human"]

    def test_partial_match(self):
        ids = ["human_ref", "human_alt", "mouse"]
        matches = fuzzy_match("human", ids)
        assert "human_ref" in matches
        assert "human_alt" in matches
        assert "mouse" not in matches

    def test_case_insensitive(self):
        ids = ["HUMAN", "Mouse", "fish"]
        assert fuzzy_match("human", ids) == ["HUMAN"]
        assert fuzzy_match("MOUSE", ids) == ["Mouse"]

    def test_no_match(self):
        ids = ["human", "mouse", "fish"]
        assert fuzzy_match("zebra", ids) == []

    def test_empty_ids(self):
        assert fuzzy_match("human", []) == []


class TestColorize:
    """Tests for residue colorization."""

    def test_colorize_returns_string(self):
        result = colorize("A")
        assert isinstance(result, str)
        assert "A" in result

    def test_colorize_includes_reset(self):
        result = colorize("A")
        assert "\033[0m" in result  # RESET code

    def test_colorize_gap(self):
        result = colorize("-")
        assert "-" in result

    def test_colorize_seq(self):
        result = colorize_seq("MAL")
        assert "M" in result
        assert "A" in result
        assert "L" in result


class TestVerticalPosLabels:
    """Tests for vertical position label generation."""

    def test_single_digit(self):
        positions = [1, 2, 3, 4, 5]
        rows = vertical_pos_labels(positions, pad=0)
        assert len(rows) == 1
        assert rows[0] == "12345"

    def test_double_digit(self):
        positions = [8, 9, 10, 11, 12]
        rows = vertical_pos_labels(positions, pad=0)
        assert len(rows) == 2
        # Top row: tens digit (blank for 8,9, then 1s)
        # Bottom row: ones digit

    def test_with_none(self):
        positions = [1, None, 3]
        rows = vertical_pos_labels(positions, pad=0)
        assert " " in rows[0]  # None becomes space

    def test_with_padding(self):
        positions = [1, 2, 3]
        rows = vertical_pos_labels(positions, pad=5)
        assert rows[0].startswith("     ")  # 5 spaces of padding

    def test_empty_positions(self):
        assert vertical_pos_labels([], pad=0) == []

    def test_all_none(self):
        positions = [None, None, None]
        assert vertical_pos_labels(positions, pad=0) == []

    def test_sparse_mode(self):
        positions = [1, 2, 3, 4, 5]
        rows = vertical_pos_labels(positions, pad=0, sparse=True)
        # In sparse mode, odd indices (1, 3) should be spaces
        assert rows[0][1] == " "  # index 1
        assert rows[0][3] == " "  # index 3


class TestIsContiguous:
    """Tests for contiguous range detection."""

    def test_contiguous(self):
        assert is_contiguous([1, 2, 3, 4, 5]) is True

    def test_not_contiguous_gap(self):
        assert is_contiguous([1, 2, 4, 5]) is False

    def test_not_contiguous_none(self):
        assert is_contiguous([1, None, 3]) is False

    def test_single_element(self):
        assert is_contiguous([5]) is True

    def test_empty(self):
        assert is_contiguous([]) is True


class TestParsePositionPart:
    """Tests for position/range parsing."""

    def test_single_position(self):
        assert parse_position_part("5") == [5]

    def test_range(self):
        assert parse_position_part("5-8") == [5, 6, 7, 8]

    def test_range_single(self):
        assert parse_position_part("5-5") == [5]


class TestParseQuery:
    """Tests for full query parsing."""

    def test_ref_only(self):
        ref, positions, is_range = parse_query("human")
        assert ref == "human"
        assert positions is None
        assert is_range is False

    def test_ref_with_position(self):
        ref, positions, is_range = parse_query("human:150")
        assert ref == "human"
        assert positions == [150]
        assert is_range is False

    def test_ref_with_range(self):
        ref, positions, is_range = parse_query("human:50-55")
        assert ref == "human"
        assert positions == [50, 51, 52, 53, 54, 55]
        assert is_range is True

    def test_ref_with_multiple_positions(self):
        ref, positions, is_range = parse_query("human:50,60,70")
        assert ref == "human"
        assert positions == [50, 60, 70]
        assert is_range is False

    def test_ref_with_mixed(self):
        ref, positions, is_range = parse_query("human:50,60-65,70")
        assert ref == "human"
        assert positions == [50, 60, 61, 62, 63, 64, 65, 70]
        assert is_range is False

    def test_ref_with_colon_in_name(self):
        # Last colon is the delimiter
        ref, positions, is_range = parse_query("sp:P12345:50")
        assert ref == "sp:P12345"
        assert positions == [50]


class TestMSAExplorer:
    """Integration tests for MSAExplorer."""

    @pytest.fixture
    def explorer(self):
        msa = load_msa(str(FIXTURES_DIR / "simple.fasta"))
        return MSAExplorer(msa)

    def test_init(self, explorer):
        assert explorer.ref is None
        assert len(explorer.msa) == 3

    def test_cmd_ref_sets_reference(self, explorer):
        explorer.cmd_ref(["human"])
        assert explorer.ref == "human"

    def test_cmd_ref_fuzzy_match(self, explorer):
        explorer.cmd_ref(["hum"])
        assert explorer.ref == "human"

    def test_handle_quit(self, explorer):
        with pytest.raises(SystemExit):
            explorer.handle("quit")

    def test_handle_numeric_as_position(self, explorer):
        # When ref is set, bare numbers are treated as positions
        explorer.ref = "human"
        # Should not raise - just runs cmd_pos internally
        explorer.handle("3")

    def test_handle_range_shorthand(self, explorer):
        explorer.ref = "human"
        # Should not raise - just runs cmd_slice internally
        explorer.handle("1-5")
