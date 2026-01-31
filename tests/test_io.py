"""Tests for file parsing - FASTA and Stockholm formats."""

import pytest
from pathlib import Path
from msaframe import MSAFrame, read_fasta
from msaframe.cli import read_stockholm, load_msa


FIXTURES_DIR = Path(__file__).parent / "fixtures"


class TestReadFasta:
    """Tests for the read_fasta() parser."""

    def test_basic_parse(self, tmp_path):
        fasta = tmp_path / "test.fasta"
        fasta.write_text(">seq1\nACDEF\n>seq2\nACDEF\n")
        result = read_fasta(str(fasta))
        assert result == {"seq1": "ACDEF", "seq2": "ACDEF"}

    def test_multiline_sequence(self, tmp_path):
        fasta = tmp_path / "test.fasta"
        fasta.write_text(">seq1\nACD\nEFG\nHIK\n")
        result = read_fasta(str(fasta))
        assert result["seq1"] == "ACDEFGHIK"

    def test_header_with_description(self, tmp_path):
        # Only first word of header used as ID
        fasta = tmp_path / "test.fasta"
        fasta.write_text(">seq1 some description here\nACDEF\n")
        result = read_fasta(str(fasta))
        assert "seq1" in result
        assert "some" not in result

    def test_empty_lines_ignored(self, tmp_path):
        fasta = tmp_path / "test.fasta"
        fasta.write_text(">seq1\nACD\n\nEFG\n\n>seq2\nHIK\n")
        result = read_fasta(str(fasta))
        assert result["seq1"] == "ACDEFG"
        assert result["seq2"] == "HIK"

    def test_fixture_file(self):
        result = read_fasta(str(FIXTURES_DIR / "simple.fasta"))
        assert len(result) == 3
        assert "human" in result
        assert result["human"] == "MALW--KTGV"

    def test_creates_valid_msaframe(self):
        seqs = read_fasta(str(FIXTURES_DIR / "simple.fasta"))
        msa = MSAFrame(seqs)
        assert len(msa) == 3
        assert msa.width == 10


class TestReadStockholm:
    """Tests for the Stockholm format parser."""

    def test_basic_parse(self, tmp_path):
        sto = tmp_path / "test.sto"
        sto.write_text("# STOCKHOLM 1.0\nseq1 ACDEF\nseq2 ACDEG\n//\n")
        result = read_stockholm(str(sto))
        assert result == {"seq1": "ACDEF", "seq2": "ACDEG"}

    def test_ignores_comments(self, tmp_path):
        sto = tmp_path / "test.sto"
        sto.write_text("# STOCKHOLM 1.0\n# comment line\nseq1 ACDEF\n//\n")
        result = read_stockholm(str(sto))
        assert list(result.keys()) == ["seq1"]

    def test_ignores_gf_annotations(self, tmp_path):
        sto = tmp_path / "test.sto"
        sto.write_text("# STOCKHOLM 1.0\n#=GF ID TestFamily\n#=GF DE Description\nseq1 ACDEF\n//\n")
        result = read_stockholm(str(sto))
        assert list(result.keys()) == ["seq1"]

    def test_ignores_gc_annotations(self, tmp_path):
        sto = tmp_path / "test.sto"
        sto.write_text("# STOCKHOLM 1.0\nseq1 ACDEF\n#=GC SS_cons .....\n//\n")
        result = read_stockholm(str(sto))
        assert list(result.keys()) == ["seq1"]

    def test_fixture_file(self):
        result = read_stockholm(str(FIXTURES_DIR / "simple.sto"))
        assert len(result) == 3
        assert "human" in result
        assert result["human"] == "MALW--KTGV"


class TestLoadMsa:
    """Tests for auto-detecting file format."""

    def test_autodetects_fasta(self):
        msa = load_msa(str(FIXTURES_DIR / "simple.fasta"))
        assert len(msa) == 3
        assert "human" in msa.ids

    def test_autodetects_stockholm(self):
        msa = load_msa(str(FIXTURES_DIR / "simple.sto"))
        assert len(msa) == 3
        assert "human" in msa.ids

    def test_unknown_format_raises(self, tmp_path):
        f = tmp_path / "unknown.txt"
        f.write_text("some random content\n")
        with pytest.raises(ValueError, match="Unknown format"):
            load_msa(str(f))

    def test_both_formats_produce_same_msa(self):
        fasta_msa = load_msa(str(FIXTURES_DIR / "simple.fasta"))
        sto_msa = load_msa(str(FIXTURES_DIR / "simple.sto"))

        assert fasta_msa.ids == sto_msa.ids
        for seq_id in fasta_msa.ids:
            assert fasta_msa[seq_id] == sto_msa[seq_id]
