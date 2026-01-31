"""Shared fixtures for MSAFrame tests."""

import pytest
from msaframe import MSAFrame


@pytest.fixture
def simple_msa():
    """3-sequence MSA with known gap positions for testing indexing.

    human:  MALW--KTGV  (8 residues, gaps at cols 4-5)
    mouse:  MSLWGAKTGV  (10 residues, no gaps)
    fish:   M-LWGA-TGV  (8 residues, gaps at cols 1, 6)
    """
    return MSAFrame({
        "human": "MALW--KTGV",
        "mouse": "MSLWGAKTGV",
        "fish":  "M-LWGA-TGV",
    })


@pytest.fixture
def single_seq_msa():
    """Edge case: single sequence."""
    return MSAFrame({"only": "ACDEF"})


@pytest.fixture
def all_gaps_column():
    """MSA where some columns have gaps in all but reference."""
    return MSAFrame({
        "ref":  "MAAA",
        "seq1": "M--A",
        "seq2": "M--A",
    })


@pytest.fixture
def custom_gap_char():
    """MSA using '.' as gap character."""
    return MSAFrame({
        "seq1": "MA.EF",
        "seq2": "MACEF",
    }, gap_char=".")
