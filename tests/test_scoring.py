
from bioinformatics.scoring import (
    gc_content,
    sequence_length,
    nucleotide_count,
    sequence_score
)


def test_gc_content():
    assert gc_content("GGCCAT") == 66.66666666666666


def test_sequence_length():
    assert sequence_length("ATGC") == 4


def test_nucleotide_count():
    result = nucleotide_count("AATGCC")

    assert result == {
        "A": 2,
        "T": 1,
        "G": 1,
        "C": 2
    }


def test_empty_sequence_gc():
    assert gc_content("") == 0.0


def test_sequence_score():
    result = sequence_score("ATGC")

    assert result["length"] == 4
    assert result["gc_content"] == 50.0
