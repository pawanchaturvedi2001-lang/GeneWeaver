
import pytest

from bioinformatics.sequence_statistics import (
    calculate_sequence_statistics
)


def test_sequence_length():
    result = calculate_sequence_statistics("ATGC")
    assert result["sequence_length"] == 4


def test_nucleotide_counts():
    result = calculate_sequence_statistics("AATTGGCCN")

    assert result["nucleotide_counts"] == {
        "A": 2,
        "T": 2,
        "G": 2,
        "C": 2,
        "N": 1
    }


def test_gc_content():
    result = calculate_sequence_statistics("GGCCAT")

    assert result["gc_content"] == 66.67


def test_at_content():
    result = calculate_sequence_statistics("AATTGG")

    assert result["at_content"] == 66.67


def test_sequence_is_converted_to_uppercase():
    result = calculate_sequence_statistics("atgc")

    assert result["nucleotide_counts"] == {
        "A": 1,
        "T": 1,
        "G": 1,
        "C": 1,
        "N": 0
    }


def test_sequence_whitespace_is_removed():
    result = calculate_sequence_statistics("ATG C\nGC")

    assert result["sequence_length"] == 6


def test_nucleotide_composition():
    result = calculate_sequence_statistics("ATGC")

    assert result["nucleotide_composition"] == {
        "A": 25.0,
        "T": 25.0,
        "G": 25.0,
        "C": 25.0,
        "N": 0.0
    }


def test_invalid_characters_are_rejected():
    with pytest.raises(ValueError):
        calculate_sequence_statistics("ATGX")


def test_empty_sequence_is_rejected():
    with pytest.raises(ValueError):
        calculate_sequence_statistics("")


def test_non_string_sequence_is_rejected():
    with pytest.raises(TypeError):
        calculate_sequence_statistics(123)
