
import pytest

from bioinformatics.visualization import (
    generate_mismatch_visualization_data,
)


def test_visualization_identifies_matches():
    result = generate_mismatch_visualization_data("ATGC", "ATGC")

    assert all(item["status"] == "match" for item in result)
    assert len(result) == 4


def test_visualization_identifies_mismatches():
    result = generate_mismatch_visualization_data("ATGC", "ATTC")

    assert result[2]["status"] == "mismatch"
    assert result[2]["sequence1_base"] == "G"
    assert result[2]["sequence2_base"] == "T"


def test_visualization_identifies_gaps():
    result = generate_mismatch_visualization_data("AT-GC", "ATCGC")

    assert result[2]["status"] == "gap"
    assert result[2]["sequence1_base"] == "-"
    assert result[2]["sequence2_base"] == "C"


def test_visualization_returns_zero_based_positions():
    result = generate_mismatch_visualization_data("ATG", "ATC")

    assert [item["alignment_position"] for item in result] == [
        0, 1, 2
    ]


def test_visualization_is_case_insensitive():
    result = generate_mismatch_visualization_data("atgc", "ATGC")

    assert all(item["status"] == "match" for item in result)


def test_visualization_rejects_non_string_sequence():
    with pytest.raises(TypeError):
        generate_mismatch_visualization_data(None, "ATGC")


def test_visualization_rejects_unequal_lengths():
    with pytest.raises(ValueError):
        generate_mismatch_visualization_data("ATGC", "ATG")


def test_visualization_rejects_empty_sequences():
    with pytest.raises(ValueError):
        generate_mismatch_visualization_data("", "")
