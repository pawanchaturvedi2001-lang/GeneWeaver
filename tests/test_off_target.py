
import pytest

from bioinformatics.off_target import (
    find_off_targets,
    reverse_complement,
)


def test_reverse_complement():
    assert reverse_complement("ATGC") == "GCAT"


def test_finds_exact_pam_associated_match():
    results = find_off_targets(
        "ACGTACGTAGG",
        "ACGTACGT",
        max_mismatches=0,
    )

    assert len(results) == 1
    assert results[0]["start"] == 0
    assert results[0]["end"] == 8
    assert results[0]["strand"] == "+"
    assert results[0]["pam_sequence"] == "AGG"
    assert results[0]["mismatch_count"] == 0
    assert results[0]["percentage_identity"] == 100.0


def test_finds_match_with_one_mismatch():
    results = find_off_targets(
        "ACGTTCGTAGG",
        "ACGTACGT",
        max_mismatches=1,
    )

    assert len(results) == 1
    assert results[0]["mismatch_count"] == 1
    assert results[0]["mismatch_positions"] == [4]
    assert results[0]["percentage_identity"] == 87.5


def test_rejects_matches_without_valid_pam():
    results = find_off_targets(
        "ACGTACGTAAA",
        "ACGTACGT",
        max_mismatches=0,
    )

    assert results == []


def test_custom_pam_pattern():
    results = find_off_targets(
        "ACGTACGTAGC",
        "ACGTACGT",
        pam_pattern="NGC",
        max_mismatches=0,
    )

    assert len(results) == 1
    assert results[0]["pam_sequence"] == "AGC"


def test_rejects_non_string_guide():
    with pytest.raises(TypeError):
        find_off_targets("ACGTACGTAGG", 123)


def test_rejects_negative_mismatch_limit():
    with pytest.raises(ValueError):
        find_off_targets(
            "ACGTACGTAGG",
            "ACGTACGT",
            max_mismatches=-1,
        )


def test_rejects_invalid_pam_pattern():
    with pytest.raises(ValueError):
        find_off_targets(
            "ACGTACGTAGG",
            "ACGTACGT",
            pam_pattern="XYZ",
        )


def test_rejects_ambiguous_guide():
    with pytest.raises(ValueError):
        find_off_targets(
            "ACGTACGTAGG",
            "ACGTNCGT",
        )
