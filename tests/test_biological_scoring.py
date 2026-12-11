
import pytest

from bioinformatics.biological_scoring import (
    calculate_off_target_score,
)


def test_perfect_match_receives_maximum_score():
    match = {
        "mismatch_positions": [],
        "pam_sequence": "AGG",
    }

    result = calculate_off_target_score(match, guide_length=20)

    assert result["biological_score"] == 100
    assert result["seed_mismatches"] == 0
    assert result["distal_mismatches"] == 0


def test_seed_mismatch_has_larger_penalty():
    seed_match = {
        "mismatch_positions": [15],
        "pam_sequence": "AGG",
    }

    distal_match = {
        "mismatch_positions": [2],
        "pam_sequence": "AGG",
    }

    seed_result = calculate_off_target_score(
        seed_match, guide_length=20
    )

    distal_result = calculate_off_target_score(
        distal_match, guide_length=20
    )

    assert seed_result["biological_score"] < (
        distal_result["biological_score"]
    )


def test_multiple_mismatches_reduce_score():
    perfect_match = {
        "mismatch_positions": [],
        "pam_sequence": "AGG",
    }

    mismatch_match = {
        "mismatch_positions": [2, 5, 15],
        "pam_sequence": "AGG",
    }

    perfect_result = calculate_off_target_score(
        perfect_match, guide_length=20
    )

    mismatch_result = calculate_off_target_score(
        mismatch_match, guide_length=20
    )

    assert mismatch_result["biological_score"] < (
        perfect_result["biological_score"]
    )


def test_score_stays_within_zero_and_one_hundred():
    match = {
        "mismatch_positions": list(range(20)),
        "pam_sequence": "AGG",
    }

    result = calculate_off_target_score(
        match,
        guide_length=20,
        seed_length=10,
    )

    assert 0 <= result["biological_score"] <= 100


def test_score_returns_penalty_breakdown():
    match = {
        "mismatch_positions": [2, 15],
        "pam_sequence": "AGG",
    }

    result = calculate_off_target_score(
        match, guide_length=20
    )

    assert result["seed_mismatches"] == 1
    assert result["distal_mismatches"] == 1
    assert result["seed_penalty"] == 10
    assert result["distal_penalty"] == 5
    assert result["pam_score"] == 10


def test_custom_seed_length():
    match = {
        "mismatch_positions": [12],
        "pam_sequence": "AGG",
    }

    result = calculate_off_target_score(
        match,
        guide_length=20,
        seed_length=8,
    )

    assert result["seed_mismatches"] == 1


def test_rejects_invalid_guide_length():
    match = {
        "mismatch_positions": [],
        "pam_sequence": "AGG",
    }

    with pytest.raises(ValueError):
        calculate_off_target_score(match, guide_length=0)


def test_rejects_invalid_seed_length():
    match = {
        "mismatch_positions": [],
        "pam_sequence": "AGG",
    }

    with pytest.raises(ValueError):
        calculate_off_target_score(
            match,
            guide_length=20,
            seed_length=21,
        )


def test_rejects_non_dictionary_match():
    with pytest.raises(TypeError):
        calculate_off_target_score([], guide_length=20)


def test_rejects_out_of_range_mismatch_position():
    match = {
        "mismatch_positions": [20],
        "pam_sequence": "AGG",
    }

    with pytest.raises(ValueError):
        calculate_off_target_score(match, guide_length=20)


def test_rejects_negative_penalty():
    match = {
        "mismatch_positions": [],
        "pam_sequence": "AGG",
    }

    with pytest.raises(ValueError):
        calculate_off_target_score(
            match,
            guide_length=20,
            seed_mismatch_penalty=-1,
        )
