
def calculate_off_target_score(
    match,
    guide_length,
    seed_length=None,
    seed_mismatch_penalty=10,
    distal_mismatch_penalty=5,
    pam_weight=10,
):
    """
    Calculate a configurable heuristic score for an off-target match.

    The guide's 3' end is treated as the PAM-proximal seed region.

    By default, the seed length is 10 bases, or the full guide
    length when the guide is shorter than 10 bases.

    Returns a score from 0 to 100 and a breakdown of its components.
    This score is not a validated prediction of cleavage efficiency.
    """

    if not isinstance(match, dict):
        raise TypeError("Match must be a dictionary.")

    if (
        not isinstance(guide_length, int)
        or isinstance(guide_length, bool)
        or guide_length <= 0
    ):
        raise ValueError("Guide length must be a positive integer.")

    if seed_length is None:
        seed_length = min(10, guide_length)

    if (
        not isinstance(seed_length, int)
        or isinstance(seed_length, bool)
        or not 1 <= seed_length <= guide_length
    ):
        raise ValueError(
            "Seed length must be between 1 and guide length."
        )

    penalties = {
        "seed_mismatch_penalty": seed_mismatch_penalty,
        "distal_mismatch_penalty": distal_mismatch_penalty,
        "pam_weight": pam_weight,
    }

    for name, value in penalties.items():
        if isinstance(value, bool) or not isinstance(
            value, (int, float)
        ):
            raise TypeError(f"{name} must be numeric.")

        if value < 0:
            raise ValueError(f"{name} cannot be negative.")

    mismatch_positions = match.get("mismatch_positions")

    if not isinstance(mismatch_positions, list):
        raise ValueError(
            "Match must contain a mismatch_positions list."
        )

    for position in mismatch_positions:
        if (
            not isinstance(position, int)
            or isinstance(position, bool)
        ):
            raise TypeError("Mismatch positions must be integers.")

        if not 0 <= position < guide_length:
            raise ValueError(
                "Mismatch position is outside the guide sequence."
            )

    if len(set(mismatch_positions)) != len(mismatch_positions):
        raise ValueError("Mismatch positions must be unique.")

    pam_sequence = match.get("pam_sequence")

    if not isinstance(pam_sequence, str):
        raise TypeError("PAM sequence must be a string.")

    # The PAM-proximal seed is at the guide's 3' end.
    seed_start = guide_length - seed_length

    seed_mismatches = sum(
        position >= seed_start
        for position in mismatch_positions
    )

    distal_mismatches = (
        len(mismatch_positions) - seed_mismatches
    )

    seed_penalty = (
        seed_mismatches * seed_mismatch_penalty
    )

    distal_penalty = (
        distal_mismatches * distal_mismatch_penalty
    )

    # The scanner only returns matches with a valid PAM.
    pam_score = pam_weight if pam_sequence else 0

    raw_score = (
        90
        + pam_score
        - seed_penalty
        - distal_penalty
    )

    biological_score = round(
        max(0, min(100, raw_score)),
        2,
    )

    return {
        "biological_score": biological_score,
        "seed_mismatches": seed_mismatches,
        "distal_mismatches": distal_mismatches,
        "seed_penalty": seed_penalty,
        "distal_penalty": distal_penalty,
        "pam_score": pam_score,
        "pam_proximal_seed_length": seed_length,
    }
