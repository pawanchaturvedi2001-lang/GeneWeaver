
def generate_mismatch_visualization_data(
    aligned_sequence1,
    aligned_sequence2,
):
    """
    Generate position-by-position data for alignment visualization.

    Each alignment column is classified as:
        match: Both bases are identical.
        mismatch: Both bases differ.
        gap: At least one sequence contains a gap.

    Alignment positions are zero-based.
    """

    if not isinstance(aligned_sequence1, str):
        raise TypeError("Aligned sequence 1 must be a string.")

    if not isinstance(aligned_sequence2, str):
        raise TypeError("Aligned sequence 2 must be a string.")

    if not aligned_sequence1 or not aligned_sequence2:
        raise ValueError("Aligned sequences cannot be empty.")

    if len(aligned_sequence1) != len(aligned_sequence2):
        raise ValueError(
            "Aligned sequences must have equal lengths."
        )

    visualization_data = []

    for position, (base1, base2) in enumerate(
        zip(aligned_sequence1.upper(), aligned_sequence2.upper())
    ):
        if base1 == "-" or base2 == "-":
            status = "gap"
        elif base1 == base2:
            status = "match"
        else:
            status = "mismatch"

        visualization_data.append({
            "alignment_position": position,
            "sequence1_base": base1,
            "sequence2_base": base2,
            "status": status,
        })

    return visualization_data
