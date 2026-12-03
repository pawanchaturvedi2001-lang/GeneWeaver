
def calculate_alignment_metrics(aligned_sequence1, aligned_sequence2):
    """
    Calculate alignment quality metrics for two aligned DNA sequences.

    Returns:
        dict: Matches, mismatches, gaps, alignment length,
              and percentage identity.
    """

    if not isinstance(aligned_sequence1, str) or not isinstance(
        aligned_sequence2, str
    ):
        raise TypeError("Aligned sequences must be strings.")

    if len(aligned_sequence1) != len(aligned_sequence2):
        raise ValueError("Aligned sequences must have equal lengths.")

    if not aligned_sequence1:
        raise ValueError("Aligned sequences cannot both be empty.")

    matches = 0
    mismatches = 0
    gaps = 0

    for base1, base2 in zip(aligned_sequence1, aligned_sequence2):
        if base1 == "-" or base2 == "-":
            gaps += 1
        elif base1 == base2:
            matches += 1
        else:
            mismatches += 1

    alignment_length = len(aligned_sequence1)

    percentage_identity = (
        matches / alignment_length
    ) * 100

    return {
        "matches": matches,
        "mismatches": mismatches,
        "gaps": gaps,
        "alignment_length": alignment_length,
        "percentage_identity": round(percentage_identity, 2),
    }


def generate_alignment_report(
    aligned_sequence1,
    aligned_sequence2,
    alignment_score
):
    """
    Generate a summary report for a sequence alignment.
    """

    if isinstance(alignment_score, bool) or not isinstance(
        alignment_score, (int, float)
    ):
        raise TypeError("Alignment score must be numeric.")

    metrics = calculate_alignment_metrics(
        aligned_sequence1,
        aligned_sequence2
    )

    return {
        "alignment_score": alignment_score,
        **metrics,
    }
