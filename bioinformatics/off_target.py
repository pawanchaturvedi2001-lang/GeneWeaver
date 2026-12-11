
"""
PAM-aware candidate off-target scanning for DNA sequences.

Coordinates are zero-based and end-exclusive.
The default PAM pattern is NGG, commonly used for SpCas9.
"""

from bioinformatics.sequence_cleaner import clean_dna_sequence


IUPAC_BASES = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "AG",
    "Y": "CT",
    "S": "GC",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}


def reverse_complement(sequence):
    """Return the reverse complement of a DNA sequence."""
    if not isinstance(sequence, str):
        raise TypeError("Sequence must be a string.")

    sequence = clean_dna_sequence(sequence)

    complement = str.maketrans(
        "ATGCN",
        "TACGN",
    )

    return sequence.translate(complement)[::-1]


def _validate_pam_pattern(pam_pattern):
    if not isinstance(pam_pattern, str):
        raise TypeError("PAM pattern must be a string.")

    pattern = pam_pattern.upper()

    if not pattern:
        raise ValueError("PAM pattern cannot be empty.")

    invalid = set(pattern) - set(IUPAC_BASES)

    if invalid:
        raise ValueError(
            f"Invalid PAM pattern characters: {sorted(invalid)}"
        )

    return pattern


def _pam_matches(sequence, pattern):
    if len(sequence) != len(pattern):
        return False

    return all(
        base in IUPAC_BASES[code]
        for base, code in zip(sequence, pattern)
    )


def _scan_strand(
    reference,
    guide,
    pam_pattern,
    max_mismatches,
    strand,
):
    guide_length = len(guide)
    pam_length = len(pam_pattern)

    results = []

    for start in range(
        len(reference) - guide_length - pam_length + 1
    ):
        if strand == "+":
            protospacer_start = start
            protospacer_end = start + guide_length

            candidate = reference[
                protospacer_start:protospacer_end
            ]

            pam = reference[
                protospacer_end:protospacer_end + pam_length
            ]

        else:
            pam = reverse_complement(
                reference[start:start + pam_length]
            )

            protospacer_start = start + pam_length
            protospacer_end = protospacer_start + guide_length

            candidate = reverse_complement(
                reference[protospacer_start:protospacer_end]
            )

        if not _pam_matches(pam, pam_pattern):
            continue

        mismatch_positions = [
            index
            for index, (guide_base, candidate_base)
            in enumerate(zip(guide, candidate))
            if guide_base != candidate_base
        ]

        mismatch_count = len(mismatch_positions)

        if mismatch_count > max_mismatches:
            continue

        results.append({
            "start": protospacer_start,
            "end": protospacer_end,
            "strand": strand,
            "guide_sequence": guide,
            "matched_sequence": candidate,
            "pam_sequence": pam,
            "mismatch_count": mismatch_count,
            "mismatch_positions": mismatch_positions,
            "percentage_identity": round(
                (guide_length - mismatch_count)
                / guide_length * 100,
                2,
            ),
        })

    return results


def find_off_targets(
    reference_sequence,
    guide_sequence,
    pam_pattern="NGG",
    max_mismatches=3,
):
    """
    Find candidate PAM-associated matches on both DNA strands.

    Args:
        reference_sequence: DNA reference sequence.
        guide_sequence: DNA guide/protospacer sequence.
        pam_pattern: Configurable IUPAC PAM pattern.
        max_mismatches: Maximum allowed substitutions.

    Returns:
        List of candidate matches with genomic coordinates,
        strand, PAM, mismatch positions and percentage identity.

    Coordinates are zero-based and end-exclusive.
    Mismatch positions are zero-based within the guide.
    """

    reference = clean_dna_sequence(reference_sequence)
    guide = clean_dna_sequence(guide_sequence)
    pam_pattern = _validate_pam_pattern(pam_pattern)

    if "N" in guide:
        raise ValueError(
            "Guide sequence cannot contain ambiguous N bases."
        )

    if (
        isinstance(max_mismatches, bool)
        or not isinstance(max_mismatches, int)
    ):
        raise TypeError("Maximum mismatches must be an integer.")

    if max_mismatches < 0:
        raise ValueError(
            "Maximum mismatches cannot be negative."
        )

    if max_mismatches > len(guide):
        raise ValueError(
            "Maximum mismatches cannot exceed guide length."
        )

    results = []

    results.extend(
        _scan_strand(
            reference,
            guide,
            pam_pattern,
            max_mismatches,
            "+",
        )
    )

    results.extend(
        _scan_strand(
            reference,
            guide,
            pam_pattern,
            max_mismatches,
            "-",
        )
    )

    results.sort(
        key=lambda result: (
            result["start"],
            result["strand"],
        )
    )

    return results
