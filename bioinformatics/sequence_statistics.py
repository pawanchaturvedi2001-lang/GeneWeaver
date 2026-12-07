
def calculate_sequence_statistics(sequence):
    """
    Calculate basic statistics for a DNA sequence.

    Supported nucleotide characters: A, T, G, C, N.

    Returns:
        dict: Sequence length, nucleotide counts,
              GC content, AT content, and composition.
    """

    if not isinstance(sequence, str):
        raise TypeError("DNA sequence must be a string.")

    # Clean the sequence
    sequence = "".join(sequence.split()).upper()

    if not sequence:
        raise ValueError("DNA sequence cannot be empty.")

    valid_nucleotides = set("ATGCN")

    invalid_characters = set(sequence) - valid_nucleotides

    if invalid_characters:
        raise ValueError(
            f"Invalid DNA characters: {sorted(invalid_characters)}"
        )

    # Count each nucleotide
    nucleotide_counts = {
        nucleotide: sequence.count(nucleotide)
        for nucleotide in "ATGCN"
    }

    sequence_length = len(sequence)

    # Calculate GC and AT content
    gc_count = nucleotide_counts["G"] + nucleotide_counts["C"]
    at_count = nucleotide_counts["A"] + nucleotide_counts["T"]

    gc_content = (gc_count / sequence_length) * 100
    at_content = (at_count / sequence_length) * 100

    return {
        "sequence_length": sequence_length,
        "nucleotide_counts": nucleotide_counts,
        "gc_content": round(gc_content, 2),
        "at_content": round(at_content, 2),
        "nucleotide_composition": {
            nucleotide: round(
                (count / sequence_length) * 100, 2
            )
            for nucleotide, count in nucleotide_counts.items()
        }
    }
