"""Sequence normalization and cleaning utilities."""
def clean_sequence(sequence, alphabet="DNA"):
    sequence = sequence.upper()

    if alphabet.upper() == "DNA":
        valid_chars = set("ACGTN")
    elif alphabet.upper() == "RNA":
        valid_chars = set("ACGUN")
    elif alphabet.upper() == "PROTEIN":
        valid_chars = set("ACDEFGHIKLMNPQRSTVWYBXZJUO*")
    else:
        raise ValueError("Unsupported alphabet")

    cleaned = "".join(
        char for char in sequence if char in valid_chars
    )

    return cleaned


if __name__ == "__main__":
    sequence = "atgcxyz123"

    result = clean_sequence(sequence)

    print("Original:", sequence)
    print("Cleaned:", result)