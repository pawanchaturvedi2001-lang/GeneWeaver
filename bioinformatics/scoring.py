"""Sequence alignment scoring utilities."""
def gc_content(sequence):
    sequence = sequence.upper()

    if not sequence:
        return 0.0

    gc_count = sequence.count("G") + sequence.count("C")

    return (gc_count / len(sequence)) * 100


def sequence_length(sequence):
    return len(sequence)


def nucleotide_count(sequence):
    sequence = sequence.upper()

    return {
        "A": sequence.count("A"),
        "T": sequence.count("T"),
        "G": sequence.count("G"),
        "C": sequence.count("C")
    }


def sequence_score(sequence):
    gc = gc_content(sequence)

    return {
        "length": sequence_length(sequence),
        "gc_content": round(gc, 2),
        "nucleotide_count": nucleotide_count(sequence)
    }


if __name__ == "__main__":
    sequence = "ATGCGCGTA"

    print(sequence_score(sequence))