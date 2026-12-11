
def chunk_sequence(sequence, chunk_size):
    """
    Split a DNA sequence into smaller chunks.

    Args:
        sequence: DNA sequence as a string.
        chunk_size: Maximum length of each chunk.

    Returns:
        A list containing the sequence chunks.
    """

    if not isinstance(sequence, str):
        raise TypeError("Sequence must be a string.")

    if not isinstance(chunk_size, int) or isinstance(chunk_size, bool):
        raise TypeError("Chunk size must be an integer.")

    if chunk_size <= 0:
        raise ValueError("Chunk size must be greater than zero.")

    chunks = []

    for i in range(0, len(sequence), chunk_size):
        chunks.append(sequence[i:i + chunk_size])

    return chunks


def chunk_sequence_with_overlap(sequence, chunk_size, overlap):
    """
    Split a DNA sequence into chunks with overlapping regions.

    Args:
        sequence: DNA sequence as a string.
        chunk_size: Maximum length of each chunk.
        overlap: Number of characters shared between chunks.

    Returns:
        A list containing overlapping sequence chunks.
    """

    if not isinstance(sequence, str):
        raise TypeError("Sequence must be a string.")

    if not isinstance(chunk_size, int) or isinstance(chunk_size, bool):
        raise TypeError("Chunk size must be an integer.")

    if not isinstance(overlap, int) or isinstance(overlap, bool):
        raise TypeError("Overlap must be an integer.")

    if chunk_size <= 0:
        raise ValueError("Chunk size must be greater than zero.")

    if overlap < 0:
        raise ValueError("Overlap cannot be negative.")

    if overlap >= chunk_size:
        raise ValueError("Overlap must be smaller than chunk size.")

    chunks = []
    step = chunk_size - overlap

    for i in range(0, len(sequence), step):
        chunks.append(sequence[i:i + chunk_size])

    return chunks
