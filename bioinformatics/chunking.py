"""Sequence chunking utilities."""
def chunk_sequence(sequence, chunk_size=100, overlap=0):
    if chunk_size <= 0:
        raise ValueError("chunk_size must be positive")

    if overlap < 0 or overlap >= chunk_size:
        raise ValueError("overlap must be between 0 and chunk_size - 1")

    chunks = []
    step = chunk_size - overlap

    for start in range(0, len(sequence), step):
        chunk = sequence[start:start + chunk_size]

        if chunk:
            chunks.append(chunk)

    return chunks


if __name__ == "__main__":
    sequence = "ATGCGTACGTAGCTAGCTAG"

    chunks = chunk_sequence(
        sequence,
        chunk_size=5,
        overlap=1
    )

    for index, chunk in enumerate(chunks, start=1):
        print(f"Chunk {index}: {chunk}")