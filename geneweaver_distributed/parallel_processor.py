
"""
GeneWeaver Parallel DNA Processing
Member 2 - Week 4: Distributed Computing
"""

from dask import delayed
from dask.distributed import Client, LocalCluster

from bioinformatics.chunking import chunk_sequence
from bioinformatics.sequence_cleaner import clean_sequence
from bioinformatics.scoring import sequence_score


def process_chunk(chunk):
    """Clean and analyze one DNA chunk."""

    cleaned = clean_sequence(chunk)

    return sequence_score(cleaned)


def create_cluster(n_workers=2):
    """Create a local Dask cluster."""

    cluster = LocalCluster(
        n_workers=n_workers,
        threads_per_worker=1,
        processes=False,
        dashboard_address=None
    )

    client = Client(cluster)

    return cluster, client


def process_dna_parallel(
    sequence,
    chunk_size=100,
    overlap=0,
    n_workers=2
):
    """
    Split a DNA sequence into chunks
    and process them using Dask workers.
    """

    if not isinstance(sequence, str):
        raise TypeError("Sequence must be a string.")

    if not sequence:
        return []

    if not isinstance(chunk_size, int) or isinstance(chunk_size, bool):
        raise TypeError("Chunk size must be an integer.")

    if not isinstance(overlap, int) or isinstance(overlap, bool):
        raise TypeError("Overlap must be an integer.")

    chunks = chunk_sequence(
        sequence,
        chunk_size=chunk_size,
        overlap=overlap
    )

    cluster, client = create_cluster(n_workers)

    try:
        tasks = [
            delayed(process_chunk)(chunk)
            for chunk in chunks
        ]

        futures = client.compute(tasks)
        results = client.gather(futures)

        return results

    finally:
        client.close()
        cluster.close()


if __name__ == "__main__":

    dna_sequence = (
        "ATGCGTACGTAGCTAGCTAG"
        "GGCCATTAATGCATGC"
    )

    print("Starting Parallel DNA Processing...")

    results = process_dna_parallel(
        dna_sequence,
        chunk_size=8,
        overlap=0,
        n_workers=2
    )

    print("\nParallel Processing Results:")

    for index, result in enumerate(results, start=1):
        print(f"Chunk {index}: {result}")

    print("\nParallel DNA processing completed successfully!")
