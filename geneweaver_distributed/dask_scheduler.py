

"""
GeneWeaver Distributed Processing
Member 2 - Week 4: Distributed Computing
"""

from dask import delayed
from dask.distributed import Client, LocalCluster

from bioinformatics.sequence_cleaner import clean_sequence
from bioinformatics.scoring import sequence_score


def process_sequence(sequence):
    """Clean and analyze one DNA sequence."""

    cleaned = clean_sequence(sequence)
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


def run_parallel(sequences, n_workers=2):
    """Process DNA sequences using Dask workers."""

    if not isinstance(sequences, (list, tuple)):
        raise TypeError("Sequences must be a list or tuple.")

    if not sequences:
        return []

    cluster, client = create_cluster(n_workers)

    try:
        tasks = [
            delayed(process_sequence)(sequence)
            for sequence in sequences
        ]

        futures = client.compute(tasks)
        results = client.gather(futures)

        return results

    finally:
        client.close()
        cluster.close()


if __name__ == "__main__":

    sequences = [
        "ATGCGTAC",
        "GGCCATTA",
        "ATATGGCC",
        "CGCGCGTA"
    ]

    print("Starting GeneWeaver Distributed Processing...")

    results = run_parallel(sequences, n_workers=2)

    print("\nDistributed Processing Results:")

    for index, result in enumerate(results, start=1):
        print(f"Sequence {index}: {result}")

    print("\nDistributed processing completed successfully!")
