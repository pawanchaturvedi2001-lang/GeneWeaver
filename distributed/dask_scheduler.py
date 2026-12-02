"""Distributed task scheduling with Dask."""
"""
GeneWeaver Distributed Processing

Member 2 - Week 3

Dask distributed workload management
and multiple GPU worker support.

Implementation planned for Week 3.
"""
from dask import delayed, compute

from bioinformatics.sequence_cleaner import clean_sequence
from bioinformatics.scoring import sequence_score


@delayed
def process_sequence(sequence):
    cleaned = clean_sequence(sequence)

    score = sequence_score(cleaned)

    return score


def run_parallel(sequences):
    tasks = [
        process_sequence(sequence)
        for sequence in sequences
    ]

    results = compute(*tasks, scheduler="threads")

    return list(results)


if __name__ == "__main__":
    sequences = [
        "ATGCGTAC",
        "GGCCATTA",
        "ATATGGCC",
        "CGCGCGTA"
    ]

    results = run_parallel(sequences)

    for result in results:
        print(result)