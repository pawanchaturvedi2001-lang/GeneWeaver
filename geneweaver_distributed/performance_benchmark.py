
"""
GeneWeaver Performance Benchmark
Member 2 - Week 4: Sequential vs Parallel Processing
"""

import time

from bioinformatics.chunking import chunk_sequence
from geneweaver_distributed.parallel_processor import (
    process_chunk,
    process_dna_parallel
)


def run_benchmark(
    sequence_length=100000,
    chunk_size=1000,
    overlap=0,
    n_workers=2
):
    """Compare sequential and Dask parallel processing."""

    # Generate a sample DNA sequence
    pattern = "ATGCGTAC"

    dna_sequence = (
        pattern * (sequence_length // len(pattern) + 1)
    )[:sequence_length]

    print("GeneWeaver Performance Benchmark")
    print("--------------------------------")
    print(f"DNA sequence length: {sequence_length}")
    print(f"Chunk size: {chunk_size}")
    print(f"Dask workers: {n_workers}")

    # --------------------------------
    # 1. Sequential Processing
    # --------------------------------

    chunks = chunk_sequence(
        dna_sequence,
        chunk_size=chunk_size,
        overlap=overlap
    )

    print(f"\nTotal chunks: {len(chunks)}")

    start_time = time.perf_counter()

    sequential_results = [
        process_chunk(chunk)
        for chunk in chunks
    ]

    sequential_time = time.perf_counter() - start_time

    print("\nSequential Processing:")
    print(f"Execution time: {sequential_time:.6f} seconds")

    # --------------------------------
    # 2. Parallel Processing using Dask
    # --------------------------------

    start_time = time.perf_counter()

    parallel_results = process_dna_parallel(
        dna_sequence,
        chunk_size=chunk_size,
        overlap=overlap,
        n_workers=n_workers
    )

    parallel_time = time.perf_counter() - start_time

    print("\nParallel Processing (Dask):")
    print(f"Execution time: {parallel_time:.6f} seconds")

    # --------------------------------
    # 3. Compare Results
    # --------------------------------

    print("\nPerformance Comparison:")
    print("----------------------")

    if sequential_results == parallel_results:
        print("Sequential and parallel results match.")
    else:
        raise AssertionError("Processing results do not match!")

    if parallel_time > 0:
        speedup = sequential_time / parallel_time
        print(f"Speedup: {speedup:.2f}x")

        if speedup > 1:
            print("Parallel processing was faster.")
        elif speedup < 1:
            print("Sequential processing was faster.")
        else:
            print("Both processing methods took equal time.")

    print("\nBenchmark completed successfully!")

    return {
        "sequential_time": sequential_time,
        "parallel_time": parallel_time,
        "speedup": speedup
    }


if __name__ == "__main__":

    run_benchmark(
        sequence_length=100000,
        chunk_size=1000,
        overlap=0,
        n_workers=2
    )
