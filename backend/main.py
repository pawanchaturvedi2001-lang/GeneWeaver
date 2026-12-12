
"""
GeneWeaver Main Backend Pipeline
Member 2 - GPU/HPC Engineer
Week 4: Dask Integration
"""

from bioinformatics.fasta_parser import parse_fasta

from geneweaver_distributed.parallel_processor import (
    process_dna_parallel
)


def process_fasta_file(
    file_path,
    chunk_size=100,
    overlap=0,
    n_workers=2
):
    """Parse a FASTA file and process DNA sequences in parallel."""

    sequences = parse_fasta(file_path)

    if not sequences:
        raise ValueError("No sequences found in FASTA file.")

    results = {}

    for sequence_id, sequence in sequences.items():

        print(f"\nProcessing sequence: {sequence_id}")

        chunk_results = process_dna_parallel(
            sequence,
            chunk_size=chunk_size,
            overlap=overlap,
            n_workers=n_workers
        )

        results[sequence_id] = chunk_results

    return results


if __name__ == "__main__":

    print("Starting GeneWeaver Main Pipeline...")
    print("FASTA + Dask Distributed Processing")

    print("\nUse process_fasta_file() with a FASTA file path.")

