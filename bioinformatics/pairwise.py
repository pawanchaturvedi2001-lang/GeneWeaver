
from itertools import combinations
from pathlib import Path

from bioinformatics.fasta_parser import parse_fasta
from bioinformatics.sequence_cleaner import clean_dna_sequence
from bioinformatics.cpu_alignment import global_align, local_align
from bioinformatics.scoring import generate_alignment_report


def analyze_all_pairs(file_path, alignment_method="global"):
    """
    Compare every possible pair of DNA sequences in a FASTA file.

    Supported methods:
        global: Needleman-Wunsch alignment
        local: Smith-Waterman alignment

    Returns:
        dict: Analysis summary and pairwise alignment reports.
    """

    if not isinstance(alignment_method, str):
        raise TypeError("Alignment method must be a string.")

    alignment_method = alignment_method.lower()

    if alignment_method not in ("global", "local"):
        raise ValueError(
            "Alignment method must be 'global' or 'local'."
        )

    # Step 1: Read FASTA records
    records = parse_fasta(file_path)

    # Step 2: Clean all DNA sequences
    cleaned_records = []

    for record in records:
        cleaned_records.append({
            "id": record["id"],
            "description": record["description"],
            "sequence": clean_dna_sequence(record["sequence"])
        })

    if len(cleaned_records) < 2:
        raise ValueError(
            "At least two DNA sequences are required for comparison."
        )

    # Step 3: Select alignment algorithm
    if alignment_method == "global":
        alignment_function = global_align
    else:
        alignment_function = local_align

    # Step 4: Generate every unique sequence pair
    alignment_results = []

    for record1, record2 in combinations(cleaned_records, 2):
        aligned_sequence1, aligned_sequence2, score = (
            alignment_function(
                record1["sequence"],
                record2["sequence"]
            )
        )

        # Step 5: Generate alignment report
        report = generate_alignment_report(
            aligned_sequence1,
            aligned_sequence2,
            score
        )

        alignment_results.append({
            "sequence1_id": record1["id"],
            "sequence2_id": record2["id"],
            "aligned_sequence1": aligned_sequence1,
            "aligned_sequence2": aligned_sequence2,
            "report": report
        })

    # Step 6: Return complete pairwise analysis
    return {
        "input_file": str(Path(file_path)),
        "sequence_count": len(cleaned_records),
        "alignment_method": alignment_method,
        "comparison_count": len(alignment_results),
        "results": alignment_results
    }
