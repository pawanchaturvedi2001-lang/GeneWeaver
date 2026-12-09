
from pathlib import Path

from bioinformatics.fasta_parser import parse_fasta
from bioinformatics.sequence_cleaner import clean_dna_sequence
from bioinformatics.cpu_alignment import global_align, local_align
from bioinformatics.scoring import generate_alignment_report
from bioinformatics.result_exporter import export_alignment_results


def analyze_fasta(file_path, alignment_method="global", output_file=None):
    """
    Run a complete DNA sequence analysis pipeline.

    The first FASTA sequence is aligned against every
    subsequent sequence.

    Supported methods:
        global: Needleman-Wunsch alignment
        local: Smith-Waterman alignment

    Args:
        file_path: Path to the input FASTA file.
        alignment_method: Alignment method to use.
        output_file: Optional path for exporting alignment results as CSV.

    Returns:
        dict: Analysis summary and alignment reports.
    """

    if not isinstance(alignment_method, str):
        raise TypeError("Alignment method must be a string.")

    alignment_method = alignment_method.lower()

    if alignment_method not in ("global", "local"):
        raise ValueError(
            "Alignment method must be 'global' or 'local'."
        )

    if output_file is not None and not isinstance(
        output_file, (str, Path)
    ):
        raise TypeError("Output file must be a string or Path.")

    # Step 1: Read FASTA records
    records = parse_fasta(file_path)

    # Step 2: Clean DNA sequences
    for record in records:
        record["sequence"] = clean_dna_sequence(
            record["sequence"]
        )

    if len(records) < 2:
        raise ValueError(
            "At least two DNA sequences are required for alignment."
        )

    # Step 3: Select alignment algorithm
    if alignment_method == "global":
        alignment_function = global_align
    else:
        alignment_function = local_align

    # Step 4: Align the first sequence against all others
    reference_record = records[0]
    alignment_results = []

    for record in records[1:]:
        aligned_sequence1, aligned_sequence2, score = (
            alignment_function(
                reference_record["sequence"],
                record["sequence"]
            )
        )

        # Step 5: Generate alignment report
        report = generate_alignment_report(
            aligned_sequence1,
            aligned_sequence2,
            score
        )

        alignment_results.append({
            "sequence1_id": reference_record["id"],
            "sequence2_id": record["id"],
            "aligned_sequence1": aligned_sequence1,
            "aligned_sequence2": aligned_sequence2,
            "report": report
        })

    # Step 6: Export results when an output file is provided
    if output_file is not None:
        export_alignment_results(
            alignment_results,
            output_file
        )

    # Step 7: Return complete analysis results
    return {
        "input_file": str(Path(file_path)),
        "sequence_count": len(records),
        "alignment_method": alignment_method,
        "results": alignment_results,
        "output_file": (
            str(Path(output_file))
            if output_file is not None
            else None
        )
    }
