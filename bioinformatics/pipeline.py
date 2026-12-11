
from pathlib import Path

from bioinformatics.fasta_parser import parse_fasta
from bioinformatics.sequence_cleaner import clean_dna_sequence
from bioinformatics.cpu_alignment import global_align, local_align
from bioinformatics.scoring import generate_alignment_report
from bioinformatics.result_exporter import export_alignment_results
from bioinformatics.sequence_statistics import (
    calculate_sequence_statistics,
)
from bioinformatics.off_target import find_off_targets
from bioinformatics.biological_scoring import (
    calculate_off_target_score,
)


def analyze_fasta(
    file_path,
    alignment_method="global",
    output_file=None,
    guide_sequence=None,
    pam_pattern="NGG",
    max_mismatches=3,
):
    """
    Run a complete DNA sequence analysis pipeline.

    Calculates statistics for every FASTA sequence and aligns
    the first sequence against every subsequent sequence.

    Optionally scans every FASTA sequence for potential
    guide-associated off-target matches and scores each candidate.

    Supported alignment methods:
        global: Needleman-Wunsch alignment
        local: Smith-Waterman alignment

    Off-target scanning:
        guide_sequence: Optional DNA guide sequence.
        pam_pattern: PAM motif, default is NGG.
        max_mismatches: Maximum allowed guide mismatches.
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

    # Step 3: Calculate statistics for every sequence
    sequence_statistics = []

    for record in records:
        statistics = calculate_sequence_statistics(
            record["sequence"]
        )

        sequence_statistics.append({
            "sequence_id": record["id"],
            "statistics": statistics,
        })

    # Step 4: Select alignment algorithm
    if alignment_method == "global":
        alignment_function = global_align
    else:
        alignment_function = local_align

    # Step 5: Align the first sequence against all others
    reference_record = records[0]
    alignment_results = []

    for record in records[1:]:
        aligned_sequence1, aligned_sequence2, score = (
            alignment_function(
                reference_record["sequence"],
                record["sequence"],
            )
        )

        report = generate_alignment_report(
            aligned_sequence1,
            aligned_sequence2,
            score,
        )

        alignment_results.append({
            "sequence1_id": reference_record["id"],
            "sequence2_id": record["id"],
            "aligned_sequence1": aligned_sequence1,
            "aligned_sequence2": aligned_sequence2,
            "report": report,
        })

    # Step 6: Optionally scan and score off-target matches
    off_target_results = []

    if guide_sequence is not None:
        normalized_guide = clean_dna_sequence(guide_sequence)
        guide_length = len(normalized_guide)

        for record in records:
            matches = find_off_targets(
                reference_sequence=record["sequence"],
                guide_sequence=normalized_guide,
                pam_pattern=pam_pattern,
                max_mismatches=max_mismatches,
            )

            for match in matches:
                score_details = calculate_off_target_score(
                    match,
                    guide_length=guide_length,
                )

                off_target_results.append({
                    "sequence_id": record["id"],
                    **match,
                    **score_details,
                })

    # Step 7: Export alignment results when requested
    if output_file is not None:
        export_alignment_results(
            alignment_results,
            output_file,
        )

    # Step 8: Return complete analysis results
    return {
        "input_file": str(Path(file_path)),
        "sequence_count": len(records),
        "alignment_method": alignment_method,
        "sequence_statistics": sequence_statistics,
        "results": alignment_results,
        "off_target_results": off_target_results,
        "output_file": (
            str(Path(output_file))
            if output_file is not None
            else None
        ),
    }
