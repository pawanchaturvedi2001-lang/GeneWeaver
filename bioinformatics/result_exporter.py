
import csv
from pathlib import Path


def export_sequence_statistics(statistics, output_file):
    """
    Export DNA sequence statistics to a CSV file.
    """

    if not isinstance(statistics, dict):
        raise TypeError("Statistics must be provided as a dictionary.")

    required_keys = {
        "sequence_length",
        "nucleotide_counts",
        "gc_content",
        "at_content",
        "nucleotide_composition"
    }

    if not required_keys.issubset(statistics):
        raise ValueError("Statistics dictionary is missing required fields.")

    output_path = Path(output_file)

    if output_path.suffix.lower() != ".csv":
        raise ValueError("Output file must have a .csv extension.")

    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.writer(csv_file)

        writer.writerow(["Metric", "Value"])
        writer.writerow(["Sequence Length", statistics["sequence_length"]])

        for nucleotide, count in statistics["nucleotide_counts"].items():
            writer.writerow([f"{nucleotide} Count", count])

        writer.writerow(["GC Content (%)", statistics["gc_content"]])
        writer.writerow(["AT Content (%)", statistics["at_content"]])

        for nucleotide, percentage in statistics["nucleotide_composition"].items():
            writer.writerow([
                f"{nucleotide} Composition (%)",
                percentage
            ])

    return str(output_path)


def export_alignment_results(results, output_file):
    """
    Export pairwise DNA alignment results to a CSV file.
    """

    if not isinstance(results, list):
        raise TypeError("Alignment results must be provided as a list.")

    output_path = Path(output_file)

    if output_path.suffix.lower() != ".csv":
        raise ValueError("Output file must have a .csv extension.")

    output_path.parent.mkdir(parents=True, exist_ok=True)

    fieldnames = [
        "sequence1_id",
        "sequence2_id",
        "aligned_sequence1",
        "aligned_sequence2",
        "alignment_score",
        "matches",
        "mismatches",
        "gaps",
        "alignment_length",
        "percentage_identity"
    ]

    with output_path.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=fieldnames)
        writer.writeheader()

        for result in results:
            if not isinstance(result, dict):
                raise TypeError("Each alignment result must be a dictionary.")

            required_keys = {
                "sequence1_id",
                "sequence2_id",
                "aligned_sequence1",
                "aligned_sequence2",
                "report"
            }

            if not required_keys.issubset(result):
                raise ValueError("An alignment result is missing required fields.")

            report = result["report"]

            row = {
                "sequence1_id": result["sequence1_id"],
                "sequence2_id": result["sequence2_id"],
                "aligned_sequence1": result["aligned_sequence1"],
                "aligned_sequence2": result["aligned_sequence2"],
                "alignment_score": report["alignment_score"],
                "matches": report["matches"],
                "mismatches": report["mismatches"],
                "gaps": report["gaps"],
                "alignment_length": report["alignment_length"],
                "percentage_identity": report["percentage_identity"]
            }

            writer.writerow(row)

    return str(output_path)
