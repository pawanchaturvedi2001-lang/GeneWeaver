
import csv

import pytest

from bioinformatics.result_exporter import (
    export_sequence_statistics,
    export_alignment_results
)


SAMPLE_STATISTICS = {
    "sequence_length": 4,
    "nucleotide_counts": {
        "A": 1,
        "T": 1,
        "G": 1,
        "C": 1,
        "N": 0
    },
    "gc_content": 50.0,
    "at_content": 50.0,
    "nucleotide_composition": {
        "A": 25.0,
        "T": 25.0,
        "G": 25.0,
        "C": 25.0,
        "N": 0.0
    }
}


SAMPLE_ALIGNMENT_RESULTS = [
    {
        "sequence1_id": "seq1",
        "sequence2_id": "seq2",
        "aligned_sequence1": "ATGC",
        "aligned_sequence2": "ATGC",
        "report": {
            "alignment_score": 8,
            "matches": 4,
            "mismatches": 0,
            "gaps": 0,
            "alignment_length": 4,
            "percentage_identity": 100.0
        }
    }
]


def test_export_sequence_statistics(tmp_path):
    output_file = tmp_path / "statistics.csv"

    result = export_sequence_statistics(
        SAMPLE_STATISTICS,
        output_file
    )

    assert output_file.exists()
    assert result == str(output_file)

    with output_file.open(encoding="utf-8") as file:
        rows = list(csv.reader(file))

    assert rows[0] == ["Metric", "Value"]
    assert ["Sequence Length", "4"] in rows
    assert ["GC Content (%)", "50.0"] in rows


def test_export_sequence_statistics_creates_directory(tmp_path):
    output_file = tmp_path / "reports" / "statistics.csv"

    export_sequence_statistics(SAMPLE_STATISTICS, output_file)

    assert output_file.exists()


def test_export_statistics_rejects_non_dictionary(tmp_path):
    with pytest.raises(TypeError):
        export_sequence_statistics([], tmp_path / "statistics.csv")


def test_export_statistics_rejects_missing_fields(tmp_path):
    with pytest.raises(ValueError):
        export_sequence_statistics(
            {"sequence_length": 4},
            tmp_path / "statistics.csv"
        )


def test_export_statistics_rejects_non_csv_file(tmp_path):
    with pytest.raises(ValueError):
        export_sequence_statistics(
            SAMPLE_STATISTICS,
            tmp_path / "statistics.txt"
        )


def test_export_alignment_results(tmp_path):
    output_file = tmp_path / "alignments.csv"

    result = export_alignment_results(
        SAMPLE_ALIGNMENT_RESULTS,
        output_file
    )

    assert output_file.exists()
    assert result == str(output_file)

    with output_file.open(encoding="utf-8") as file:
        rows = list(csv.DictReader(file))

    assert len(rows) == 1
    assert rows[0]["sequence1_id"] == "seq1"
    assert rows[0]["sequence2_id"] == "seq2"
    assert rows[0]["alignment_score"] == "8"
    assert rows[0]["percentage_identity"] == "100.0"


def test_export_empty_alignment_results(tmp_path):
    output_file = tmp_path / "empty_alignments.csv"

    export_alignment_results([], output_file)

    assert output_file.exists()

    with output_file.open(encoding="utf-8") as file:
        rows = list(csv.reader(file))

    assert len(rows) == 1
    assert rows[0][0] == "sequence1_id"


def test_export_alignment_rejects_non_list(tmp_path):
    with pytest.raises(TypeError):
        export_alignment_results(
            {},
            tmp_path / "alignments.csv"
        )


def test_export_alignment_rejects_non_dictionary_result(tmp_path):
    with pytest.raises(TypeError):
        export_alignment_results(
            ["invalid"],
            tmp_path / "alignments.csv"
        )


def test_export_alignment_rejects_missing_fields(tmp_path):
    with pytest.raises(ValueError):
        export_alignment_results(
            [{"sequence1_id": "seq1"}],
            tmp_path / "alignments.csv"
        )


def test_export_alignment_rejects_non_csv_file(tmp_path):
    with pytest.raises(ValueError):
        export_alignment_results(
            SAMPLE_ALIGNMENT_RESULTS,
            tmp_path / "alignments.txt"
        )
