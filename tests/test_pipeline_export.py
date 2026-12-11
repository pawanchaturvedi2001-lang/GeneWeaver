
import csv

import pytest

from bioinformatics.pipeline import analyze_fasta


FASTA_FILE = "tests/data/sample.fasta"


def test_pipeline_exports_alignment_results_to_csv(tmp_path):
    output_file = tmp_path / "alignment_results.csv"

    result = analyze_fasta(
        FASTA_FILE,
        output_file=output_file,
    )

    assert output_file.exists()
    assert result["output_file"] == str(output_file)

    with output_file.open(
        "r",
        newline="",
        encoding="utf-8",
    ) as csv_file:
        rows = list(csv.DictReader(csv_file))

    assert len(rows) == len(result["results"])
    assert rows[0]["sequence1_id"] == result["results"][0]["sequence1_id"]


def test_pipeline_exports_local_alignment_results_to_csv(tmp_path):
    output_file = tmp_path / "local_results.csv"

    result = analyze_fasta(
        FASTA_FILE,
        alignment_method="local",
        output_file=output_file,
    )

    assert output_file.exists()
    assert result["alignment_method"] == "local"
    assert len(result["results"]) >= 1


def test_pipeline_does_not_export_when_output_file_is_omitted():
    result = analyze_fasta(FASTA_FILE)

    assert result["output_file"] is None
    assert len(result["results"]) >= 1


def test_pipeline_rejects_invalid_output_file_type():
    with pytest.raises(TypeError):
        analyze_fasta(
            FASTA_FILE,
            output_file=123,
        )


def test_pipeline_rejects_non_csv_output_file(tmp_path):
    output_file = tmp_path / "results.txt"

    with pytest.raises(ValueError):
        analyze_fasta(
            FASTA_FILE,
            output_file=output_file,
        )
