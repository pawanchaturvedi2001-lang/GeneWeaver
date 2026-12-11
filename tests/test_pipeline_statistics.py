
import pytest

from bioinformatics.pipeline import analyze_fasta


FASTA_FILE = "tests/data/sample.fasta"


def test_pipeline_includes_statistics_for_every_sequence():
    result = analyze_fasta(FASTA_FILE)

    assert "sequence_statistics" in result
    assert len(result["sequence_statistics"]) == result["sequence_count"]


def test_pipeline_statistics_include_sequence_ids():
    result = analyze_fasta(FASTA_FILE)

    statistics = result["sequence_statistics"]

    assert len(statistics) > 0

    for item in statistics:
        assert "sequence_id" in item
        assert "statistics" in item


def test_pipeline_statistics_contain_expected_fields():
    result = analyze_fasta(FASTA_FILE)

    statistics = result["sequence_statistics"][0]["statistics"]

    expected_fields = {
        "sequence_length",
        "nucleotide_counts",
        "gc_content",
        "at_content",
        "nucleotide_composition",
    }

    assert expected_fields.issubset(statistics.keys())


def test_pipeline_nucleotide_counts_contain_expected_bases():
    result = analyze_fasta(FASTA_FILE)

    counts = result["sequence_statistics"][0]["statistics"][
        "nucleotide_counts"
    ]

    assert {"A", "T", "G", "C"}.issubset(counts.keys())


def test_pipeline_preserves_alignment_results():
    result = analyze_fasta(FASTA_FILE)

    assert len(result["results"]) >= 1
    assert result["alignment_method"] == "global"


def test_pipeline_statistics_work_with_local_alignment():
    result = analyze_fasta(
        FASTA_FILE,
        alignment_method="local",
    )

    assert len(result["sequence_statistics"]) == result["sequence_count"]
    assert result["alignment_method"] == "local"
