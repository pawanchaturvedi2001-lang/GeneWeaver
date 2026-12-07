
from pathlib import Path

import pytest

from bioinformatics.pairwise import analyze_all_pairs


SAMPLE_FASTA = Path(__file__).parent / "data" / "sample.fasta"


def test_pairwise_global_comparison():
    result = analyze_all_pairs(SAMPLE_FASTA, "global")

    assert result["alignment_method"] == "global"
    assert result["sequence_count"] >= 2
    assert result["comparison_count"] == (
        result["sequence_count"] * (result["sequence_count"] - 1) // 2
    )


def test_pairwise_local_comparison():
    result = analyze_all_pairs(SAMPLE_FASTA, "local")

    assert result["alignment_method"] == "local"
    assert result["comparison_count"] > 0


def test_pairwise_results_contain_reports():
    result = analyze_all_pairs(SAMPLE_FASTA)

    for comparison in result["results"]:
        assert "sequence1_id" in comparison
        assert "sequence2_id" in comparison
        assert "aligned_sequence1" in comparison
        assert "aligned_sequence2" in comparison
        assert "report" in comparison


def test_invalid_alignment_method():
    with pytest.raises(ValueError):
        analyze_all_pairs(SAMPLE_FASTA, "invalid")


def test_non_string_alignment_method():
    with pytest.raises(TypeError):
        analyze_all_pairs(SAMPLE_FASTA, 123)


def test_single_sequence_file_is_rejected(tmp_path):
    fasta_file = tmp_path / "single.fasta"
    fasta_file.write_text(">sequence1\nATGC\n", encoding="utf-8")

    with pytest.raises(ValueError):
        analyze_all_pairs(fasta_file)
