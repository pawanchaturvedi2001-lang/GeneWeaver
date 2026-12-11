
from pathlib import Path

import pytest

from bioinformatics.fasta_parser import parse_fasta
from bioinformatics.sequence_cleaner import clean_dna_sequence
from bioinformatics.chunking import (
    chunk_sequence,
    chunk_sequence_with_overlap,
)
from bioinformatics.cpu_alignment import global_align, local_align


FASTA_FILE = Path(__file__).parent / "data" / "sample.fasta"


# --------------------------------------------------
# FASTA PARSER TESTS
# --------------------------------------------------

def test_parse_fasta_extracts_sequence_ids():
    records = parse_fasta(FASTA_FILE)

    assert [record["id"] for record in records] == [
        "gene_001", "gene_002", "gene_003"
    ]


def test_parse_fasta_extracts_sequences():
    records = parse_fasta(FASTA_FILE)

    sequences = {
        record["id"]: record["sequence"]
        for record in records
    }

    assert sequences["gene_001"] == "ATGCCTAG"
    assert sequences["gene_002"] == "TTGGCCAA"
    assert sequences["gene_003"] == "ATATCGCG"


def test_parse_fasta_extracts_descriptions():
    records = parse_fasta(FASTA_FILE)

    descriptions = {
        record["id"]: record["description"]
        for record in records
    }

    assert descriptions["gene_001"] == "gene_001 Human gene"
    assert descriptions["gene_002"] == "gene_002 Sample gene"
    assert descriptions["gene_003"] == "gene_003 Test DNA sequence"


def test_parse_fasta_file_not_found():
    with pytest.raises(FileNotFoundError):
        parse_fasta("nonexistent.fasta")


def test_parse_fasta_rejects_duplicate_ids(tmp_path):
    fasta_file = tmp_path / "duplicate.fasta"

    fasta_file.write_text(
        ">gene_001\nATGC\n"
        ">gene_001\nTTGG\n"
    )

    with pytest.raises(ValueError, match="Duplicate sequence ID"):
        parse_fasta(fasta_file)


def test_parse_fasta_rejects_empty_sequences(tmp_path):
    fasta_file = tmp_path / "empty.fasta"

    fasta_file.write_text(
        ">gene_001\n"
        ">gene_002\nATGC\n"
    )

    with pytest.raises(ValueError, match="Empty sequence"):
        parse_fasta(fasta_file)


def test_parse_fasta_rejects_empty_file(tmp_path):
    fasta_file = tmp_path / "empty_file.fasta"
    fasta_file.write_text("")

    with pytest.raises(ValueError, match="no valid sequences"):
        parse_fasta(fasta_file)


# --------------------------------------------------
# DNA SEQUENCE CLEANER TESTS
# --------------------------------------------------

def test_clean_sequence_converts_to_uppercase():
    assert clean_dna_sequence("atgc") == "ATGC"


def test_clean_sequence_removes_whitespace():
    assert clean_dna_sequence("AT G\nC\tT") == "ATGCT"


def test_clean_sequence_accepts_valid_dna():
    assert clean_dna_sequence("ATGCN") == "ATGCN"


def test_clean_sequence_rejects_invalid_characters():
    with pytest.raises(ValueError):
        clean_dna_sequence("ATGX")


def test_clean_sequence_rejects_empty_sequence():
    with pytest.raises(ValueError):
        clean_dna_sequence("")


def test_clean_sequence_rejects_non_string():
    with pytest.raises(TypeError):
        clean_dna_sequence(123)


# --------------------------------------------------
# BASIC DNA CHUNKING TESTS
# --------------------------------------------------

def test_chunk_sequence_splits_evenly():
    assert chunk_sequence("ATGCGTAC", 4) == [
        "ATGC", "GTAC"
    ]


def test_chunk_sequence_handles_remainder():
    assert chunk_sequence("ATGCGTA", 3) == [
        "ATG", "CGT", "A"
    ]


def test_chunk_sequence_handles_short_sequence():
    assert chunk_sequence("ATG", 5) == ["ATG"]


def test_chunk_sequence_rejects_invalid_chunk_size():
    with pytest.raises(ValueError):
        chunk_sequence("ATGCGT", 0)


def test_chunk_sequence_rejects_non_integer_chunk_size():
    with pytest.raises(TypeError):
        chunk_sequence("ATGCGT", 2.5)


def test_chunk_sequence_rejects_non_string_sequence():
    with pytest.raises(TypeError):
        chunk_sequence(123, 3)


# --------------------------------------------------
# OVERLAPPING DNA CHUNKING TESTS
# --------------------------------------------------

def test_chunk_sequence_with_overlap():
    assert chunk_sequence_with_overlap(
        "ATGCGTAC", 4, 2
    ) == [
        "ATGC", "GCGT", "GTAC", "AC"
    ]


def test_chunk_sequence_with_zero_overlap():
    assert chunk_sequence_with_overlap(
        "ATGCGTAC", 4, 0
    ) == [
        "ATGC", "GTAC"
    ]


def test_chunk_sequence_with_overlap_handles_remainder():
    assert chunk_sequence_with_overlap(
        "ATGCGTA", 4, 1
    ) == [
        "ATGC", "CGTA", "A"
    ]


def test_chunk_sequence_with_overlap_rejects_negative_overlap():
    with pytest.raises(ValueError):
        chunk_sequence_with_overlap("ATGCGT", 4, -1)


def test_chunk_sequence_with_overlap_rejects_overlap_equal_to_chunk_size():
    with pytest.raises(ValueError):
        chunk_sequence_with_overlap("ATGCGT", 4, 4)


def test_chunk_sequence_with_overlap_rejects_invalid_chunk_size():
    with pytest.raises(ValueError):
        chunk_sequence_with_overlap("ATGCGT", 0, 1)


# --------------------------------------------------
# CPU GLOBAL ALIGNMENT TESTS
# --------------------------------------------------

def test_global_align_identical_sequences():
    aligned1, aligned2, score = global_align("ATGC", "ATGC")

    assert aligned1 == "ATGC"
    assert aligned2 == "ATGC"
    assert score == 4


def test_global_align_different_sequences():
    aligned1, aligned2, score = global_align("ATGC", "ATCC")

    assert len(aligned1) == len(aligned2)
    assert score == 2


def test_global_align_with_insertion():
    aligned1, aligned2, score = global_align("ATGC", "ATGGC")

    assert len(aligned1) == len(aligned2)
    assert "-" in aligned1 or "-" in aligned2
    assert score == 2


def test_global_align_with_deletion():
    aligned1, aligned2, score = global_align("ATGGC", "ATGC")

    assert len(aligned1) == len(aligned2)
    assert "-" in aligned1 or "-" in aligned2
    assert score == 2


def test_global_align_empty_sequences():
    aligned1, aligned2, score = global_align("", "")

    assert aligned1 == ""
    assert aligned2 == ""
    assert score == 0


def test_global_align_rejects_non_string_sequences():
    with pytest.raises(TypeError):
        global_align(123, "ATGC")


def test_global_align_rejects_invalid_scoring_parameters():
    with pytest.raises(TypeError):
        global_align("ATGC", "ATGC", match_score="one")


# --------------------------------------------------
# CPU LOCAL ALIGNMENT TESTS
# Smith-Waterman Algorithm
# --------------------------------------------------

def test_local_align_identical_sequences():
    aligned1, aligned2, score = local_align("ATGC", "ATGC")

    assert aligned1 == "ATGC"
    assert aligned2 == "ATGC"
    assert score == 8


def test_local_align_finds_best_matching_region():
    aligned1, aligned2, score = local_align(
        "GGTTGACTA",
        "TGTTACGG"
    )

    assert aligned1 == "GTTGAC"
    assert aligned2 == "GTT-AC"
    assert score == 8


def test_local_align_finds_common_subsequence():
    aligned1, aligned2, score = local_align(
        "GGTTACGG",
        "AATTACCC"
    )

    assert aligned1 == "TTAC"
    assert aligned2 == "TTAC"
    assert score == 8


def test_local_align_no_matching_characters():
    aligned1, aligned2, score = local_align("AAAA", "TTTT")

    assert aligned1 == ""
    assert aligned2 == ""
    assert score == 0


def test_local_align_empty_sequences():
    aligned1, aligned2, score = local_align("", "")

    assert aligned1 == ""
    assert aligned2 == ""
    assert score == 0


def test_local_align_rejects_non_string_sequences():
    with pytest.raises(TypeError):
        local_align(123, "ATGC")


def test_local_align_rejects_invalid_scoring_parameters():
    with pytest.raises(TypeError):
        local_align(
            "ATGC",
            "ATGC",
            match_score="two"
        )

# ALIGNMENT SCORING TESTS

from bioinformatics.scoring import (
    calculate_alignment_metrics,
    generate_alignment_report,
)


def test_calculate_alignment_metrics():
    result = calculate_alignment_metrics("ATGC", "ATCC")

    assert result["matches"] == 3
    assert result["mismatches"] == 1
    assert result["gaps"] == 0
    assert result["alignment_length"] == 4
    assert result["percentage_identity"] == 75.0


def test_calculate_alignment_metrics_with_gaps():
    result = calculate_alignment_metrics("AT-GC", "ATCGC")

    assert result["matches"] == 4
    assert result["mismatches"] == 0
    assert result["gaps"] == 1
    assert result["alignment_length"] == 5
    assert result["percentage_identity"] == 80.0


def test_calculate_alignment_metrics_rejects_unequal_lengths():
    import pytest

    with pytest.raises(ValueError):
        calculate_alignment_metrics("ATGC", "ATG")


def test_calculate_alignment_metrics_rejects_non_string():
    import pytest

    with pytest.raises(TypeError):
        calculate_alignment_metrics(123, "ATGC")


def test_calculate_alignment_metrics_rejects_empty_sequences():
    import pytest

    with pytest.raises(ValueError):
        calculate_alignment_metrics("", "")


def test_generate_alignment_report():
    report = generate_alignment_report("ATGC", "ATCC", 5)

    assert report["alignment_score"] == 5
    assert report["matches"] == 3
    assert report["mismatches"] == 1
    assert report["gaps"] == 0
    assert report["percentage_identity"] == 75.0


def test_generate_alignment_report_rejects_invalid_score():
    import pytest

    with pytest.raises(TypeError):
        generate_alignment_report("ATGC", "ATGC", "five")

# DNA ANALYSIS PIPELINE TESTS

from bioinformatics.pipeline import analyze_fasta


def test_pipeline_runs_global_alignment():
    result = analyze_fasta(FASTA_FILE, alignment_method="global")

    assert result["sequence_count"] == 3
    assert result["alignment_method"] == "global"
    assert len(result["results"]) == 2


def test_pipeline_runs_local_alignment():
    result = analyze_fasta(FASTA_FILE, alignment_method="local")

    assert result["sequence_count"] == 3
    assert result["alignment_method"] == "local"
    assert len(result["results"]) == 2


def test_pipeline_generates_alignment_reports():
    result = analyze_fasta(FASTA_FILE)

    for alignment in result["results"]:
        report = alignment["report"]

        assert "alignment_score" in report
        assert "matches" in report
        assert "mismatches" in report
        assert "gaps" in report
        assert "percentage_identity" in report


def test_pipeline_rejects_invalid_alignment_method():
    with pytest.raises(ValueError):
        analyze_fasta(FASTA_FILE, alignment_method="invalid")


def test_pipeline_rejects_non_string_alignment_method():
    with pytest.raises(TypeError):
        analyze_fasta(FASTA_FILE, alignment_method=123)


def test_pipeline_requires_two_sequences(tmp_path):
    fasta_file = tmp_path / "single.fasta"
    fasta_file.write_text(">gene_001\nATGC\n")

    with pytest.raises(ValueError, match="At least two"):
        analyze_fasta(fasta_file)
