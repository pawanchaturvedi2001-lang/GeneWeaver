
from pathlib import Path

import pytest

from bioinformatics.fasta_parser import parse_fasta
from bioinformatics.sequence_cleaner import clean_dna_sequence
from bioinformatics.chunking import (
    chunk_sequence,
    chunk_sequence_with_overlap
)


# Locate the sample FASTA file
SAMPLE_FASTA = Path(__file__).parent / "data" / "sample.fasta"


# ==================================
# FASTA PARSER TESTS
# ==================================

def test_parse_fasta_returns_three_records():
    records = parse_fasta(SAMPLE_FASTA)
    assert len(records) == 3


def test_parse_fasta_extracts_sequence_ids():
    records = parse_fasta(SAMPLE_FASTA)
    assert [record["id"] for record in records] == [
        "gene_001",
        "gene_002",
        "gene_003"
    ]


def test_parse_fasta_extracts_sequences():
    records = parse_fasta(SAMPLE_FASTA)
    assert [record["sequence"] for record in records] == [
        "ATGCCTAG",
        "TTGGCCAA",
        "ATATCGCG"
    ]


def test_parse_fasta_extracts_descriptions():
    records = parse_fasta(SAMPLE_FASTA)
    assert records[0]["description"] == "gene_001 Human gene"


def test_parse_fasta_file_not_found():
    with pytest.raises(FileNotFoundError):
        parse_fasta("missing_file.fasta")


def test_parse_fasta_detects_duplicate_ids(tmp_path):
    fasta_file = tmp_path / "duplicate.fasta"

    fasta_file.write_text(
        ">gene_001 First sequence\n"
        "ATGC\n"
        ">gene_001 Duplicate sequence\n"
        "TTAA\n",
        encoding="utf-8"
    )

    with pytest.raises(ValueError, match="Duplicate sequence ID"):
        parse_fasta(fasta_file)


def test_parse_fasta_rejects_empty_sequences(tmp_path):
    fasta_file = tmp_path / "empty.fasta"

    fasta_file.write_text(
        ">gene_001 Empty sequence\n"
        ">gene_002 Valid sequence\n"
        "ATGC\n",
        encoding="utf-8"
    )

    with pytest.raises(ValueError, match="Empty sequence"):
        parse_fasta(fasta_file)


# ==================================
# DNA SEQUENCE CLEANER TESTS
# ==================================

def test_clean_dna_sequence_converts_to_uppercase():
    assert clean_dna_sequence("atgc") == "ATGC"


def test_clean_dna_sequence_removes_whitespace():
    assert clean_dna_sequence("atg c\nca") == "ATGCCA"


def test_clean_dna_sequence_accepts_ambiguous_nucleotide():
    assert clean_dna_sequence("ATGCN") == "ATGCN"


def test_clean_dna_sequence_rejects_invalid_characters():
    with pytest.raises(ValueError, match="Invalid DNA characters"):
        clean_dna_sequence("ATGX")


def test_clean_dna_sequence_rejects_empty_sequence():
    with pytest.raises(ValueError, match="cannot be empty"):
        clean_dna_sequence("   ")


def test_clean_dna_sequence_rejects_non_string_input():
    with pytest.raises(TypeError, match="must be a string"):
        clean_dna_sequence(123)


# ==================================
# DNA SEQUENCE CHUNKING TESTS
# ==================================

def test_chunk_sequence_splits_evenly():
    assert chunk_sequence("ATGCCGTTAAGC", 4) == [
        "ATGC", "CGTT", "AAGC"
    ]


def test_chunk_sequence_handles_remaining_characters():
    assert chunk_sequence("ATGCCGT", 3) == [
        "ATG", "CCG", "T"
    ]


def test_chunk_sequence_with_size_one():
    assert chunk_sequence("ATGC", 1) == [
        "A", "T", "G", "C"
    ]


def test_chunk_sequence_with_size_larger_than_sequence():
    assert chunk_sequence("ATGC", 10) == ["ATGC"]


def test_chunk_sequence_rejects_zero_chunk_size():
    with pytest.raises(ValueError, match="greater than zero"):
        chunk_sequence("ATGC", 0)


def test_chunk_sequence_rejects_non_integer_chunk_size():
    with pytest.raises(TypeError, match="must be an integer"):
        chunk_sequence("ATGC", 2.5)


# ==================================
# DNA SEQUENCE OVERLAP TESTS
# ==================================

def test_chunk_sequence_with_overlap():
    assert chunk_sequence_with_overlap(
        "ATGCCGTTAAGC", 5, 2
    ) == ["ATGCC", "CCGTT", "TTAAG", "AGC"]


def test_chunk_sequence_with_zero_overlap():
    assert chunk_sequence_with_overlap(
        "ATGCCG", 3, 0
    ) == ["ATG", "CCG"]


def test_chunk_sequence_with_overlap_larger_than_zero():
    assert chunk_sequence_with_overlap(
        "ATGCCG", 4, 1
    ) == ["ATGC", "CCG"]


def test_chunk_sequence_rejects_negative_overlap():
    with pytest.raises(ValueError, match="cannot be negative"):
        chunk_sequence_with_overlap("ATGC", 4, -1)


def test_chunk_sequence_rejects_overlap_equal_to_chunk_size():
    with pytest.raises(ValueError, match="smaller than chunk size"):
        chunk_sequence_with_overlap("ATGC", 4, 4)


def test_chunk_sequence_rejects_non_integer_overlap():
    with pytest.raises(TypeError, match="Overlap must be an integer"):
        chunk_sequence_with_overlap("ATGC", 4, 1.5)
