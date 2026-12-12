
def test_invalid_worker_count():
    with pytest.raises(ValueError):
        process_dna_parallel("ATGC", n_workers=0)


def test_negative_worker_count():
    with pytest.raises(ValueError):
        process_dna_parallel("ATGC", n_workers=-1)


def test_invalid_worker_count_with_empty_sequence():
    with pytest.raises(ValueError):
        process_dna_parallel("", n_workers=0)

import pytest

from geneweaver_distributed.parallel_processor import (
    process_chunk,
    process_dna_parallel
)


def test_process_chunk():
    result = process_chunk("ATGC")

    assert result["length"] == 4
    assert result["gc_content"] == 50.0
    assert result["nucleotide_count"] == {
        "A": 1,
        "T": 1,
        "G": 1,
        "C": 1
    }


def test_parallel_dna_processing():
    sequence = "ATGCGTACGGCC"

    results = process_dna_parallel(
        sequence,
        chunk_size=4,
        overlap=0,
        n_workers=2
    )

    assert len(results) == 3
    assert results[0]["gc_content"] == 50.0
    assert results[1]["gc_content"] == 50.0
    assert results[2]["gc_content"] == 100.0


def test_empty_sequence():
    assert process_dna_parallel("") == []


def test_invalid_sequence():
    with pytest.raises(TypeError):
        process_dna_parallel(123)


def test_invalid_chunk_size():
    with pytest.raises(ValueError):
        process_dna_parallel("ATGC", chunk_size=0)


def test_invalid_overlap():
    with pytest.raises(ValueError):
        process_dna_parallel(
            "ATGCGTAC",
            chunk_size=4,
            overlap=4
        )


def test_invalid_worker_count():
    with pytest.raises(ValueError):
        process_dna_parallel(
            "ATGC",
            n_workers=0
        )


def test_negative_worker_count():
    with pytest.raises(ValueError):
        process_dna_parallel(
            "ATGC",
            n_workers=-1
        )


def test_invalid_worker_count_with_empty_sequence():
    with pytest.raises(ValueError):
        process_dna_parallel(
            "",
            n_workers=0
        )
