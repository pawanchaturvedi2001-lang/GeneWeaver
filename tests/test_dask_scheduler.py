
import pytest

from geneweaver_distributed.dask_scheduler import (
    process_sequence,
    run_parallel
)


def test_process_sequence():
    result = process_sequence("ATGC")

    assert result["length"] == 4
    assert result["gc_content"] == 50.0
    assert result["nucleotide_count"] == {
        "A": 1,
        "T": 1,
        "G": 1,
        "C": 1
    }


def test_run_parallel():
    sequences = ["ATGC", "GGCC", "AATT"]

    results = run_parallel(sequences, n_workers=2)

    assert len(results) == 3
    assert results[0]["length"] == 4
    assert results[1]["gc_content"] == 100.0
    assert results[2]["gc_content"] == 0.0


def test_empty_sequences():
    assert run_parallel([]) == []


def test_invalid_input():
    with pytest.raises(TypeError):
        run_parallel("ATGC")
