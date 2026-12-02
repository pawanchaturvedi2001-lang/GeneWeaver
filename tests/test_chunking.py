
from bioinformatics.chunking import chunk_sequence


def test_basic_chunking():
    result = chunk_sequence("ATGCGTAC", chunk_size=4)

    assert result == ["ATGC", "GTAC"]


def test_chunking_with_overlap():
    result = chunk_sequence(
        "ATGCGTAC",
        chunk_size=4,
        overlap=1
    )

    assert result == ["ATGC", "GTAC", "AC"]


def test_sequence_shorter_than_chunk():
    result = chunk_sequence("ATGC", chunk_size=10)

    assert result == ["ATGC"]


def test_empty_sequence():
    result = chunk_sequence("", chunk_size=4)

    assert result == []


def test_invalid_chunk_size():
    try:
        chunk_sequence("ATGC", chunk_size=0)
        assert False
    except ValueError:
        assert True
