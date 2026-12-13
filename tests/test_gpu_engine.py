
import pytest
from gpu_engine.gpu_memory import encode_sequence


def test_encode_sequence():
    result = encode_sequence("ATGC")
    assert result.tolist() == [65, 84, 71, 67]


def test_encode_empty_sequence():
    with pytest.raises(ValueError):
        encode_sequence("")

