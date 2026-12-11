import numpy as np
import pytest

from gpu_engine.gpu_memory import (
    allocate_gpu_output,
    validate_allocation_size,
)


@pytest.mark.parametrize("size", [0, -1, -10])
def test_invalid_gpu_allocation_size(size):
    with pytest.raises(ValueError):
        validate_allocation_size(size)


def test_non_integer_gpu_allocation_size():
    with pytest.raises(TypeError):
        validate_allocation_size("4")


def test_numpy_integer_gpu_allocation_size():
    validate_allocation_size(np.int64(4))


def test_gpu_output_allocation_requires_positive_size():
    with pytest.raises(ValueError):
        allocate_gpu_output(0)
