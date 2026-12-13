
import numpy as np


def validate_allocation_size(size):
    """Validate a positive element count before allocating GPU memory."""

    if isinstance(size, bool) or not isinstance(size, (int, np.integer)):
        raise TypeError("GPU allocation size must be an integer")

    if size <= 0:
        raise ValueError("GPU allocation size must be positive")


def encode_sequence(sequence):
    """
    Convert DNA sequence into numerical values.
    """

    sequence = sequence.upper()
    valid_bases = set("ATGC")

    if not sequence:
        raise ValueError("DNA sequence cannot be empty")

    if not set(sequence).issubset(valid_bases):
        raise ValueError("Invalid DNA sequence")

    return np.frombuffer(
        sequence.encode("ascii"),
        dtype=np.uint8
    )


def allocate_gpu_output(size):
    """
    Allocate output memory on the CUDA GPU.
    """

    validate_allocation_size(size)

    from numba import cuda

    return cuda.device_array(
        size,
        dtype=np.int32
    )


if __name__ == "__main__":

    dna = "ATGC"

    result = encode_sequence(dna)

    print("Original DNA:", dna)
    print("Numerical DNA:", result)
    print("Data Type:", result.dtype)
    print("Sequence Length:", len(result))
    print("GPU MEMORY FILE STARTED")
