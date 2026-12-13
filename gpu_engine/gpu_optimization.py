
"""Helpers for predictable GPU alignment performance measurements."""

from dataclasses import dataclass
import time

from .cpu_alignment import align_sequences_cpu


@dataclass(frozen=True)
class LaunchConfiguration:
    """CUDA launch dimensions for a one-dimensional workload."""

    blocks_per_grid: int
    threads_per_block: int


def calculate_launch_configuration(
    total_work,
    threads_per_block=128,
):
    """Return a launch configuration that covers total_work."""

    if isinstance(total_work, bool) or not isinstance(total_work, int):
        raise TypeError("total_work must be an integer")
    if total_work <= 0:
        raise ValueError("total_work must be positive")
    if isinstance(threads_per_block, bool) or not isinstance(
        threads_per_block, int
    ):
        raise TypeError("threads_per_block must be an integer")
    if threads_per_block <= 0:
        raise ValueError("threads_per_block must be positive")

    blocks = (total_work + threads_per_block - 1) // threads_per_block
    return LaunchConfiguration(blocks, threads_per_block)


def alignment_work_size(sequence1, sequence2):
    """Return the number of alignment offsets."""

    if not sequence1 or not sequence2:
        raise ValueError("Sequences cannot be empty")
    return len(sequence1) + len(sequence2) - 1


def _cuda_available():
    """Safely check whether CUDA is available."""

    try:
        from numba import cuda
        return cuda.is_available()
    except Exception:
        return False


def benchmark_alignment(sequence1, sequence2, warmup=True):
    """Measure CPU and GPU alignment when CUDA is available."""

    alignment_work_size(sequence1, sequence2)

    start = time.perf_counter()
    cpu_result = align_sequences_cpu(sequence1, sequence2)
    cpu_time = time.perf_counter() - start

    result = {
        "cpu_time": cpu_time,
        "cpu_result": cpu_result,
        "gpu_available": False,
    }

    if not _cuda_available():
        return result

    try:
        from numba import cuda
        from .cuda_alignment import align_sequences_gpu

        if warmup:
            align_sequences_gpu(sequence1, sequence2)
            cuda.synchronize()

        start = time.perf_counter()
        gpu_result = align_sequences_gpu(sequence1, sequence2)
        cuda.synchronize()
        gpu_time = time.perf_counter() - start

        result.update({
            "gpu_time": gpu_time,
            "gpu_result": gpu_result,
            "speedup": cpu_time / gpu_time if gpu_time else 0.0,
            "gpu_available": True,
        })

    except Exception:
        # Keep the CPU result if GPU initialization or execution fails.
        return result

    return result
