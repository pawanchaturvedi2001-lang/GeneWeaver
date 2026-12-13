import pytest

from gpu_engine.gpu_optimization import (
    alignment_work_size,
    benchmark_alignment,
    calculate_launch_configuration,
)


def test_launch_configuration_covers_work():
    configuration = calculate_launch_configuration(100_000 + 100_000 - 1)

    assert configuration.threads_per_block == 128
    assert configuration.blocks_per_grid == 1563
    assert (
        configuration.blocks_per_grid * configuration.threads_per_block
        >= 199_999
    )


def test_launch_configuration_rejects_invalid_values():
    with pytest.raises(ValueError):
        calculate_launch_configuration(0)
    with pytest.raises(ValueError):
        calculate_launch_configuration(4, 0)


def test_large_sequence_work_size():
    sequence = "ATGC" * 25_000

    assert alignment_work_size(sequence, sequence) == 199_999


def test_benchmark_returns_cpu_result_without_cuda():
    result = benchmark_alignment("ATGC", "ATGC")

    assert result["cpu_result"]["best_score"] == 4
    assert result["cpu_time"] >= 0
    assert "gpu_available" in result
