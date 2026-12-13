# Week 3: GPU Optimization

## Scope

Week 3 adds reusable performance helpers without changing the existing CUDA
alignment API. `gpu_optimization.py` calculates safe one-dimensional CUDA
launch dimensions and provides a CPU/GPU timing helper. GPU imports remain
lazy so the project continues to run on machines without CUDA.

## Memory management

`gpu_memory.validate_allocation_size` rejects zero, negative, boolean, and
non-integer allocation sizes before a device allocation is attempted.
`allocate_gpu_output` uses this validation while preserving its existing
`int32` output buffer.

## Benchmarking

`benchmark_alignment(sequence1, sequence2)` always measures the existing CPU
alignment implementation. When CUDA is available, it warms up the kernel
first, synchronizes around the timed call, and returns GPU time and speedup.
On CPU-only systems it returns the CPU result with `gpu_available=False`.

The alignment workload for two sequences is `len(sequence1) + len(sequence2) -
1`. For two 100,000-base sequences, this is 199,999 offsets and the default
128-thread launch requires 1,563 blocks. The tests validate this calculation
without attempting the existing quadratic CPU alignment on a 100,000-base
input.

## Validation

Run the complete suite from the repository root:

```text
pytest
```

CUDA-specific tests remain skipped when no CUDA device is available.
