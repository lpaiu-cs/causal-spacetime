"""Pytest collection guards for digest-pinned CUDA-required tests.

The frozen S4/S4d confirmatory test files are SHA-256-pinned in their
``freeze_manifest.json`` records and cannot be edited without invalidating
provenance. This hook gates only the two CUDA-required test functions in
those frozen files when CuPy or a CUDA device is unavailable (e.g., CPU-only
GitHub Actions runners), leaving all CPU-verifiable tests active.
"""

from __future__ import annotations

import pytest

CUDA_REQUIRED_FROZEN_TESTS: frozenset[tuple[str, str]] = frozenset(
    {
        (
            "test_subspacing_s4_confirmatory.py",
            "test_s4_g7_mobius_and_gpu_gradients",
        ),
        (
            "test_subspacing_s4d_confirmatory.py",
            "test_s4d_ochiai_and_tiny_ball_initializers_inside_diamond",
        ),
    }
)


def _cuda_available() -> bool:
    try:
        import cupy as cp

        return int(cp.cuda.runtime.getDeviceCount()) > 0
    except Exception:
        return False


def pytest_collection_modifyitems(
    config: pytest.Config, items: list[pytest.Item]
) -> None:
    targets = [
        item
        for item in items
        if (item.path.name, getattr(item, "originalname", item.name))
        in CUDA_REQUIRED_FROZEN_TESTS
    ]
    if not targets or _cuda_available():
        return
    skip_cuda = pytest.mark.skip(
        reason="CUDA/CuPy unavailable on CPU-only runner (frozen GPU test)"
    )
    for item in targets:
        item.add_marker(skip_cuda)
