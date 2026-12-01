"""Regression tests for historical S1-S4d provenance and CPU-only CI gating."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "experiments" / "exploratory"))
sys.path.insert(0, str(ROOT / "tests"))

import check_subspacing_historical as hist  # noqa: E402
import conftest as test_conftest  # noqa: E402
from brinkmann_valley_probe import rosen_to_minkowski  # noqa: E402
from subspacing_cone_observer import (  # noqa: E402
    apply_g7,
    pf_volume_loss_grad_xq,
)
from subspacing_wave_sim import WaveGeometry  # noqa: E402


def test_historical_subspacing_provenance_all_campaigns_from_git_history():
    """All 7 frozen subspacing campaigns verify strictly from Git object history."""
    rows = hist.verify_all()
    assert len(rows) == 7
    by_name = {r["campaign"]: r for r in rows}
    assert by_name["subspacing_confirmatory"]["files_verified"] == 7
    assert by_name["subspacing_s2"]["files_verified"] == 7
    assert by_name["subspacing_s3"]["files_verified"] == 8
    assert by_name["subspacing_s4"]["files_verified"] == 9
    assert by_name["subspacing_s4b"]["files_verified"] == 11
    assert by_name["subspacing_s4c"]["files_verified"] == 12
    assert by_name["subspacing_s4d"]["files_verified"] == 13
    assert sum(r["files_verified"] for r in rows) == 67


def test_historical_serializer_is_strict_not_permissive():
    """Declared CRLF/LF serialization rules must not silently accept the wrong EOL."""
    s3_blob = subprocess.check_output(
        [
            "git",
            "show",
            "0be0673cc7c8af332ec5282549c0d2b98806b965:experiments/exploratory/subspacing_observer.py",
        ],
        cwd=ROOT,
    )
    serialized = hist.serialize_historical_bytes(
        s3_blob, "subspacing_s3", "experiments/exploratory/subspacing_observer.py"
    )
    lf_only = s3_blob.replace(b"\r\n", b"\n")
    assert serialized != lf_only
    assert (
        hashlib.sha256(serialized).hexdigest()
        == "359509f17f23d08e62fed2cb927c5459d05ace3fe41de6f12e971d322308555a"
    )
    assert hashlib.sha256(lf_only).hexdigest() != hashlib.sha256(serialized).hexdigest()


def test_s3_historical_verifier_runs_isolated_on_cpu():
    """Untouched historical S3 verifier passes at campaign commit despite HEAD edits."""
    res = hist.run_historical_verifier("subspacing_s3", skip_replay=True)
    assert res["audit_passed"] is True
    assert res["verdict"] == "CONFIRMED"
    assert (
        res["verifier_head_commit"]
        == res["historical_provenance"]["campaign_commit"]
        == "b1c1f58798660992a34381c33875dc1182fc6a79"
    )


def test_s4_g7_mobius_and_pf_volume_gradients_cpu():
    """CPU-verifiable G_7 causal invariance and Beta(2,2) (X, q) gradient parity."""
    rng = np.random.default_rng(123)
    geom = WaveGeometry(4.0, "background", 1.0 / 64.0)
    pts_r = geom.sprinkle(128, rng, "cpu")
    pts_m = rosen_to_minkowski(pts_r, 4.0)

    warped = apply_g7(pts_m, np.array([0.12, 0.2, -0.3, 0.4, 0.08, -0.05, 0.09]))
    dt0 = pts_m[None, :, 0] - pts_m[:, None, 0]
    dr0 = np.sum((pts_m[None, :, 1:] - pts_m[:, None, 1:]) ** 2, axis=-1)
    dtw = warped[None, :, 0] - warped[:, None, 0]
    drw = np.sum((warped[None, :, 1:] - warped[:, None, 1:]) ** 2, axis=-1)
    ord0 = (dt0 > 0) & (dt0**2 > dr0)
    assert np.array_equal(ord0, (dtw > 0) & (dtw**2 > drw))

    p_obs = ord0.sum(axis=0).astype(np.float64) / 128.0
    f_obs = ord0.sum(axis=1).astype(np.float64) / 128.0
    x = (pts_m + rng.normal(scale=0.05, size=pts_m.shape)).ravel()
    _, gpf_x, gpf_q = pf_volume_loss_grad_xq(x, 4.0, p_obs, f_obs)
    eps = 1e-6
    for idx in rng.choice(len(x), size=12, replace=False):
        xp, xm = x.copy(), x.copy()
        xp[idx] += eps
        xm[idx] -= eps
        fd_p = (
            pf_volume_loss_grad_xq(xp, 4.0, p_obs, f_obs)[0]
            - pf_volume_loss_grad_xq(xm, 4.0, p_obs, f_obs)[0]
        ) / (2 * eps)
        assert abs(fd_p - gpf_x[idx]) / max(abs(fd_p), 1.0) < 1e-8

    fd_q = (
        pf_volume_loss_grad_xq(x, 4.0 + eps, p_obs, f_obs)[0]
        - pf_volume_loss_grad_xq(x, 4.0 - eps, p_obs, f_obs)[0]
    ) / (2 * eps)
    assert abs(fd_q - gpf_q) / max(abs(fd_q), 1.0) < 1e-8


def test_conftest_gates_only_frozen_cuda_tests(monkeypatch):
    """Collection hook skips only the 2 frozen CUDA tests when CUDA is unavailable."""

    def _fake_item(filename: str, name: str):
        markers: list[object] = []
        return SimpleNamespace(
            path=ROOT / "tests" / filename,
            originalname=name,
            name=name,
            markers=markers,
            add_marker=markers.append,
        )

    gpu_s4 = _fake_item(
        "test_subspacing_s4_confirmatory.py", "test_s4_g7_mobius_and_gpu_gradients"
    )
    gpu_s4d = _fake_item(
        "test_subspacing_s4d_confirmatory.py",
        "test_s4d_ochiai_and_tiny_ball_initializers_inside_diamond",
    )
    cpu_s4d = _fake_item(
        "test_subspacing_s4d_confirmatory.py",
        "test_s4d_gates_and_frozen_results_parity",
    )

    monkeypatch.setattr(test_conftest, "_cuda_available", lambda: False)
    test_conftest.pytest_collection_modifyitems(None, [gpu_s4, gpu_s4d, cpu_s4d])
    assert len(gpu_s4.markers) == 1 and gpu_s4.markers[0].name == "skip"
    assert len(gpu_s4d.markers) == 1 and gpu_s4d.markers[0].name == "skip"
    assert cpu_s4d.markers == []

    gpu_s4_ok = _fake_item(
        "test_subspacing_s4_confirmatory.py", "test_s4_g7_mobius_and_gpu_gradients"
    )
    monkeypatch.setattr(test_conftest, "_cuda_available", lambda: True)
    test_conftest.pytest_collection_modifyitems(None, [gpu_s4_ok])
    assert gpu_s4_ok.markers == []
