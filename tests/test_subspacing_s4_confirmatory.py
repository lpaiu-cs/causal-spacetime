"""Unit tests synchronizing the frozen S4 runner, observer, and verifier."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "experiments" / "exploratory"))
sys.path.insert(0, str(ROOT / "experiments" / "positive_control"))

import check_subspacing_s4_confirmatory as checker  # noqa: E402
import subspacing_s4_confirmatory as runner  # noqa: E402
from brinkmann_valley_probe import brinkmann_push, rosen_to_minkowski  # noqa: E402
from seed_windows import assert_windows_disjoint_and_fresh  # noqa: E402
from subspacing_cone_observer import (  # noqa: E402
    BlindConeObserver,
    apply_g7,
    bitpack_from_query,
    pf_volume_loss_grad_xq,
)
from subspacing_wave_sim import OrderOracle, WaveGeometry  # noqa: E402


def _synthetic_s4_runs(seed: int = 19) -> list[dict]:
    rng = np.random.default_rng(seed)
    runs = []
    for job in runner.build_jobs():
        if job["kind"] == "spectral":
            arm = job["arm"]
            if arm in ("N8_q4", "N16_q4", "M_warp_q4", "M_shear_q4", "N16_q1"):
                z = 2.48 + float(rng.normal(0, 0.25))
                pf = float(rng.choice(np.arange(44.0, 300.0, 2.0)))
                qh = float(job["q"] + rng.normal(0, 0.06))
                viols = 600 if arm == "M_shear_q4" else 0
            else:
                base_z = {
                    "W2_q4": 2.70,
                    "W4_q4": 3.50,
                    "W8_q4": 4.85,
                    "W8p_q4": 4.75,
                    "W16_q4": 5.45,
                    "W16_q1": 4.55,
                }[arm]
                z = base_z + float(rng.normal(0, 0.25))
                pf = float(job["r"]) if arm != "W2_q4" else 120.0
                qh = float(job["q"] + rng.normal(0, 0.04))
                viols = 0
            runs.append(
                {
                    **job,
                    "n_actual": int(job["n"]),
                    "phi": 0.5,
                    "lam_rest_full_over_lphys": 0.6,
                    "viols": viols,
                    "tip_min": [0.001, 0.001],
                    "q_mle0": qh,
                    "used_qlock": bool(job["q"] > 2.2),
                    "q_hat": qh,
                    "q_abs_err": float(abs(qh - job["q"])),
                    "q_signed_err": float(qh - job["q"]),
                    "z_mle": z - 0.1,
                    "f_mle": pf,
                    "z_scan": z,
                    "f_scan": pf,
                    "detected": bool(z >= runner.Z_TH),
                    "freq_locked": bool(abs(pf - job["r"]) <= runner.LOCK_HALF_WIDTH),
                }
            )
        else:
            u_base = {2048: 0.021, 4096: 0.012, 8192: 0.0066}[int(job["n"])]
            u_v = u_base * float(1.0 + rng.normal(0, 0.04))
            runs.append(
                {
                    **job,
                    "n_actual": int(job["n"]),
                    "viols": 0,
                    "tip_min": [0.001, 0.001],
                    "v_init": 20000,
                    "v_mid_chord": 140,
                    "u_rms": u_v,
                    "smooth_rms": 0.98 * u_v,
                    "local_rms": 5.5 / float(job["n"]),
                    "r2_deg3": 0.98,
                    "a_eff": 0.04,
                }
            )
    return runs


def test_s4_seed_blocks_fresh_and_constant_parity():
    blocks = runner.check_seed_freshness()
    assert blocks == checker.FROZEN_BLOCKS
    assert runner.Z_TH == checker.FROZEN_Z_TH == 3.75
    assert runner.LOCK_HALF_WIDTH == checker.FROZEN_LOCK_WIDTH == 4.0
    np.testing.assert_allclose(runner.FREQUENCIES, checker.FROZEN_FREQUENCIES)
    jobs = runner.build_jobs()
    assert len(jobs) == 202
    assert [(j["arm"], j["seed"]) for j in jobs] == [
        (e["arm"], e["seed"]) for e in checker.expected_job_specs()
    ]
    for collision in (51_000_005, 52_200_010, 53_400_002, 881_005):
        bad = list(blocks) + [("collision", collision, collision + 5)]
        with pytest.raises(SystemExit):
            assert_windows_disjoint_and_fresh(
                bad, runner.ALL_SPENT_RANGES, 0, 55_000_000, "test_s4"
            )


def test_s4_ast_quad_oracle_and_confirmed_gates():
    assert checker.audit_observer_ast()["passed"]
    oracle_res = checker.independent_rosen_order_check(seed=54_300_000, n_pts=24)
    assert oracle_res["passed"] and oracle_res["regimes_checked"] == 7
    assert oracle_res["mismatches"] == 0

    runs = _synthetic_s4_runs()
    summary = runner.evaluate_gates(runs)
    assert summary["verdict"] == "CONFIRMED"
    assert len(summary["gates"]) == 20
    rec = checker.recompute_and_verify_gates(
        {"summary": summary, "runs": runs}, check_job_binding=True
    )
    assert rec["verdict"] == "CONFIRMED"
    assert rec["disagreements"] == []
    frozen_res = ROOT / "docs" / "prereg" / "frozen" / "subspacing_s4" / "results.json"
    if frozen_res.exists():
        checker.recompute_and_verify_gates(
            json.loads(frozen_res.read_text("utf-8")), check_job_binding=True
        )


def test_s4_failing_gates_and_tamper_detection():
    runs_bad = _synthetic_s4_runs(seed=23)
    inflated = 0
    for r in runs_bad:
        if r["arm"] == "M_warp_q4" and inflated < 5:
            r["z_scan"] = 4.10
            r["detected"] = True
            inflated += 1
    s_bad = runner.evaluate_gates(runs_bad)
    assert not s_bad["gates"]["G1m"]["pass"]
    assert s_bad["verdict"] == "MIXED_OR_FAIL"
    assert (
        checker.recompute_and_verify_gates({"summary": s_bad, "runs": runs_bad})[
            "verdict"
        ]
        == "MIXED_OR_FAIL"
    )

    tampered = _synthetic_s4_runs(seed=29)
    tampered[0]["detected"] = True
    with pytest.raises(AssertionError, match="detected flag mismatch"):
        checker.recompute_and_verify_gates(
            {"summary": runner.evaluate_gates(tampered), "runs": tampered}
        )


def test_s4_g7_mobius_and_gpu_gradients():
    rng = np.random.default_rng(123)
    geom = WaveGeometry(4.0, "background", 1.0 / 64.0)
    pts_r = geom.sprinkle(128, rng, "cpu")
    pts_m = rosen_to_minkowski(pts_r, 4.0)

    # Exact G_7 preserves all Minkowski causal signs
    warped = apply_g7(pts_m, np.array([0.12, 0.2, -0.3, 0.4, 0.08, -0.05, 0.09]))
    dt0 = pts_m[None, :, 0] - pts_m[:, None, 0]
    dr0 = np.sum((pts_m[None, :, 1:] - pts_m[:, None, 1:]) ** 2, axis=-1)
    dtw = warped[None, :, 0] - warped[:, None, 0]
    drw = np.sum((warped[None, :, 1:] - warped[:, None, 1:]) ** 2, axis=-1)
    assert np.array_equal((dt0 > 0) & (dt0**2 > dr0), (dtw > 0) & (dtw**2 > drw))

    # Co-moving Brinkmann push causes fewer initial cone violations than naive da_only
    oracle = OrderOracle(geom, pts_r, "gpu")
    fb, bb = bitpack_from_query(oracle.query, 128)
    obs = BlindConeObserver(fb, bb, 128)
    _, _, v_da = obs.hinge_val_grad(
        brinkmann_push(pts_m, 0.20, "da_only").ravel(), 0.0, 20.0
    )
    _, _, v_nl = obs.hinge_val_grad(
        brinkmann_push(pts_m, 0.20, "nonlinear").ravel(), 0.0, 20.0
    )
    assert v_nl < v_da

    # Analytic vs FD gradient parity on GPU hinge, hardtip, and Beta(2,2) (X, q)
    x = (pts_m + rng.normal(scale=0.05, size=pts_m.shape)).ravel()
    _, gh, _ = obs.hinge_val_grad(x, margin=0.003, tip_weight=20.0)
    _, gb = obs.hardtip_val_grad(x, beta=40.0, tip_wall=800.0)
    p_obs, f_obs = obs.get_pf()
    _, gpf_x, gpf_q = pf_volume_loss_grad_xq(x, 4.0, p_obs, f_obs)
    eps = 1e-6
    for idx in rng.choice(len(x), size=12, replace=False):
        xp, xm = x.copy(), x.copy()
        xp[idx] += eps
        xm[idx] -= eps
        fd_h = (
            obs.hinge_val_grad(xp, 0.003, 20.0)[0]
            - obs.hinge_val_grad(xm, 0.003, 20.0)[0]
        ) / (2 * eps)
        fd_b = (
            obs.hardtip_val_grad(xp, 40.0, 800.0)[0]
            - obs.hardtip_val_grad(xm, 40.0, 800.0)[0]
        ) / (2 * eps)
        fd_p = (
            pf_volume_loss_grad_xq(xp, 4.0, p_obs, f_obs)[0]
            - pf_volume_loss_grad_xq(xm, 4.0, p_obs, f_obs)[0]
        ) / (2 * eps)
        assert abs(fd_h - gh[idx]) / max(abs(fd_h), 1.0) < 1e-7
        assert abs(fd_b - gb[idx]) / max(abs(fd_b), 1.0) < 1e-7
        assert abs(fd_p - gpf_x[idx]) / max(abs(fd_p), 1.0) < 1e-8

    fd_q = (
        pf_volume_loss_grad_xq(x, 4.0 + eps, p_obs, f_obs)[0]
        - pf_volume_loss_grad_xq(x, 4.0 - eps, p_obs, f_obs)[0]
    ) / (2 * eps)
    assert abs(fd_q - gpf_q) / max(abs(fd_q), 1.0) < 1e-8
