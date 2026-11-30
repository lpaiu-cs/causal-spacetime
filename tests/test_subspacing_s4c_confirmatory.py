"""Unit tests synchronizing the S4c runner, boundary guards, and verifier."""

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

import check_subspacing_s4c_confirmatory as checker  # noqa: E402
import subspacing_s4c_confirmatory as runner  # noqa: E402
from brinkmann_valley_probe import rosen_to_minkowski  # noqa: E402
from seed_windows import assert_windows_disjoint_and_fresh  # noqa: E402
from subspacing_cone_observer import (  # noqa: E402
    _safe_apply_g7,
    contract_inside_diamond,
)
from subspacing_wave_sim import WaveGeometry  # noqa: E402


def _synthetic_s4c_runs(seed: int = 41) -> list[dict]:
    rng = np.random.default_rng(seed)
    runs = []
    for job in runner.build_jobs():
        if job["kind"] == "spectral":
            arm = job["arm"]
            if arm in ("N8_q4", "N16_q4", "M_warp_q4", "M_shear_q4", "N16_q1"):
                z = 2.45 + float(rng.normal(0, 0.25))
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


def test_s4c_disjoint_from_54m_55m_and_all_history():
    blocks = runner.check_seed_freshness()
    assert blocks == checker.FROZEN_BLOCKS
    jobs = runner.build_jobs()
    assert len(jobs) == 202
    assert [(j["arm"], j["seed"]) for j in jobs] == [
        (e["arm"], e["seed"]) for e in checker.expected_job_specs()
    ]
    for collision in (
        55_100_008,
        55_000_000,
        54_000_000,
        53_200_001,
        886_105,
    ):
        bad = list(blocks) + [("collision", collision, collision + 3)]
        with pytest.raises(SystemExit):
            assert_windows_disjoint_and_fresh(
                bad, runner.ALL_SPENT_RANGES, 0, 57_000_000, "test_s4c"
            )


def test_s4c_diamond_contraction_and_safe_g7_preserve_causal_order():
    rng = np.random.default_rng(77)
    geom = WaveGeometry(4.0, "background", 1.0 / 64.0)
    pts_r = geom.sprinkle(96, rng, "cpu")
    pts_m = rosen_to_minkowski(pts_r, 4.0)

    # Artificially push one point outside the past lightcone while keeping order
    pts_pushed = pts_m.copy()
    pts_pushed -= np.array([2.0e-4, 0.0, 0.0, 0.0])
    dt0 = pts_pushed[None, :, 0] - pts_pushed[:, None, 0]
    dr0 = np.sum((pts_pushed[None, :, 1:] - pts_pushed[:, None, 1:]) ** 2, axis=-1)
    ord0 = (dt0 > 0.0) & (dt0 * dt0 > dr0)

    inside = contract_inside_diamond(pts_pushed, min_tip=2.0e-4)
    ri = np.linalg.norm(inside[:, 1:], axis=1)
    d_in = float(np.min(np.minimum(inside[:, 0] - ri, (1.0 - inside[:, 0]) - ri)))
    assert d_in >= 2.0e-4
    dt1 = inside[None, :, 0] - inside[:, None, 0]
    dr1 = np.sum((inside[None, :, 1:] - inside[:, None, 1:]) ** 2, axis=-1)
    assert np.array_equal(ord0, (dt1 > 0.0) & (dt1 * dt1 > dr1))

    # Huge conformal boost backtracks safely inside diamond without cone inversion
    safe_pts, _ = _safe_apply_g7(
        inside, np.array([3.5, 0.2, -0.4, 0.3, 4.0, -3.0, 2.5]), min_tip=8.0e-5
    )
    rs = np.linalg.norm(safe_pts[:, 1:], axis=1)
    d_sf = float(
        np.min(np.minimum(safe_pts[:, 0] - rs, (1.0 - safe_pts[:, 0]) - rs))
    )
    assert d_sf >= 8.0e-5
    dt2 = safe_pts[None, :, 0] - safe_pts[:, None, 0]
    dr2 = np.sum((safe_pts[None, :, 1:] - safe_pts[:, None, 1:]) ** 2, axis=-1)
    assert np.array_equal(ord0, (dt2 > 0.0) & (dt2 * dt2 > dr2))


def test_s4c_gates_and_frozen_results_parity():
    runs = _synthetic_s4c_runs()
    summary = runner.evaluate_gates(runs)
    assert summary["verdict"] == "CONFIRMED"
    rec = checker.recompute_and_verify_gates(
        {"summary": summary, "runs": runs}, check_job_binding=True
    )
    assert rec["verdict"] == "CONFIRMED"
    frozen_res = ROOT / "docs" / "prereg" / "frozen" / "subspacing_s4c" / "results.json"
    if frozen_res.exists():
        checker.recompute_and_verify_gates(
            json.loads(frozen_res.read_text("utf-8")), check_job_binding=True
        )
