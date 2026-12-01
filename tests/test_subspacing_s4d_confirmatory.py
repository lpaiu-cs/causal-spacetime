"""Unit tests synchronizing the S4d runner, untangler initializers, and verifier."""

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

import check_subspacing_s4d_confirmatory as checker  # noqa: E402
import subspacing_s4d_confirmatory as runner  # noqa: E402
from seed_windows import assert_windows_disjoint_and_fresh  # noqa: E402
from subspacing_cone_observer import (  # noqa: E402
    BlindConeObserver,
    bitpack_from_query,
)
from subspacing_wave_sim import OrderOracle, WaveGeometry  # noqa: E402


def _synthetic_s4d_runs(seed: int = 53) -> list[dict]:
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


def test_s4d_disjoint_from_54m_55m_56m_and_all_history():
    blocks = runner.check_seed_freshness()
    assert blocks == checker.FROZEN_BLOCKS
    jobs = runner.build_jobs()
    assert len(jobs) == 202
    assert [(j["arm"], j["seed"]) for j in jobs] == [
        (e["arm"], e["seed"]) for e in checker.expected_job_specs()
    ]
    for collision in (
        56_310_004,
        56_000_000,
        55_100_008,
        54_000_000,
        53_200_001,
        887_004,
    ):
        bad = list(blocks) + [("collision", collision, collision + 3)]
        with pytest.raises(SystemExit):
            assert_windows_disjoint_and_fresh(
                bad, runner.ALL_SPENT_RANGES, 0, 58_000_000, "test_s4d"
            )


def test_s4d_ochiai_and_tiny_ball_initializers_inside_diamond():
    rng = np.random.default_rng(91)
    geom = WaveGeometry(4.0, "circular_wave", 1.0 / 90.0, phi=0.4)
    pts = geom.sprinkle(256, rng, "gpu")
    orc = OrderOracle(geom, pts, "gpu")
    fb, bb = bitpack_from_query(orc.query, 256)
    obs = BlindConeObserver(fb, bb, 256)

    for v0 in (obs.quad_free_ochiai_init(101), obs.tiny_ball_init(202)):
        assert v0.shape == (256, 4)
        r = np.linalg.norm(v0[:, 1:], axis=1)
        assert float(np.min(np.minimum(v0[:, 0] - r, (1.0 - v0[:, 0]) - r))) > 1.0e-3


def test_s4d_gates_and_frozen_results_parity():
    runs = _synthetic_s4d_runs()
    summary = runner.evaluate_gates(runs)
    assert summary["verdict"] == "CONFIRMED"
    rec = checker.recompute_and_verify_gates(
        {"summary": summary, "runs": runs}, check_job_binding=True
    )
    assert rec["verdict"] == "CONFIRMED"
    frozen_res = ROOT / "docs" / "prereg" / "frozen" / "subspacing_s4d" / "results.json"
    if frozen_res.exists():
        checker.recompute_and_verify_gates(
            json.loads(frozen_res.read_text("utf-8")), check_job_binding=True
        )
