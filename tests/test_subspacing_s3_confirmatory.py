"""Unit tests synchronizing the frozen S3 confirmatory runner and hardened verifier."""

from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "experiments" / "positive_control"))

import check_subspacing_s3_confirmatory as checker  # noqa: E402
import subspacing_s3_confirmatory as runner  # noqa: E402
from seed_windows import assert_windows_disjoint_and_fresh  # noqa: E402


def _synthetic_s3_runs(seed: int = 17) -> list[dict]:
    rng = np.random.default_rng(seed)
    runs = []
    for job in runner.build_jobs():
        if job["kind"] == "subspacing":
            arm = job["arm"]
            if arm in ("N22", "N23", "X_null_q1_23", "M_warp_q4", "M_warp_q1"):
                z = 1.98 + float(rng.normal(0, 0.14))
                pf = float(rng.choice(np.arange(36.0, 257.0, 4.0)))
                qh = float(job["q"] + rng.normal(0, 0.008))
            else:
                base_z = {
                    "W1": 5.5,
                    "W1p": 5.2,
                    "W2": 4.8,
                    "W3": 4.3,
                    "W4": 3.8,
                    "X_sub_q1_r32": 4.5,
                    "X_sub_q1_r48": 4.2,
                }[arm]
                z = base_z + float(rng.normal(0, 0.3))
                pf = float(job["r"])
                qh = float(job["q"] + rng.normal(0, 0.006))
            runs.append(
                {
                    **job,
                    "whitened_peak_z": z,
                    "whitened_peak_frequency": pf,
                    "q_hat": qh,
                    "q_abs_err": float(abs(qh - job["q"])),
                    "calibration_rms": 4.0e-5,
                    "c_ref_estimate": 0.02,
                    "whittle_converged": True,
                    "detected": bool(z >= runner.Z_TH),
                    "freq_locked": bool(
                        abs(pf - job["r"]) <= runner.LOCK_HALF_WIDTH
                    ),
                }
            )
        else:
            ratio = 0.86 if job["r"] <= 4.0 else 0.025
            runs.append({**job, "electric_ratio": ratio, "c_norm": 1.2})
    return runs


def test_s3_seed_blocks_fresh_and_constant_parity():
    blocks = runner.check_seed_freshness()
    assert blocks == checker.FROZEN_BLOCKS
    assert runner.Z_TH == checker.FROZEN_Z_TH == 2.50
    assert runner.LOCK_HALF_WIDTH == checker.FROZEN_LOCK_WIDTH == 8.0
    np.testing.assert_allclose(runner.FREQUENCIES, checker.FROZEN_FREQUENCIES)
    jobs = runner.build_jobs()
    assert len(jobs) == 368
    assert [(j["arm"], j["seed"]) for j in jobs] == [
        (e["arm"], e["seed"]) for e in checker.expected_job_specs()
    ]
    for collision in (51_000_005, 52_200_010, 786_100):
        bad = list(blocks) + [("collision", collision, collision + 10)]
        with pytest.raises(SystemExit):
            assert_windows_disjoint_and_fresh(
                bad, runner.ALL_SPENT_RANGES, 0, 54_000_000, "test_s3"
            )


def test_s3_ast_quad_oracle_and_confirmed_gates():
    assert checker.audit_observer_ast()["passed"]
    oracle_res = checker.independent_rosen_order_check(seed=53_400_000, n_pts=30)
    assert oracle_res["passed"] and oracle_res["regimes_checked"] == 8
    assert oracle_res["mismatches"] == 0

    runs = _synthetic_s3_runs()
    summary = runner.evaluate_gates(runs)
    assert summary["verdict"] == "CONFIRMED"
    assert len(summary["gates"]) == 28
    rec = checker.recompute_and_verify_gates(
        {"summary": summary, "runs": runs}, check_job_binding=True
    )
    assert rec["verdict"] == "CONFIRMED"
    assert rec["disagreements"] == []
    frozen_res = ROOT / "docs" / "prereg" / "frozen" / "subspacing_s3" / "results.json"
    if frozen_res.exists():
        checker.recompute_and_verify_gates(
            json.loads(frozen_res.read_text("utf-8")), check_job_binding=True
        )


def test_s3_failing_gates_and_tamper_detection():
    # 1. Failing misspecified null gate G1m -> MIXED_OR_FAIL
    runs_bad_mw = _synthetic_s3_runs(seed=21)
    inflated = 0
    for r in runs_bad_mw:
        if r["arm"] == "M_warp_q4" and inflated < 4:
            r["whitened_peak_z"] = 2.95
            r["detected"] = True
            inflated += 1
    s_mw = runner.evaluate_gates(runs_bad_mw)
    assert not s_mw["gates"]["G1m"]["pass"]
    assert s_mw["verdict"] == "MIXED_OR_FAIL"
    assert checker.recompute_and_verify_gates(
        {"summary": s_mw, "runs": runs_bad_mw}, check_job_binding=True
    )["verdict"] == "MIXED_OR_FAIL"

    # 2. Failing optimizer convergence gate G0 -> MIXED_OR_FAIL
    runs_bad_conv = _synthetic_s3_runs(seed=22)
    runs_bad_conv[0]["whittle_converged"] = False
    s_conv = runner.evaluate_gates(runs_bad_conv)
    assert not s_conv["gates"]["G0"]["pass"]
    assert s_conv["verdict"] == "MIXED_OR_FAIL"

    # 3. Hardened checker catches swapped seed & corrupted derived q_abs_err
    runs_ok = _synthetic_s3_runs(seed=23)
    s_ok = runner.evaluate_gates(runs_ok)
    tampered_seed = copy.deepcopy(runs_ok)
    tampered_seed[0]["seed"] = tampered_seed[0]["seed"] + 999
    with pytest.raises(AssertionError, match="Job mismatch"):
        checker.recompute_and_verify_gates(
            {"summary": s_ok, "runs": tampered_seed}, check_job_binding=True
        )

    tampered_qerr = copy.deepcopy(runs_ok)
    tampered_qerr[0]["q_abs_err"] = 0.999
    with pytest.raises(AssertionError, match="Corrupted q_abs_err"):
        checker.recompute_and_verify_gates(
            {"summary": s_ok, "runs": tampered_qerr}, check_job_binding=True
        )
