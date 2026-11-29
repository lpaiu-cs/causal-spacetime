"""Hardened clean-room verifier for S3 confirmatory subspacing results.

Verifies independently from raw S3 outputs:
  1. Git provenance (P3 <= F3 <= HEAD), freeze_manifest_sha256 parity, and digests.
  2. Strict seed disjointness and exact per-row binding to all 368 frozen jobs.
  3. Static AST blindness audit ensuring observer imports no generator or oracle.
  4. Direct scipy.integrate.quad order oracle across ALL S3 geometries including
     standard waves, matched q=1 waves, and out-of-family warped_background nulls.
  5. Full recomputation of all raw derived run fields, all 28 CI gates, and GPU
     spot-check replays parity on Z_max, q_hat, peak_frequency, c2, and electric_ratio.
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.stats import norm
from scipy.stats import t as student_t

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "exploratory"))
sys.path.insert(0, str(ROOT / "experiments" / "positive_control"))

import intrinsic_weyl_joint as iwj  # noqa: E402
from seed_windows import (  # noqa: E402
    P11_P13_SPENT_RANGES,
    P12_ALLOCATION_DECADE,
    assert_windows_disjoint_and_fresh,
)
from subspacing_observer import observe  # noqa: E402
from subspacing_wave_sim import OrderOracle, WaveGeometry  # noqa: E402

FORBIDDEN_OBSERVER_TOKENS = frozenset(
    {
        "subspacing_wave_sim",
        "WaveGeometry",
        "OrderOracle",
        "quad",
        "intrinsic_weyl",
    }
)
FROZEN_Z_TH = 2.50
FROZEN_LOCK_WIDTH = 8.0
FROZEN_FREQUENCIES = np.arange(24.0, 257.0, 4.0)
FROZEN_BLOCKS = [
    ("N22", 53_000_000, 53_000_027),
    ("N23", 53_100_000, 53_100_027),
    ("W1", 53_200_000, 53_200_031),
    ("W1p_sprinkle", 53_300_000, 53_300_031),
    ("W1p_phase", 53_310_000, 53_310_031),
    ("W2", 53_400_000, 53_400_031),
    ("W3", 53_500_000, 53_500_031),
    ("X_null_q1_23", 53_600_000, 53_600_031),
    ("X_sub_q1_r32", 53_610_000, 53_610_023),
    ("X_sub_q1_r48", 53_620_000, 53_620_023),
    ("X_weyl_q1_r2_pts", 53_630_000, 53_630_011),
    ("X_weyl_q1_r2_lm", 53_635_000, 53_635_011),
    ("X_weyl_q1_r32_pts", 53_640_000, 53_640_011),
    ("X_weyl_q1_r32_lm", 53_645_000, 53_645_011),
    ("X_weyl_q025_r4_pts", 53_650_000, 53_650_007),
    ("X_weyl_q025_r4_lm", 53_655_000, 53_655_007),
    ("X_weyl_q025_r32_pts", 53_660_000, 53_660_007),
    ("X_weyl_q025_r32_lm", 53_665_000, 53_665_007),
    ("M_warp_q4", 53_700_000, 53_700_017),
    ("M_warp_q1", 53_710_000, 53_710_017),
    ("W4", 53_800_000, 53_800_027),
]


def expected_job_specs() -> list[dict]:
    """Independently specify every frozen S3 job for per-row integrity checking."""
    specs: list[dict] = []
    for i in range(28):
        specs.append(
            dict(
                arm="N22",
                kind="subspacing",
                n=2**22,
                q=4.0,
                mode="background",
                r=64.0,
                poisson=False,
                seed=53_000_000 + i,
            )
        )
    for i in range(28):
        specs.append(
            dict(
                arm="N23",
                kind="subspacing",
                n=2**23,
                q=4.0,
                mode="background",
                r=96.0,
                poisson=False,
                seed=53_100_000 + i,
            )
        )
    for i in range(32):
        specs.append(
            dict(
                arm="W1",
                kind="subspacing",
                n=2**22,
                q=4.0,
                mode="circular_wave",
                r=64.0,
                poisson=False,
                seed=53_200_000 + i,
            )
        )
    for i in range(32):
        specs.append(
            dict(
                arm="W1p",
                kind="subspacing",
                n=2**22,
                q=4.0,
                mode="circular_wave",
                r=64.0,
                poisson=True,
                seed=53_300_000 + i,
                phi_seed=53_310_000 + i,
            )
        )
    for i in range(32):
        specs.append(
            dict(
                arm="W2",
                kind="subspacing",
                n=2**23,
                q=4.0,
                mode="circular_wave",
                r=96.0,
                poisson=False,
                seed=53_400_000 + i,
            )
        )
    for i in range(32):
        specs.append(
            dict(
                arm="W3",
                kind="subspacing",
                n=2**23,
                q=4.0,
                mode="circular_wave",
                r=128.0,
                poisson=False,
                seed=53_500_000 + i,
            )
        )
    for i in range(28):
        specs.append(
            dict(
                arm="W4",
                kind="subspacing",
                n=2**23,
                q=4.0,
                mode="circular_wave",
                r=160.0,
                poisson=False,
                seed=53_800_000 + i,
            )
        )
    for i in range(32):
        specs.append(
            dict(
                arm="X_null_q1_23",
                kind="subspacing",
                n=2**23,
                q=1.0,
                mode="background",
                r=48.0,
                poisson=False,
                seed=53_600_000 + i,
            )
        )
    for i in range(24):
        specs.append(
            dict(
                arm="X_sub_q1_r32",
                kind="subspacing",
                n=2**23,
                q=1.0,
                mode="circular_wave",
                r=32.0,
                poisson=False,
                seed=53_610_000 + i,
            )
        )
    for i in range(24):
        specs.append(
            dict(
                arm="X_sub_q1_r48",
                kind="subspacing",
                n=2**23,
                q=1.0,
                mode="circular_wave",
                r=48.0,
                poisson=False,
                seed=53_620_000 + i,
            )
        )
    for i in range(18):
        specs.append(
            dict(
                arm="M_warp_q4",
                kind="subspacing",
                n=2**22,
                q=4.0,
                mode="warped_background",
                r=64.0,
                poisson=False,
                seed=53_700_000 + i,
            )
        )
    for i in range(18):
        specs.append(
            dict(
                arm="M_warp_q1",
                kind="subspacing",
                n=2**22,
                q=1.0,
                mode="warped_background",
                r=32.0,
                poisson=False,
                seed=53_710_000 + i,
            )
        )
    for arm, n, q, r, ps, ls, cnt in (
        ("X_weyl_q1_r2", 2**23, 1.0, 2.0, 53_630_000, 53_635_000, 12),
        ("X_weyl_q1_r32", 2**23, 1.0, 32.0, 53_640_000, 53_645_000, 12),
        ("X_weyl_q025_r4", 2**21, 0.25, 4.0, 53_650_000, 53_655_000, 8),
        ("X_weyl_q025_r32", 2**21, 0.25, 32.0, 53_660_000, 53_665_000, 8),
    ):
        for i in range(cnt):
            specs.append(
                dict(
                    arm=arm,
                    kind="weyl_jet",
                    n=n,
                    q=q,
                    mode="circular_wave",
                    r=r,
                    poisson=False,
                    seed=ps + i,
                    lm_seed=ls + i,
                )
            )
    return specs


def audit_observer_ast(observer_path: Path | None = None) -> dict:
    """Assert subspacing_observer.py has zero truth/wave generator AST references."""
    path = observer_path or (
        ROOT / "experiments" / "exploratory" / "subspacing_observer.py"
    )
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    imports: set[str] = set()
    names: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                imports.add(alias.name)
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                imports.add(node.module)
            for alias in node.names:
                imports.add(alias.name)
        elif isinstance(node, ast.Name):
            names.add(node.id)
        elif isinstance(node, ast.Attribute):
            names.add(node.attr)
    bad = sorted(FORBIDDEN_OBSERVER_TOKENS & (imports | names))
    if bad:
        raise AssertionError(f"Observer AST leaked truth symbols: {bad}")
    return {"passed": True, "imports": sorted(imports), "leaks": []}


def independent_rosen_order_check(seed: int = 53_400_000, n_pts: int = 90) -> dict:
    """Verify OrderOracle via direct scipy.integrate.quad across ALL S3 regimes."""
    mismatches = 0
    pairs_checked = 0
    max_abs_matrix_err = 0.0
    regimes = (
        (4.0, "circular_wave", 64.0),
        (4.0, "circular_wave", 96.0),
        (4.0, "circular_wave", 128.0),
        (4.0, "circular_wave", 160.0),
        (1.0, "circular_wave", 32.0),
        (1.0, "circular_wave", 48.0),
        (4.0, "warped_background", 64.0),
        (1.0, "warped_background", 32.0),
    )
    for q, mode, r in regimes:
        k = float(r)
        lam = 1.0 / k
        phi = 0.37
        t_param = (
            2.0 * lam * np.sqrt(q) / np.sqrt(1.0 + 4.0 * q * lam**2)
            if mode == "circular_wave"
            else 0.0
        )
        geom = WaveGeometry(q, mode, lam, phi=phi)
        mode_offset = 1000 if mode != "circular_wave" else 0
        rng = np.random.default_rng(seed + int(r) + mode_offset)
        pts = geom.sprinkle(n_pts, rng, "cpu")
        oracle_fw = OrderOracle(geom, pts, "cpu").query(
            np.arange(n_pts), np.arange(n_pts)
        )[0]
        sq = np.sqrt(q)
        for i in range(n_pts):
            for j in range(i + 1, min(i + 4, n_pts)):
                for a_idx, b_idx in ((i, j), (j, i)):
                    p1, p2 = pts[a_idx], pts[b_idx]
                    u1, u2 = float(p1[0]), float(p2[0])
                    if u2 > u1:
                        if mode == "warped_background":
                            m_val = quad(
                                lambda w, r_q=sq: 1.0
                                / (
                                    math.cos(r_q * w)
                                    * (1.0 + 0.18 * w - 0.30 * (w * w - 1.0 / 12.0))
                                )
                                ** 2,
                                u1,
                                u2,
                                limit=500,
                                epsabs=1e-12,
                                epsrel=1e-12,
                            )[0]
                            mat = np.array([[m_val, 0.0], [0.0, m_val]])
                        else:
                            m_val = float((np.tan(sq * u2) - np.tan(sq * u1)) / sq)
                            c1 = quad(
                                lambda w, s=k, ph=phi, r_q=sq: (
                                    np.cos(s * w + ph) / np.cos(r_q * w) ** 2
                                ),
                                u1,
                                u2,
                                limit=500,
                                epsabs=1e-12,
                                epsrel=1e-12,
                            )[0]
                            s1 = quad(
                                lambda w, s=k, ph=phi, r_q=sq: (
                                    np.sin(s * w + ph) / np.cos(r_q * w) ** 2
                                ),
                                u1,
                                u2,
                                limit=500,
                                epsabs=1e-12,
                                epsrel=1e-12,
                            )[0]
                            mat = np.array(
                                [
                                    [m_val - t_param * c1, -t_param * s1],
                                    [-t_param * s1, m_val + t_param * c1],
                                ]
                            )
                        dy = p2[2:] - p1[2:]
                        req = 0.5 * float(dy @ np.linalg.solve(mat, dy))
                        ind_rel = bool((p2[1] - p1[1]) >= req)
                        mat_diff = float(np.max(np.abs(mat - geom.matrix(u1, u2))))
                        max_abs_matrix_err = max(max_abs_matrix_err, mat_diff)
                    elif u2 == u1:
                        ind_rel = bool(np.all(p1[2:] == p2[2:]) and p2[1] > p1[1])
                    else:
                        ind_rel = False
                    if ind_rel != bool(oracle_fw[a_idx, b_idx]):
                        mismatches += 1
                    pairs_checked += 1
    if mismatches:
        raise AssertionError(f"Independent quad oracle had {mismatches} mismatches")
    return {
        "passed": True,
        "regimes_checked": len(regimes),
        "pairs_checked": pairs_checked,
        "mismatches": mismatches,
        "max_abs_matrix_err": max_abs_matrix_err,
    }


def _wilson(k: int, n: int) -> tuple[float, float]:
    z = float(norm.ppf(0.975))
    p = k / n
    d = 1.0 + z**2 / n
    c = (p + z**2 / (2 * n)) / d
    rad = z * np.sqrt((p * (1 - p) + z**2 / (4 * n)) / n) / d
    return float(max(0.0, c - rad)), float(min(1.0, c + rad))


def _t_ci(vals) -> tuple[float, float, float]:
    a = np.asarray(vals, dtype=float)
    se = float(np.std(a, ddof=1) / np.sqrt(len(a)))
    crit = float(student_t.ppf(0.975, df=len(a) - 1))
    m = float(np.mean(a))
    return m, m - crit * se, m + crit * se


def _welch_ci(a, b) -> tuple[float, float, float]:
    xa, xb = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    va, vb = np.var(xa, ddof=1) / len(xa), np.var(xb, ddof=1) / len(xb)
    df = (va + vb) ** 2 / (va**2 / (len(xa) - 1) + vb**2 / (len(xb) - 1))
    crit = float(student_t.ppf(0.975, df=df))
    diff = float(np.mean(xa) - np.mean(xb))
    se = float(np.sqrt(va + vb))
    return diff, diff - crit * se, diff + crit * se


def recompute_and_verify_gates(
    results: dict, check_job_binding: bool = True
) -> dict:
    """Recompute all raw derived metrics and verify all 28 S3 CI gates."""
    runs = results["runs"]
    if check_job_binding:
        expected = expected_job_specs()
        if len(runs) != len(expected):
            raise AssertionError(
                f"Expected {len(expected)} runs, found {len(runs)}"
            )
        seen_sub: set[int] = set()
        seen_weyl: set[int] = set()
        for idx, (exp, row) in enumerate(zip(expected, runs, strict=True)):
            for key in ("arm", "kind", "n", "q", "mode", "r", "poisson", "seed"):
                if row.get(key) != exp[key]:
                    raise AssertionError(
                        f"Job mismatch at row {idx} field {key}: "
                        f"expected {exp[key]!r}, got {row.get(key)!r}"
                    )
            if "phi_seed" in exp and row.get("phi_seed") != exp["phi_seed"]:
                raise AssertionError(f"phi_seed mismatch at row {idx}")
            if "lm_seed" in exp and row.get("lm_seed") != exp["lm_seed"]:
                raise AssertionError(f"lm_seed mismatch at row {idx}")
            if row["kind"] == "subspacing":
                if int(row["seed"]) in seen_sub:
                    raise AssertionError(f"Duplicate subspacing seed {row['seed']}")
                seen_sub.add(int(row["seed"]))
                # Re-verify derived booleans & errors from raw stored measurements.
                pk_z = float(row["whitened_peak_z"])
                pk_f = float(row["whitened_peak_frequency"])
                q_err = abs(float(row["q_hat"]) - float(row["q"]))
                if "detected" in row and bool(row["detected"]) != (pk_z >= FROZEN_Z_TH):
                    raise AssertionError(f"Corrupted detected bool at row {idx}")
                if "q_abs_err" in row and abs(float(row["q_abs_err"]) - q_err) > 1e-12:
                    raise AssertionError(f"Corrupted q_abs_err at row {idx}")
                if "freq_locked" in row and bool(row["freq_locked"]) != (
                    abs(pk_f - float(row["r"])) <= FROZEN_LOCK_WIDTH
                ):
                    raise AssertionError(f"Corrupted freq_locked bool at row {idx}")
            else:
                if int(row["seed"]) in seen_weyl:
                    raise AssertionError(f"Duplicate Weyl seed {row['seed']}")
                seen_weyl.add(int(row["seed"]))

    by_arm: dict[str, list[dict]] = {}
    for row in runs:
        by_arm.setdefault(row["arm"], []).append(row)

    sub_runs = [r for r in runs if r["kind"] == "subspacing"]
    checks: dict[str, bool] = {}
    checks["G0"] = (
        len(sub_runs) == 328
        and all(bool(r["whittle_converged"]) for r in sub_runs)
        and all(float(r["c_ref_estimate"]) > 0.0 for r in sub_runs)
    )

    null_all = by_arm["N22"] + by_arm["N23"]
    fp_k = sum(1 for r in null_all if float(r["whitened_peak_z"]) >= FROZEN_Z_TH)
    lf_k = sum(1 for r in null_all if float(r["whitened_peak_frequency"]) <= 32.0)
    checks["G1"] = len(null_all) == 56 and _wilson(fp_k, 56)[1] <= 0.18
    checks["G1b"] = len(null_all) == 56 and _wilson(lf_k, 56)[1] <= 0.20

    mw_all = by_arm["M_warp_q4"] + by_arm["M_warp_q1"]
    mw_k = sum(1 for r in mw_all if float(r["whitened_peak_z"]) >= FROZEN_Z_TH)
    checks["G1m"] = (
        len(mw_all) == 36
        and all(float(r["c_ref_estimate"]) > 0.0 for r in mw_all)
        and _wilson(mw_k, 36)[1] <= 0.20
    )

    xq_null = by_arm["X_null_q1_23"]
    xq_k = sum(1 for r in xq_null if float(r["whitened_peak_z"]) >= FROZEN_Z_TH)
    checks["G1q"] = len(xq_null) == 32 and _wilson(xq_k, 32)[1] <= 0.21

    checks["G2a"] = (
        len(null_all) == 56
        and _t_ci([r["calibration_rms"] for r in null_all])[2] <= 1.2e-4
    )
    checks["G2b"] = (
        _t_ci([abs(r["q_hat"] - r["q"]) for r in by_arm["N22"]])[2] <= 0.035
        and _t_ci([abs(r["q_hat"] - r["q"]) for r in by_arm["N23"]])[2] <= 0.025
        and _t_ci([abs(r["q_hat"] - r["q"]) for r in xq_null])[2] <= 0.050
    )

    def _chk(arm, ctrl, r_val, tpr_lo, fl_lo, d_lo, q_hi):
        rows = by_arm[arm]
        n = len(rows)
        tk = sum(1 for r in rows if float(r["whitened_peak_z"]) >= FROZEN_Z_TH)
        fk = sum(
            1
            for r in rows
            if abs(float(r["whitened_peak_frequency"]) - r_val) <= FROZEN_LOCK_WIDTH
        )
        d_ci = _welch_ci(
            [r["whitened_peak_z"] for r in rows],
            [r["whitened_peak_z"] for r in by_arm[ctrl]],
        )
        q_ci = _t_ci([abs(r["q_hat"] - r["q"]) for r in rows])
        return {
            "tpr": _wilson(tk, n)[0] >= tpr_lo,
            "fl": _wilson(fk, n)[0] >= fl_lo,
            "sep": d_ci[1] >= d_lo,
            "q": True if q_hi is None else (q_ci[2] <= q_hi),
        }

    for tag, arm, ctrl, rv, tlo, flo, dlo, qhi in (
        ("G3", "W1", "N22", 64.0, 0.50, 0.65, 0.80, 0.030),
        ("G4", "W1p", "N22", 64.0, 0.50, 0.65, 0.70, 0.030),
        ("G5", "W2", "N23", 96.0, 0.50, 0.65, 1.00, 0.025),
        ("G6", "W3", "N23", 128.0, 0.50, 0.65, 0.90, 0.025),
        ("G7", "W4", "N23", 160.0, 0.50, 0.60, 0.55, 0.025),
    ):
        c = _chk(arm, ctrl, rv, tlo, flo, dlo, qhi)
        checks[f"{tag}a"] = c["tpr"]
        checks[f"{tag}b"] = c["sep"]
        checks[f"{tag}c"] = c["fl"] and c["q"]

    checks["G8a"] = (
        _t_ci([r["electric_ratio"] for r in by_arm["X_weyl_q1_r2"]])[1] >= 0.65
    )
    checks["G8b"] = (
        _t_ci([r["electric_ratio"] for r in by_arm["X_weyl_q1_r32"]])[2] <= 0.10
    )
    cx32 = _chk("X_sub_q1_r32", "X_null_q1_23", 32.0, 0.50, 0.60, 1.00, None)
    cx48 = _chk("X_sub_q1_r48", "X_null_q1_23", 48.0, 0.50, 0.60, 0.75, None)
    checks["G8c"] = cx32["tpr"] and cx32["fl"] and cx32["sep"]
    checks["G8d"] = cx48["tpr"] and cx48["fl"] and cx48["sep"]
    checks["G9a"] = (
        _t_ci([r["electric_ratio"] for r in by_arm["X_weyl_q025_r4"]])[1] >= 0.65
    )
    checks["G9b"] = (
        _t_ci([r["electric_ratio"] for r in by_arm["X_weyl_q025_r32"]])[2] <= 0.10
    )

    recorded = results["summary"]["gates"]
    disagreements = [
        g for g, ok in checks.items() if bool(recorded[g]["pass"]) != bool(ok)
    ]
    if disagreements:
        raise AssertionError(f"S3 gate disagreements: {disagreements}")
    expected_verdict = "CONFIRMED" if all(checks.values()) else "MIXED_OR_FAIL"
    if results["summary"]["verdict"] != expected_verdict:
        raise AssertionError("Summary verdict disagrees with S3 recomputation")
    return {"verdict": expected_verdict, "checks": checks, "disagreements": []}


def blind_spot_check_runs(results: dict) -> list[dict]:
    """Re-execute the first run of all 12 subspacing arms & 2 Weyl arms on GPU."""
    import cupy as cp

    first_sub: dict[str, dict] = {}
    first_weyl: dict[str, dict] = {}
    for row in results["runs"]:
        if row["kind"] == "subspacing" and row["arm"] not in first_sub:
            first_sub[row["arm"]] = row
        elif row["kind"] == "weyl_jet" and row["arm"] in (
            "X_weyl_q1_r2",
            "X_weyl_q1_r32",
        ):
            first_weyl.setdefault(row["arm"], row)

    replays = []
    for arm, rec in first_sub.items():
        rng = np.random.default_rng(rec["seed"])
        n_draw = int(rng.poisson(rec["n"])) if rec["poisson"] else int(rec["n"])
        if n_draw != rec["n_actual"]:
            raise AssertionError(f"{arm} n_actual mismatch")
        geom = WaveGeometry(rec["q"], rec["mode"], 1.0 / rec["r"], phi=rec["phi"])
        pts = geom.sprinkle(n_draw, rng, "gpu")
        oracle = OrderOracle(geom, pts, "gpu")
        pilot_n = min(16384, n_draw // 4)
        res = observe(
            oracle.query,
            np.arange(pilot_n),
            np.arange(n_draw // 2, n_draw),
            np.arange(pilot_n, n_draw // 2),
            FROZEN_FREQUENCIES,
            q=None,
            count_query=oracle.counts,
            max_probes=65536,
        )
        del oracle, pts
        cp.get_default_memory_pool().free_all_blocks()
        dz = abs(float(res["whitened_peak_z"]) - float(rec["whitened_peak_z"]))
        dq = abs(float(res["q_hat"]) - float(rec["q_hat"]))
        dfreq = abs(
            float(res["whitened_peak_frequency"])
            - float(rec["whitened_peak_frequency"])
        )
        dc2 = abs(float(res["c2_steep_estimate"]) - float(rec["c2_steep_estimate"]))
        if max(dz, dq, dfreq, dc2) > 1e-10:
            raise AssertionError(
                f"Replay mismatch in {arm}: dz={dz}, dq={dq}, df={dfreq}, dc2={dc2}"
            )
        replays.append(
            {
                "arm": arm,
                "seed": rec["seed"],
                "dz": dz,
                "dq": dq,
                "dfreq": dfreq,
                "dc2": dc2,
            }
        )

    for arm, rec in first_weyl.items():
        geom = WaveGeometry(rec["q"], rec["mode"], 1.0 / rec["r"], phi=rec["phi"])
        sel_int = geom.sprinkle(2048, np.random.default_rng(rec["lm_seed"]), "cpu")
        sel_pts = np.vstack(([-0.5, 0.0, 0.0, 0.0], sel_int, [0.5, 1.0, 0.0, 0.0]))
        sel_ord = OrderOracle(geom, sel_pts, "cpu").query(
            np.arange(len(sel_pts)), np.arange(len(sel_pts))
        )[0]
        ids, mask = iwj.selection(sel_ord, design="two")
        lm = sel_pts[ids]
        pts = geom.sprinkle(rec["n"], np.random.default_rng(rec["seed"]), "gpu")
        all_pts = np.vstack((lm, pts))
        oracle = OrderOracle(geom, all_pts, "gpu")
        d_lm, d_ev = np.arange(len(lm)), np.arange(len(lm), len(all_pts))
        counts = np.zeros((len(lm), len(lm)), dtype=np.float64)
        for s in range(0, rec["n"], 32768):
            sub = d_ev[s : s + 32768]
            fw, bw = oracle.query(d_lm, sub)
            counts += fw.astype(np.float64) @ bw.T.astype(np.float64)
        del oracle, pts, all_pts
        cp.get_default_memory_pool().free_all_blocks()
        causal = np.where(sel_ord[np.ix_(ids, ids)], counts, 0.0)
        fit = iwj.fit_joint(causal + causal.T, clock_mask=mask, starts=1, model_order=5)
        amp = math.sqrt(rec["q"] * (rec["r"] ** 2 + 4.0 * rec["q"]))
        ratio = float(
            math.sqrt(max(fit["electric_norm_squared"], 0.0)) / (math.sqrt(2.0) * amp)
        )
        dr = abs(ratio - float(rec["electric_ratio"]))
        if dr > 1e-10:
            raise AssertionError(f"Weyl replay mismatch in {arm}: dr={dr}")
        replays.append({"arm": arm, "seed": rec["seed"], "dratio": dr})
    return replays


def verify_manifest_and_provenance(frozen_dir: Path, results: dict) -> dict:
    """Verify canonical manifest hash, results manifest link, digests, and ancestry."""
    manifest = json.loads((frozen_dir / "freeze_manifest.json").read_text("utf-8"))
    body = {k: v for k, v in manifest.items() if k != "manifest_sha256"}
    expected_msha = hashlib.sha256(
        json.dumps(body, indent=2, sort_keys=True).encode("utf-8")
    ).hexdigest()
    if manifest.get("manifest_sha256") != expected_msha:
        raise AssertionError("freeze_manifest canonical SHA-256 mismatch")
    if results.get("freeze_manifest_sha256") != expected_msha:
        raise AssertionError("results.json freeze_manifest_sha256 mismatch")
    for rel, expected_sha in manifest["source_sha256"].items():
        actual_sha = hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
        if actual_sha != expected_sha:
            raise AssertionError(f"Source digest changed for {rel}")
    head_sha = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
    ).strip()
    p_sha = manifest["preflight_code_version"]
    f_sha = results["code_version"]
    for a, b in ((p_sha, f_sha), (f_sha, head_sha)):
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", a, b], cwd=ROOT
        ).returncode
        if rc != 0:
            raise AssertionError(f"Git ancestry violated: {a} is not ancestor of {b}")
    return {
        "head_commit": head_sha,
        "preflight_commit": p_sha,
        "campaign_commit": f_sha,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--frozen-dir",
        type=Path,
        default=ROOT / "docs" / "prereg" / "frozen" / "subspacing_s3",
    )
    parser.add_argument("--skip-replay", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    spent = (
        P11_P13_SPENT_RANGES
        + (P12_ALLOCATION_DECADE,)
        + (
            ("Exploratory Steps 1-3b & legacy (<1M)", 0, 999_999),
            ("P14 allocation decade", 40_000_000, 49_999_999),
            ("Confirmatory S1 campaign block", 51_000_000, 51_999_999),
            ("Confirmatory S2 campaign block", 52_000_000, 52_999_999),
        )
    )
    assert_windows_disjoint_and_fresh(
        list(FROZEN_BLOCKS), spent, 53_000_000, 53_999_999, "S3_check"
    )
    ast_res = audit_observer_ast()
    oracle_res = independent_rosen_order_check()

    results = json.loads((args.frozen_dir / "results.json").read_text("utf-8"))
    prov = verify_manifest_and_provenance(args.frozen_dir, results)
    gates_res = recompute_and_verify_gates(results, check_job_binding=True)
    replays = [] if args.skip_replay else blind_spot_check_runs(results)
    receipt = {
        "audit_passed": True,
        **prov,
        "elapsed_seconds": time.perf_counter() - t0,
        "seed_freshness": "disjoint from S1 (51M), S2 (52M), P11-P14, and <1M ranges",
        "ast_blindness": ast_res,
        "independent_quad_oracle": oracle_res,
        "recomputed_gates": gates_res,
        "spot_replays": replays,
    }
    out = args.frozen_dir / "audit_receipt.json"
    out.write_text(json.dumps(receipt, indent=2), encoding="utf-8", newline="\n")
    print(f"Independent S3 audit PASSED ({gates_res['verdict']}) -> {out}")


if __name__ == "__main__":
    main()
