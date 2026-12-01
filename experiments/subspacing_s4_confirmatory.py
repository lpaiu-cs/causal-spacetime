"""Preregistered confirmatory S4 runner for sub-2 cone-margin wave detection.

Preserves strict P4 -> F4 -> R4 commit provenance on a clean worktree, enforces
seed disjointness against all spent ranges (exploratory <2M, P11-P14, S1 51M,
S2 52M, and S3 53M), executes 202 held-out runs on GPU in 54M, and evaluates
all 20 two-sided 95% CI gates.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import norm
from scipy.stats import t as student_t

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "exploratory"))
sys.path.insert(0, str(ROOT / "experiments" / "positive_control"))

from brinkmann_valley_probe import (  # noqa: E402
    measure_brinkmann_valley_one,
    rosen_to_minkowski,
)
from seed_windows import (  # noqa: E402
    P11_P13_SPENT_RANGES,
    P12_ALLOCATION_DECADE,
    assert_windows_disjoint_and_fresh,
)
from subspacing_cone_observer import (  # noqa: E402
    DEFAULT_FREQUENCIES,
    BlindConeObserver,
    bitpack_from_query,
    observe_cone,
)
from subspacing_wave_sim import OrderOracle, WaveGeometry  # noqa: E402

Z_95 = float(norm.ppf(0.975))
FREQUENCIES = DEFAULT_FREQUENCIES.copy()
Z_TH = 3.75
LOCK_HALF_WIDTH = 4.0

S4_WINDOW_FLOOR = 54_000_000
S4_WINDOW_CEIL = 54_999_999

EXTRA_SPENT_RANGES = (
    ("Exploratory & scratch pilots (<1M)", 0, 999_999),
    ("P14 allocation decade", 40_000_000, 49_999_999),
    ("Confirmatory S1 campaign block", 51_000_000, 51_999_999),
    ("Confirmatory S2 campaign block", 52_000_000, 52_999_999),
    ("Confirmatory S3 campaign block", 53_000_000, 53_999_999),
)
ALL_SPENT_RANGES = (
    P11_P13_SPENT_RANGES + (P12_ALLOCATION_DECADE,) + EXTRA_SPENT_RANGES
)

SEED_BLOCKS = [
    ("N8_q4", 54_000_000, 54_000_017),
    ("N16_q4", 54_100_000, 54_100_013),
    ("M_warp_q4", 54_200_000, 54_200_013),
    ("M_shear_q4", 54_210_000, 54_210_013),
    ("W2_q4", 54_300_000, 54_300_013),
    ("W4_q4", 54_310_000, 54_310_015),
    ("W8_q4", 54_320_000, 54_320_017),
    ("W8p_q4_sprinkle", 54_330_000, 54_330_015),
    ("W8p_q4_phase", 54_335_000, 54_335_015),
    ("W16_q4", 54_340_000, 54_340_015),
    ("N16_q1", 54_400_000, 54_400_021),
    ("W16_q1", 54_410_000, 54_410_021),
    ("V_valley_q4", 54_500_000, 54_500_017),
]

FROZEN_SOURCE_PATHS = (
    "docs/prereg/subspacing_s4_confirmatory.md",
    "docs/paper/subspacing_wave/data/exploratory_s4_cone_pilot.json",
    "experiments/exploratory/subspacing_cone_observer.py",
    "experiments/exploratory/brinkmann_valley_probe.py",
    "experiments/exploratory/subspacing_wave_sim.py",
    "experiments/positive_control/seed_windows.py",
    "experiments/subspacing_s4_confirmatory.py",
    "experiments/check_subspacing_s4_confirmatory.py",
    "tests/test_subspacing_s4_confirmatory.py",
)

DEFAULT_FROZEN_DIR = ROOT / "docs" / "prereg" / "frozen" / "subspacing_s4"
DEFAULT_CKPT = ROOT / "outputs" / "subspacing_s4_ckpt.json"


def check_seed_freshness() -> list[tuple[str, int, int]]:
    """Verify every S4 block is disjoint from spent history and within 54M."""
    return assert_windows_disjoint_and_fresh(
        list(SEED_BLOCKS),
        ALL_SPENT_RANGES,
        S4_WINDOW_FLOOR,
        S4_WINDOW_CEIL,
        "S4",
    )


def git_head_and_status(repo: Path = ROOT) -> tuple[str, str]:
    """Return (full_sha, porcelain_status) from git."""
    sha = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=repo, text=True
    ).strip()
    status = subprocess.check_output(
        ["git", "status", "--porcelain"], cwd=repo, text=True
    ).strip()
    return sha, status


def source_digests(repo: Path = ROOT) -> dict[str, str]:
    """Compute SHA-256 hex digests for every frozen protocol and code file."""
    return {
        rel: hashlib.sha256((repo / rel).read_bytes()).hexdigest()
        for rel in FROZEN_SOURCE_PATHS
    }


def wilson_ci(k: int, n: int, z: float = Z_95) -> tuple[float, float]:
    """Closed-form two-sided Wilson score confidence interval for k / n."""
    if n <= 0:
        raise ValueError("n must be positive")
    p = k / n
    den = 1.0 + z**2 / n
    ctr = (p + z**2 / (2.0 * n)) / den
    rad = z * np.sqrt((p * (1.0 - p) + z**2 / (4.0 * n)) / n) / den
    return float(max(0.0, ctr - rad)), float(min(1.0, ctr + rad))


def student_mean_ci(values) -> dict[str, float]:
    """Two-sided 95% Student-t CI for a single-sample mean."""
    arr = np.asarray(values, dtype=float)
    n = len(arr)
    mean = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1))
    se = sd / float(np.sqrt(n))
    crit = float(student_t.ppf(0.975, df=n - 1))
    return {
        "n": int(n),
        "mean": mean,
        "sd": sd,
        "se": se,
        "df": int(n - 1),
        "ci95_lo": float(mean - crit * se),
        "ci95_hi": float(mean + crit * se),
    }


def welch_diff_ci(treat, control) -> dict[str, float]:
    """Two-sided 95% Welch-Satterthwaite t-CI for mean(treat) - mean(control)."""
    a = np.asarray(treat, dtype=float)
    b = np.asarray(control, dtype=float)
    va = float(np.var(a, ddof=1)) / len(a)
    vb = float(np.var(b, ddof=1)) / len(b)
    se = float(np.sqrt(va + vb))
    diff = float(np.mean(a) - np.mean(b))
    if se == 0.0:
        return {
            "diff": diff,
            "se": 0.0,
            "df": float(len(a) + len(b) - 2),
            "ci95_lo": diff,
            "ci95_hi": diff,
        }
    df = (va + vb) ** 2 / (va**2 / (len(a) - 1) + vb**2 / (len(b) - 1))
    crit = float(student_t.ppf(0.975, df=df))
    return {
        "diff": diff,
        "se": se,
        "df": float(df),
        "ci95_lo": float(diff - crit * se),
        "ci95_hi": float(diff + crit * se),
    }


def ols_slope_ci(x_vals, y_vals) -> dict[str, float]:
    """Two-sided 95% Student-t CI for ordinary least-squares slope dy / dx."""
    x = np.asarray(x_vals, dtype=float)
    y = np.asarray(y_vals, dtype=float)
    n = len(x)
    xc = x - float(np.mean(x))
    yc = y - float(np.mean(y))
    sxx = float(np.sum(xc * xc))
    slope = float(np.sum(xc * yc) / sxx)
    resid = yc - slope * xc
    se = float(np.sqrt(np.sum(resid * resid) / ((n - 2) * sxx)))
    crit = float(student_t.ppf(0.975, df=n - 2))
    return {
        "n": int(n),
        "slope": slope,
        "se": se,
        "df": int(n - 2),
        "ci95_lo": float(slope - crit * se),
        "ci95_hi": float(slope + crit * se),
    }


def build_jobs() -> list[dict]:
    """Construct the exact 202 frozen S4 confirmatory job specifications."""
    jobs: list[dict] = []
    for i in range(18):
        jobs.append(
            dict(
                arm="N8_q4",
                kind="spectral",
                n=8192,
                q=4.0,
                mode="background",
                r=130.0,
                poisson=False,
                seed=54_000_000 + i,
            )
        )
    for i in range(14):
        jobs.append(
            dict(
                arm="N16_q4",
                kind="spectral",
                n=16384,
                q=4.0,
                mode="background",
                r=190.0,
                poisson=False,
                seed=54_100_000 + i,
            )
        )
    for i in range(14):
        jobs.append(
            dict(
                arm="M_warp_q4",
                kind="spectral",
                n=8192,
                q=4.0,
                mode="warped_background",
                r=130.0,
                poisson=False,
                seed=54_200_000 + i,
            )
        )
    for i in range(14):
        jobs.append(
            dict(
                arm="M_shear_q4",
                kind="spectral",
                n=8192,
                q=4.0,
                mode="sheared_background",
                r=130.0,
                poisson=False,
                seed=54_210_000 + i,
            )
        )
    for i in range(14):
        jobs.append(
            dict(
                arm="W2_q4",
                kind="spectral",
                n=2048,
                q=4.0,
                mode="circular_wave",
                r=62.0,
                poisson=False,
                seed=54_300_000 + i,
            )
        )
    for i in range(16):
        jobs.append(
            dict(
                arm="W4_q4",
                kind="spectral",
                n=4096,
                q=4.0,
                mode="circular_wave",
                r=90.0,
                poisson=False,
                seed=54_310_000 + i,
            )
        )
    for i in range(18):
        jobs.append(
            dict(
                arm="W8_q4",
                kind="spectral",
                n=8192,
                q=4.0,
                mode="circular_wave",
                r=130.0,
                poisson=False,
                seed=54_320_000 + i,
            )
        )
    for i in range(16):
        jobs.append(
            dict(
                arm="W8p_q4",
                kind="spectral",
                n=8192,
                q=4.0,
                mode="circular_wave",
                r=130.0,
                poisson=True,
                seed=54_330_000 + i,
                phi_seed=54_335_000 + i,
            )
        )
    for i in range(16):
        jobs.append(
            dict(
                arm="W16_q4",
                kind="spectral",
                n=16384,
                q=4.0,
                mode="circular_wave",
                r=190.0,
                poisson=False,
                seed=54_340_000 + i,
            )
        )
    for i in range(22):
        jobs.append(
            dict(
                arm="N16_q1",
                kind="spectral",
                n=16384,
                q=1.0,
                mode="background",
                r=190.0,
                poisson=False,
                seed=54_400_000 + i,
            )
        )
    for i in range(22):
        jobs.append(
            dict(
                arm="W16_q1",
                kind="spectral",
                n=16384,
                q=1.0,
                mode="circular_wave",
                r=190.0,
                poisson=False,
                seed=54_410_000 + i,
            )
        )
    for idx_n, n_val in enumerate((2048, 4096, 8192)):
        for j in range(6):
            jobs.append(
                dict(
                    arm="V_valley_q4",
                    kind="valley",
                    n=n_val,
                    q=4.0,
                    mode="background",
                    r=64.0,
                    amp=0.25,
                    poisson=False,
                    seed=54_500_000 + idx_n * 6 + j,
                )
            )
    return jobs


def _run_spectral_one(job: dict) -> dict:
    import cupy as cp

    t0 = time.perf_counter()
    seed = int(job["seed"])
    rng = np.random.default_rng(seed)
    if job["poisson"]:
        n_actual = int(rng.poisson(job["n"]))
        phi = float(
            np.random.default_rng(int(job["phi_seed"])).uniform(0.0, 2.0 * np.pi)
        )
    else:
        n_actual = int(job["n"])
        phi = float(rng.uniform(0.0, 2.0 * np.pi))

    geom = WaveGeometry(job["q"], job["mode"], lam=1.0 / job["r"], phi=phi)
    pts = geom.sprinkle(n_actual, rng, backend="gpu")
    oracle = OrderOracle(geom, pts, backend="gpu")
    res = observe_cone(
        oracle.query,
        n_actual,
        obs_seed=seed + 5000,
        frequencies=FREQUENCIES,
    )
    del oracle, pts
    cp.get_default_memory_pool().free_all_blocks()

    l_phys = float((geom.volume / n_actual) ** 0.25)
    lam_rest_full = float(np.sqrt(2.0) * 2.0 * np.pi / job["r"])
    z_val = float(res["z_scan"])
    f_val = float(res["f_scan"])
    q_hat = float(res["q_hat"])
    rm, rp = res["tip_min"]
    return {
        **job,
        "n_actual": n_actual,
        "phi": phi,
        "lam_rest_full_over_lphys": lam_rest_full / l_phys,
        "viols": int(res["viols"]),
        "tip_min": [float(rm), float(rp)],
        "q_mle0": float(res["q_mle0"]),
        "used_qlock": bool(res["used_qlock"]),
        "q_hat": q_hat,
        "q_abs_err": float(abs(q_hat - job["q"])),
        "q_signed_err": float(q_hat - job["q"]),
        "z_mle": float(res["z_mle"]),
        "f_mle": float(res["f_mle"]),
        "z_scan": z_val,
        "f_scan": f_val,
        "detected": bool(z_val >= Z_TH),
        "freq_locked": bool(abs(f_val - job["r"]) <= LOCK_HALF_WIDTH),
        "total_seconds": time.perf_counter() - t0,
    }


def _run_valley_one(job: dict) -> dict:
    import cupy as cp

    t0 = time.perf_counter()
    seed = int(job["seed"])
    rng = np.random.default_rng(seed)
    n_val = int(job["n"])
    geom = WaveGeometry(job["q"], "background", lam=1.0 / job["r"])
    pts_r = geom.sprinkle(n_val, rng, backend="gpu")
    truth_mink = rosen_to_minkowski(pts_r, job["q"])
    oracle = OrderOracle(geom, pts_r, backend="gpu")
    fwd_bits, bwd_bits = bitpack_from_query(oracle.query, n_val)
    obs = BlindConeObserver(fwd_bits, bwd_bits, n_val)
    vres = measure_brinkmann_valley_one(obs, truth_mink, amp=float(job["amp"]))
    rm = float(
        np.min(truth_mink[:, 0] - np.linalg.norm(truth_mink[:, 1:], axis=1))
    )
    del oracle, fwd_bits, bwd_bits, obs
    cp.get_default_memory_pool().free_all_blocks()
    return {
        **job,
        "n_actual": n_val,
        "viols": int(vres["v_proj"]),
        "tip_min": [rm, rm],
        "v_init": int(vres["v_init"]),
        "v_mid_chord": int(vres["v_mid_chord"]),
        "u_rms": float(vres["u_rms"]),
        "smooth_rms": float(vres["smooth_rms"]),
        "local_rms": float(vres["local_rms"]),
        "r2_deg3": float(vres["r2_deg3"]),
        "a_eff": float(vres["a_eff"]),
        "total_seconds": time.perf_counter() - t0,
    }


def evaluate_gates(runs: list[dict]) -> dict:
    """Evaluate all 20 frozen two-sided 95% CI gates from S4 run records."""
    by_arm: dict[str, list[dict]] = {}
    for r in runs:
        by_arm.setdefault(r["arm"], []).append(r)

    gates: dict[str, dict] = {}

    # G0: Exact v = 0 feasibility on 188 embeddable runs (excludes M_shear_q4)
    embeddable = [r for r in runs if r["arm"] != "M_shear_q4"]
    feas_k = sum(
        1
        for r in embeddable
        if int(r["viols"]) == 0
        and min(float(r["tip_min"][0]), float(r["tip_min"][1])) > 0.0
    )
    gates["G0"] = {
        "k": feas_k,
        "n": len(embeddable),
        "pass": bool(feas_k == len(embeddable) == 188),
    }

    def _fpr_gate(rows: list[dict], hi_bound: float) -> dict:
        k = sum(1 for r in rows if float(r["z_scan"]) >= Z_TH)
        lo, hi = wilson_ci(k, len(rows))
        return {
            "k": k,
            "n": len(rows),
            "ci95_lo": lo,
            "ci95_hi": hi,
            "bound_hi": hi_bound,
            "pass": bool(hi <= hi_bound),
        }

    std_null_q4 = by_arm["N8_q4"] + by_arm["N16_q4"]
    curved_null_q4 = by_arm["M_warp_q4"] + by_arm["M_shear_q4"]
    null_q1 = by_arm["N16_q1"]

    gates["G1"] = _fpr_gate(std_null_q4, 0.21)
    gates["G1m"] = _fpr_gate(curved_null_q4, 0.24)
    gates["G1q"] = _fpr_gate(null_q1, 0.30)

    q_err_q4 = student_mean_ci([abs(r["q_hat"] - r["q"]) for r in std_null_q4])
    gates["G2a"] = {
        **q_err_q4,
        "bound_hi": 0.20,
        "pass": bool(q_err_q4["ci95_hi"] <= 0.20),
    }

    q_err_q1 = student_mean_ci([abs(r["q_hat"] - r["q"]) for r in null_q1])
    gates["G2b"] = {
        **q_err_q1,
        "bound_hi": 0.20,
        "pass": bool(q_err_q1["ci95_hi"] <= 0.20),
    }

    def _prop_lo(rows: list[dict], pred, lo_bound: float) -> dict:
        k = sum(1 for r in rows if pred(r))
        lo, hi = wilson_ci(k, len(rows))
        return {
            "k": k,
            "n": len(rows),
            "ci95_lo": lo,
            "ci95_hi": hi,
            "bound_lo": lo_bound,
            "pass": bool(lo >= lo_bound),
        }

    def _sep_lo(treat: list[dict], ctrl: list[dict], lo_bound: float) -> dict:
        w = welch_diff_ci([r["z_scan"] for r in treat], [r["z_scan"] for r in ctrl])
        return {**w, "bound_lo": lo_bound, "pass": bool(w["ci95_lo"] >= lo_bound)}

    # G3a-b: W4_q4 (N=4096, 0.85 l_phys)
    gates["G3a"] = _prop_lo(
        by_arm["W4_q4"],
        lambda r: abs(float(r["f_scan"]) - float(r["r"])) <= LOCK_HALF_WIDTH,
        0.55,
    )
    gates["G3b"] = _sep_lo(by_arm["W4_q4"], by_arm["N8_q4"], 0.45)

    # G4a-c: W8_q4 (N=8192, 0.70 l_phys)
    gates["G4a"] = _prop_lo(by_arm["W8_q4"], lambda r: float(r["z_scan"]) >= Z_TH, 0.60)
    gates["G4b"] = _sep_lo(by_arm["W8_q4"], by_arm["N8_q4"], 1.50)
    gates["G4c"] = _prop_lo(
        by_arm["W8_q4"],
        lambda r: abs(float(r["f_scan"]) - float(r["r"])) <= LOCK_HALF_WIDTH,
        0.60,
    )

    # G4pa-b: Poisson W8p_q4
    w8p_tpr = _prop_lo(by_arm["W8p_q4"], lambda r: float(r["z_scan"]) >= Z_TH, 0.55)
    w8p_lck = _prop_lo(
        by_arm["W8p_q4"],
        lambda r: abs(float(r["f_scan"]) - float(r["r"])) <= LOCK_HALF_WIDTH,
        0.55,
    )
    gates["G4pa"] = {
        "tpr": w8p_tpr,
        "freq_lock": w8p_lck,
        "pass": bool(w8p_tpr["pass"] and w8p_lck["pass"]),
    }
    gates["G4pb"] = _sep_lo(by_arm["W8p_q4"], by_arm["N8_q4"], 1.30)

    # G5a-c: Deep sub-spacing W16_q4 (N=16384, 0.57 l_phys)
    gates["G5a"] = _prop_lo(
        by_arm["W16_q4"], lambda r: float(r["z_scan"]) >= Z_TH, 0.60
    )
    gates["G5b"] = _sep_lo(by_arm["W16_q4"], by_arm["N16_q4"], 1.80)
    w16_lck = _prop_lo(
        by_arm["W16_q4"],
        lambda r: abs(float(r["f_scan"]) - float(r["r"])) <= LOCK_HALF_WIDTH,
        0.60,
    )
    w16_q = student_mean_ci([abs(r["q_hat"] - r["q"]) for r in by_arm["W16_q4"]])
    gates["G5c"] = {
        "freq_lock": w16_lck,
        "q_abs_err": {
            **w16_q,
            "bound_hi": 0.12,
            "pass": bool(w16_q["ci95_hi"] <= 0.12),
        },
        "pass": bool(w16_lck["pass"] and w16_q["ci95_hi"] <= 0.12),
    }

    # G6: Sub-2 positive log-log scaling slope across W2, W4, W8, W16 (n=64)
    ladder = by_arm["W2_q4"] + by_arm["W4_q4"] + by_arm["W8_q4"] + by_arm["W16_q4"]
    sl_w = ols_slope_ci(
        [np.log(float(r["n_actual"])) for r in ladder],
        [np.log(float(r["z_scan"])) for r in ladder],
    )
    gates["G6"] = {**sl_w, "bound_lo": 0.20, "pass": bool(sl_w["ci95_lo"] >= 0.20)}

    # G7a-b: Standard weak-focusing W16_q1 (q=1.0, N=16384, 0.61 l_phys)
    w16q1_tpr = _prop_lo(by_arm["W16_q1"], lambda r: float(r["z_scan"]) >= Z_TH, 0.45)
    w16q1_lck = _prop_lo(
        by_arm["W16_q1"],
        lambda r: abs(float(r["f_scan"]) - float(r["r"])) <= LOCK_HALF_WIDTH,
        0.45,
    )
    gates["G7a"] = {
        "tpr": w16q1_tpr,
        "freq_lock": w16q1_lck,
        "pass": bool(w16q1_tpr["pass"] and w16q1_lck["pass"]),
    }
    gates["G7b"] = _sep_lo(by_arm["W16_q1"], by_arm["N16_q1"], 0.60)

    # G8: Brinkmann valley exponent gamma_valley >= 0.65 and chord viols >= 20
    v_rows = by_arm["V_valley_q4"]
    sl_val = ols_slope_ci(
        [np.log(float(r["n_actual"])) for r in v_rows],
        [-np.log(float(r["u_rms"])) for r in v_rows],
    )
    chord_k = sum(1 for r in v_rows if int(r["v_mid_chord"]) >= 20)
    gates["G8"] = {
        "gamma_valley": {
            **sl_val,
            "bound_lo": 0.65,
            "pass": bool(sl_val["ci95_lo"] >= 0.65),
        },
        "chord_nonconvex_k": chord_k,
        "chord_n": len(v_rows),
        "pass": bool(sl_val["ci95_lo"] >= 0.65 and chord_k == len(v_rows) == 18),
    }

    arm_summaries = {}
    for arm, rows in by_arm.items():
        if rows[0]["kind"] == "spectral":
            arm_summaries[arm] = {
                "n": len(rows),
                "z_scan": student_mean_ci([r["z_scan"] for r in rows]),
                "z_mle": student_mean_ci([r["z_mle"] for r in rows]),
                "detected_k": sum(1 for r in rows if float(r["z_scan"]) >= Z_TH),
                "freq_locked_k": sum(
                    1
                    for r in rows
                    if abs(float(r["f_scan"]) - float(r["r"])) <= LOCK_HALF_WIDTH
                ),
                "zero_viols_k": sum(1 for r in rows if int(r["viols"]) == 0),
                "q_abs_err": student_mean_ci([abs(r["q_hat"] - r["q"]) for r in rows]),
                "q_signed_err": student_mean_ci([r["q_hat"] - r["q"] for r in rows]),
            }
        else:
            arm_summaries[arm] = {
                "n": len(rows),
                "u_rms": student_mean_ci([r["u_rms"] for r in rows]),
                "local_rms": student_mean_ci([r["local_rms"] for r in rows]),
                "r2_deg3": student_mean_ci([r["r2_deg3"] for r in rows]),
                "min_chord_viols": int(min(r["v_mid_chord"] for r in rows)),
            }

    all_pass = all(g["pass"] for g in gates.values())
    return {
        "verdict": "CONFIRMED" if all_pass else "MIXED_OR_FAIL",
        "gates": gates,
        "arm_summaries": arm_summaries,
    }


def run_preflight(frozen_dir: Path) -> Path:
    """Verify clean checkout P4, seed disjointness, GPU, and write freeze_manifest."""
    import cupy as cp

    check_seed_freshness()
    sha, status = git_head_and_status()
    if status:
        raise SystemExit(f"Refusing preflight on dirty worktree:\n{status}")
    if cp.cuda.runtime.getDeviceCount() < 1:
        raise SystemExit("CUDA GPU device required for S4 preflight")
    dev = cp.cuda.runtime.getDeviceProperties(0)["name"].decode("utf-8", "replace")
    digests = source_digests()
    jobs = build_jobs()
    manifest = {
        "prereg_doc": "docs/prereg/subspacing_s4_confirmatory.md",
        "preflight_code_version": sha,
        "gpu_device": dev,
        "z_th": Z_TH,
        "lock_half_width": LOCK_HALF_WIDTH,
        "frequencies": FREQUENCIES.tolist(),
        "total_runs": len(jobs),
        "seed_blocks": [
            {"label": lb, "lo": lo, "hi": hi} for lb, lo, hi in SEED_BLOCKS
        ],
        "source_sha256": digests,
    }
    manifest_bytes = json.dumps(manifest, indent=2, sort_keys=True).encode("utf-8")
    manifest["manifest_sha256"] = hashlib.sha256(manifest_bytes).hexdigest()

    frozen_dir.mkdir(parents=True, exist_ok=True)
    out = frozen_dir / "freeze_manifest.json"
    out.write_text(json.dumps(manifest, indent=2), encoding="utf-8", newline="\n")
    print(f"Wrote S4 freeze manifest for HEAD={sha[:7]} to {out}")
    return out


def run_campaign(frozen_dir: Path, ckpt_path: Path) -> Path:
    """Execute full held-out S4 campaign on clean frozen commit F4."""
    import cupy as cp

    check_seed_freshness()
    sha, status = git_head_and_status()
    if status:
        raise SystemExit(f"Refusing campaign on dirty worktree:\n{status}")
    manifest_path = frozen_dir / "freeze_manifest.json"
    if not manifest_path.exists():
        raise SystemExit(f"Missing freeze manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest["source_sha256"] != source_digests():
        raise SystemExit("Frozen source SHA-256 mismatch; code changed after preflight")
    res_path = frozen_dir / "results.json"
    if res_path.exists():
        raise SystemExit(f"Refusing to overwrite existing confirmatory {res_path}")

    p_sha = manifest["preflight_code_version"]
    anc = subprocess.run(["git", "merge-base", "--is-ancestor", p_sha, sha], cwd=ROOT)
    if anc.returncode != 0:
        raise SystemExit(f"Preflight commit {p_sha} is not an ancestor of {sha}")

    jobs = build_jobs()
    runs_by_key: dict[tuple[str, int], dict] = {}
    if ckpt_path.exists():
        saved = json.loads(ckpt_path.read_text(encoding="utf-8"))
        for row in saved.get("runs", []):
            runs_by_key[(row["arm"], int(row["seed"]))] = row
        print(f"Resuming S4 from checkpoint with {len(runs_by_key)}/{len(jobs)} done")

    ckpt_path.parent.mkdir(parents=True, exist_ok=True)
    t_all = time.perf_counter()
    for idx, job in enumerate(jobs):
        key = (job["arm"], int(job["seed"]))
        if key in runs_by_key:
            continue
        row = (
            _run_spectral_one(job)
            if job["kind"] == "spectral"
            else _run_valley_one(job)
        )
        runs_by_key[key] = row
        ordered = [
            runs_by_key[(j["arm"], int(j["seed"]))]
            for j in jobs
            if (j["arm"], int(j["seed"])) in runs_by_key
        ]
        tmp = ckpt_path.with_suffix(".tmp")
        tmp.write_text(json.dumps({"runs": ordered}, indent=2), encoding="utf-8")
        tmp.replace(ckpt_path)

        if row["kind"] == "spectral":
            print(
                f"[{idx + 1:3d}/{len(jobs)} {row['arm']:10s} s={row['seed']}] "
                f"v={row['viols']} Z={row['z_scan']:.2f}@{row['f_scan']:.0f} "
                f"(MLE={row['z_mle']:.2f}@{row['f_mle']:.0f}) "
                f"qh={row['q_hat']:.3f} dt={row['total_seconds']:.1f}s",
                flush=True,
            )
        else:
            print(
                f"[{idx + 1:3d}/{len(jobs)} {row['arm']:10s} s={row['seed']}] "
                f"N={row['n_actual']:4d} v={row['viols']} u_rms={row['u_rms']:.2e} "
                f"chord_v={row['v_mid_chord']} dt={row['total_seconds']:.1f}s",
                flush=True,
            )

    ordered_runs = [runs_by_key[(j["arm"], int(j["seed"]))] for j in jobs]
    summary = evaluate_gates(ordered_runs)
    dev = cp.cuda.runtime.getDeviceProperties(0)["name"].decode("utf-8", "replace")
    out = {
        "code_version": sha,
        "preflight_code_version": p_sha,
        "freeze_manifest_sha256": manifest["manifest_sha256"],
        "gpu_device": dev,
        "elapsed_seconds": time.perf_counter() - t_all,
        "summary": summary,
        "runs": ordered_runs,
    }
    res_path.write_text(json.dumps(out, indent=2), encoding="utf-8", newline="\n")
    print(f"Wrote S4 confirmatory results ({summary['verdict']}) to {res_path}")
    return res_path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mode", choices=("preflight", "campaign", "evaluate"), required=True
    )
    parser.add_argument("--frozen-dir", type=Path, default=DEFAULT_FROZEN_DIR)
    parser.add_argument("--ckpt", type=Path, default=DEFAULT_CKPT)
    args = parser.parse_args()

    if args.mode == "preflight":
        run_preflight(args.frozen_dir)
    elif args.mode == "campaign":
        run_campaign(args.frozen_dir, args.ckpt)
    else:
        data = json.loads((args.frozen_dir / "results.json").read_text("utf-8"))
        summary = evaluate_gates(data["runs"])
        print(
            json.dumps(
                {"verdict": summary["verdict"], "gates": summary["gates"]}, indent=2
            )
        )


if __name__ == "__main__":
    main()
