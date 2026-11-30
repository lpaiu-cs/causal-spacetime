"""Hardened clean-room verifier for S4 confirmatory sub-2 cone-refinement results.

Verifies independently from raw S4 outputs:
  1. Git provenance (P4 <= F4 <= HEAD), freeze_manifest_sha256 parity, and digests.
  2. Strict seed disjointness and exact per-row binding to all 202 frozen jobs.
  3. Static AST blindness audit ensuring subspacing_cone_observer.py imports no
     generator, oracle, or truth-side coordinate symbols.
  4. Direct scipy.integrate.quad order oracle across ALL S4 geometries including
     standard waves, q=1 waves, warped_background, and sheared_background nulls.
  5. Full independent recomputation of all 20 two-sided 95% CI gates and GPU
     spot-check replays on Z_scan, q_hat, f_scan, viols, and valley u_rms.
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
    BlindConeObserver,
    bitpack_from_query,
    observe_cone,
)
from subspacing_wave_sim import OrderOracle, WaveGeometry  # noqa: E402

FORBIDDEN_OBSERVER_TOKENS = frozenset(
    {
        "subspacing_wave_sim",
        "WaveGeometry",
        "OrderOracle",
        "quad",
        "intrinsic_weyl",
        "rosen_to_minkowski",
    }
)
FROZEN_Z_TH = 3.75
FROZEN_LOCK_WIDTH = 4.0
FROZEN_FREQUENCIES = np.arange(36.0, 321.0, 2.0)
FROZEN_BLOCKS = [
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


def expected_job_specs() -> list[dict]:
    """Independently specify every frozen S4 job for per-row integrity checking."""
    specs: list[dict] = []
    for arm, n_val, q_val, mode, r_val, cnt, base in (
        ("N8_q4", 8192, 4.0, "background", 130.0, 18, 54_000_000),
        ("N16_q4", 16384, 4.0, "background", 190.0, 14, 54_100_000),
        ("M_warp_q4", 8192, 4.0, "warped_background", 130.0, 14, 54_200_000),
        ("M_shear_q4", 8192, 4.0, "sheared_background", 130.0, 14, 54_210_000),
        ("W2_q4", 2048, 4.0, "circular_wave", 62.0, 14, 54_300_000),
        ("W4_q4", 4096, 4.0, "circular_wave", 90.0, 16, 54_310_000),
        ("W8_q4", 8192, 4.0, "circular_wave", 130.0, 18, 54_320_000),
    ):
        for i in range(cnt):
            specs.append(
                dict(
                    arm=arm,
                    kind="spectral",
                    n=n_val,
                    q=q_val,
                    mode=mode,
                    r=r_val,
                    poisson=False,
                    seed=base + i,
                )
            )
    for i in range(16):
        specs.append(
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
    for arm, n_val, q_val, mode, r_val, cnt, base in (
        ("W16_q4", 16384, 4.0, "circular_wave", 190.0, 16, 54_340_000),
        ("N16_q1", 16384, 1.0, "background", 190.0, 22, 54_400_000),
        ("W16_q1", 16384, 1.0, "circular_wave", 190.0, 22, 54_410_000),
    ):
        for i in range(cnt):
            specs.append(
                dict(
                    arm=arm,
                    kind="spectral",
                    n=n_val,
                    q=q_val,
                    mode=mode,
                    r=r_val,
                    poisson=False,
                    seed=base + i,
                )
            )
    for idx_n, n_val in enumerate((2048, 4096, 8192)):
        for j in range(6):
            specs.append(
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
    return specs


def audit_observer_ast(observer_path: Path | None = None) -> dict:
    """Assert subspacing_cone_observer.py has zero truth/generator AST leaks."""
    path = observer_path or (
        ROOT / "experiments" / "exploratory" / "subspacing_cone_observer.py"
    )
    src = path.read_text(encoding="utf-8")
    if "importlib" in src or "__import__" in src:
        raise AssertionError("Dynamic import prohibited in blind observer")
    tree = ast.parse(src, filename=str(path))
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


def independent_rosen_order_check(seed: int = 54_300_000, n_pts: int = 40) -> dict:
    """Verify OrderOracle via direct scipy.integrate.quad across all S4 regimes."""
    mismatches = 0
    pairs_checked = 0
    max_abs_matrix_err = 0.0
    regimes = (
        (4.0, "circular_wave", 62.0),
        (4.0, "circular_wave", 90.0),
        (4.0, "circular_wave", 130.0),
        (4.0, "circular_wave", 190.0),
        (1.0, "circular_wave", 190.0),
        (4.0, "warped_background", 130.0),
        (4.0, "sheared_background", 130.0),
    )
    for idx_reg, (q, mode, r) in enumerate(regimes):
        lam = 1.0 / float(r)
        phi = 0.37
        geom = WaveGeometry(q, mode, lam, phi=phi)
        rng = np.random.default_rng(seed + idx_reg * 100)
        pts = geom.sprinkle(n_pts, rng, "cpu")
        oracle_fw = OrderOracle(geom, pts, "cpu").query(
            np.arange(n_pts), np.arange(n_pts)
        )[0]
        sq = math.sqrt(q)
        for i in range(n_pts):
            for j in range(i + 1, min(i + 4, n_pts)):
                for a_idx, b_idx in ((i, j), (j, i)):
                    p1, p2 = pts[a_idx], pts[b_idx]
                    u1, u2 = float(p1[0]), float(p2[0])
                    if u2 > u1:
                        if mode == "warped_background":
                            m_val = quad(
                                lambda w, rq=sq: 1.0
                                / (
                                    math.cos(rq * w)
                                    * (1.0 + 0.18 * w - 0.30 * (w * w - 1.0 / 12.0))
                                )
                                ** 2,
                                u1,
                                u2,
                                limit=500,
                                epsabs=1e-12,
                                epsrel=1e-12,
                            )[0]
                            re_val, im_val = 0.0, 0.0
                        elif mode == "sheared_background":
                            m_val = quad(
                                lambda w, rq=sq: (
                                    math.cosh(2.0 * (0.08 * w + 0.03 * w * w))
                                    / (math.cos(rq * w) ** 2)
                                ),
                                u1,
                                u2,
                                limit=500,
                                epsabs=1e-12,
                                epsrel=1e-12,
                            )[0]
                            sh_int = quad(
                                lambda w, rq=sq: (
                                    math.sinh(2.0 * (0.08 * w + 0.03 * w * w))
                                    / (math.cos(rq * w) ** 2)
                                ),
                                u1,
                                u2,
                                limit=500,
                                epsabs=1e-12,
                                epsrel=1e-12,
                            )[0]
                            re_val = sh_int * math.cos(2.0 * 0.42)
                            im_val = sh_int * math.sin(2.0 * 0.42)
                        else:
                            m_val = (math.tan(sq * u2) - math.tan(sq * u1)) / sq
                            t_fac = (
                                2.0
                                * lam
                                * sq
                                / math.sqrt(1.0 + 4.0 * q * lam * lam)
                                if mode == "circular_wave"
                                else 0.0
                            )
                            c_int = quad(
                                lambda w, rq=sq, rr=r, ph=phi: (
                                    math.cos(rr * w + ph) / (math.cos(rq * w) ** 2)
                                ),
                                u1,
                                u2,
                                limit=500,
                                epsabs=1e-12,
                                epsrel=1e-12,
                            )[0]
                            s_int = quad(
                                lambda w, rq=sq, rr=r, ph=phi: (
                                    math.sin(rr * w + ph) / (math.cos(rq * w) ** 2)
                                ),
                                u1,
                                u2,
                                limit=500,
                                epsabs=1e-12,
                                epsrel=1e-12,
                            )[0]
                            re_val = t_fac * c_int
                            im_val = t_fac * s_int

                        k_quad = np.array(
                            [[m_val - re_val, -im_val], [-im_val, m_val + re_val]]
                        )
                        max_abs_matrix_err = max(
                            max_abs_matrix_err,
                            float(np.max(np.abs(k_quad - geom.matrix(u1, u2)))),
                        )
                        dv = float(p2[1] - p1[1])
                        dx = float(p2[2] - p1[2])
                        dy = float(p2[3] - p1[3])
                        det = m_val * m_val - re_val * re_val - im_val * im_val
                        num = (
                            (m_val + re_val) * dx * dx
                            + 2.0 * im_val * dx * dy
                            + (m_val - re_val) * dy * dy
                        )
                        pred = (dv - num / (2.0 * det)) >= 0.0
                    else:
                        pred = False
                    if bool(oracle_fw[a_idx, b_idx]) != bool(pred):
                        mismatches += 1
                    pairs_checked += 1

    if mismatches != 0 or max_abs_matrix_err > 1e-10:
        raise AssertionError(
            f"Quad oracle failed: mismatches={mismatches}, err={max_abs_matrix_err}"
        )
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
    den = 1.0 + z * z / n
    ctr = (p + z * z / (2.0 * n)) / den
    rad = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / den
    return max(0.0, ctr - rad), min(1.0, ctr + rad)


def _t_ci(vals) -> tuple[float, float, float]:
    arr = np.asarray(vals, dtype=float)
    m = float(np.mean(arr))
    se = float(np.std(arr, ddof=1) / math.sqrt(len(arr)))
    c = float(student_t.ppf(0.975, df=len(arr) - 1))
    return m, m - c * se, m + c * se


def _welch_ci(a_vals, b_vals) -> tuple[float, float, float]:
    a = np.asarray(a_vals, dtype=float)
    b = np.asarray(b_vals, dtype=float)
    va = float(np.var(a, ddof=1)) / len(a)
    vb = float(np.var(b, ddof=1)) / len(b)
    se = math.sqrt(va + vb)
    d = float(np.mean(a) - np.mean(b))
    if se == 0.0:
        return d, d, d
    df = (va + vb) ** 2 / (va**2 / (len(a) - 1) + vb**2 / (len(b) - 1))
    c = float(student_t.ppf(0.975, df=df))
    return d, d - c * se, d + c * se


def _ols_ci(x_vals, y_vals) -> tuple[float, float, float]:
    x = np.asarray(x_vals, dtype=float)
    y = np.asarray(y_vals, dtype=float)
    xc = x - float(np.mean(x))
    yc = y - float(np.mean(y))
    sxx = float(np.sum(xc * xc))
    b1 = float(np.sum(xc * yc) / sxx)
    res = yc - b1 * xc
    se = math.sqrt(float(np.sum(res * res)) / ((len(x) - 2) * sxx))
    c = float(student_t.ppf(0.975, df=len(x) - 2))
    return b1, b1 - c * se, b1 + c * se


def recompute_and_verify_gates(results: dict, check_job_binding: bool = True) -> dict:
    """Independently recompute all 20 S4 gates and check per-row binding."""
    runs = results["runs"]
    if check_job_binding:
        specs = expected_job_specs()
        if len(runs) != len(specs):
            raise AssertionError(f"Expected {len(specs)} runs, got {len(runs)}")
        for r, s in zip(runs, specs, strict=True):
            for k in ("arm", "kind", "n", "q", "mode", "r", "poisson", "seed"):
                if r.get(k) != s[k]:
                    raise AssertionError(f"Row binding mismatch on {k}: {r} vs {s}")
            if s["kind"] == "spectral":
                if bool(r["detected"]) != (float(r["z_scan"]) >= FROZEN_Z_TH):
                    raise AssertionError(f"detected flag mismatch in {r['arm']}")
                if bool(r["freq_locked"]) != (
                    abs(float(r["f_scan"]) - float(r["r"])) <= FROZEN_LOCK_WIDTH
                ):
                    raise AssertionError(f"freq_locked flag mismatch in {r['arm']}")

    by_arm: dict[str, list[dict]] = {}
    for r in runs:
        by_arm.setdefault(r["arm"], []).append(r)

    checks: dict[str, bool] = {}
    emb = [r for r in runs if r["arm"] != "M_shear_q4"]
    checks["G0"] = len(emb) == 188 and all(
        int(r["viols"]) == 0
        and min(float(r["tip_min"][0]), float(r["tip_min"][1])) > 0.0
        for r in emb
    )

    std_n4 = by_arm["N8_q4"] + by_arm["N16_q4"]
    curv_n4 = by_arm["M_warp_q4"] + by_arm["M_shear_q4"]
    n1 = by_arm["N16_q1"]

    checks["G1"] = (
        _wilson(sum(float(r["z_scan"]) >= FROZEN_Z_TH for r in std_n4), len(std_n4))[1]
        <= 0.21
    )
    checks["G1m"] = (
        _wilson(sum(float(r["z_scan"]) >= FROZEN_Z_TH for r in curv_n4), len(curv_n4))[
            1
        ]
        <= 0.24
    )
    checks["G1q"] = (
        _wilson(sum(float(r["z_scan"]) >= FROZEN_Z_TH for r in n1), len(n1))[1] <= 0.30
    )
    checks["G2a"] = _t_ci([abs(r["q_hat"] - r["q"]) for r in std_n4])[2] <= 0.20
    checks["G2b"] = _t_ci([abs(r["q_hat"] - r["q"]) for r in n1])[2] <= 0.20

    checks["G3a"] = (
        _wilson(
            sum(
                abs(float(r["f_scan"]) - float(r["r"])) <= FROZEN_LOCK_WIDTH
                for r in by_arm["W4_q4"]
            ),
            len(by_arm["W4_q4"]),
        )[0]
        >= 0.55
    )
    checks["G3b"] = (
        _welch_ci(
            [r["z_scan"] for r in by_arm["W4_q4"]],
            [r["z_scan"] for r in by_arm["N8_q4"]],
        )[1]
        >= 0.45
    )

    checks["G4a"] = (
        _wilson(
            sum(float(r["z_scan"]) >= FROZEN_Z_TH for r in by_arm["W8_q4"]),
            len(by_arm["W8_q4"]),
        )[0]
        >= 0.60
    )
    checks["G4b"] = (
        _welch_ci(
            [r["z_scan"] for r in by_arm["W8_q4"]],
            [r["z_scan"] for r in by_arm["N8_q4"]],
        )[1]
        >= 1.50
    )
    checks["G4c"] = (
        _wilson(
            sum(
                abs(float(r["f_scan"]) - float(r["r"])) <= FROZEN_LOCK_WIDTH
                for r in by_arm["W8_q4"]
            ),
            len(by_arm["W8_q4"]),
        )[0]
        >= 0.60
    )

    w8p = by_arm["W8p_q4"]
    checks["G4pa"] = (
        _wilson(sum(float(r["z_scan"]) >= FROZEN_Z_TH for r in w8p), len(w8p))[0]
        >= 0.55
        and _wilson(
            sum(
                abs(float(r["f_scan"]) - float(r["r"])) <= FROZEN_LOCK_WIDTH
                for r in w8p
            ),
            len(w8p),
        )[0]
        >= 0.55
    )
    checks["G4pb"] = (
        _welch_ci(
            [r["z_scan"] for r in w8p], [r["z_scan"] for r in by_arm["N8_q4"]]
        )[1]
        >= 1.30
    )

    w16 = by_arm["W16_q4"]
    checks["G5a"] = (
        _wilson(sum(float(r["z_scan"]) >= FROZEN_Z_TH for r in w16), len(w16))[0]
        >= 0.60
    )
    checks["G5b"] = (
        _welch_ci(
            [r["z_scan"] for r in w16], [r["z_scan"] for r in by_arm["N16_q4"]]
        )[1]
        >= 1.80
    )
    checks["G5c"] = (
        _wilson(
            sum(
                abs(float(r["f_scan"]) - float(r["r"])) <= FROZEN_LOCK_WIDTH
                for r in w16
            ),
            len(w16),
        )[0]
        >= 0.60
        and _t_ci([abs(r["q_hat"] - r["q"]) for r in w16])[2] <= 0.12
    )

    lad = by_arm["W2_q4"] + by_arm["W4_q4"] + by_arm["W8_q4"] + by_arm["W16_q4"]
    checks["G6"] = (
        _ols_ci(
            [math.log(float(r["n_actual"])) for r in lad],
            [math.log(float(r["z_scan"])) for r in lad],
        )[1]
        >= 0.20
    )

    wq1 = by_arm["W16_q1"]
    checks["G7a"] = (
        _wilson(sum(float(r["z_scan"]) >= FROZEN_Z_TH for r in wq1), len(wq1))[0]
        >= 0.45
        and _wilson(
            sum(
                abs(float(r["f_scan"]) - float(r["r"])) <= FROZEN_LOCK_WIDTH
                for r in wq1
            ),
            len(wq1),
        )[0]
        >= 0.45
    )
    checks["G7b"] = (
        _welch_ci([r["z_scan"] for r in wq1], [r["z_scan"] for r in n1])[1] >= 0.60
    )

    vrows = by_arm["V_valley_q4"]
    checks["G8"] = (
        _ols_ci(
            [math.log(float(r["n_actual"])) for r in vrows],
            [-math.log(float(r["u_rms"])) for r in vrows],
        )[1]
        >= 0.65
        and len(vrows) == 18
        and all(int(r["v_mid_chord"]) >= 20 for r in vrows)
    )

    recorded = results["summary"]["gates"]
    disagreements = [
        g for g, ok in checks.items() if bool(recorded[g]["pass"]) != bool(ok)
    ]
    if disagreements:
        raise AssertionError(f"S4 gate disagreements: {disagreements}")
    expected_verdict = "CONFIRMED" if all(checks.values()) else "MIXED_OR_FAIL"
    if results["summary"]["verdict"] != expected_verdict:
        raise AssertionError("Summary verdict disagrees with S4 recomputation")
    return {"verdict": expected_verdict, "checks": checks, "disagreements": []}


def blind_spot_check_runs(results: dict) -> list[dict]:
    """Re-execute representative runs on GPU and verify deterministic parity."""
    import cupy as cp

    target_arms = ("W2_q4", "W4_q4", "W8_q4", "M_warp_q4", "V_valley_q4")
    picked: dict[str, dict] = {}
    for row in results["runs"]:
        if row["arm"] in target_arms and row["arm"] not in picked:
            picked[row["arm"]] = row

    replays = []
    for arm, rec in picked.items():
        seed = int(rec["seed"])
        rng = np.random.default_rng(seed)
        if rec["kind"] == "spectral":
            n_draw = (
                int(rng.poisson(rec["n"])) if rec["poisson"] else int(rec["n"])
            )
            phi = (
                float(
                    np.random.default_rng(int(rec["phi_seed"])).uniform(
                        0.0, 2.0 * np.pi
                    )
                )
                if rec["poisson"]
                else float(rng.uniform(0.0, 2.0 * np.pi))
            )
            geom = WaveGeometry(rec["q"], rec["mode"], 1.0 / rec["r"], phi=phi)
            pts = geom.sprinkle(n_draw, rng, "gpu")
            oracle = OrderOracle(geom, pts, "gpu")
            res = observe_cone(
                oracle.query,
                n_draw,
                obs_seed=seed + 5000,
                frequencies=FROZEN_FREQUENCIES,
            )
            del oracle, pts
            cp.get_default_memory_pool().free_all_blocks()
            dz = abs(float(res["z_scan"]) - float(rec["z_scan"]))
            dq = abs(float(res["q_hat"]) - float(rec["q_hat"]))
            dfreq = abs(float(res["f_scan"]) - float(rec["f_scan"]))
            dv = abs(int(res["viols"]) - int(rec["viols"]))
            if max(dz, dq, dfreq, dv) > 1e-10:
                raise AssertionError(
                    f"Replay mismatch in {arm}: dz={dz}, dq={dq}, df={dfreq}, dv={dv}"
                )
            replays.append(
                {"arm": arm, "seed": seed, "dz": dz, "dq": dq, "dfreq": dfreq, "dv": dv}
            )
        else:
            geom = WaveGeometry(rec["q"], "background", 1.0 / rec["r"])
            pts_r = geom.sprinkle(int(rec["n"]), rng, "gpu")
            truth_mink = rosen_to_minkowski(pts_r, rec["q"])
            oracle = OrderOracle(geom, pts_r, "gpu")
            fb, bb = bitpack_from_query(oracle.query, int(rec["n"]))
            obs = BlindConeObserver(fb, bb, int(rec["n"]))
            vres = measure_brinkmann_valley_one(obs, truth_mink, amp=float(rec["amp"]))
            del oracle, fb, bb, obs
            cp.get_default_memory_pool().free_all_blocks()
            du = abs(float(vres["u_rms"]) - float(rec["u_rms"]))
            if du > 1e-10:
                raise AssertionError(f"Valley replay mismatch in {arm}: du={du}")
            replays.append({"arm": arm, "seed": seed, "du_rms": du})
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
        default=ROOT / "docs" / "prereg" / "frozen" / "subspacing_s4",
    )
    parser.add_argument("--skip-replay", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    spent = (
        P11_P13_SPENT_RANGES
        + (P12_ALLOCATION_DECADE,)
        + (
            ("Exploratory & scratch pilots (<1M)", 0, 999_999),
            ("P14 allocation decade", 40_000_000, 49_999_999),
            ("Confirmatory S1 campaign block", 51_000_000, 51_999_999),
            ("Confirmatory S2 campaign block", 52_000_000, 52_999_999),
            ("Confirmatory S3 campaign block", 53_000_000, 53_999_999),
        )
    )
    assert_windows_disjoint_and_fresh(
        list(FROZEN_BLOCKS), spent, 54_000_000, 54_999_999, "S4_check"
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
        "seed_freshness": "disjoint from S1-S3 (51M-53M), P11-P14, and <1M ranges",
        "ast_blindness": ast_res,
        "independent_quad_oracle": oracle_res,
        "recomputed_gates": gates_res,
        "spot_replays": replays,
    }
    out = args.frozen_dir / "audit_receipt.json"
    out.write_text(json.dumps(receipt, indent=2), encoding="utf-8", newline="\n")
    print(f"Independent S4 audit PASSED ({gates_res['verdict']}) -> {out}")


if __name__ == "__main__":
    main()
