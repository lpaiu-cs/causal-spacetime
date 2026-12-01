"""Post-R3 retrospective S3 Whittle convergence/KKT audit and spin-2 shear null probe.

Leaves frozen docs/prereg/frozen/subspacing_s3 artifacts untouched while:
1. Replaying all 163 frozen S3 subspacing runs where c1 > 0 or c2 == 0 under
   the fixed converged-only Whittle multi-start selector and KKT gradient norm;
2. Executing n=18 blind GPU controls on the new spin-2 non-oscillatory Weyl null
   geometry (mode='sheared_background', q=4, N=2^22, exploratory seeds 787_000..787_017)
   plus independent scipy.integrate.quad order/matrix verification.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "exploratory"))
sys.path.insert(0, str(ROOT / "experiments" / "positive_control"))
sys.path.insert(0, str(ROOT / "experiments"))

from subspacing_observer import observe  # noqa: E402
from subspacing_s3_confirmatory import (  # noqa: E402
    FREQUENCIES,
    LOCK_HALF_WIDTH,
    MAX_PROBES,
    PILOT_CAP,
    Z_TH,
    student_mean_ci,
    wilson_ci,
)
from subspacing_wave_sim import OrderOracle, WaveGeometry  # noqa: E402

FROZEN_S3_RESULTS = ROOT / "docs/prereg/frozen/subspacing_s3/results.json"
DEFAULT_OUT = ROOT / "docs/paper/subspacing_wave/data/s3_whittle_and_shear_audit.json"
DEFAULT_CKPT = ROOT / "outputs/audit_s3_post_fixes_ckpt.json"

SHEAR_SEEDS = tuple(range(787_000, 787_018))


def _save_ckpt(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2), encoding="utf-8", newline="\n")
    tmp.replace(path)


def _run_observe_gpu(
    seed: int, n_base: int, q: float, mode: str, r: float, phi: float, poisson: bool
) -> tuple[dict, int, float, float]:
    import cupy as cp

    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)
    n_draw = int(rng.poisson(n_base)) if poisson else int(n_base)
    geom = WaveGeometry(q, mode, 1.0 / r, phi=phi)
    pts = geom.sprinkle(n_draw, rng, "gpu")
    oracle = OrderOracle(geom, pts, "gpu")

    pilot_n = min(PILOT_CAP, n_draw // 4)
    pilot = np.arange(pilot_n)
    probes = np.arange(pilot_n, n_draw // 2)
    references = np.arange(n_draw // 2, n_draw)
    cache: dict[tuple[bytes, ...], np.ndarray] = {}

    def counts(refs, at, early=(), late=(), _oracle=oracle):
        key = tuple(
            hashlib.blake2b(
                np.asarray(g, dtype=np.int64).tobytes(), digest_size=16
            ).digest()
            for g in (refs, at, early, late)
        )
        if key not in cache:
            cache[key] = _oracle.counts(refs, at, early, late)
        return cache[key]

    try:
        res = observe(
            oracle.query,
            pilot,
            references,
            probes,
            FREQUENCIES,
            q=None,
            count_query=counts,
            max_probes=MAX_PROBES,
        )
        return res, n_draw, float(geom.volume), time.perf_counter() - t0
    finally:
        del oracle, pts
        cp.get_default_memory_pool().free_all_blocks()


def verify_sheared_geometry() -> dict:
    """Verify NEC, nonzero Weyl shear, and quad/GPU parity on sheared_background."""
    geom = WaveGeometry(4.0, "sheared_background", 1.0 / 64.0)
    grid = np.linspace(-0.5, 0.5, 501)
    s1, s2, theta0 = geom.shear
    beta_p = s1 + 2.0 * s2 * grid
    beta_pp = np.full_like(grid, 2.0 * s2)
    r_uu = 2.0 * (geom.q - beta_p**2)
    weyl_tidal = 2.0 * (beta_pp - 2.0 * geom.k * np.tan(geom.k * grid) * beta_p)

    rot = np.array(
        [[np.cos(theta0), -np.sin(theta0)], [np.sin(theta0), np.cos(theta0)]]
    )
    mat_errs = []
    for u1, u2 in ((-0.41, 0.19), (-0.12, 0.44)):
        got = geom.matrix(u1, u2)
        exp = np.zeros((2, 2))
        for i in range(2):
            for j in range(2):

                def entry(w, ii=i, jj=j):
                    bw = float(s1 * w + s2 * w * w)
                    ginv = (
                        rot
                        @ np.diag([np.exp(-2.0 * bw), np.exp(2.0 * bw)])
                        @ rot.T
                        / (np.cos(geom.k * w) ** 2)
                    )
                    return float(ginv[ii, jj])

                exp[i, j] = quad(entry, u1, u2, epsabs=1e-12, epsrel=1e-12)[0]
        mat_errs.append(float(np.max(np.abs(got - exp))))

    import cupy as cp

    pts = geom.sprinkle(512, np.random.default_rng(787_200), "gpu")
    oracle_gpu = OrderOracle(geom, pts, "gpu")
    fw_gpu, _ = oracle_gpu.query(np.arange(32), np.arange(32, 64))
    del oracle_gpu
    cp.get_default_memory_pool().free_all_blocks()

    discrepancies = 0
    for i in range(32):
        u1, v1, y1 = float(pts[i, 0]), float(pts[i, 1]), pts[i, 2:]
        u2, v2, y2 = float(pts[32 + i, 0]), float(pts[32 + i, 1]), pts[32 + i, 2:]
        if u2 > u1:
            mat = np.zeros((2, 2))
            for a in range(2):
                for b in range(2):

                    def ent(w, ii=a, jj=b):
                        bw = float(s1 * w + s2 * w * w)
                        ginv = (
                            rot
                            @ np.diag([np.exp(-2.0 * bw), np.exp(2.0 * bw)])
                            @ rot.T
                            / (np.cos(geom.k * w) ** 2)
                        )
                        return float(ginv[ii, jj])

                    mat[a, b] = quad(ent, u1, u2, epsabs=1e-12, epsrel=1e-12)[0]
            dy = y2 - y1
            expected = bool((v2 - v1) >= 0.5 * float(dy @ np.linalg.inv(mat) @ dy))
        else:
            expected = False
        if bool(fw_gpu[i, i]) != expected:
            discrepancies += 1

    return {
        "q": geom.q,
        "shear_params": list(geom.shear),
        "physical_volume": float(geom.volume),
        "lphys_at_2p22": float((geom.volume / (2**22)) ** 0.25),
        "nec_R_uu_min": float(np.min(r_uu)),
        "nec_R_uu_max": float(np.max(r_uu)),
        "weyl_tidal_abs_min": float(np.min(np.abs(weyl_tidal))),
        "weyl_tidal_abs_max": float(np.max(np.abs(weyl_tidal))),
        "quad_matrix_max_err": float(max(mat_errs)),
        "quad_order_discrepancies": int(discrepancies),
        "quad_order_checked": 32,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--ckpt", type=Path, default=DEFAULT_CKPT)
    args = parser.parse_args()

    s3 = json.loads(FROZEN_S3_RESULTS.read_text(encoding="utf-8"))
    sub_runs = [r for r in s3["runs"] if r["kind"] == "subspacing"]
    c1_zero = sum(1 for r in sub_runs if r["c1_estimate"] == 0.0)
    c2_zero = sum(1 for r in sub_runs if r["c2_steep_estimate"] == 0.0)
    both_pos = sum(
        1 for r in sub_runs if r["c1_estimate"] > 0.0 and r["c2_steep_estimate"] > 0.0
    )
    audit_targets = [
        r
        for r in sub_runs
        if (r["c1_estimate"] > 0.0 and r["c2_steep_estimate"] > 0.0)
        or r["c2_steep_estimate"] == 0.0
    ]

    state: dict = {"whittle": {}, "shear": {}}
    if args.ckpt.exists():
        state = json.loads(args.ckpt.read_text(encoding="utf-8"))

    t_start = time.perf_counter()
    shear_geom = verify_sheared_geometry()

    for idx, rec in enumerate(audit_targets):
        key = str(rec["seed"])
        if key in state["whittle"]:
            continue
        res, n_draw, _, elapsed = _run_observe_gpu(
            rec["seed"],
            rec["n"],
            rec["q"],
            rec["mode"],
            rec["r"],
            rec["phi"],
            rec["poisson"],
        )
        if n_draw != rec["n_actual"]:
            raise AssertionError(
                f"n_actual mismatch on {rec['arm']} {rec['seed']}: "
                f"{n_draw} != {rec['n_actual']}"
            )
        new_z = float(res["whitened_peak_z"])
        new_freq = float(res["whitened_peak_frequency"])
        new_q = float(res["q_hat"])
        new_c1 = float(res["c1_estimate"])
        new_c2 = float(res["c2_steep_estimate"])
        new_conv = bool(res["whittle_converged"])
        is_wave = rec["mode"] == "circular_wave"
        state["whittle"][key] = {
            "arm": rec["arm"],
            "seed": rec["seed"],
            "n_actual": n_draw,
            "mode": rec["mode"],
            "elapsed": elapsed,
            "old_z": float(rec["whitened_peak_z"]),
            "new_z": new_z,
            "old_freq": float(rec["whitened_peak_frequency"]),
            "new_freq": new_freq,
            "old_q_hat": float(rec["q_hat"]),
            "new_q_hat": new_q,
            "old_c1": float(rec["c1_estimate"]),
            "new_c1": new_c1,
            "old_c2": float(rec["c2_steep_estimate"]),
            "new_c2": new_c2,
            "old_conv": bool(rec["whittle_converged"]),
            "new_conv": new_conv,
            "n_2d_ok": int(res["whittle_n_2d_ok"]),
            "grad_inf": float(res["whittle_selected_grad_inf"]),
            "dz": abs(new_z - float(rec["whitened_peak_z"])),
            "dc1": abs(new_c1 - float(rec["c1_estimate"])),
            "dc2": abs(new_c2 - float(rec["c2_steep_estimate"])),
            "dfreq": abs(new_freq - float(rec["whitened_peak_frequency"])),
            "dq": abs(new_q - float(rec["q_hat"])),
            "detected_changed": bool(new_z >= Z_TH) != bool(rec["detected"]),
            "locked_changed": (
                bool(abs(new_freq - rec["r"]) <= LOCK_HALF_WIDTH)
                != bool(rec["freq_locked"])
            )
            if is_wave
            else False,
            "conv_changed": new_conv != bool(rec["whittle_converged"]),
        }
        if (idx + 1) % 10 == 0 or idx + 1 == len(audit_targets):
            _save_ckpt(args.ckpt, state)
            print(
                f"[whittle {idx + 1}/{len(audit_targets)}] "
                f"{rec['arm']} s={rec['seed']} dz={state['whittle'][key]['dz']:.2e} "
                f"n2ok={res['whittle_n_2d_ok']} "
                f"grad={res['whittle_selected_grad_inf']:.2e}",
                flush=True,
            )

    for idx, seed in enumerate(SHEAR_SEEDS):
        key = str(seed)
        if key in state["shear"]:
            continue
        res, n_draw, vol, elapsed = _run_observe_gpu(
            seed, 2**22, 4.0, "sheared_background", 64.0, 0.37, False
        )
        pk_z = float(res["whitened_peak_z"])
        pk_f = float(res["whitened_peak_frequency"])
        q_hat = float(res["q_hat"])
        state["shear"][key] = {
            "arm": "M_shear_q4",
            "seed": seed,
            "n": n_draw,
            "q": 4.0,
            "mode": "sheared_background",
            "physical_volume": vol,
            "elapsed": elapsed,
            "whitened_peak_z": pk_z,
            "whitened_snr": float(res["whitened_snr"]),
            "whitened_peak_frequency": pk_f,
            "detected": bool(pk_z >= Z_TH),
            "low_freq_peak": bool(pk_f <= 32.0),
            "q_hat": q_hat,
            "q_signed_err": float(q_hat - 4.0),
            "q_abs_err": float(abs(q_hat - 4.0)),
            "calibration_rms": float(res["calibration_rms"]),
            "c1_estimate": float(res["c1_estimate"]),
            "c2_steep_estimate": float(res["c2_steep_estimate"]),
            "whittle_converged": bool(res["whittle_converged"]),
            "whittle_n_2d_ok": int(res["whittle_n_2d_ok"]),
            "whittle_selected_grad_inf": float(res["whittle_selected_grad_inf"]),
        }
        _save_ckpt(args.ckpt, state)
        print(
            f"[shear {idx + 1}/{len(SHEAR_SEEDS)}] "
            f"s={seed} Z={pk_z:.3f} f={pk_f:.0f} q_hat={q_hat:.4f}",
            flush=True,
        )

    _save_ckpt(args.ckpt, state)
    w_rows = [state["whittle"][str(r["seed"])] for r in audit_targets]
    s_rows = [state["shear"][str(s)] for s in SHEAR_SEEDS]

    det_k = sum(1 for r in s_rows if r["detected"])
    lf_k = sum(1 for r in s_rows if r["low_freq_peak"])
    out = {
        "scope": "Post-R3 Whittle convergence/KKT audit + spin-2 sheared_background",
        "frozen_s3_commit": s3["code_version"],
        "elapsed_seconds": time.perf_counter() - t_start,
        "whittle_audit": {
            "total_subspacing_runs": len(sub_runs),
            "c1_zero_count": c1_zero,
            "c2_zero_count": c2_zero,
            "both_positive_count": both_pos,
            "audited_count": len(w_rows),
            "new_converged_count": sum(1 for r in w_rows if r["new_conv"]),
            "conv_changed_seeds": [r["seed"] for r in w_rows if r["conv_changed"]],
            "detected_changed_seeds": [
                r["seed"] for r in w_rows if r["detected_changed"]
            ],
            "locked_changed_seeds": [r["seed"] for r in w_rows if r["locked_changed"]],
            "n_2d_ok_lt_4_count": sum(1 for r in w_rows if r["n_2d_ok"] < 4),
            "both_pos_n_2d_ok_lt_4_count": sum(
                1
                for r in w_rows
                if r["old_c1"] > 0 and r["old_c2"] > 0 and r["n_2d_ok"] < 4
            ),
            "min_n_2d_ok": min((r["n_2d_ok"] for r in w_rows), default=4),
            "both_pos_min_n_2d_ok": min(
                (r["n_2d_ok"] for r in w_rows if r["old_c1"] > 0 and r["old_c2"] > 0),
                default=4,
            ),
            "max_grad_inf": max(r["grad_inf"] for r in w_rows),
            "max_dz": max(r["dz"] for r in w_rows),
            "max_dc1": max(r["dc1"] for r in w_rows),
            "max_dc2": max(r["dc2"] for r in w_rows),
            "max_dfreq": max(r["dfreq"] for r in w_rows),
            "max_dq": max(r["dq"] for r in w_rows),
            "rows": w_rows,
        },
        "sheared_background_probe": {
            "geometry": shear_geom,
            "seed_range": [SHEAR_SEEDS[0], SHEAR_SEEDS[-1]],
            "summary": {
                "n": len(s_rows),
                "det_count": det_k,
                "det_rate": det_k / len(s_rows),
                "det_ci95": list(wilson_ci(det_k, len(s_rows))),
                "lf_count": lf_k,
                "whittle_converged_count": sum(
                    1 for r in s_rows if r["whittle_converged"]
                ),
                "min_n_2d_ok": min(r["whittle_n_2d_ok"] for r in s_rows),
                "max_grad_inf": max(r["whittle_selected_grad_inf"] for r in s_rows),
                "z_max": student_mean_ci([r["whitened_peak_z"] for r in s_rows]),
                "q_abs_err": student_mean_ci([r["q_abs_err"] for r in s_rows]),
                "q_signed_err": student_mean_ci([r["q_signed_err"] for r in s_rows]),
                "cal_rms": student_mean_ci([r["calibration_rms"] for r in s_rows]),
                "c1_mean": float(np.mean([r["c1_estimate"] for r in s_rows])),
                "c2_mean": float(np.mean([r["c2_steep_estimate"] for r in s_rows])),
            },
            "rows": s_rows,
        },
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2), encoding="utf-8", newline="\n")
    print(f"Audit complete -> {args.out}")


if __name__ == "__main__":
    main()
