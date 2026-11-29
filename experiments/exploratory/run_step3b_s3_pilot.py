"""Exploratory Step 3b GPU pilot for S3 design under Neutral C1 Whittle loss.

Strictly exploratory seeds (786_000..786_999); combines with 782_000..784_999 pilot
measurements to size S3 gates pre-data without touching the reserved 53M decade.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "exploratory"))
sys.path.insert(0, str(ROOT / "experiments" / "positive_control"))

import intrinsic_weyl_joint as iwj  # noqa: E402
from subspacing_observer import observe  # noqa: E402
from subspacing_wave_sim import OrderOracle, WaveGeometry  # noqa: E402

FREQS = np.arange(24.0, 257.0, 4.0)
OUT_PATH = ROOT / "outputs" / "exploratory_step3b_s3_pilot.json"


def _run_spectral(arm: str, n: int, q: float, mode: str, r: float, seed: int) -> dict:
    import cupy as cp

    t0 = time.perf_counter()
    geom = WaveGeometry(q, mode, 1.0 / r, phi=0.37)
    pts = geom.sprinkle(n, np.random.default_rng(seed), "gpu")
    oracle = OrderOracle(geom, pts, "gpu")
    pilot_n = min(16384, n // 4)
    try:
        res = observe(
            oracle.query,
            np.arange(pilot_n),
            np.arange(n // 2, n),
            np.arange(pilot_n, n // 2),
            FREQS,
            q=None,
            count_query=oracle.counts,
            max_probes=65536,
        )
        return {
            "arm": arm,
            "kind": "subspacing",
            "n": n,
            "q": q,
            "mode": mode,
            "r": r,
            "seed": seed,
            "dt": time.perf_counter() - t0,
            "whitened_peak_z": float(res["whitened_peak_z"]),
            "whitened_peak_frequency": float(res["whitened_peak_frequency"]),
            "q_hat": float(res["q_hat"]),
            "q_abs_err": float(abs(res["q_hat"] - q)),
            "calibration_rms": float(res["calibration_rms"]),
            "c1_estimate": float(res["c1_estimate"]),
            "c2_steep_estimate": float(res["c2_steep_estimate"]),
            "shot_sd": float(res["shot_sd"]),
            "whittle_converged": bool(res["whittle_converged"]),
        }
    finally:
        del oracle, pts
        cp.get_default_memory_pool().free_all_blocks()


def _run_weyl(arm: str, q: float, r: float, n: int, seed: int) -> dict:
    import cupy as cp

    t0 = time.perf_counter()
    geom = WaveGeometry(q, "circular_wave", 1.0 / r, phi=0.37)
    sel_int = geom.sprinkle(2048, np.random.default_rng(seed + 10000), "cpu")
    sel_pts = np.vstack(([-0.5, 0.0, 0.0, 0.0], sel_int, [0.5, 1.0, 0.0, 0.0]))
    sel_ord = OrderOracle(geom, sel_pts, "cpu").query(
        np.arange(len(sel_pts)), np.arange(len(sel_pts))
    )[0]
    ids, mask = iwj.selection(sel_ord, design="two")
    lm = sel_pts[ids]
    pts = geom.sprinkle(n, np.random.default_rng(seed), "gpu")
    all_pts = np.vstack((lm, pts))
    oracle = OrderOracle(geom, all_pts, "gpu")
    try:
        d_lm, d_ev = np.arange(len(lm)), np.arange(len(lm), len(all_pts))
        counts = np.zeros((len(lm), len(lm)), dtype=np.float64)
        for s in range(0, n, 32768):
            sub = d_ev[s : s + 32768]
            fw, bw = oracle.query(d_lm, sub)
            counts += fw.astype(np.float64) @ bw.T.astype(np.float64)
        sym = np.where(sel_ord[np.ix_(ids, ids)], counts, 0.0)
        fit = iwj.fit_joint(sym + sym.T, clock_mask=mask, starts=1, model_order=5)
        amp = math.sqrt(q * (r**2 + 4.0 * q))
        ratio = float(
            math.sqrt(max(fit["electric_norm_squared"], 0.0)) / (math.sqrt(2.0) * amp)
        )
        return {
            "arm": arm,
            "kind": "weyl_jet",
            "n": n,
            "q": q,
            "mode": "circular_wave",
            "r": r,
            "seed": seed,
            "dt": time.perf_counter() - t0,
            "electric_ratio": ratio,
            "c_norm": float(np.linalg.norm(fit["coefficients"])),
            "optimizer_success": bool(fit["optimizer_success"]),
        }
    finally:
        del oracle, pts, all_pts
        cp.get_default_memory_pool().free_all_blocks()


def main():
    rows: list[dict] = []
    spectral_specs = [
        ("X_null_q1_23", 2**23, 1.0, "background", 48.0, 4, 786_000),
        ("X_q1_r32_23", 2**23, 1.0, "circular_wave", 32.0, 4, 786_100),
        ("X_q1_r48_23", 2**23, 1.0, "circular_wave", 48.0, 4, 786_200),
        ("M_warp_q4_23", 2**23, 4.0, "warped_background", 64.0, 2, 786_500),
        ("M_warp_q1_23", 2**23, 1.0, "warped_background", 48.0, 2, 786_510),
        ("W_r192_24", 2**24, 4.0, "circular_wave", 192.0, 2, 786_600),
    ]
    for arm, n, q, mode, r, cnt, bseed in spectral_specs:
        for i in range(cnt):
            rec = _run_spectral(arm, n, q, mode, r, bseed + i)
            rows.append(rec)
            print(
                f"[{arm} #{i} s={rec['seed']}] dt={rec['dt']:.1f}s "
                f"Z={rec['whitened_peak_z']:.3f}@{rec['whitened_peak_frequency']:.0f} "
                f"q={rec['q_hat']:.4f} conv={rec['whittle_converged']}",
                flush=True,
            )

    for arm, q, r, n, cnt, bseed in [
        ("X_weyl_q1_r2_23", 1.0, 2.0, 2**23, 4, 786_300),
        ("X_weyl_q1_r32_23", 1.0, 32.0, 2**23, 4, 786_400),
    ]:
        for i in range(cnt):
            rec = _run_weyl(arm, q, r, n, bseed + i)
            rows.append(rec)
            print(
                f"[{arm} #{i} s={rec['seed']}] dt={rec['dt']:.2f}s "
                f"ratio={rec['electric_ratio']:.4f}",
                flush=True,
            )

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps({"rows": rows}, indent=2), encoding="utf-8")
    print(f"Saved {len(rows)} pilot rows to {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
