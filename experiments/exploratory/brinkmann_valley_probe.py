"""Brinkmann co-moving triple-displacement curved-valley probe and G7 alignment.

Provides truth-side alignment diagnostics (strictly separated from the blind
observer module ``subspacing_cone_observer.py``) and minimal-displacement
projection onto the exact zero-violation (v = 0) causal realization space along
the cubic Schwarzian/Brinkmann Ricci-focusing soft mode.
"""

from __future__ import annotations

import time

import numpy as np
from scipy.optimize import least_squares, minimize
from subspacing_cone_observer import BlindConeObserver, apply_g7


def rosen_to_minkowski(pts_rosen: np.ndarray, q: float) -> np.ndarray:
    """Exact conformal map from background Rosen chart (u, v, y) to Minkowski."""
    u = pts_rosen[:, 0]
    v = pts_rosen[:, 1]
    y = pts_rosen[:, 2:]
    if q > 0.0:
        k = np.sqrt(q)
        m_u = np.tan(k * u) / k
        m_scale = 2.0 * np.tan(0.5 * k) / k
    else:
        m_u = u
        m_scale = 1.0
    a = (m_u + 0.5 * m_scale) / m_scale
    t = 0.5 * (a + v)
    z = 0.5 * (a - v)
    y_mink = y / np.sqrt(2.0 * m_scale)
    return np.column_stack((t, z, y_mink))


def interior_mask(pts: np.ndarray) -> np.ndarray:
    """Central diamond core mask avoiding boundary truncation."""
    t = pts[:, 0]
    r = np.linalg.norm(pts[:, 1:], axis=1)
    rad = np.minimum(t, 1.0 - t)
    return (t >= 0.20) & (t <= 0.80) & (r <= 0.70 * rad)


def align_so3(est: np.ndarray, truth: np.ndarray) -> tuple[np.ndarray, float, bool]:
    """Best O(3) spatial alignment fixing T."""
    best_err = np.inf
    best_pts = est
    best_ref = False
    for ref in (False, True):
        x = est.copy()
        if ref:
            x[:, 3] *= -1.0
        h_mat = x[:, 1:].T @ truth[:, 1:]
        u_mat, _, vt_mat = np.linalg.svd(h_mat)
        rot = vt_mat.T @ u_mat.T
        if np.linalg.det(rot) < 0:
            vt_mat[-1, :] *= -1.0
            rot = vt_mat.T @ u_mat.T
        aligned = np.column_stack((x[:, 0], x[:, 1:] @ rot.T))
        err = float(np.sqrt(np.mean(np.sum((aligned - truth) ** 2, axis=1))))
        if err < best_err:
            best_err = err
            best_pts = aligned
            best_ref = ref
    return best_pts, best_err, best_ref


def align_g7_interior(
    est: np.ndarray, truth: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Align ``est`` to ``truth`` modulo O(3) and tip-preserving conformal group G_7."""
    so3_pts, _, _ = align_so3(est, truth)
    n = len(truth)
    sub_idx = np.linspace(0, n - 1, min(n, 2048), dtype=int)
    fit1 = least_squares(
        lambda p: (
            apply_g7(so3_pts[sub_idx], p, reflect=False) - truth[sub_idx]
        ).ravel(),
        np.zeros(7),
        method="lm",
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12,
    )
    int_idx = np.flatnonzero(interior_mask(truth))
    fit_int = least_squares(
        lambda p: (
            apply_g7(so3_pts[int_idx], p, reflect=False) - truth[int_idx]
        ).ravel(),
        fit1.x,
        method="lm",
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12,
    )
    return apply_g7(so3_pts, fit_int.x, reflect=False), fit_int.x


def analyze_residual(truth: np.ndarray, aligned: np.ndarray) -> dict[str, float]:
    """Decompose interior u-residual into deg-3 polynomial drift + local jitter."""
    m = interior_mask(truth)
    xt = truth[m]
    xa = aligned[m]
    du = (xa[:, 0] + xa[:, 1]) - (xt[:, 0] + xt[:, 1])

    t, z, y1, y2 = xt[:, 0], xt[:, 1], xt[:, 2], xt[:, 3]
    cols = [np.ones_like(t)]
    coords = (t - 0.5, z, y1, y2)
    for c1 in coords:
        cols.append(c1)
    for i in range(4):
        for j in range(i, 4):
            cols.append(coords[i] * coords[j])
    for i in range(4):
        for j in range(i, 4):
            for k in range(j, 4):
                cols.append(coords[i] * coords[j] * coords[k])
    design = np.column_stack(cols)
    coef, *_ = np.linalg.lstsq(design, du, rcond=None)
    smooth = design @ coef
    loc = du - smooth

    u0 = (xt[:, 0] + xt[:, 1]) - 0.5
    b_mat = np.column_stack((np.ones_like(u0), u0, u0 * (1.0 - 4.0 * u0 * u0)))
    b_coef, *_ = np.linalg.lstsq(b_mat, du, rcond=None)

    u_rms = float(np.sqrt(np.mean(du * du)))
    smooth_rms = float(np.sqrt(np.mean(smooth * smooth)))
    local_rms = float(np.sqrt(np.mean(loc * loc)))
    r2_deg3 = float(np.sum(smooth * smooth) / max(np.sum(du * du), 1e-30))
    return {
        "u_rms": u_rms,
        "smooth_rms": smooth_rms,
        "local_rms": local_rms,
        "r2_deg3": r2_deg3,
        "a_eff": float(b_coef[2]),
    }


def brinkmann_push(
    pts: np.ndarray, amp: float, mode: str = "nonlinear"
) -> np.ndarray:
    """Apply co-moving Schwarzian/Brinkmann cubic soft mode to Minkowski coordinates."""
    t = pts[:, 0]
    z = pts[:, 1]
    y = pts[:, 2:]
    a = t + z
    b = t - z
    u0 = a - 0.5
    da = amp * u0 * (1.0 - 4.0 * u0 * u0)
    dap = amp * (1.0 - 12.0 * u0 * u0)
    dapp = -24.0 * amp * u0
    y2 = np.sum(y * y, axis=1)

    if mode == "da_only":
        a_new, b_new, y_new = a + da, b.copy(), y.copy()
    elif mode == "linear":
        a_new = a + da
        y_new = y * (1.0 + 0.5 * dap)[:, None]
        b_new = b + 0.5 * dapp * y2
    elif mode == "nonlinear":
        fp = np.maximum(1.0 + dap, 1e-6)
        a_new = a + da
        y_new = y * np.sqrt(fp)[:, None]
        b_new = b + 0.5 * (dapp / fp) * y2
    else:
        raise ValueError(f"Unknown Brinkmann mode: {mode}")

    return np.column_stack((0.5 * (a_new + b_new), 0.5 * (a_new - b_new), y_new))


def measure_brinkmann_valley_one(
    obs: BlindConeObserver,
    truth_mink: np.ndarray,
    amp: float = 0.25,
    mus: tuple[float, ...] = (1e-2, 1e-4, 1e-6, 0.0),
) -> dict[str, float | int]:
    """Push ``truth_mink`` along nonlinear Brinkmann soft mode and project to v = 0."""
    t0 = time.perf_counter()
    x_target = brinkmann_push(truth_mink, amp, mode="nonlinear")
    x0 = x_target.astype(np.float64).ravel()
    _, _, v_init = obs.hinge_val_grad(x0, margin=0.0, tip_weight=20.0)

    x = x0.copy()
    for idx, mu in enumerate(mus):
        is_last = idx == len(mus) - 1
        mit = 1200 if is_last else 350

        def obj(z, m=mu):
            h_val, h_grad, _ = obs.hinge_val_grad(z, margin=0.0, tip_weight=20.0)
            if m > 0.0:
                diff = z - x0
                return h_val + 0.5 * m * float(np.dot(diff, diff)), h_grad + m * diff
            return h_val, h_grad

        res = minimize(
            obj,
            x,
            jac=True,
            method="L-BFGS-B",
            options={
                "maxiter": mit,
                "ftol": 0.0 if is_last else 1e-15,
                "gtol": 1e-13,
                "maxcor": 40,
            },
        )
        x = res.x
        _, _, viols = obs.hinge_val_grad(x, margin=0.0, tip_weight=20.0)
        if is_last and viols > 0:
            res2 = minimize(
                lambda z: obs.hinge_val_grad(z, margin=0.0, tip_weight=20.0)[:2],
                x,
                jac=True,
                method="L-BFGS-B",
                options={"maxiter": 1500, "ftol": 0.0, "gtol": 1e-14, "maxcor": 50},
            )
            x = res2.x
            _, _, viols = obs.hinge_val_grad(x, margin=0.0, tip_weight=20.0)

    pts_proj = x.reshape(obs.n, 4)
    aligned, _ = align_g7_interior(pts_proj, truth_mink)
    mid = 0.5 * (truth_mink + aligned)
    _, _, v_mid = obs.hinge_val_grad(mid.ravel(), margin=0.0, tip_weight=20.0)
    st = analyze_residual(truth_mink, aligned)
    return {
        "v_init": int(v_init),
        "v_proj": int(viols),
        "v_mid_chord": int(v_mid),
        "u_rms": st["u_rms"],
        "smooth_rms": st["smooth_rms"],
        "local_rms": st["local_rms"],
        "r2_deg3": st["r2_deg3"],
        "a_eff": st["a_eff"],
        "elapsed": time.perf_counter() - t0,
    }
