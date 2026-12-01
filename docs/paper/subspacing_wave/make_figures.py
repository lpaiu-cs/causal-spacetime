"""Generate publication-quality vector figures Fig1.pdf--Fig4.pdf.

Reads frozen confirmatory JSON archives (S3 baseline and primary S4d 57M
results), verifying frozen decision constants (Z_th=3.75, lock tolerance +-4)
against the archive and computing plotted points and annotations from the JSON
data. Uses 152 mm two-panel vector layouts, >= 6.0 pt annotation / 7.5--9 pt
axis typography, panel labels a/b, and colorblind-safe Okabe-Ito-derived encodings.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import t as student_t  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]

S3_RES = ROOT / "docs/prereg/frozen/subspacing_s3/results.json"
S4D_RES = ROOT / "docs/prereg/frozen/subspacing_s4d/results.json"

BLUE = "#0072B2"
TEAL = "#009E73"
AMBER = "#D55E00"
GOLD = "#E69F00"
PURPLE = "#7E57C2"
SLATE = "#64748B"
INK = "#111827"
AXIS = "#94A3B8"
GRID = "#E2E8F0"
SHADE = "#F1F5F9"

FIG_W = 5.98  # 152 mm
Z_TH = 3.75
LOCK_TOL = 4.0


def _setup_rc() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": AXIS,
            "axes.linewidth": 0.8,
            "xtick.color": INK,
            "ytick.color": INK,
            "text.color": INK,
        }
    )


def _style(ax, letter: str, xlabel: str, ylabel: str, xlog=False, ylog=False) -> None:
    if xlog:
        ax.set_xscale("log")
    if ylog:
        ax.set_yscale("log")
    ax.text(
        -0.11,
        1.03,
        letter,
        transform=ax.transAxes,
        fontsize=11,
        fontweight="bold",
        va="bottom",
        ha="left",
        color=INK,
    )
    ax.set_xlabel(xlabel, fontsize=8.4, color=INK)
    ax.set_ylabel(ylabel, fontsize=8.4, color=INK)
    ax.grid(True, which="major", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=7.7, length=3.2, width=0.7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _load_s4d() -> tuple[dict, dict[str, list[dict]]]:
    s4d = json.loads(S4D_RES.read_text(encoding="utf-8"))
    by_arm: dict[str, list[dict]] = {}
    for row in s4d["runs"]:
        by_arm.setdefault(row["arm"], []).append(row)
        if row.get("kind") == "spectral":
            if bool(row["detected"]) != (float(row["z_scan"]) >= Z_TH):
                raise AssertionError(
                    f"Z_TH={Z_TH} mismatch on {row['arm']} seed {row['seed']}"
                )
            if float(row.get("r", 0.0)) > 0.0 and "freq_locked" in row:
                exp_lk = abs(float(row["f_scan"]) - float(row["r"])) <= LOCK_TOL
                if bool(row["freq_locked"]) != exp_lk:
                    raise AssertionError(
                        f"LOCK_TOL={LOCK_TOL} mismatch on {row['arm']} "
                        f"seed {row['seed']}"
                    )
    return s4d, by_arm


def _save(fig, name: str, preview_dir: Path | None) -> None:
    fig.savefig(HERE / f"{name}.pdf", metadata={"CreationDate": None})
    if preview_dir is not None:
        preview_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview_dir / f"{name}.png", dpi=220)
    plt.close(fig)


def make_fig1(preview_dir: Path | None = None) -> None:
    """Fig. 1: Sub-discreteness landscape and Brinkmann curved-valley scaling."""
    s4d, by_arm = _load_s4d()
    s3 = json.loads(S3_RES.read_text(encoding="utf-8"))
    s3_by_arm: dict[str, list[dict]] = {}
    for row in s3["runs"]:
        s3_by_arm.setdefault(row["arm"], []).append(row)

    _setup_rc()
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(FIG_W, 3.00), constrained_layout=True
    )

    # Panel a: Full rest-frame cycle lambda_rest / l_phys vs N
    _style(
        ax_a,
        "a",
        "sprinkled events $N$",
        "full rest-frame cycle $\\lambda_{\\mathrm{rest}} / \\ell_{\\mathrm{phys}}$",
        xlog=True,
        ylog=True,
    )
    s3_ns, s3_lams, s3_vphys = [], [], []
    for key in ("W1", "W2", "W3", "W4"):
        if key not in s3_by_arm or not s3_by_arm[key]:
            raise KeyError(f"Expected S3 arm {key!r} missing from {S3_RES}")
        row0 = s3_by_arm[key][0]
        nv = float(row0["n"])
        rv = float(row0["r"])
        vp = float(row0["physical_volume"])
        s3_ns.append(nv)
        s3_vphys.append(vp)
        l_p = (vp / nv) ** 0.25
        s3_lams.append((math.sqrt(2.0) * 2.0 * math.pi / rv) / l_p)

    v_q4 = float(np.mean(s3_vphys))
    n_grid = np.geomspace(1200.0, 2.0e7, 200)
    lphys_grid = (v_q4 / n_grid) ** 0.25
    lam_43 = (math.sqrt(2.0) * 2.0 * math.pi / (n_grid ** 0.75)) / lphys_grid
    lam_20 = (math.sqrt(2.0) * 2.0 * math.pi / (n_grid ** 0.5)) / lphys_grid
    lam_185 = (math.sqrt(2.0) * 2.0 * math.pi / (n_grid ** (1.0 / 1.85))) / lphys_grid

    ax_a.axhspan(0.08, 1.0, color="#EFF6FF", alpha=0.85, zorder=0)
    ax_a.fill_between(
        n_grid, 0.08, np.minimum(lam_43, 25.0), color="#FEE2E2", alpha=0.55, zorder=1
    )
    ax_a.axhline(1.0, color=BLUE, linestyle="--", linewidth=0.95, zorder=2)
    ax_a.plot(n_grid, lam_43, color=AMBER, linestyle=":", linewidth=1.1, zorder=2)
    ax_a.plot(n_grid, lam_20, color=SLATE, linestyle="-.", linewidth=1.0, zorder=2)
    ax_a.plot(
        n_grid, lam_185, color=BLUE, linestyle="-", linewidth=1.0, alpha=0.7, zorder=2
    )

    ax_a.plot(
        s3_ns,
        s3_lams,
        marker="s",
        linestyle="none",
        color=SLATE,
        markerfacecolor="white",
        markersize=5.2,
        markeredgewidth=1.2,
        label="S3 triangulation ($q{=}4$)",
        zorder=4,
    )

    s4_ns, s4_lams = [], []
    for arm in ("W2_q4", "W4_q4", "W8_q4", "W16_q4"):
        rows = by_arm[arm]
        s4_ns.append(rows[0]["n"])
        s4_lams.append(float(np.mean([r["lam_rest_full_over_lphys"] for r in rows])))
    ax_a.plot(
        s4_ns,
        s4_lams,
        marker="o",
        linestyle="none",
        color=BLUE,
        markersize=5.4,
        label="S4d cone ($q{=}4, \\alpha{=}1.85$)",
        zorder=5,
    )
    w16q1 = by_arm["W16_q1"]
    w16q1_lam = float(np.mean([r["lam_rest_full_over_lphys"] for r in w16q1]))
    ax_a.plot(
        [w16q1[0]["n"]],
        [w16q1_lam],
        marker="^",
        linestyle="none",
        color=TEAL,
        markersize=6.0,
        label=f"S4d cone ($q{{=}}1, {w16q1_lam:.2f}\\,\\ell_{{\\mathrm{{phys}}}}$)",
        zorder=5,
    )

    n_ratio = int(round(max(s3_ns) / s4_ns[-1]))
    ann_txt = (
        f"${n_ratio}\\times$ fewer events\n"
        f"(${s4_lams[-1]:.2f}\\,\\ell_{{\\mathrm{{phys}}}}$)"
    )
    ax_a.annotate(
        ann_txt,
        xy=(s4_ns[-1], s4_lams[-1]),
        xytext=(6.0e4, 0.30),
        fontsize=6.6,
        color=BLUE,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": BLUE, "lw": 0.9},
    )
    ax_a.text(
        1.7e5,
        1.13,
        "$\\lambda_{\\mathrm{rest}} = \\ell_{\\mathrm{phys}}$",
        fontsize=6.9,
        color=BLUE,
    )
    s3_rng_txt = (
        f"S3 (${min(s3_lams):.2f}\u2013{max(s3_lams):.2f}"
        "\\,\\ell_{\\mathrm{phys}}$)"
    )
    ax_a.text(
        2.7e5,
        2.15,
        s3_rng_txt,
        fontsize=6.5,
        color=SLATE,
    )
    ax_a.text(
        1.5e3,
        0.125,
        "$\\alpha < 4/3$ shot-noise floor",
        fontsize=6.1,
        color=AMBER,
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.88, pad=1.2),
        zorder=5,
    )
    ax_a.text(3.2e4, 1.55, "$\\alpha=2$", fontsize=6.7, color=SLATE, rotation=-20)

    ax_a.set_xlim(1.3e3, 1.8e7)
    ax_a.set_ylim(0.11, 20.0)
    ax_a.legend(fontsize=6.3, frameon=False, loc="upper left")

    # Panel b: Brinkmann curved-valley scaling (V_valley_q4, G8)
    _style(
        ax_b,
        "b",
        "sprinkled events $N$ ($q=4$ background)",
        "interior conformal $a$-residual RMS ($G_7$-aligned)",
        xlog=True,
        ylog=True,
    )
    vruns = by_arm["V_valley_q4"]
    ns_v = np.array([r["n"] for r in vruns], dtype=float)
    us_v = np.array([r["u_rms"] for r in vruns], dtype=float)
    locs_v = np.array([r["local_rms"] for r in vruns], dtype=float)

    rng_jit = np.random.default_rng(0)
    jx = np.exp(rng_jit.uniform(-0.04, 0.04, size=len(ns_v)))
    ax_b.scatter(ns_v * jx, us_v, s=16, color=AMBER, alpha=0.45, zorder=3)
    ax_b.scatter(ns_v * jx, locs_v, s=14, marker="s", color=TEAL, alpha=0.45, zorder=3)

    u_means = []
    n_vals = [2048, 4096, 8192]
    for nv in n_vals:
        sub_u = us_v[ns_v == nv]
        sub_l = locs_v[ns_v == nv]
        t_c = float(student_t.ppf(0.975, df=len(sub_u) - 1))
        um = float(sub_u.mean())
        use = float(sub_u.std(ddof=1) / math.sqrt(len(sub_u)))
        lm = float(sub_l.mean())
        lse = float(sub_l.std(ddof=1) / math.sqrt(len(sub_l)))
        u_means.append(um)
        ax_b.errorbar(
            [nv],
            [um],
            yerr=[[t_c * use], [t_c * use]],
            fmt="o",
            color=AMBER,
            markersize=5.0,
            capsize=2.5,
            linewidth=1.3,
            zorder=5,
            label="Brinkmann valley $a_{\\mathrm{rms}}$" if nv == 2048 else None,
        )
        ax_b.errorbar(
            [nv],
            [lm],
            yerr=[[t_c * lse], [t_c * lse]],
            fmt="s",
            color=TEAL,
            markersize=4.5,
            capsize=2.5,
            linewidth=1.2,
            zorder=5,
            label="local cell residual" if nv == 2048 else None,
        )

    n_line = np.geomspace(1750.0, 9800.0, 100)
    g8 = s4d["summary"]["gates"]["G8"]["gamma_valley"]
    c_u = float(np.polyfit(np.log(ns_v), np.log(us_v), 1)[1])
    ax_b.plot(
        n_line,
        np.exp(c_u) * (n_line ** (-g8["slope"])),
        color=AMBER,
        linewidth=1.3,
        label=(
            f"OLS $\\gamma_{{\\mathrm{{val}}}}={g8['slope']:.3f}"
            f"\\,[{g8['ci95_lo']:.2f},{g8['ci95_hi']:.2f}]$"
        ),
        zorder=4,
    )
    ax_b.plot(
        n_line,
        u_means[0] * (n_line / 2048.0) ** (-0.5),
        color=SLATE,
        linestyle="--",
        linewidth=1.0,
        label="$\\propto N^{-1/2}$ (triangulation floor)",
        zorder=2,
    )
    sl_loc = -float(np.polyfit(np.log(ns_v), np.log(locs_v), 1)[0])
    c_loc = float(np.polyfit(np.log(ns_v), np.log(locs_v), 1)[1])
    ax_b.plot(
        n_line,
        np.exp(c_loc) * (n_line ** (-sl_loc)),
        color=TEAL,
        linestyle=":",
        linewidth=1.1,
        label=f"local fit $\\propto N^{{-{sl_loc:.2f}}}$",
        zorder=4,
    )

    n_vproj = sum(int(r["viols"]) == 0 for r in vruns)
    n_ch = sum(int(r["v_mid_chord"]) >= 20 for r in vruns)
    ch_min = min(int(r["v_mid_chord"]) for r in vruns)
    ch_max = max(int(r["v_mid_chord"]) for r in vruns)
    ax_b.text(
        0.04,
        0.05,
        (
            f"{n_vproj}/{len(vruns)} exact $v_{{\\mathrm{{proj}}}}=0$\n"
            f"{n_ch}/{len(vruns)} chord viols: {ch_min}\u2013{ch_max}"
        ),
        transform=ax_b.transAxes,
        fontsize=6.5,
        color=INK,
        bbox={
            "boxstyle": "round,pad=0.28",
            "facecolor": SHADE,
            "edgecolor": AXIS,
            "lw": 0.6,
        },
    )
    ax_b.set_xticks(n_vals)
    ax_b.set_xticklabels(["2048", "4096", "8192"], fontsize=7.8)
    ax_b.minorticks_off()
    ax_b.set_xlim(1700, 10200)
    ax_b.set_ylim(5.2e-4, 9.5e-2)
    ax_b.legend(fontsize=6.0, frameon=False, loc="upper right")

    _save(fig, "Fig1", preview_dir)


def make_fig2(preview_dir: Path | None = None) -> None:
    """Fig. 2: Positive sub-2 scaling (G6) and 11-arm confirmatory Z_scan summary."""
    s4d, by_arm = _load_s4d()
    arms = s4d["summary"]["arm_summaries"]
    g6 = s4d["summary"]["gates"]["G6"]

    _setup_rc()
    fig, (ax_a, ax_b) = plt.subplots(
        1,
        2,
        figsize=(FIG_W, 3.20),
        gridspec_kw={"width_ratios": [1.0, 1.18]},
        constrained_layout=True,
    )

    # Panel a: Positive scaling along alpha = 1.85 (q=4)
    _style(
        ax_a,
        "a",
        "sprinkled events $N$ ($\\alpha=1.85$, $q=4$)",
        "blind spectral peak $Z_{\\mathrm{scan}}$",
        xlog=True,
        ylog=True,
    )
    rng = np.random.default_rng(1)
    lad_arms = [("W2_q4", 2048), ("W4_q4", 4096), ("W8_q4", 8192), ("W16_q4", 16384)]
    ns_all, zs_all = [], []
    for arm, nv in lad_arms:
        zs = np.array([r["z_scan"] for r in by_arm[arm]], dtype=float)
        ns_all.extend([nv] * len(zs))
        zs_all.extend(zs.tolist())
        jx = np.exp(rng.uniform(-0.045, 0.045, size=len(zs)))
        ax_a.scatter(nv * jx, zs, s=14, color=BLUE, alpha=0.28, zorder=3)
        ai = arms[arm]["z_scan"]
        ax_a.errorbar(
            [nv],
            [ai["mean"]],
            yerr=[[ai["mean"] - ai["ci95_lo"]], [ai["ci95_hi"] - ai["mean"]]],
            fmt="o",
            color=BLUE,
            markersize=5.2,
            capsize=2.6,
            linewidth=1.35,
            zorder=5,
            label="wave ($q{=}4$, fixed-$N$)" if arm == "W2_q4" else None,
        )

    ai_p = arms["W8p_q4"]["z_scan"]
    ax_a.errorbar(
        [8192 * 1.10],
        [ai_p["mean"]],
        yerr=[[ai_p["mean"] - ai_p["ci95_lo"]], [ai_p["ci95_hi"] - ai_p["mean"]]],
        fmt="D",
        color=PURPLE,
        markersize=4.8,
        capsize=2.4,
        linewidth=1.2,
        zorder=5,
        label="wave Poisson-$N$",
    )

    for arm, nv, mk, lbl in (
        ("N8_q4", 8192 * 0.91, "s", "null ($q{=}4$ bg / warp / shear)"),
        ("N16_q4", 16384 * 0.93, "s", None),
        ("M_warp_q4", 8192 * 1.00, "^", None),
        ("M_shear_q4", 8192 * 1.08, "v", None),
    ):
        ai = arms[arm]["z_scan"]
        ax_a.errorbar(
            [nv],
            [ai["mean"]],
            yerr=[[ai["mean"] - ai["ci95_lo"]], [ai["ci95_hi"] - ai["mean"]]],
            fmt=mk,
            color=TEAL,
            markerfacecolor="white",
            markersize=4.5,
            capsize=2.0,
            linewidth=1.0,
            zorder=4,
            label=lbl,
        )

    n_line = np.geomspace(1800.0, 19000.0, 100)
    c_fit = float(np.polyfit(np.log(ns_all), np.log(zs_all), 1)[1])
    ax_a.plot(
        n_line,
        np.exp(c_fit) * (n_line ** g6["slope"]),
        color=BLUE,
        linewidth=1.35,
        label=(
            f"OLS $s={g6['slope']:+.3f}"
            f"\\,[{g6['ci95_lo']:+.2f},\\,"
            f"{{{g6['ci95_hi']:+.2f}}}]$"
        ),
        zorder=4,
    )
    gval = float(s4d["summary"]["gates"]["G8"]["gamma_valley"]["slope"])
    s_lo = 1.0 + 0.5 * gval - 2.0 / 1.85
    s_hi = 1.5 - 2.0 / 1.85
    z8_geom = float(
        np.exp(np.mean(np.log([r["z_scan"] for r in by_arm["W8_q4"]])))
    )
    n_ref = n_line[n_line >= 3800]
    y_lo = z8_geom * (n_ref / 8192.0) ** s_lo
    y_hi = z8_geom * (n_ref / 8192.0) ** s_hi
    ax_a.fill_between(n_ref, y_lo, y_hi, color=AMBER, alpha=0.12, zorder=2)
    heur_lbl = (
        f"post-hoc $[{s_lo:+.3f},\\,{{{s_hi:+.3f}}}]$ "
        "($\\gamma_{\\mathrm{val}}\u20131$)"
    )
    ax_a.plot(
        n_ref,
        y_hi,
        color=AMBER,
        linestyle="--",
        linewidth=0.95,
        label=heur_lbl,
        zorder=3,
    )
    ax_a.plot(n_ref, y_lo, color=AMBER, linestyle=":", linewidth=0.95, zorder=3)
    ax_a.axhline(Z_TH, color=SLATE, linestyle=":", linewidth=1.0, zorder=2)
    ax_a.text(
        1820, 3.88, f"$Z_{{\\mathrm{{th}}}}={Z_TH:.2f}$", fontsize=6.7, color=SLATE
    )
    ax_a.set_xticks([2048, 4096, 8192, 16384])
    ax_a.set_xticklabels(["2048", "4096", "8192", "16384"], fontsize=7.6)
    ax_a.set_yticks([2.0, 3.0, 4.0, 5.0, 6.0, 8.0])
    ax_a.set_yticklabels(["2", "3", "4", "5", "6", "8"], fontsize=7.6)
    ax_a.minorticks_off()
    ax_a.set_xlim(1700, 20500)
    ax_a.set_ylim(1.85, 9.2)
    ax_a.legend(fontsize=6.0, frameon=False, loc="upper left")

    # Panel b: Full 11-arm Z_scan empirical distributions (184 held-out spectral runs)
    _style(
        ax_b,
        "b",
        "blind spectral peak $Z_{\\mathrm{scan}}$",
        "",
        xlog=False,
        ylog=False,
    )

    def _lam(arm_key: str) -> float:
        return float(
            np.mean([r["lam_rest_full_over_lphys"] for r in by_arm[arm_key]])
        )

    arm_order = [
        ("N8_q4", "N8 ($q{=}4$)", True),
        ("N16_q4", "N16 ($q{=}4$)", True),
        ("M_warp_q4", "Warp ($q{=}4$)", True),
        ("M_shear_q4", "Shear ($q{=}4$)", True),
        ("N16_q1", "N16 ($q{=}1$)", True),
        ("W2_q4", f"W2 (${_lam('W2_q4'):.2f}\\,\\ell$)", False),
        ("W4_q4", f"W4 (${_lam('W4_q4'):.2f}\\,\\ell$)", False),
        ("W8_q4", f"W8 (${_lam('W8_q4'):.2f}\\,\\ell$)", False),
        ("W8p_q4", "W8p (Pois.)", False),
        ("W16_q4", f"W16 (${_lam('W16_q4'):.2f}\\,\\ell$)", False),
        ("W16_q1", f"W16 ($q{{=}}1, {_lam('W16_q1'):.2f}\\,\\ell$)", False),
    ]
    null_keys = [k for k, _, is_null in arm_order if is_null]
    max_null = max(r["z_scan"] for k in null_keys for r in by_arm[k])
    ys = np.arange(len(arm_order))[::-1]
    ax_b.axvspan(1.8, max_null, color="#ECFDF5", alpha=0.85, zorder=0)
    ax_b.axvline(max_null, color=TEAL, linestyle=":", linewidth=0.85, zorder=1)
    ax_b.axvline(Z_TH, color=AMBER, linestyle="--", linewidth=1.0, zorder=2)
    ax_b.axhline(5.5, color=AXIS, linestyle="-", linewidth=0.6, zorder=1)

    for y_pos, (key, _lbl, is_null) in zip(ys, arm_order, strict=True):
        zs = np.array([r["z_scan"] for r in by_arm[key]], dtype=float)
        jy = rng.uniform(-0.18, 0.18, size=len(zs))
        col = TEAL if is_null else (PURPLE if key == "W16_q1" else BLUE)
        ax_b.scatter(zs, y_pos + jy, s=11, color=col, alpha=0.35, zorder=3)
        ai = arms[key]["z_scan"]
        ax_b.errorbar(
            [ai["mean"]],
            [y_pos],
            xerr=[[ai["mean"] - ai["ci95_lo"]], [ai["ci95_hi"] - ai["mean"]]],
            fmt="D" if is_null else "o",
            color=col,
            markersize=4.3,
            capsize=2.0,
            linewidth=1.2,
            zorder=5,
        )
        det_k = arms[key]["detected_k"]
        n_a = arms[key]["n"]
        lk_k = arms[key]["freq_locked_k"]
        tag = f"FP {det_k}/{n_a}" if is_null else f"{det_k}/{n_a} (L{lk_k})"
        ax_b.text(7.35, y_pos, tag, va="center", ha="left", fontsize=6.4, color=INK)

    ax_b.text(
        max_null - 0.08,
        10.95,
        f"max null {max_null:.2f}",
        ha="right",
        va="bottom",
        fontsize=6.1,
        color=TEAL,
    )
    ax_b.text(
        3.83,
        10.95,
        f"$Z_{{\\mathrm{{th}}}}{{=}}{Z_TH:.2f}$",
        ha="left",
        va="bottom",
        fontsize=6.3,
        color=AMBER,
    )
    ax_b.set_yticks(ys)
    ax_b.set_yticklabels([lbl for _, lbl, _ in arm_order], fontsize=6.9)
    ax_b.set_xlim(1.85, 9.05)
    ax_b.set_ylim(-0.65, 11.75)

    _save(fig, "Fig2", preview_dir)


def make_fig3(preview_dir: Path | None = None) -> None:
    """Fig. 3: Blind wavenumber lock precision and conformal focusing recovery."""
    s4d, by_arm = _load_s4d()
    arms = s4d["summary"]["arm_summaries"]

    _setup_rc()
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(FIG_W, 3.10), constrained_layout=True
    )

    # Panel a: Frequency error f_scan - r across wave arms
    _style(
        ax_a,
        "a",
        "wave arm ($\\alpha = 1.85$)",
        "blind wavenumber offset $\\hat{\\omega}_{\\mathrm{scan}} - r$",
        xlog=False,
        ylog=False,
    )
    w_arms = [
        ("W2_q4", "W2\n($2\\mathrm{k}$)"),
        ("W4_q4", "W4\n($4\\mathrm{k}$)"),
        ("W8_q4", "W8\n($8\\mathrm{k}$)"),
        ("W8p_q4", "W8p\n(Pois.)"),
        ("W16_q4", "W16\n($16\\mathrm{k}$)"),
        ("W16_q1", "W16\n($q{=}1$)"),
    ]
    ax_a.axhspan(-LOCK_TOL, LOCK_TOL, color="#EFF6FF", alpha=0.95, zorder=0)
    ax_a.axhline(0.0, color=BLUE, linestyle="-", linewidth=0.7, alpha=0.6, zorder=1)
    ax_a.axhline(LOCK_TOL, color=BLUE, linestyle="--", linewidth=0.75, zorder=1)
    ax_a.axhline(-LOCK_TOL, color=BLUE, linestyle="--", linewidth=0.75, zorder=1)

    rng = np.random.default_rng(2)
    for idx, (key, _lbl) in enumerate(w_arms):
        rows = by_arm[key]
        df = np.array([r["f_scan"] - r["r"] for r in rows], dtype=float)
        in_band = np.abs(df) <= LOCK_TOL
        col = PURPLE if key == "W16_q1" else BLUE
        jx = rng.uniform(-0.18, 0.18, size=len(df))
        ax_a.scatter(
            idx + jx[in_band],
            df[in_band],
            s=20,
            color=col,
            alpha=0.72,
            zorder=4,
        )
        out_df = df[~in_band]
        if len(out_df):
            y_clip = np.where(
                out_df > 0, np.minimum(out_df, 10.2), np.maximum(out_df, -10.2)
            )
            ax_a.scatter(
                idx + jx[~in_band],
                y_clip,
                s=20,
                marker="^",
                facecolors="white",
                edgecolors=AMBER,
                linewidths=1.0,
                zorder=4,
            )
        lk = int(np.sum(in_band))
        ax_a.text(
            idx,
            -14.2,
            f"{lk}/{len(df)}",
            ha="center",
            va="bottom",
            fontsize=6.8,
            fontweight="bold",
            color=col if lk == len(df) else INK,
        )

    ax_a.text(
        0.02,
        0.93,
        "locked ($\\pm 4$ band)",
        transform=ax_a.transAxes,
        fontsize=6.4,
        color=BLUE,
    )
    ax_a.text(
        0.43,
        0.93,
        "$\\triangle$ off-band (clipped $\\pm 10.2$)",
        transform=ax_a.transAxes,
        fontsize=6.2,
        color=AMBER,
    )
    ax_a.set_xticks(range(len(w_arms)))
    ax_a.set_xticklabels([lbl for _, lbl in w_arms], fontsize=6.8)
    ax_a.set_xlim(-0.58, len(w_arms) - 0.42)
    ax_a.set_ylim(-14.8, 14.8)
    ax_a.set_yticks([-10, -4, 0, 4, 10])

    # Panel b: Blind focusing signed error q_hat - q across arms
    _style(
        ax_b,
        "b",
        "blind focusing error $\\hat{q} - q$ (95% CI)",
        "",
        xlog=False,
        ylog=False,
    )
    q_arms = [
        ("N8_q4", "N8 ($q{=}4$)", True),
        ("N16_q4", "N16 ($q{=}4$)", True),
        ("M_shear_q4", "Shear ($q{=}4$)", True),
        ("W2_q4", "W2 ($2\\mathrm{k}$)", False),
        ("W4_q4", "W4 ($4\\mathrm{k}$)", False),
        ("W8_q4", "W8 ($8\\mathrm{k}$)", False),
        ("W8p_q4", "W8p (Pois.)", False),
        ("W16_q4", "W16 ($16\\mathrm{k}$)", False),
        ("N16_q1", "N16 ($q{=}1$)", True),
        ("W16_q1", "W16 ($q{=}1$)", False),
    ]
    ys = np.arange(len(q_arms))[::-1]
    ax_b.axvspan(-0.20, 0.20, color=SHADE, zorder=0)
    ax_b.axvline(0.0, color=INK, linestyle="-", linewidth=0.75, zorder=1)
    ax_b.axvline(-0.20, color=SLATE, linestyle=":", linewidth=0.7, zorder=1)
    ax_b.axvline(0.20, color=SLATE, linestyle=":", linewidth=0.7, zorder=1)

    for y_pos, (key, _lbl, is_null) in zip(ys, q_arms, strict=True):
        dqs = np.array([r["q_signed_err"] for r in by_arm[key]], dtype=float)
        jy = rng.uniform(-0.16, 0.16, size=len(dqs))
        col = TEAL if is_null else (PURPLE if "q1" in key else BLUE)
        ax_b.scatter(dqs, y_pos + jy, s=10, color=col, alpha=0.30, zorder=3)
        qs = arms[key]["q_signed_err"]
        ax_b.errorbar(
            [qs["mean"]],
            [y_pos],
            xerr=[[qs["mean"] - qs["ci95_lo"]], [qs["ci95_hi"] - qs["mean"]]],
            fmt="D" if is_null else "o",
            color=col,
            markersize=4.3,
            capsize=2.0,
            linewidth=1.2,
            zorder=5,
        )
        qa = arms[key]["q_abs_err"]["mean"]
        ax_b.text(
            0.50,
            y_pos,
            f"$|\\Delta q|={qa:.3f}$",
            va="center",
            ha="left",
            fontsize=6.2,
            color=INK,
        )

    warp_dq = arms["M_warp_q4"]["q_signed_err"]["mean"]
    warp_fp = arms["M_warp_q4"]["detected_k"]
    warp_n = arms["M_warp_q4"]["n"]
    ax_b.text(
        -0.84,
        -1.15,
        (
            f"Warp control ($a_w \\neq \\cos$): $\\hat{{q}}-q={warp_dq:+.3f}$ "
            f"(FP {warp_fp}/{warp_n})"
        ),
        fontsize=6.1,
        color=TEAL,
        zorder=6,
        bbox={
            "boxstyle": "round,pad=0.18",
            "facecolor": "white",
            "edgecolor": "none",
            "alpha": 0.94,
        },
    )
    ax_b.set_yticks(ys)
    ax_b.set_yticklabels([lbl for _, lbl, _ in q_arms], fontsize=6.9)
    ax_b.set_xlim(-0.88, 0.96)
    ax_b.set_ylim(-1.55, len(q_arms) - 0.35)

    _save(fig, "Fig3", preview_dir)


def make_fig4(preview_dir: Path | None = None) -> None:
    """Fig. 4: Weak-focusing q=1 anatomy and null/Poisson survival curves."""
    _s4d, by_arm = _load_s4d()

    _setup_rc()
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(FIG_W, 3.00), constrained_layout=True
    )

    # Panel a: Paired Z_mle vs Z_scan scatter for N16_q1 & W16_q1
    _style(
        ax_a,
        "a",
        "unscanned MLE peak $Z_{\\mathrm{mle}}$",
        "local-scan peak $Z_{\\mathrm{scan}}$",
        xlog=False,
        ylog=False,
    )
    ax_a.plot(
        [1.7, 5.6], [1.7, 5.6], color=AXIS, linestyle=":", linewidth=0.9, zorder=1
    )
    ax_a.axhline(Z_TH, color=AMBER, linestyle="--", linewidth=0.95, zorder=2)

    n1 = by_arm["N16_q1"]
    w1 = by_arm["W16_q1"]
    n1_fp = sum(bool(r["detected"]) for r in n1)
    ax_a.scatter(
        [r["z_mle"] for r in n1],
        [r["z_scan"] for r in n1],
        marker="D",
        s=22,
        color=TEAL,
        facecolors="white",
        linewidths=1.0,
        label=f"N16 ($q{{=}}1$, {n1_fp}/{len(n1)} FP)",
        zorder=3,
    )
    if any(r["detected"] and not r["freq_locked"] for r in w1):
        raise AssertionError("W16_q1 detected run is not freq_locked")
    w_hit = [r for r in w1 if r["detected"] and r["freq_locked"]]
    w_lk_sub = [r for r in w1 if (not r["detected"]) and r["freq_locked"]]
    w_miss = [r for r in w1 if (not r["detected"]) and (not r["freq_locked"])]

    ax_a.scatter(
        [r["z_mle"] for r in w_hit],
        [r["z_scan"] for r in w_hit],
        marker="o",
        s=26,
        color=BLUE,
        label=f"W16 ($q{{=}}1$) det. & lock ({len(w_hit)}/{len(w1)})",
        zorder=5,
    )
    ax_a.scatter(
        [r["z_mle"] for r in w_lk_sub],
        [r["z_scan"] for r in w_lk_sub],
        marker="o",
        s=32,
        color=GOLD,
        edgecolors=INK,
        linewidths=0.85,
        label=f"W16 locked, $Z<{Z_TH:.2f}$ ({len(w_lk_sub)}/{len(w1)})",
        zorder=7,
    )
    ax_a.scatter(
        [r["z_mle"] for r in w_miss],
        [r["z_scan"] for r in w_miss],
        marker="s",
        s=22,
        facecolors="white",
        edgecolors=SLATE,
        linewidths=1.0,
        label=f"W16 unlocked subthreshold ({len(w_miss)}/{len(w1)})",
        zorder=5,
    )
    ax_a.text(
        5.08,
        3.83,
        f"$Z_{{\\mathrm{{th}}}}={Z_TH:.2f}$",
        fontsize=6.6,
        color=AMBER,
        ha="right",
    )
    ax_a.set_xlim(1.75, 5.15)
    ax_a.set_ylim(2.05, 6.45)
    ax_a.legend(fontsize=6.0, frameon=False, loc="upper left")

    # Panel b: Exact empirical exceedance step function P(Z_scan >= z)
    _style(
        ax_b,
        "b",
        "spectral threshold $z$",
        "empirical exceedance fraction $P(Z_{\\mathrm{scan}} \\geq z)$",
        xlog=False,
        ylog=False,
    )
    w16_lam = float(np.mean([r["lam_rest_full_over_lphys"] for r in by_arm["W16_q4"]]))
    curves = [
        ("N8_q4", "N8 ($q{=}4$)", TEAL, "-", 1.1),
        ("N16_q4", "N16 ($q{=}4$)", TEAL, "--", 1.1),
        ("M_warp_q4", "Warp ($q{=}4$)", GOLD, "-", 1.2),
        ("M_shear_q4", "Shear ($q{=}4$)", AMBER, ":", 1.3),
        ("N16_q1", "N16 ($q{=}1$)", SLATE, "-.", 1.1),
        ("W8_q4", "W8 fixed-$N$", BLUE, "-", 1.5),
        ("W8p_q4", "W8p Poisson-$N$", PURPLE, "--", 1.5),
        ("W16_q4", f"W16 (${w16_lam:.2f}\\,\\ell$)", INK, "-", 1.6),
    ]
    for key, lbl, col, ls, lw in curves:
        s_vals = np.sort(np.array([r["z_scan"] for r in by_arm[key]], dtype=float))
        n_s = len(s_vals)
        uniq, first_idx = np.unique(s_vals, return_index=True)
        # Exact left-continuous P(Z >= z): flat on (u_{k-1}, u_k] at count(Z >= u_k)/n
        p_ge = (n_s - first_idx) / n_s
        x_lo = min(1.9, float(uniq[0]) - 0.1)
        x_hi = max(7.6, float(uniq[-1]) + 0.2)
        xs = np.concatenate(([x_lo], uniq, [x_hi]))
        ys_step = np.concatenate(([1.0], p_ge, [0.0]))
        ax_b.step(
            xs, ys_step, where="pre", color=col, linestyle=ls, linewidth=lw, label=lbl
        )

    null_arms = ("N8_q4", "N16_q4", "M_warp_q4", "M_shear_q4", "N16_q1")
    null_fp = sum(int(r["detected"]) for k in null_arms for r in by_arm[k])
    null_tot = sum(len(by_arm[k]) for k in null_arms)
    ax_b.axvline(Z_TH, color=AMBER, linestyle="--", linewidth=0.95, zorder=2)
    ax_b.text(
        3.83,
        0.08,
        f"$Z_{{\\mathrm{{th}}}}={Z_TH:.2f}$\n({null_fp}/{null_tot} nulls)",
        fontsize=6.5,
        color=AMBER,
    )
    ax_b.set_xlim(1.95, 8.35)
    ax_b.set_ylim(-0.04, 1.06)
    ax_b.legend(fontsize=6.0, frameon=False, loc="upper right", ncol=1)

    _save(fig, "Fig4", preview_dir)


def main() -> None:
    preview_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    make_fig1(preview_dir)
    make_fig2(preview_dir)
    make_fig3(preview_dir)
    make_fig4(preview_dir)
    print("Generated Fig1.pdf, Fig2.pdf, Fig3.pdf, Fig4.pdf in", HERE)


if __name__ == "__main__":
    main()
