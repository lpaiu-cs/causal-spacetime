"""Generate publication-quality vector figures for docs/paper/subspacing_wave.

Reads only committed/saved JSON summaries. Sized to 119 mm text width with
8 pt sans-serif lettering, panel labels a/b, and colorblind-safe shape+stroke encodings.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUT = HERE / "data"

S1_RES = ROOT / "docs/prereg/frozen/subspacing_confirmatory/results.json"
S2_RES = ROOT / "docs/prereg/frozen/subspacing_s2/results.json"
S3_RES = ROOT / "docs/prereg/frozen/subspacing_s3/results.json"

BLUE, TEAL, AMBER, GRAY = "#1f6feb", "#0f766e", "#d97706", "#78716c"
INK, AXIS, GRID = "#111827", "#cbd5e1", "#e2e8f0"


def _style(ax, letter, xlabel, ylabel, xlog=True, ylog=True):
    if xlog:
        ax.set_xscale("log")
    if ylog:
        ax.set_yscale("log")
    ax.text(
        -0.12,
        1.04,
        letter,
        transform=ax.transAxes,
        fontsize=10,
        fontweight="bold",
        va="bottom",
    )
    ax.set_xlabel(xlabel, fontsize=8, color=INK)
    ax.set_ylabel(ylabel, fontsize=8, color=INK)
    ax.grid(True, which="major", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(colors=INK, labelsize=8, length=3, width=0.6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
        ax.spines[side].set_linewidth(0.8)


def make_fig1():
    """Fig. 1: Normalized U2 conformal gap scaling and replica phase decoherence."""
    p = OUT / "u2_and_replica_summary.json"
    if not p.exists():
        raise FileNotFoundError(p)
    d = json.loads(p.read_text(encoding="utf-8"))
    plt.rcParams.update({"font.family": "sans-serif", "pdf.fonttype": 42})
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(4.685, 2.50), constrained_layout=True
    )

    _style(
        ax_a,
        "a",
        "sprinkled events $N$",
        "normalized gap $\\lambda_{\\min}^\\perp / \\lambda_{\\mathrm{med}}$",
        xlog=True,
        ylog=True,
    )
    sched_meta = (
        ("fixed", "fixed $\\eta$", "o", "-"),
        ("quarter", "$\\eta\\propto N^{-1/4}$", "s", "--"),
        ("half", "$\\eta\\propto N^{-1/2}$", "^", ":"),
    )
    for dim, d_lbl, col, mfc_flag in (
        (2, "1+1D (2g)", BLUE, False),
        (4, "3+1D (7g)", AMBER, True),
    ):
        for sched, s_lbl, mk, ls in sched_meta:
            sub = sorted(
                [
                    r
                    for r in d["spectral"]
                    if r["dim"] == dim and r["schedule"] == sched
                ],
                key=lambda x: x["N"],
            )
            ns = np.array([r["N"] for r in sub], dtype=float)
            gm = np.array([r["gap_over_median"] for r in sub], dtype=float)
            slope = float(np.polyfit(np.log(ns), np.log(gm), 1)[0])
            ax_a.plot(
                ns,
                gm,
                marker=mk,
                linestyle=ls,
                color=col,
                markerfacecolor="white" if mfc_flag else col,
                linewidth=1.25,
                markersize=3.8,
                label=f"{d_lbl}, {s_lbl} ({slope:+.2f})",
            )
    ax_a.minorticks_off()
    ax_a.set_xticks([128, 256, 512, 1024])
    ax_a.set_xticklabels(["128", "256", "512", "1024"], fontsize=7.2)
    ax_a.set_ylim(5e-5, 1.35)
    ax_a.legend(
        fontsize=4.6,
        frameon=False,
        loc="upper left",
        ncol=2,
        columnspacing=0.5,
        handletextpad=0.3,
    )

    _style(
        ax_b,
        "b",
        "exponent $\\alpha = \\log N / \\log r$",
        "phase coherence $|\\langle e^{i(\\hat{u}-u)/\\bar\\lambda_u}\\rangle|$",
        xlog=False,
        ylog=False,
    )
    rep20 = sorted(
        [r for r in d["replica_aggregates"] if r["N"] == 2**20],
        key=lambda x: x["alpha"],
    )
    alphas = [r["alpha"] for r in rep20]
    cohs = [r["phase_coherence_abs"] for r in rep20]
    jitters = [r["u_error_rms_over_lambda"] for r in rep20]
    ax_b.plot(
        alphas,
        cohs,
        marker="o",
        color=TEAL,
        linewidth=1.5,
        label="known-$q$ explor.",
    )
    for al, ch, jit in zip(alphas, cohs, jitters, strict=True):
        if abs(al - 2.0) < 0.05:
            xytext, va = (8, 5), "bottom"
        elif abs(al - 2.22) < 0.05:
            xytext, va = (10, -9), "top"
        else:
            xytext, va = (0, 5), "bottom"
        ax_b.annotate(
            f"{jit:.1f}",
            (al, ch),
            textcoords="offset points",
            xytext=xytext,
            ha="center",
            va=va,
            fontsize=6.5,
            color=GRAY,
        )
    ax_b.axvline(2.0, color=GRAY, linestyle=":", linewidth=0.9)
    ax_b.set_ylim(-0.05, 0.98)
    ax_b.set_xlim(1.9, 3.5)
    ax_b.text(2.04, 0.85, "$\\alpha=2$", fontsize=7.2, color=GRAY)

    fig.savefig(HERE / "Fig1.pdf")
    plt.close(fig)


def make_fig2():
    """Fig. 2: Continuum Weyl rolloff and matched finite-N crossover."""
    p = OUT / "exploratory_step3_crossover.json"
    if not p.exists():
        raise FileNotFoundError(p)
    if not S3_RES.exists():
        raise FileNotFoundError(S3_RES)
    d = json.loads(p.read_text(encoding="utf-8"))
    s3 = json.loads(S3_RES.read_text(encoding="utf-8"))
    cont = d["continuum"]
    fin = d["finite"]
    arms = s3["summary"]["arm_summaries"]

    plt.rcParams.update({"font.family": "sans-serif", "pdf.fonttype": 42})
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(4.685, 2.75), constrained_layout=True
    )

    _style(
        ax_a,
        "a",
        "reduced wavenumber $r = 1/\\bar\\lambda_u$ ($T=\\sqrt{2}$)",
        "Weyl ratio $\\sqrt{\\widehat E^2}/(\\sqrt{2}C_{\\mathrm{peak}})$",
        xlog=True,
        ylog=False,
    )
    for label, cond, marker, mfc, color in (
        (
            "$q=0.01$ fixed energy",
            [
                x
                for x in cont["fixed_q"]
                if x["q"] == 0.01 and x["mode"] == "circular_wave"
            ],
            "o",
            BLUE,
            BLUE,
        ),
        (
            "$q=0.25$ fixed energy",
            [
                x
                for x in cont["fixed_q"]
                if x["q"] == 0.25 and x["mode"] == "circular_wave"
            ],
            "s",
            "white",
            AMBER,
        ),
        ("$C_0=0.5$ fixed crest", cont["fixed_crest_c0"], "^", TEAL, TEAL),
    ):
        ax_a.plot(
            [x["r"] for x in cond],
            [x["electric_ratio"] for x in cond],
            marker=marker,
            color=color,
            markerfacecolor=mfc,
            linewidth=1.3,
            markersize=3.8,
            label=label,
        )
    ax_a.axvspan(16.0, 48.0, color="#f1f5f9", zorder=0)
    ax_a.axhline(1.0, color=GRAY, linestyle="--", linewidth=0.75)
    ax_a.set_ylim(-0.05, 1.12)
    ax_a.legend(fontsize=6.2, frameon=False, loc="lower left")

    _style(
        ax_b,
        "b",
        "reduced wavenumber $r = 1/\\bar\\lambda_u$",
        "reduced Weyl ratio (5th-deg.)",
        xlog=True,
        ylog=False,
    )
    ax_b.axvspan(16.0, 48.0, color="#f1f5f9", zorder=0)

    w_fin = sorted(
        [x for x in fin["weyl_finite"] if x["mode"] == "circular_wave"],
        key=lambda x: x["r"],
    )
    ax_b.plot(
        [x["r"] for x in w_fin],
        [x["electric_ratio"] for x in w_fin],
        marker="s",
        markerfacecolor="white",
        color=AMBER,
        linestyle="--",
        linewidth=1.0,
        markersize=3.2,
        label="Weyl ($q{=}0.25,2^{21}$)",
    )
    # Matched S3 q=1, 2^23 Weyl arm + S3 q=0.25, 2^21 benchmark
    matched_r = [2.0, 32.0]
    matched_vals = [
        arms["X_weyl_q1_r2"]["electric_ratio"],
        arms["X_weyl_q1_r32"]["electric_ratio"],
    ]
    ax_b.plot(
        matched_r,
        [v["mean"] for v in matched_vals],
        color=AMBER,
        linewidth=1.3,
        zorder=4,
    )
    for r_w, er, mk, mfc, lbl in (
        (2.0, matched_vals[0], "D", AMBER, "S3 Weyl ($q{=}1,2^{23}$)"),
        (32.0, matched_vals[1], "D", AMBER, None),
        (
            4.0,
            arms["X_weyl_q025_r4"]["electric_ratio"],
            "D",
            "white",
            "S3 Weyl ($q{=}0.25$)",
        ),
        (32.0, arms["X_weyl_q025_r32"]["electric_ratio"], "D", "white", None),
    ):
        yerr = [[er["mean"] - er["ci95_lo"]], [er["ci95_hi"] - er["mean"]]]
        ax_b.errorbar(
            [r_w],
            [er["mean"]],
            yerr=yerr,
            fmt=mk,
            color=AMBER,
            markerfacecolor=mfc,
            markersize=4.0,
            capsize=2.0,
            linewidth=1.15,
            label=lbl,
            zorder=5,
        )
    ax_b.set_ylim(-0.08, 1.50)
    ax_b.set_yticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax_b.yaxis.label.set_color(AMBER)
    ax_b.tick_params(axis="y", colors=AMBER, labelsize=7.5)

    ax_r = ax_b.twinx()
    ax_r.set_ylabel("spectral peak $Z_{\\max}$", fontsize=8, color=TEAL)
    ax_r.spines["top"].set_visible(False)
    ax_r.spines["left"].set_visible(False)
    ax_r.spines["bottom"].set_visible(False)
    ax_r.spines["right"].set_color(TEAL)
    ax_r.spines["right"].set_linewidth(0.8)
    ax_r.tick_params(axis="y", colors=TEAL, labelsize=7.5, length=3, width=0.6)

    for q_val, col_sc, ls_sc, lbl_sc in (
        (0.25, "#94a3b8", ":", "scout ($q{=}0.25$)"),
        (1.0, "#64748b", "--", "scout ($q{=}1$)"),
    ):
        sub_sc = sorted(
            [
                x
                for x in fin["subspacing_finite"]
                if x["q"] == q_val and x["mode"] == "circular_wave"
            ],
            key=lambda x: x["r"],
        )
        ax_r.plot(
            [x["r"] for x in sub_sc],
            [x["wide_peak_z"] for x in sub_sc],
            marker="o",
            markerfacecolor="white",
            color=col_sc,
            linestyle=ls_sc,
            linewidth=0.95,
            markersize=2.8,
            label=lbl_sc,
        )
    for r_s, arm_s, marker, col, lbl in (
        (32.0, "X_sub_q1_r32", "o", BLUE, "S3 spec. ($q{=}1,2^{23}$)"),
        (48.0, "X_sub_q1_r48", "o", BLUE, None),
        (64.0, "W1", "^", TEAL, "S3 spec. ($q{=}4$)"),
        (96.0, "W2", "^", TEAL, None),
        (128.0, "W3", "^", TEAL, None),
        (160.0, "W4", "^", TEAL, None),
    ):
        zm = arms[arm_s]["z_max"]
        yerr = [[zm["mean"] - zm["ci95_lo"]], [zm["ci95_hi"] - zm["mean"]]]
        ax_r.errorbar(
            [r_s],
            [zm["mean"]],
            yerr=yerr,
            fmt=marker,
            color=col,
            markersize=4.2,
            capsize=2.0,
            linewidth=1.25,
            label=lbl,
            zorder=5,
        )
    ax_r.axhline(2.50, color=BLUE, linestyle="--", linewidth=0.75)
    ax_r.text(1.12, 2.65, "$Z_{\\mathrm{th}}=2.50$", fontsize=6.2, color=BLUE)
    ax_r.set_ylim(1.2, 9.6)
    ax_r.set_yticks([2.0, 4.0, 6.0, 8.0])

    h1, l1 = ax_b.get_legend_handles_labels()
    h2, l2 = ax_r.get_legend_handles_labels()
    ax_r.legend(
        h1 + h2,
        l1 + l2,
        fontsize=4.8,
        frameon=False,
        loc="upper right",
        ncol=2,
        columnspacing=0.45,
        handletextpad=0.3,
    )

    fig.savefig(HERE / "Fig2.pdf")
    plt.close(fig)


def make_fig3():
    """Fig. 3: Sequential S1->S2->S3 Z_max evolution and S3 focusing accuracy."""
    for p in (S1_RES, S2_RES, S3_RES):
        if not p.exists():
            raise FileNotFoundError(f"Missing {p}")
    a1 = json.loads(S1_RES.read_text(encoding="utf-8"))["summary"]["arm_summaries"]
    a2 = json.loads(S2_RES.read_text(encoding="utf-8"))["summary"]["arm_summaries"]
    a3 = json.loads(S3_RES.read_text(encoding="utf-8"))["summary"]["arm_summaries"]

    plt.rcParams.update({"font.family": "sans-serif", "pdf.fonttype": 42})
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(4.685, 3.05), constrained_layout=True
    )

    _style(
        ax_a,
        "a",
        "",
        "whitened peak $Z_{\\max}$ (mean $\\pm$ 95% CI)",
        xlog=False,
        ylog=False,
    )
    # (short_lbl, s1_key, s2_key, s3_key, is_null)
    arm_rows = [
        ("N22", "N22", "N22", "N22", True),
        ("N23", "N23", "N23", "N23", True),
        ("Nq1", "X_null_q1", "X_null_q1", "X_null_q1_23", True),
        ("Mw4", None, None, "M_warp_q4", True),
        ("Mw1", None, None, "M_warp_q1", True),
        ("X1,32", "X_sub_q1_r32", None, "X_sub_q1_r32", False),
        ("X1,48", None, "X_sub_q1_r48", "X_sub_q1_r48", False),
        ("W1", "W1", "W1", "W1", False),
        ("W1p", "W1p", "W1p", "W1p", False),
        ("W2", "W2", "W2", "W2", False),
        ("W3", "W3", "W3", "W3", False),
        ("W4", None, None, "W4", False),
    ]
    xs = np.arange(len(arm_rows))
    for i, (_, k1, k2, k3, is_null) in enumerate(arm_rows):
        if k1 and k1 in a1:
            z1 = a1[k1]["z_max"]
            ax_a.errorbar(
                [i - 0.22],
                [z1["mean"]],
                yerr=[[z1["mean"] - z1["ci95_lo"]], [z1["ci95_hi"] - z1["mean"]]],
                fmt="s",
                color=GRAY,
                markerfacecolor="white",
                markersize=3.2,
                capsize=1.4,
                linewidth=0.85,
                label="S1 ($1+c_1/\\omega^2$)" if i == 0 else None,
            )
        if k2 and k2 in a2:
            z2 = a2[k2]["z_max"]
            ax_a.errorbar(
                [i],
                [z2["mean"]],
                yerr=[[z2["mean"] - z2["ci95_lo"]], [z2["ci95_hi"] - z2["mean"]]],
                fmt="^",
                color=AMBER,
                markerfacecolor="white",
                markersize=3.3,
                capsize=1.4,
                linewidth=0.85,
                label="S2 (cusp $\\rho>4.5$)" if i == 0 else None,
            )
        z3 = a3[k3]["z_max"]
        col3 = TEAL if is_null else BLUE
        mk3 = "D" if is_null else "o"
        lbl3 = (
            "S3 null (Neutral $\\mathrm{C}^1$)"
            if k3 == "N22"
            else ("S3 wave (Neutral $\\mathrm{C}^1$)" if k3 == "W1" else None)
        )
        ax_a.errorbar(
            [i + 0.22],
            [z3["mean"]],
            yerr=[[z3["mean"] - z3["ci95_lo"]], [z3["ci95_hi"] - z3["mean"]]],
            fmt=mk3,
            color=col3,
            markersize=3.6,
            capsize=1.5,
            linewidth=1.1,
            label=lbl3,
        )
    ax_a.axhline(2.50, color=BLUE, linestyle="--", linewidth=0.75)
    ax_a.axhline(3.30, color=GRAY, linestyle=":", linewidth=0.75)
    ax_a.set_xticks(xs)
    ax_a.set_xticklabels(
        [lbl for lbl, *_ in arm_rows], fontsize=6.2, rotation=40, ha="right"
    )
    ax_a.set_ylim(1.3, 9.5)
    ax_a.legend(fontsize=5.3, frameon=False, loc="upper left")

    # Panel b: S3 blind focusing error |q_hat - q| on unwarped arms
    _style(
        ax_b,
        "b",
        "S3 blind focusing error $|\\hat{q} - q|$",
        "",
        xlog=False,
        ylog=False,
    )
    b_arms = [row for row in arm_rows if row[0] not in ("Mw4", "Mw1")]
    ys = np.arange(len(b_arms))[::-1]
    for y_pos, (_short_lbl, _, _, k3, is_null) in zip(ys, b_arms, strict=True):
        info = a3[k3]
        qe = info["q_abs_err"]
        col = TEAL if is_null else BLUE
        mk = "D" if is_null else "o"
        ax_b.errorbar(
            [qe["mean"]],
            [y_pos],
            xerr=[[qe["mean"] - qe["ci95_lo"]], [qe["ci95_hi"] - qe["mean"]]],
            fmt=mk,
            color=col,
            markersize=3.6,
            capsize=1.6,
            linewidth=1.1,
        )
        n_arm = info["n"]
        det_k = info["detected_k"]
        lock_k = info["freq_locked_k"]
        ex_k = info["exact_locked_k"]
        tag = (
            f"FP {det_k}/{n_arm}"
            if is_null
            else f"{det_k}/{n_arm}, L{lock_k} (ex {ex_k})"
        )
        ax_b.text(0.029, y_pos, tag, va="center", ha="left", fontsize=5.6, color=INK)
    ax_b.axvline(0.025, color=GRAY, linestyle=":", linewidth=0.7)
    ax_b.axvline(0.035, color=GRAY, linestyle="--", linewidth=0.7)
    ax_b.set_yticks(ys)
    ax_b.set_yticklabels([lbl for lbl, *_ in b_arms], fontsize=6.4)
    ax_b.set_xlim(0.0, 0.068)
    ax_b.set_ylim(-1.45, len(b_arms) - 0.3)
    ax_b.text(
        0.001,
        -1.08,
        "Mw4, Mw1: FP 0/18 ($\\hat q{-}q=+0.43,+0.55$); shear$\\dagger$: FP 2/18",
        fontsize=4.9,
        color=TEAL,
        va="center",
    )

    fig.savefig(HERE / "Fig3.pdf")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated Fig1.pdf, Fig2.pdf, Fig3.pdf in", HERE)
