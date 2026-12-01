# Preregistered S4c Confirmatory Protocol: Global Multi-Scale Cone Untangling, Open-Diamond Conformal Safety, and Sub-2 Gravitational Wave Detection (`56M` Decade)

**Status:** Pre-Data Design (`P4c` — frozen pre-data prior to `F4c` and `R4c`).  
**Supersedes:** Preserves `S1` (`36e551a`), `S2` (`022166c`), `S3` (`b1c1f58`), the fail-closed `S4` `G0` operational abort (`384b558`, `docs/prereg/subspacing_s4_incident.md`, retiring `54_000_000..54_999_999`), and the fail-closed `S4b` `G0` operational abort (`52a33bf`, `docs/prereg/subspacing_s4b_incident.md`, retiring `55_000_000..55_999_999`). Neither `S4` nor `S4b` executed any wave job (`0 / 102` wave runs) or produced a scientific verdict, and all statistical gates (`G0`–`G8`), thresholds (`Z_TH = 3.75`, `LOCK_HALF_WIDTH = 4.0`), and sample sizes (`202` runs) remain **identical** to `docs/prereg/subspacing_s4_confirmatory.md`.

## 1. Root-Cause Numerical Remediation Entering `S4c` (Verified Pre-Data on `<1M` Seeds)

Post-incident diagnostics on `<1M` exploratory seeds (`886_000..886_009` and `886_100..886_123`) isolated and closed three purely numerical edge cases at $N = 16{,}384$:

1. **Global-Scale Coarse Log-Barrier Initiation ($\beta = 6.0$):** Starting the smooth log-barrier ramp at $\beta = 25.0$ gave logistic transition width $4/\beta = 0.16$, smaller than diamond-scale anchor folds. Prepending global $\beta = 6.0$ (`beta = (6.0, 25.0, 100.0, c_top)`, transition width $4/\beta = 0.67$) untangled `10 / 10` (`100%`) fresh $N = 16{,}384, q = 4.0$ seeds (`886_000..886_009`) on the very first attempt (`~34k` local shell pairs prior to hinge projection), and the premature `vh_hist` plateau heuristic has been removed in favor of up to `4` unconditional restarts (`if v_h == 0: break`).
2. **Positive Micro-Margin Strict Feasibility Projector (`polish_strict_feasible`):** At exact `margin = 0.0`, the quadratic hinge loss $\frac{1}{2}\max(0, -s_{ij} g_{ij})^2$ has vanishing gradient as $s_{ij} g_{ij} \to 0^-$, allowing L-BFGS-B to terminate at `gtol = 1e-13` with `1`–`2` pairs lingering at $s_{ij} g_{ij} \approx -10^{-13}$. Projecting via positive micro-margins (`1.5e-6 -> 1.5e-7 -> 1.5e-8`) gives nonzero slope $\ge 1.5\times 10^{-8} \gg \text{gtol}$ across $s_{ij} g_{ij} = 0$, achieving exact `viols == 0` in finitely many iterations.
3. **Open-Diamond Conformal Automorphism Guard (`contract_inside_diamond` + `_safe_apply_g7`):** In `S4b`, `fix_conformal_gauge_and_q_blind` checked light-cone validity only on interior-filtered points (`t > 1e-4`) before applying `apply_g7` to all $N$ points; if a single boundary point crossed $\partial I((0,\mathbf{0}),(1,\mathbf{0}))$ (`tip_min = -4.55e-7`), Möbius inversion $x \mapsto x/x^2$ wrapped that single point through conformal infinity and inverted its causal order against ~94% of the diamond (`15,445 / 16,384` violations). `S4c` enforces an exact order-preserving centered Lorentzian contraction (`X' = c + lam * (X - c)`, `min_tip >= 2.0e-4`), boundary-extremal inclusion in subsampled warmstarts, Lie-algebra backtracking `_safe_apply_g7` (`min_tip >= 1.0e-8` on all $N$ points so macroscopic conformal boosts are unconstrained while strictly inside the open diamond, followed by `1.0e-4` centered restoration), and a `1.0e-4` inward CUDA tip wall.

## 2. Seed Budget & Strict Disjointness (`56M` Decade)

All `S4c` seeds reside strictly inside `56_000_000 .. 56_999_999`, verified disjoint via `seed_windows.py` against `<1M` exploratory/stress pilots (`0..999_999`), `P11`–`P14` (`1M..49.99M`), `S1` (`51M`), `S2` (`52M`), `S3` (`53M`), retired `S4` (`54M`), and retired `S4b` (`55M`).

| Arm | Geometry / Condition | $N$ | $r$ ($\lambda_{\text{rest}}/\ell_{\text{phys}}$) | `n` | Seed Block (`56M`) |
|---|---|---:|---|---:|---|
| `N8_q4` | `background`, $q=4.0$ | `8192` | `130` | `18` | `56_000_000..017` |
| `N16_q4` | `background`, $q=4.0$ | `16384` | `190` | `14` | `56_100_000..013` |
| `M_warp_q4` | `warped_background`, $q=4.0$ | `8192` | `130` | `14` | `56_200_000..013` |
| `M_shear_q4` | `sheared_background`, $q=4.0$ | `8192` | `130` | `14` | `56_210_000..013` |
| `W2_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `2048` | `62` (`1.04`) | `14` | `56_300_000..013` |
| `W4_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `4096` | `90` (`0.85`) | `16` | `56_310_000..015` |
| `W8_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `8192` | `130` (`0.70`) | `18` | `56_320_000..017` |
| `W8p_q4` | Poisson($8192$), `circular_wave`, $q=4.0$ | `8192` | `130` (`0.70`) | `16` | `56_330_000..015` (+ $\phi$ `56_335_000..015`) |
| `W16_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `16384` | `190` (**`0.57`**) | `16` | `56_340_000..015` |
| `N16_q1` | `background`, $q=1.0$ | `16384` | `190` | `22` | `56_400_000..021` |
| `W16_q1` | `circular_wave`, $q=1.0, \alpha=1.85$ | `16384` | `190` (**`0.61`**) | `22` | `56_410_000..021` |
| `V_valley_q4` | Brinkmann valley (`background`, $q=4.0$) | `2048,4096,8192` (`6` ea) | — | `18` | `56_500_000..017` |
| **Total** | | | | **202** | |

## 3. Frozen Two-Sided 95% CI Gates (`Z_TH = 3.75`, `LOCK_HALF_WIDTH = 4.0`)

All 20 gates (`G0` through `G8`) and two-sided 95% CI constructions are identical to `docs/prereg/subspacing_s4_confirmatory.md` §3 (`G0` requires `188/188` `viols == 0` and `tip_min > 0` across all conformally embeddable runs, enforced with an immediate fail-closed campaign guard). Verdict is `CONFIRMED` iff all 20 gates pass simultaneously.
