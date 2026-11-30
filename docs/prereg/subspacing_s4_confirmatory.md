# Preregistered S4 Confirmatory Protocol: Sub-2 Non-Triangulated Cone-Margin Refinement, Brinkmann Curved-Valley Scaling, and Genuine Sub-Discreteness Wave Detection

**Status:** Pre-Data Design (`P4` — frozen pre-data prior to `F4` and `R4`).  
**Context:** Preserves `S1` (`36e551a`), `S2` (`022166c`), and `S3` (`b1c1f58`, `28/28` gates passed at scaling exponent $\alpha = 2.0$, $N = 2^{22}\text{--}2^{23}$, full rest-frame cycle $\ge 1.12\,\ell_{\text{phys}}$) verbatim as the pair-triangulation baseline. `S4` tests whether replacing intermediate pair triangulation with **joint global causal-cone refinement + matched-shell spin-2 Rao spectroscopy** breaks the $\alpha = 2$ triangulation ceiling and detects circular vacuum gravitational waves strictly inside the sub-discreteness regime ($\lambda_{\text{rest}}/\ell_{\text{phys}} < 1$) at $\alpha \approx 1.85$ ($N \le 16{,}384$, a $1{,}024\times$ event reduction relative to $2^{24}$).

## 1. Scientific Protocol & Blind Observer Contract (Fixed Before `P4`)

1. **Clean-Room Blindness (`experiments/exploratory/subspacing_cone_observer.py`):**
   The observer receives **only** a strict causal-order query callback `order_query(rows, cols)` (packed on GPU into `fwd_bits`, `bwd_bits`), event count $N$, and a deterministic observer RNG seed `obs_seed = seed + 5000`. It imports **no** truth-side geometry, metric, coordinate, or sprinkling symbol (`subspacing_wave_sim`, `WaveGeometry`, `OrderOracle`, `quad`, `intrinsic_weyl`).

2. **Unified Blind Reconstruction Pipeline (`BlindConeObserver.refine_and_score`):**
   - **Stage 0 (3D-Spanning Anchor Volume Init):** Draw 4 candidate $10\times 10$ ordered anchor bicliques from order-only past/future fractions $(p_i, f_i)$ and keep the draw maximizing the 3rd Gram singular value $\sigma_3$ to prevent coplanar anchor folds, followed by secondary 64-anchor triangulation and $10^{-5}$ twin-breaking micro-jitter.
   - **Stage 1–2 (Balanced Hard-Wall Untangling + Exact $v=0$ Snap):** L-BFGS-B on one-sided diamond hard-wall logistic barrier $\beta \in (25, 100, \mathrm{clip}(0.05 N, 200, 600))$ followed by squared-hinge snap (`margin = 0`, `tip_weight = 20`; up to 2 deterministic anchor attempts if $v > 0$).
   - **Stage 3 (Two-Stage Conformal Gauge & Internal Volume Lock):** Isotropic $q=0$ conformal boost/dilation centering over $(\log\lambda, \vec{\eta})$ followed by 256-direction Fibonacci $S^2$ scan and multi-start 7-parameter $(q, G_7/SO(2))$ density MLE (`q_mle0`). Whenever `q_mle0 > 2.2` (strong background focusing contrast, 100% blind trigger), run 2 self-consistent passes coupling `hinge(margin=0)` with exact 12-point Gauss–Legendre $\mathrm{Beta}(2,2)$ internal $(p_i, f_i)$ volume fidelity annealed to $\lambda_{pf} = 0$, pulling coordinates off the cubic Brinkmann Ricci-focusing valley wall.
   - **Stage 4 (Zero-Evacuation Polish & Matched-Shell Spin-2 Rao Spectrum):** Gentle polish at `margin = 0.25/N` (with `margin = 0` safety fallback if any violation appears), preserving the tight $[0.25/N, 2/N]$ contact shell. Evaluate the oriented tight-shell spin-2 quadrupole Rao score at matched inverse width $\beta_{\text{score}} = 0.5 N$ (`min_da = 0.05`), apply $C^\infty$ compact support windowing ($|u| < 0.38$, $|v - 0.5| < 0.38$, $|\vec{y}|^2 < 0.12$) and weighted quadratic $(1, u, u^2)$ detrending (orthogonally removing smooth static/linear Weyl shear), and maximize normalized Fourier amplitude over the fixed blind grid `FREQUENCIES = [36, 320]` (step `2.0`, `143` bins) and a Fisher-scaled $5\times 5\times 3 = 75$-point local gauge grid around the blind MLE.

3. **Brinkmann Curved-Valley Scaling Probe (`experiments/exploratory/brinkmann_valley_probe.py`):**
   On conformally flat `background` realizations ($q = 4.0$, $N \in \{2048, 4096, 8192\}$), apply the exact nonlinear Schwarzian/Brinkmann co-moving cubic soft mode $\bigl(a+\delta a,\;\sqrt{1+\delta a'}\vec{Y},\;b+\tfrac{1}{2}\tfrac{\delta a''}{1+\delta a'}|\vec{Y}|^2\bigr)$ with $\delta a = 0.25\,u_0(1-4u_0^2)$ and project back onto the exact $v = 0$ causal realization space via proximal minimal displacement to measure the saturated curved-valley width $\sigma_u^{\text{valley}}(N) \propto N^{-\gamma_{\text{valley}}}$ and verify non-convexity ($v_{\text{mid}} > 0$ on the midpoint chord).

4. **Scope Boundary (Declared Pre-Data):**
   At deeper exponent $\alpha = 1.65$ ($N \le 16{,}384$, $r \le 356$), exploratory controls showed that single-event Route-C shear absorption leaves a universal $\sim 43\%$ multi-event Weyl amplitude whose finite-$N$ prefactor ($\approx 2.1$) sits below the blind extreme-value floor at $N = 16{,}384$ (requiring $N \sim 10^5$). `S4` therefore freezes its confirmatory sub-2 detection claims at $\alpha = 1.85$.

## 2. Seed Budget & Strict Disjointness (`54M` Decade)

All `S4` integer seeds reside strictly inside `54_000_000 .. 54_999_999`, verified disjoint via `seed_windows.py` against all spent ranges:
- `0 .. 1_999_999`: All exploratory pilots (including `880_000..889_999` committed in `docs/paper/subspacing_wave/data/exploratory_s4_cone_pilot.json`) and `P11/P12` experimental
- `2_000_000 .. 49_999_999`: `P12`–`P14` campaigns and reservations
- `51_000_000 .. 53_999_999`: Frozen `S1` (`51M`), `S2` (`52M`), and `S3` (`53M`) confirmatory campaigns

| Arm | Geometry / Condition | $N$ | $r$ ($\lambda_{\text{rest}}/\ell_{\text{phys}}$) | `n` | Seed Block (`54M`) | Role |
|---|---|---:|---|---:|---|---|
| `N8_q4` | `background`, $q=4.0$ | `8192` | `130` | `18` | `54_000_000..017` | Primary null ($N=8192, q=4$) |
| `N16_q4` | `background`, $q=4.0$ | `16384` | `190` | `14` | `54_100_000..013` | Primary null ($N=16384, q=4$) |
| `M_warp_q4` | `warped_background`, $q=4.0$ | `8192` | `130` | `14` | `54_200_000..013` | Misspecified curved Ricci null |
| `M_shear_q4` | `sheared_background`, $q=4.0$ | `8192` | `130` | `14` | `54_210_000..013` | Smooth non-oscillatory Weyl null |
| `W2_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `2048` | `62` (`1.04`) | `14` | `54_300_000..013` | Ladder rung 1 (onset) |
| `W4_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `4096` | `90` (`0.85`) | `16` | `54_310_000..015` | Ladder rung 2 (sub-spacing) |
| `W8_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `8192` | `130` (`0.70`) | `18` | `54_320_000..017` | Ladder rung 3 (sub-spacing) |
| `W8p_q4` | Poisson($8192$), `circular_wave`, $q=4.0$ | `8192` | `130` (`0.70`) | `16` | `54_330_000..015` (+ $\phi$ `54_335_000..015`) | Poisson-$N$ & random-phase check |
| `W16_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `16384` | `190` (**`0.57`**) | `16` | `54_340_000..015` | Ladder rung 4 (deep sub-spacing) |
| `N16_q1` | `background`, $q=1.0$ | `16384` | `190` | `22` | `54_400_000..021` | Weak-focusing null ($q=1.0$) |
| `W16_q1` | `circular_wave`, $q=1.0, \alpha=1.85$ | `16384` | `190` (**`0.61`**) | `22` | `54_410_000..021` | Weak-focusing sub-spacing wave |
| `V_valley_q4` | Brinkmann valley (`background`, $q=4.0$) | `2048,4096,8192` (`6` ea) | — | `18` | `54_500_000..017` | Curved-valley $\gamma_{\text{valley}}$ & non-convexity |
| **Total** | | | | **202** | | Expected RTX 5090 runtime ~125 min |

## 3. Fixed Thresholds & Two-Sided 95% CI Gates ($\ge 93\%$ Pre-Data Power)

- **Fixed Thresholds (Locked Pre-Data from `exploratory_s4_cone_pilot.json`):** `Z_TH = 3.75` (`0/34` pilot nulls $\ge 3.75$ across all 5 null regimes: `P_N8_q4` max `2.89`, `P_N16_q4` max `3.20`, `P_WARP_q4` max `2.61`, `P_SHEAR_q4` max `3.21`, `P_N16_q1` max `3.69`), and frequency-lock half-width `LOCK_HALF_WIDTH = 4.0` (`±2` grid steps).
- **House Rule (`AGENTS.md` / `docs/prereg/p14_weyl_curvature.md` §6):** Every proportion gate uses two-sided 95% Wilson CI, every single-sample accuracy/mean gate uses two-sided 95% Student-$t$ CI, every two-sample separation gate uses two-sided 95% Welch–Satterthwaite $t$-CI, and every log-log scaling exponent uses two-sided 95% OLS Student-$t$ CI. Every gate is sized for **$\ge 90\%$ power** (minimum realized pre-data power across all 20 gates: **`93.2%`**).

| Gate | Estimand | Pass Criterion (Two-Sided 95% CI) | Exploratory Pilot (`881k..883k`) | Pre-Data Power |
|---|---|---|---|---:|
| **G0** | Exact $v=0$ feasibility (`170` conformally embeddable spectral + `18` valley runs; excludes macroscopic Weyl `M_shear_q4`) | `188/188` achieve `viols == 0` and interior diamond `tip_min > 0` | `58/58` spectral + `18/18` valley (`100%`) | **>99%** |
| **G1** | Standard $q=4$ null FPR (`N8_q4 + N16_q4`, `n=32`) | Wilson upper95 $\le 0.21$ ($\le 2/32$) | `0/16` (`max 3.20`); conservative $p=0.025$ | **95.5%** |
| **G1m** | Curved/sheared null FPR (`M_warp_q4 + M_shear_q4`, `n=28`) | Wilson upper95 $\le 0.24$ ($\le 2/28$) | `0/12` (`max 3.21`); conservative $p=0.030$ | **94.9%** |
| **G1q** | Weak-focusing $q=1$ null FPR (`N16_q1`, `n=22`) | Wilson upper95 $\le 0.30$ ($\le 2/22$) | `0/6` (`max 3.69`); conservative $p=0.030$ | **97.2%** |
| **G2a** | Blind focusing accuracy on $q=4$ nulls (`N8_q4 + N16_q4`, `n=32`) | `mean(\|\hat{q}-4\|)` Student-$t$ upper95 $\le 0.20$ | `0.127 ± 0.067` | **>99.9%** |
| **G2b** | Blind focusing accuracy on $q=1$ nulls (`N16_q1`, `n=22`) | `mean(\|\hat{q}-1\|)` Student-$t$ upper95 $\le 0.20$ | `0.088 ± 0.087` | **>99.9%** |
| **G3a** | Sub-spacing onset `W4_q4` ($N=4096, 0.85\,\ell_{\text{phys}}$, `n=16`) lock rate | Wilson lower95 $\ge 0.55$ ($\ge 13/16$ within `±4` of `90`) | `6/6` (`100%`); conservative $p=0.90$ | **93.2%** |
| **G3b** | `W4_q4` (`n=16`) vs `N8_q4` (`n=18`) Welch $Z$ separation | Welch lower95 $\ge +0.45$ | `3.44 ± 0.25` vs `2.45 ± 0.36` (`+0.99`) | **99.8%** |
| **G4a** | `W8_q4` ($N=8192, 0.70\,\ell_{\text{phys}}$, `n=18`) TPR | Wilson lower95 $\ge 0.60$ ($\ge 15/18$ with $Z \ge 3.75$) | `6/6` (`min 4.36`); conservative $p=0.92$ | **94.9%** |
| **G4b** | `W8_q4` (`n=18`) vs `N8_q4` (`n=18`) Welch $Z$ separation | Welch lower95 $\ge +1.50$ | `4.83 ± 0.52` vs `2.45 ± 0.36` (`+2.37`) | **>99.9%** |
| **G4c** | `W8_q4` (`n=18`) frequency lock rate | Wilson lower95 $\ge 0.60$ ($\ge 15/18$ within `±4` of `130`) | `6/6` (`100%`); conservative $p=0.92$ | **94.9%** |
| **G4pa** | Poisson-$N$ `W8p_q4` (`n=16`) TPR & lock rate | Both Wilson lower95 $\ge 0.55$ ($\ge 13/16$) | Matched to `W8_q4`; conservative $p=0.90$ | **93.2%** |
| **G4pb** | Poisson-$N$ `W8p_q4` (`n=16`) vs `N8_q4` (`n=18`) Welch separation | Welch lower95 $\ge +1.30$ | Conservative `4.70 ± 0.60` vs `2.45 ± 0.36` | **99.9%** |
| **G5a** | Deep sub-spacing `W16_q4` ($N=16384, \mathbf{0.57\,\ell_{\text{phys}}}$, `n=16`) TPR | Wilson lower95 $\ge 0.60$ ($\ge 14/16$ with $Z \ge 3.75$) | `6/6` (`min 4.55`); conservative $p=0.94$ | **93.3%** |
| **G5b** | `W16_q4` (`n=16`) vs `N16_q4` (`n=14`) Welch $Z$ separation | Welch lower95 $\ge +1.80$ | `5.44 ± 0.76` vs `2.46 ± 0.34` (`+2.98`) | **>99.9%** |
| **G5c** | `W16_q4` (`n=16`) lock rate & blind `q` accuracy | Lock Wilson lo95 $\ge 0.60$ ($\ge 14/16$) AND `mean(\|\hat{q}-4\|)` hi95 $\le 0.12$ | Lock `6/6` ($p=0.94$); `\|dq\| = 0.044 ± 0.033` | **93.3%** |
| **G6** | Sub-2 positive scaling exponent $s = d\ln Z / d\ln N$ (`W2+W4+W8+W16`, `n=64`) | OLS slope two-sided 95% Student-$t$ lower bound $\ge +0.20$ | Pilot slope `+0.354 ± 0.038` (theory `+0.419`) | **>99.9%** |
| **G7a** | Weak-focusing `W16_q1` ($q=1, N=16384, \mathbf{0.61\,\ell_{\text{phys}}}$, `n=22`) lock & TPR | Both Wilson lower95 $\ge 0.45$ ($\ge 15/22$) | `5/6` (`83.3%`) both; conservative $p=0.80$ | **94.4%** |
| **G7b** | `W16_q1` (`n=22`) vs `N16_q1` (`n=22`) Welch $Z$ separation | Welch lower95 $\ge +0.60$ | `4.37 ± 1.08` vs `2.85 ± 0.49` (`+1.53`) | **94.8%** |
| **G8** | Brinkmann curved-valley exponent $\gamma_{\text{valley}} = -d\ln u_{\text{rms}}/d\ln N$ (`V_valley_q4`, `n=18`) & chord non-convexity | OLS $\gamma_{\text{valley}}$ two-sided 95% CI lower bound $\ge 0.65$ (strictly $> 0.50$) AND `18/18` midpoint chord `v_mid_chord >= 20` | Part-1 $\gamma_{\text{valley}} \approx 0.83$, chord viols `150..245` | **>99.9%** |

**Overall Campaign Verdict:** `CONFIRMED` iff all 20 preregistered two-sided 95% CI gates (`G0` through `G8`) pass simultaneously; `MIXED_OR_FAIL` reported verbatim otherwise.
