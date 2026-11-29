# Preregistered S3 Confirmatory Protocol: Neutral C1 Whitening, Matched Crossover, and Misspecified Curved Nulls

**Status:** Pre-Data Design Draft (`P3` — frozen pre-data prior to `F3` and `R3`).
**Supersedes:** Preserves `S1` (`36e551a`, `16/18`, low-$\omega$ $1/\omega^2$ failure preserved verbatim) and `S2` (`022166c`, `20/20`, $1/\omega^2 + 1/\omega^4$ with $2\sqrt{\rho - 4.5}$ cusp documented verbatim) as historical records; upgrades the blind spectral detector to resolve independent 3-way review findings prior to journal submission.

## 1. Scientific Changes Entering S3 (Fixed Before Freezing `P3`)

1. **Asymptotically Neutral $\mathrm{C}^1$ Fisher-Consistent Whittle Loss ($\tau = 3.0$):**
   Replacing `S2`'s `4.5 + 2*sqrt(rho - 4.5)` cusp (whose derivative spiked at $\rho = 4.5^+$, clamping single-chirality wave peaks into `[2.85, 3.00)` and inflating $c_2$) with the globally smooth $\mathrm{C}^1$ objective:
   $$\psi(\rho) = \begin{cases} \rho, & \rho \le \tau, \\ \tau + b \ln(\rho/\tau) + (\tau - b)(1 - \tau/\rho), & \rho > \tau, \end{cases}
   \qquad b = \frac{1 - (2\tau + 1)e^{-2\tau}}{1 - e^{-2\tau}}, \quad \tau = 3.0 \;(b \approx 0.98509).$$
   Because $b - \rho\,\psi'(\rho) = -(\tau - b)\tau/\rho \to 0^-$ for large $\rho$, narrowband outliers neither collapse $c_2 \to 0$ nor cap peak $Z_{\max}$ at `3.0`. Optimizer convergence (`whittle_converged`) is audited on every spectral run.

2. **Physical Scale & Wavelength Convention:**
   Because the carrier in Rosen coordinates is $\exp(i r u)$ (`lam = 1/r`), `1/r` denotes the **reduced coordinate wavelength** $\lambdabar = 1/r$, whereas one full coordinate cycle spans $2\pi/r$ and the flat-limit diamond height is $T = \sqrt{2}$ (curved physical volume $V = \pi \cdot \text{cdf}(-0.5 \to 0.5)$, $\ell_{\text{phys}} = (V/N)^{1/4}$). All confirmatory tables and claims explicitly separate $\lambdabar/\ell_{\text{phys}}$ from full cycle $(2\pi/r)/\ell_{\text{phys}}$ and rest-frame $\sqrt{2}(2\pi/r)/\ell_{\text{phys}}$, and track exact peak offset $\hat{\omega}_{\text{peak}} - r$ (`±8` lock tolerance) and signed focusing error $\hat{q} - q$ alongside $|\hat{q} - q|$.

3. **Misspecified Smooth Curved Non-Wave Nulls (`warped_background`):**
   Out-of-family diagonal isotropic spacetimes $\mathrm{d}s^2 = -2\,\mathrm{d}u\,\mathrm{d}v + a_w(u)^2(\mathrm{d}x_1^2 + \mathrm{d}x_2^2)$ with $a_w(u) = \cos(\sqrt{q}\,u)[1 + 0.18 u - 0.30(u^2 - 1/12)]$ ($E_\lambda \equiv 0$, $C_{abcd} \equiv 0$, strictly positive Null Energy Condition $R_{uu} > 0$) break both $u$-parity and the observer's $\cos(\sqrt{q}\,u)$ focusing template.

4. **Matched `(q = 1.0, N = 2^{23})` Crossover Ladder & Extended Frontier:**
   Both fifth-degree local Weyl jets (`X_weyl_q1_r2`, `X_weyl_q1_r32`) and blind order-only spectral arms (`X_sub_q1_r32`, `X_sub_q1_r48`) are evaluated on the **identical `(q = 1.0, N = 2^{23})` spacetime and density** against a matched `(q = 1.0, N = 2^{23})` null control (`X_null_q1_23`), alongside a deepened high-frequency frontier arm `W4` ($q=4, r=160, N=2^{23}$, $\alpha_{\lambdabar} = 3.14$). (Optional continuity arms `X_weyl_q025_r4`, `X_weyl_q025_r32` at $q=0.25, N=2^{21}$ are also retained.)

## 2. Seed Budget & Strict Disjointness (`53M` Decade)

Spent/reserved integer seed ranges verified disjoint before execution:
- `<1M` (`0..999_999`): Legacy & Steps 1–3b exploratory pilots (including `782_000..786_999`)
- `1_000_000..49_999_999`: `P11`–`P14` campaigns (`seed_windows.py`)
- `51_000_000..51_999_999`: Frozen `S1` campaign
- `52_000_000..52_999_999`: Frozen `S2` campaign
- **`53_000_000..53_999_999`**: Reserved exclusively for `S3`

| Arm | Geometry / Condition | `n` | Seed Block (`53M`) | Role |
|---|---|---:|---|---|
| `N22` | `background`, $q=4, N=2^{22}$ | 28 | `53_000_000..027` | Null control ($2^{22}$) |
| `N23` | `background`, $q=4, N=2^{23}$ | 28 | `53_100_000..027` | Null control ($2^{23}$) |
| `X_null_q1_23` | `background`, $q=1, N=2^{23}$ | 32 | `53_600_000..031` | Matched crossover null |
| `M_warp_q4` | `warped_background`, $q=4, N=2^{22}$ | 18 | `53_700_000..017` | Misspecified curved null ($q=4$) |
| `M_warp_q1` | `warped_background`, $q=1, N=2^{22}$ | 18 | `53_710_000..017` | Misspecified curved null ($q=1$) |
| `W1` | `circular_wave`, $q=4, r=64, N=2^{22}$ ($\alpha_{\lambdabar}=3.67$) | 32 | `53_200_000..031` | Primary wave |
| `W1p` | Poisson($2^{22}$), rand $\phi$, $q=4, r=64$ | 32 | `53_300_000..031` (+ $\phi$ `53_310_000..031`) | Poisson/phase robustness |
| `W2` | `circular_wave`, $q=4, r=96, N=2^{23}$ ($\alpha_{\lambdabar}=3.49$) | 32 | `53_400_000..031` | Mid sub-discreteness |
| `W3` | `circular_wave`, $q=4, r=128, N=2^{23}$ ($\alpha_{\lambdabar}=3.29$) | 32 | `53_500_000..031` | High sub-discreteness |
| `W4` | `circular_wave`, $q=4, r=160, N=2^{23}$ ($\alpha_{\lambdabar}=3.14$) | 28 | `53_800_000..027` | Extended frontier |
| `X_sub_q1_r32` | `circular_wave`, $q=1, r=32, N=2^{23}$ | 24 | `53_610_000..023` | Matched crossover spectral |
| `X_sub_q1_r48` | `circular_wave`, $q=1, r=48, N=2^{23}$ | 24 | `53_620_000..023` | Matched crossover spectral |
| `X_weyl_q1_r2` | Weyl jet, $q=1, r=2, N=2^{23}$ | 12 | `53_630_000..011` (+ lm `53_635_000..011`) | Matched crossover Weyl (long) |
| `X_weyl_q1_r32` | Weyl jet, $q=1, r=32, N=2^{23}$ | 12 | `53_640_000..011` (+ lm `53_645_000..011`) | Matched crossover Weyl (collapse) |
| `X_weyl_q025_r4` | Weyl jet, $q=0.25, r=4, N=2^{21}$ | 8 | `53_650_000..007` (+ lm `53_655_000..007`) | Low-$q$ Weyl benchmark |
| `X_weyl_q025_r32` | Weyl jet, $q=0.25, r=32, N=2^{21}$ | 8 | `53_660_000..007` (+ lm `53_665_000..007`) | Low-$q$ Weyl collapse |
| **Total** | | **368** | | Expected RTX 5090 runtime ~95 min |

## 3. Fixed Detection Protocol & Two-Sided 95% CI Gates (`Z_th = 2.50`)

- **Fixed Threshold:** `Z_th = 2.50`, locked pre-data on `42` disjoint exploratory `S3` pilot nulls (`782_000..786_511` under the exact Neutral $\mathrm{C}^1$ $\tau=3.0$ observer: `0/42 >= 2.50`, max = `2.342`, empirical mean $\approx 1.98$, SD $\approx 0.18$, LF pile-up `1/42 = 2.4%`, committed in `docs/paper/subspacing_wave/data/exploratory_s3_neutral_pilot.json`).
- **Two-Sided 95% CI Rule (`docs/prereg/p14_weyl_curvature.md` §6):** Every proportion uses two-sided 95% Wilson CI (`z = Phi^{-1}(0.975)`), every single-sample mean uses two-sided 95% Student-$t$ CI, and every two-sample separation uses two-sided 95% Welch–Satterthwaite $t$-CI. All gates are sized pre-data for **$\ge 90\%$ power** against committed exploratory pilots.

| Gate | Estimand | Pass Criterion (Two-Sided 95% CI) | Sizing Assumption (Pilot) | Pre-Data Power |
|---|---|---|---|---:|
| **G0** | Optimizer & fit health (all `328` subspacing runs) | `328/328` converged (`whittle_converged`), `c_ref > 0` | Pilot `18/18` on `3b` & `60/60` on `1b` | **>99%** |
| **G1** | Standard null FPR (`N22+N23`, `n=56`) | Wilson upper $\le 0.18$ ($\le 4/56$) | Pilot `0/16`; conservative `p=0.03` | **97.4%** |
| **G1b** | Standard null LF pile-up (`\omega \le 32`, `n=56`) | Wilson upper $\le 0.20$ ($\le 5/56$) | Pilot `0/16`; chance `3/59=0.051` | **94.0%** |
| **G1m** | Misspecified curved null FPR (`M_warp_q4+q1`, `n=36`) | `36/36` `c_ref > 0`, Wilson upper $\le 0.20$ ($\le 2/36$) | Pilot `0/16` (`max 2.30`); `p=0.03` | **90.7%** |
| **G1q** | Matched crossover null FPR (`X_null_q1_23`, `n=32`) | Wilson upper $\le 0.21$ ($\le 2/32$) | Pilot `0/10` (`q1`); `p=0.03` | **93.0%** |
| **G2a** | Null calibration residual (`N22+N23`, `n=56`) | `cal_rms` upper95 $\le 1.2\times 10^{-4}$ | Pilot `4.2e-5` | **>99.9%** |
| **G2b** | Null blind `mean(\|\hat{q}-q\|)` (`N22`, `N23`, `X_null_q1_23`) | `N22` $\le 0.035$, `N23` $\le 0.025$, `X_null_q1_23` $\le 0.050$ | Pilots `0.011, 0.008, 0.029` | **>99.9%** |
| **G3a–c** | `W1` (`r=64`, `n=32`) vs `N22` | TPR lo $\ge 0.50$ ($\ge 22/32$), Sep lo $\ge +0.80$, Lock lo $\ge 0.65$ ($\ge 27/32$), `q` hi $\le 0.030$ | Pilot `7/8`, `mean 5.79`, lock `8/8` (`0.85, 0.90`) | **>=90.6%** |
| **G4a–c** | `W1p` (`Poisson`, `n=32`) vs `N22` | TPR lo $\ge 0.50$, Sep lo $\ge +0.70$, Lock lo $\ge 0.65$, `q` hi $\le 0.030$ | Same as `W1` (`0.85, 0.90`) | **>=90.6%** |
| **G5a–c** | `W2` (`r=96`, `n=32`) vs `N23` | TPR lo $\ge 0.50$, Sep lo $\ge +1.00$, Lock lo $\ge 0.65$, `q` hi $\le 0.025$ | Pilot `S2` & `W1/W3` (`0.88, 0.90`) | **>=90.6%** |
| **G6a–c** | `W3` (`r=128`, `n=32`) vs `N23` | TPR lo $\ge 0.50$, Sep lo $\ge +0.90$, Lock lo $\ge 0.65$, `q` hi $\le 0.025$ | Pilot `S2` + `r160` (`0.85, 0.90`) | **>=90.6%** |
| **G7a–c** | `W4` (`r=160, 2^23`, `n=28`) vs `N23` | TPR lo $\ge 0.50$ ($\ge 20/28$), Sep lo $\ge +0.55$, Lock lo $\ge 0.60$ ($\ge 22/28$), `q` hi $\le 0.025$ | Pilot `5/6`, `mean 3.67`, lock `6/6` (`0.80, 0.90`) | **>=91.0%** |
| **G8a–b** | Matched Weyl `q=1, 2^23` (`n=12` each) | `r=2` `electric_ratio` lo95 $\ge 0.65$; `r=32` hi95 $\le 0.10$ | Pilot `0.877±0.071`, `0.031±0.016` | **>99.9%** |
| **G8c** | Matched `X_sub_q1_r32` (`q=1, 2^23`, `n=24`) vs `X_null_q1_23` | TPR lo $\ge 0.50$, Lock lo $\ge 0.60$, Sep lo $\ge +1.00$ | Pilot `4/4`, `4.56±0.79` (`0.85, 0.90`) | **>=91.5%** |
| **G8d** | Matched `X_sub_q1_r48` (`q=1, 2^23`, `n=24`) vs `X_null_q1_23` | TPR lo $\ge 0.50$, Lock lo $\ge 0.60$, Sep lo $\ge +0.75$ | Pilot `4/4`, `4.30±1.26` (`0.85, 0.90`) | **>=91.5%** |
| **G9a–b** | Low-$q$ Weyl benchmark (`q=0.25, 2^21`, `n=8` each) | `r=4` lo95 $\ge 0.65$; `r=32` hi95 $\le 0.10$ | `S1/S2` `0.749, 0.012` | **>99.9%** |

**Overall Campaign Verdict:** `CONFIRMED` iff every preregistered gate passes simultaneously; `MIXED_OR_FAIL` reported verbatim otherwise.
