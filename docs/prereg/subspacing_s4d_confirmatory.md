# Preregistered S4d Confirmatory Protocol: De-Quadrupoled Cone-Overlap Initialization, Independent Ball-Expansion Portfolio, and Sub-2 Gravitational Wave Detection (`57M` Decade)

**Status:** Pre-Data Design (`P4d` — frozen pre-data prior to `F4d` and `R4d`).  
**Supersedes:** Preserves `S1` (`36e551a`), `S2` (`022166c`), `S3` (`b1c1f58`), and the fail-closed `G0` operational aborts `S4` (`384b558`, `54M`), `S4b` (`52a33bf`, `55M`), and `S4c` (`fb5c6a3`, `56M`). None of the primary sub-spacing confirmatory wave arms (`W8_q4`, `W8p_q4`, `W16_q4`, `W16_q1`) were executed in `S4`, `S4b`, or `S4c`, no scientific verdict was produced, and all 20 statistical gates (`G0`–`G8`), thresholds (`Z_TH = 3.75`, `LOCK_HALF_WIDTH = 4.0`), and sample sizes (`202` runs) remain **identical** to `docs/prereg/subspacing_s4_confirmatory.md`.

## 1. Root-Cause Topological Remediation Entering `S4d` (Verified Pre-Data Across 200 `<1M` Seeds)

1. **Metric-Free De-Quadrupoled Cone-Overlap Initialization (`quad_free_ochiai_init`):** Computes normalized past/future causal-cone overlap against `512` mid-belt landmarks (`cone_overlap_k`), extracting transverse $(Y_1, Y_2)$ modes first and projecting out all degree-`1..3` transverse polynomials before extracting the longitudinal $Z$ mode (eliminating the $q=4.0$ quadrupole sheet fold; linear $R^2 \approx 0.74\text{--}0.81$ on all three spatial axes).
2. **Scale-Matched 20/24-Restart Portfolio (`untangle_skeleton`):** Cycles `quad_free_ochiai_init`, unbiased `blind_volume_init` (`N >= 8192` primary), and independent isotropic 3D Gaussian `tiny_ball_init` expansions (`betas = (2.5, 8.0, 30.0, 100.0, c_top)`; `24` max restarts for `N <= 4096`, `20` for `N >= 8192`), eliminating correlated anchor-fold failures across restarts (verified `200 / 200` `viols == 0` and `tip_min > 0` on `<1M` seeds `887_000..887_199` across `W2_q4`, `W4_q4`, `W8_q4`, `W16_q4`, `N8_q4`, `N16_q4`, `M_warp_q4`, `N16_q1`, and `W16_q1`).
3. **Fast-Path Phase Regularity, Outer Null-Corner Relocation, and Shielded Hybrid Finish:** Preserves the smooth `c_top` primary fast path (`polish_strict_feasible`) and piloted `q_mle0 > 2.2` internal `(p, f)` volume lock (`pf_volume_loss_grad_xq`), engaging the $N^2$-scaled log-barrier continuation ($\beta_{\text{cap}} = \max(6{,}400,\, 4\times 10^{-4} N^2)$), exact outer null-corner rim relocation (`relocate_residual_points`), and shielded hybrid penalty (`hardtip + gamma * hinge(2e-6)`) strictly when `v_h > 0`.

## 2. Seed Budget & Strict Disjointness (`57M` Decade)

All `S4d` seeds reside strictly inside `57_000_000 .. 57_999_999`, verified disjoint via `seed_windows.py` against `<1M` exploratory/stress pilots (`0..999_999`), `P11`–`P14` (`1M..49.99M`), `S1` (`51M`), `S2` (`52M`), `S3` (`53M`), and retired `S4` (`54M`), `S4b` (`55M`), and `S4c` (`56M`).

| Arm | Geometry / Condition | $N$ | $r$ ($\lambda_{\text{rest}}/\ell_{\text{phys}}$) | `n` | Seed Block (`57M`) |
|---|---|---:|---|---:|---|
| `N8_q4` | `background`, $q=4.0$ | `8192` | `130` | `18` | `57_000_000..017` |
| `N16_q4` | `background`, $q=4.0$ | `16384` | `190` | `14` | `57_100_000..013` |
| `M_warp_q4` | `warped_background`, $q=4.0$ | `8192` | `130` | `14` | `57_200_000..013` |
| `M_shear_q4` | `sheared_background`, $q=4.0$ | `8192` | `130` | `14` | `57_210_000..013` |
| `W2_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `2048` | `62` (`1.04`) | `14` | `57_300_000..013` |
| `W4_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `4096` | `90` (`0.85`) | `16` | `57_310_000..015` |
| `W8_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `8192` | `130` (`0.70`) | `18` | `57_320_000..017` |
| `W8p_q4` | Poisson($8192$), `circular_wave`, $q=4.0$ | `8192` | `130` (`0.70`) | `16` | `57_330_000..015` (+ $\phi$ `57_335_000..015`) |
| `W16_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `16384` | `190` (**`0.57`**) | `16` | `57_340_000..015` |
| `N16_q1` | `background`, $q=1.0$ | `16384` | `190` | `22` | `57_400_000..021` |
| `W16_q1` | `circular_wave`, $q=1.0, \alpha=1.85$ | `16384` | `190` (**`0.61`**) | `22` | `57_410_000..021` |
| `V_valley_q4` | Brinkmann valley (`background`, $q=4.0$) | `2048,4096,8192` (`6` ea) | — | `18` | `57_500_000..017` |
| **Total** | | | | **202** | |

## 3. Frozen Two-Sided 95% CI Gates (`Z_TH = 3.75`, `LOCK_HALF_WIDTH = 4.0`)

All 20 gates (`G0` through `G8`) and two-sided 95% CI constructions are identical to `docs/prereg/subspacing_s4_confirmatory.md` §3 (`G0` requires `188/188` `viols == 0` and `tip_min > 0` across all conformally embeddable runs, enforced with an immediate fail-closed campaign guard). Verdict is `CONFIRMED` iff all 20 gates pass simultaneously.
