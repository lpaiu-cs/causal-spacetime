# Preregistered S4b Confirmatory Protocol: Unbiased Anchor Untangling, Strict v=0 Monotonicity, and Sub-2 Gravitational Wave Detection (`55M` Decade)

**Status:** Pre-Data Design (`P4b` — frozen pre-data prior to `F4b` and `R4b`).  
**Supersedes:** Preserves `S1` (`36e551a`), `S2` (`022166c`), `S3` (`b1c1f58`), and the fail-closed `S4` `G0` operational abort (`384b558`, `docs/prereg/subspacing_s4_incident.md`, retiring `54_000_000..54_999_999` with `0` wave runs executed and no scientific verdict). `S4b` removes the unpiloted `max sing[2]` flat-Gram selector that caused `S4`'s `G0` abort, enforces a strict `v == 0` monotonicity invariant (`pts_safe`), verifies `8/8` (`100%`) `viols == 0` on disjoint `<1M` seeds (`885_000..885_007`), and executes all 202 held-out jobs in the fresh **`55_000_000 .. 55_999_999`** seed decade with identical statistical gates (`Z_TH = 3.75`, `LOCK_HALF_WIDTH = 4.0`).

## 1. Operational Remediation Entering `S4b` (Verified Pre-Data on `885_000..885_007`)

1. **Unbiased Anchor Biclique Draw (`subspacing_cone_observer.py`):** Accepts the first random $10\times 10$ anchor biclique with non-degenerate rank ratio $\sigma_3 / \sigma_1 \ge 0.02$ rather than maximizing $\sigma_3$ of the misspecified flat-$q=0$ Gram matrix.
2. **Up to 6 Independent Untangling Restarts + Blind Non-Conformal Plateau Stop:** Allows up to `6` independent anchor draws when `v_h > 0`, while terminating after `3` attempts if `min(vh_hist) > 400` and `max / min < 1.25` (macroscopically non-conformally-flat Weyl spacetimes).
3. **Strict `v == 0` Feasibility Invariant (`pts_safe`):** Once Stage 2 attains `v == 0`, neither the softened `(0.35, 0.03, 0.0)` internal $(p_i, f_i)$ volume-lock passes nor the `H0.25` polish is permitted to degrade `viols` back above `0`.

## 2. Seed Budget & Strict Disjointness (`55M` Decade)

All `S4b` seeds reside strictly inside `55_000_000 .. 55_999_999`, verified disjoint via `seed_windows.py` against `<1M` exploratory pilots (`0..999_999`), `P11`–`P14` (`1M..49.99M`), `S1` (`51M`), `S2` (`52M`), `S3` (`53M`), and the retired `S4` incident block (`54M`).

| Arm | Geometry / Condition | $N$ | $r$ ($\lambda_{\text{rest}}/\ell_{\text{phys}}$) | `n` | Seed Block (`55M`) |
|---|---|---:|---|---:|---|
| `N8_q4` | `background`, $q=4.0$ | `8192` | `130` | `18` | `55_000_000..017` |
| `N16_q4` | `background`, $q=4.0$ | `16384` | `190` | `14` | `55_100_000..013` |
| `M_warp_q4` | `warped_background`, $q=4.0$ | `8192` | `130` | `14` | `55_200_000..013` |
| `M_shear_q4` | `sheared_background`, $q=4.0$ | `8192` | `130` | `14` | `55_210_000..013` |
| `W2_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `2048` | `62` (`1.04`) | `14` | `55_300_000..013` |
| `W4_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `4096` | `90` (`0.85`) | `16` | `55_310_000..015` |
| `W8_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `8192` | `130` (`0.70`) | `18` | `55_320_000..017` |
| `W8p_q4` | Poisson($8192$), `circular_wave`, $q=4.0$ | `8192` | `130` (`0.70`) | `16` | `55_330_000..015` (+ $\phi$ `55_335_000..015`) |
| `W16_q4` | `circular_wave`, $q=4.0, \alpha=1.85$ | `16384` | `190` (**`0.57`**) | `16` | `55_340_000..015` |
| `N16_q1` | `background`, $q=1.0$ | `16384` | `190` | `22` | `55_400_000..021` |
| `W16_q1` | `circular_wave`, $q=1.0, \alpha=1.85$ | `16384` | `190` (**`0.61`**) | `22` | `55_410_000..021` |
| `V_valley_q4` | Brinkmann valley (`background`, $q=4.0$) | `2048,4096,8192` (`6` ea) | — | `18` | `55_500_000..017` |
| **Total** | | | | **202** | |

## 3. Frozen Two-Sided 95% CI Gates (`Z_TH = 3.75`, `LOCK_HALF_WIDTH = 4.0`)

All 20 gates (`G0` through `G8`) and thresholds are identical to `docs/prereg/subspacing_s4_confirmatory.md` §3 (each sized pre-data at $\ge 93.2\%$ power; `G0` requires `188/188` `viols == 0` and `tip_min > 0` across all conformally embeddable runs). Verdict is `CONFIRMED` iff all 20 gates pass simultaneously.
