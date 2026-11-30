# S4c Operational Incident Record: Fail-Closed `G0` Abort on Correlated Anchor-Triangulation Fold (`56M` Retired)

**Date:** 2026-11-30  
**Campaign:** `subspacing_s4c` (`P4c = 2439d2e`, `F4c = 2580ca8`)  
**Status:** Operational `G0` Feasibility Abort (`FAIL_CLOSED_G0_ABORT`) — **No Scientific Verdict (`null`)**  
**Retired Seed Decade:** `56_000_000 .. 56_999_999` (permanently spent; never reused)

## 1. What Happened

During execution of `experiments/subspacing_s4c_confirmatory.py --mode campaign` at frozen commit `2580ca8`:

- Jobs `1 .. 78` completed with `78 / 78` exact `viols == 0` and `tip_min > 0` (`18/18` `N8_q4`, `14/14` `N16_q4`, `14/14` `M_warp_q4`, `14/14` `M_shear_q4` — `0 / 60` null runs above `Z_TH = 3.75` — plus `14/14` `W2_q4` and `4/4` `W4_q4`).
- On job `79 / 202` (`W4_q4`, $N = 4{,}096, q = 4.0, r = 90.0$, `seed = 56_310_004`), all `4` restarts of `blind_volume_init` produced a folded spatial embedding (`viols = 4407`, `q_mle0 = 7.564`, `tip_min = [1.82e-4, 2.43e-4]`).
- The built-in fail-closed `G0` guard immediately aborted execution (`exit code 1`) and wrote `docs/prereg/frozen/subspacing_s4c/incident.json`. None of the primary sub-spacing confirmatory wave arms (`W8_q4`, `W8p_q4`, `W16_q4`, `W16_q1`) or `N16_q1` / `V_valley_q4` were executed.

## 2. Root Cause & Governance Disposition

1. **Correlated Flat-$q=0$ Anchor-Triangulation Folds:** Every restart in `S4c` initialized coordinates via `blind_volume_init`, which computes `t_hat` and `r2_hat` from the flat-$q=0$ volume identities $p = (t^2 - r^2)^2, f = ((1-t)^2 - r^2)^2$. At $q = 4.0$ (where longitudinal density varies by $11.7\times$), `r2_hat` is deterministically distorted across the causal set, causing ~10–15% of anchor draws to collapse one spatial axis into a 2D folded sheet (`q_mle0 > 7`) with correlated failure across anchor redraws on the same causal set (`(0.15)^4` tail event across `188` runs).
2. **Seed Retirement:** Pursuant to `AGENTS.md` and `docs/prereg/p14_o4_incident.md`, `docs/prereg/frozen/subspacing_s4c/incident.json` is committed verbatim and the entire **`56_000_000 .. 56_999_999`** seed decade is permanently retired and added to `EXTRA_SPENT_RANGES`.
3. **Pre-Data Remediation for `S4d` (`57M`):** Replace repeated `q=0` anchor-triangulation-only restarts with metric-free **Funk–Hecke causal-comparability spectral initialization** ($\ell = 1$ spherical harmonics of residualized landmark comparability) plus **independent random 3D ball + rank-time restarts** (topologically uncorrelated with $(p, f)$ anchor triangulation), verified across `200 / 200` fresh `<1M` seeds across all regimes prior to freezing `S4d` in `57_000_000 .. 57_999_999`. All statistical gates (`G0`–`G8`) and thresholds (`Z_TH = 3.75`, `LOCK_HALF_WIDTH = 4.0`) remain unchanged.
