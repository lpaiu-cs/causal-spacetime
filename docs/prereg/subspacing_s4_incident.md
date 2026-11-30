# S4 Incident — Fail-Closed Protocol Abort at Gate G0, `54M` Retired Without Scientific Verdict

This document records an **operational protocol abort**, not a scientific result, following the repository's fail-closed incident convention (`docs/prereg/p14_o4_incident.md`). The machine-readable record is `docs/prereg/frozen/subspacing_s4/incident.json`. `S4` (`P4 = 87c1008`, `F4 = aec94bf`) produced **no scientific verdict**, no gate may be described as having passed, and the entire `54_000_000 .. 54_999_999` integer seed decade is **permanently retired**.

## 1. What Happened

`S4` launched from the clean frozen commit `aec94bf` (`preflight_code_version = 87c1008`) on RTX 5090. At the 30-minute operator health check (`29 / 202` jobs completed: `18` `N8_q4` and `11` `N16_q4` background null jobs; `0` wave jobs and `0` valley jobs executed), `6 / 29` runs recorded nonzero final cone violations (`viols > 0`: `54000000` `3760`, `54000004` `10891`, `54000012` `7692`, `54000013` `9283`, `54100006` `23573`, `54100007` `131`).

Because frozen Gate `G0` requires strict `188 / 188` (`100%`) `viols == 0` across all conformally embeddable runs, the very first run (`54000000`) already deterministically falsified `G0`. Rather than spending two additional GPU hours on an already-aborted `G0` contract or rescoring `G0` post-hoc (forbidden by `AGENTS.md`), execution was terminated fail-closed and the entire `54_000_000 .. 54_999_999` decade is retired permanently.

## 2. Exact Code-Level Root Cause (Algebra & Diff Between `pilot_s4_sizing.py` and `87c1008`)

In the 64-run exploratory sizing pilot (`881_000..883_105`), `pilot_s4_sizing.py` drew a **single unbiased** $10\times 10$ anchor biclique and achieved `45 / 46` (`97.8%`) `viols == 0` on $q = 4.0$ on the first attempt. Between the pilot and `P4` (`87c1008`), two unpiloted edits were introduced simultaneously into `subspacing_cone_observer.py`:

1. **`max sing[2]` selection on the misspecified flat-$q=0$ Gram matrix (`lines 1060-1134`):** On strongly focused $q = 4.0$ backgrounds, `gram_try` uses flat-$q=0$ approximations `t_hat, r2_hat` from $(\sqrt{p}, \sqrt{f})$. Maximizing the 3rd singular value `sing_try[2]` across 4 random draws systematically selected boundary-skewed anchor sets with the largest non-Euclidean curvature distortion, increasing the per-draw topological fold rate on $q = 4.0$ from $\sim 2.2\%$ to $\sim 40\%$.
2. **Capping restarts at `range(2)` (`line 1391`) + unguarded `lam_pf = 1.0` volume pull:** Two biased draws left a $\sim 0.40^2 \approx 16\%$ residual fold rate, and `qlock` (`lam_pf = 1.0`) lacked a feasibility invariant preserving an already-attained `v == 0` skeleton if `L_pf` re-introduced violations.

## 3. Remediation for `S4b` (`55M` Fresh Seed Decade)

1. `87c1008`, `aec94bf`, `docs/prereg/frozen/subspacing_s4/freeze_manifest.json`, and this incident record remain untouched in git history (`54_000_000 .. 54_999_999` added to `EXTRA_SPENT_RANGES`).
2. `S4b` removes the biased `max sing[2]` selector (reverting to unbiased anchor draws, rejecting only rank-collapsed `sing[2]/sing[0] < 0.02`), restores up to `5` independent anchor restarts with a blind plateau stop for genuinely non-conformal spacetimes, and enforces a strict **`v == 0` monotonicity invariant (`pts_safe`)** across `qlock` and `H0.25`, verified on disjoint `<1M` seeds (`885_000..`) before freezing `P4b -> F4b -> R4b` in `55_000_000 .. 55_999_999`.
