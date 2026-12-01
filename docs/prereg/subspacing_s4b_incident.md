# S4b Incident — Automatic Fail-Closed Abort at Job 27 (`N16_q4 s=55100008`), `55M` Retired

This document records an **automatic fail-closed operational abort**, not a scientific verdict (`docs/prereg/frozen/subspacing_s4b/incident.json`). `S4b` (`P4b = 58a1626`, `F4b = 53b1ceb`) completed `26 / 202` null runs with `26 / 26` (`100%`) `viols == 0` (`18/18` `N8_q4` max $Z = 3.01$, `8/8` `N16_q4` max $Z = 3.47$; `0` wave runs executed) and automatically aborted fail-closed on job `27` (`N16_q4 s=55100008`, `viols = 15445`, `tip_min = [-4.55e-7, -2.67e-8]`). `S4b` produces **no scientific verdict**, and the entire `55_000_000 .. 55_999_999` seed decade is **permanently retired**.

## Exact Root Cause From `incident.json`

1. **Premature 3-Attempt Plateau Stop (`max(vh_hist[-3:])/min(vh_hist[-3:]) < 1.25`):** At $N = 16{,}384$, folded initializations starting directly at `beta = 25.0` (width $1/25 = 0.04 \ll 0.3$) clustered around `v_h ~ 14k–17k` (`ratio < 1.25`), falsely triggering the non-conformal plateau stop after 3 attempts (`248s`) instead of untangling globally from a wide initial scale (`beta = 4 -> 16 -> 64 -> 256`).
2. **Zero Diamond Boundary Buffer (`tip_margin = 0`):** Allowing events to sit within `-4.5e-7` of $T = |\vec{z}|$ caused `n2h >= 0` inside `fix_conformal_gauge_and_q_blind`, returning the `1e12` penalty ceiling (`q_mle0 = 4.0` unoptimized) and violating `tip_min > 0`.
