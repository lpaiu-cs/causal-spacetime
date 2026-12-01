"""Hardened clean-room verifier for S4b confirmatory sub-2 results (55M decade)."""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "experiments" / "positive_control"))

import check_subspacing_s4_confirmatory as s4_chk  # noqa: E402
from seed_windows import (  # noqa: E402
    P11_P13_SPENT_RANGES,
    P12_ALLOCATION_DECADE,
    assert_windows_disjoint_and_fresh,
)

FROZEN_Z_TH = s4_chk.FROZEN_Z_TH
FROZEN_LOCK_WIDTH = s4_chk.FROZEN_LOCK_WIDTH
FROZEN_FREQUENCIES = s4_chk.FROZEN_FREQUENCIES.copy()
FROZEN_BLOCKS = [
    (lb, lo + 1_000_000, hi + 1_000_000) for lb, lo, hi in s4_chk.FROZEN_BLOCKS
]


def expected_job_specs() -> list[dict]:
    """Independently specify all 202 frozen S4b jobs in the 55M decade."""
    specs = []
    for s in s4_chk.expected_job_specs():
        row = dict(s)
        row["seed"] = int(row["seed"]) + 1_000_000
        if "phi_seed" in row:
            row["phi_seed"] = int(row["phi_seed"]) + 1_000_000
        specs.append(row)
    return specs


def recompute_and_verify_gates(results: dict, check_job_binding: bool = True) -> dict:
    """Verify exact 55M row binding and recompute all 20 two-sided 95% CI gates."""
    if check_job_binding:
        runs = results["runs"]
        specs = expected_job_specs()
        if len(runs) != len(specs):
            raise AssertionError(f"Expected {len(specs)} runs, got {len(runs)}")
        for r, s in zip(runs, specs, strict=True):
            for k in ("arm", "kind", "n", "q", "mode", "r", "poisson", "seed"):
                if r.get(k) != s[k]:
                    raise AssertionError(f"Row binding mismatch on {k}: {r} vs {s}")
            if s["kind"] == "spectral":
                if bool(r["detected"]) != (float(r["z_scan"]) >= FROZEN_Z_TH):
                    raise AssertionError(f"detected flag mismatch in {r['arm']}")
                if bool(r["freq_locked"]) != (
                    abs(float(r["f_scan"]) - float(r["r"])) <= FROZEN_LOCK_WIDTH
                ):
                    raise AssertionError(f"freq_locked flag mismatch in {r['arm']}")
    return s4_chk.recompute_and_verify_gates(results, check_job_binding=False)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--frozen-dir",
        type=Path,
        default=ROOT / "docs" / "prereg" / "frozen" / "subspacing_s4b",
    )
    parser.add_argument("--skip-replay", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    spent = (
        P11_P13_SPENT_RANGES
        + (P12_ALLOCATION_DECADE,)
        + (
            ("Exploratory & scratch pilots (<1M)", 0, 999_999),
            ("P14 allocation decade", 40_000_000, 49_999_999),
            ("Confirmatory S1 campaign block", 51_000_000, 51_999_999),
            ("Confirmatory S2 campaign block", 52_000_000, 52_999_999),
            ("Confirmatory S3 campaign block", 53_000_000, 53_999_999),
            ("Aborted S4 campaign block (incident 384b558)", 54_000_000, 54_999_999),
        )
    )
    assert_windows_disjoint_and_fresh(
        list(FROZEN_BLOCKS), spent, 55_000_000, 55_999_999, "S4b_check"
    )
    ast_res = s4_chk.audit_observer_ast()
    oracle_res = s4_chk.independent_rosen_order_check(seed=55_300_000)

    results = json.loads((args.frozen_dir / "results.json").read_text("utf-8"))
    prov = s4_chk.verify_manifest_and_provenance(args.frozen_dir, results)
    gates_res = recompute_and_verify_gates(results, check_job_binding=True)
    replays = [] if args.skip_replay else s4_chk.blind_spot_check_runs(results)
    receipt = {
        "audit_passed": True,
        **prov,
        "elapsed_seconds": time.perf_counter() - t0,
        "seed_freshness": (
            "disjoint from S1-S3 (51M-53M), retired S4 (54M), P11-P14, and <1M"
        ),
        "ast_blindness": ast_res,
        "independent_quad_oracle": oracle_res,
        "recomputed_gates": gates_res,
        "spot_replays": replays,
    }
    out = args.frozen_dir / "audit_receipt.json"
    out.write_text(json.dumps(receipt, indent=2), encoding="utf-8", newline="\n")
    print(f"Independent S4b audit PASSED ({gates_res['verdict']}) -> {out}")


if __name__ == "__main__":
    main()
