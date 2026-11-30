"""Preregistered confirmatory S4d runner for sub-2 cone-margin wave detection (57M).

Preserves strict P4d -> F4d -> R4d commit provenance on a clean worktree, enforces
seed disjointness against all spent ranges (exploratory <1M, P11-P14, S1 51M,
S2 52M, S3 53M, and retired S4/S4b/S4c blocks 54M-56M), executes 202 held-out
runs on GPU in 57M, and evaluates all 20 two-sided 95% CI gates.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(ROOT / "experiments" / "exploratory"))
sys.path.insert(0, str(ROOT / "experiments" / "positive_control"))

import subspacing_s4_confirmatory as s4_base  # noqa: E402
from seed_windows import (  # noqa: E402
    P11_P13_SPENT_RANGES,
    P12_ALLOCATION_DECADE,
    assert_windows_disjoint_and_fresh,
)

Z_TH = s4_base.Z_TH
LOCK_HALF_WIDTH = s4_base.LOCK_HALF_WIDTH
FREQUENCIES = s4_base.FREQUENCIES.copy()

S4D_WINDOW_FLOOR = 57_000_000
S4D_WINDOW_CEIL = 57_999_999

EXTRA_SPENT_RANGES = (
    ("Exploratory & scratch pilots (<1M)", 0, 999_999),
    ("P14 allocation decade", 40_000_000, 49_999_999),
    ("Confirmatory S1 campaign block", 51_000_000, 51_999_999),
    ("Confirmatory S2 campaign block", 52_000_000, 52_999_999),
    ("Confirmatory S3 campaign block", 53_000_000, 53_999_999),
    ("Aborted S4 campaign block (incident 384b558)", 54_000_000, 54_999_999),
    ("Aborted S4b campaign block (incident 52a33bf)", 55_000_000, 55_999_999),
    ("Aborted S4c campaign block (incident fb5c6a3)", 56_000_000, 56_999_999),
)
ALL_SPENT_RANGES = (
    P11_P13_SPENT_RANGES + (P12_ALLOCATION_DECADE,) + EXTRA_SPENT_RANGES
)

SEED_BLOCKS = [
    ("N8_q4", 57_000_000, 57_000_017),
    ("N16_q4", 57_100_000, 57_100_013),
    ("M_warp_q4", 57_200_000, 57_200_013),
    ("M_shear_q4", 57_210_000, 57_210_013),
    ("W2_q4", 57_300_000, 57_300_013),
    ("W4_q4", 57_310_000, 57_310_015),
    ("W8_q4", 57_320_000, 57_320_017),
    ("W8p_q4_sprinkle", 57_330_000, 57_330_015),
    ("W8p_q4_phase", 57_335_000, 57_335_015),
    ("W16_q4", 57_340_000, 57_340_015),
    ("N16_q1", 57_400_000, 57_400_021),
    ("W16_q1", 57_410_000, 57_410_021),
    ("V_valley_q4", 57_500_000, 57_500_017),
]

FROZEN_SOURCE_PATHS = (
    "docs/prereg/subspacing_s4d_confirmatory.md",
    "docs/prereg/subspacing_s4_incident.md",
    "docs/prereg/subspacing_s4b_incident.md",
    "docs/prereg/subspacing_s4c_incident.md",
    "docs/paper/subspacing_wave/data/exploratory_s4_cone_pilot.json",
    "experiments/exploratory/subspacing_cone_observer.py",
    "experiments/exploratory/brinkmann_valley_probe.py",
    "experiments/exploratory/subspacing_wave_sim.py",
    "experiments/positive_control/seed_windows.py",
    "experiments/subspacing_s4_confirmatory.py",
    "experiments/subspacing_s4d_confirmatory.py",
    "experiments/check_subspacing_s4d_confirmatory.py",
    "tests/test_subspacing_s4d_confirmatory.py",
)

DEFAULT_FROZEN_DIR = ROOT / "docs" / "prereg" / "frozen" / "subspacing_s4d"
DEFAULT_CKPT = ROOT / "outputs" / "subspacing_s4d_ckpt.json"


def check_seed_freshness() -> list[tuple[str, int, int]]:
    """Verify every S4d block is disjoint from spent history (including 54M-56M)."""
    return assert_windows_disjoint_and_fresh(
        list(SEED_BLOCKS),
        ALL_SPENT_RANGES,
        S4D_WINDOW_FLOOR,
        S4D_WINDOW_CEIL,
        "S4d",
    )


def source_digests(repo: Path = ROOT) -> dict[str, str]:
    """Compute SHA-256 hex digests for every frozen S4d protocol and code file."""
    return {
        rel: hashlib.sha256((repo / rel).read_bytes()).hexdigest()
        for rel in FROZEN_SOURCE_PATHS
    }


def build_jobs() -> list[dict]:
    """Shift S4 job specifications cleanly from retired 54M into fresh 57M."""
    jobs = []
    for j in s4_base.build_jobs():
        row = dict(j)
        row["seed"] = int(row["seed"]) + 3_000_000
        if "phi_seed" in row:
            row["phi_seed"] = int(row["phi_seed"]) + 3_000_000
        jobs.append(row)
    return jobs


evaluate_gates = s4_base.evaluate_gates


def run_preflight(frozen_dir: Path) -> Path:
    """Verify clean checkout P4d, seed disjointness, GPU, and write freeze_manifest."""
    import cupy as cp

    check_seed_freshness()
    sha, status = s4_base.git_head_and_status()
    if status:
        raise SystemExit(f"Refusing preflight on dirty worktree:\n{status}")
    if cp.cuda.runtime.getDeviceCount() < 1:
        raise SystemExit("CUDA GPU device required for S4d preflight")
    dev = cp.cuda.runtime.getDeviceProperties(0)["name"].decode("utf-8", "replace")
    digests = source_digests()
    jobs = build_jobs()
    manifest = {
        "prereg_doc": "docs/prereg/subspacing_s4d_confirmatory.md",
        "preflight_code_version": sha,
        "gpu_device": dev,
        "z_th": Z_TH,
        "lock_half_width": LOCK_HALF_WIDTH,
        "frequencies": FREQUENCIES.tolist(),
        "total_runs": len(jobs),
        "seed_blocks": [
            {"label": lb, "lo": lo, "hi": hi} for lb, lo, hi in SEED_BLOCKS
        ],
        "source_sha256": digests,
    }
    manifest_bytes = json.dumps(manifest, indent=2, sort_keys=True).encode("utf-8")
    manifest["manifest_sha256"] = hashlib.sha256(manifest_bytes).hexdigest()

    frozen_dir.mkdir(parents=True, exist_ok=True)
    out = frozen_dir / "freeze_manifest.json"
    out.write_text(json.dumps(manifest, indent=2), encoding="utf-8", newline="\n")
    print(f"Wrote S4d freeze manifest for HEAD={sha[:7]} to {out}")
    return out


def run_campaign(frozen_dir: Path, ckpt_path: Path) -> Path:
    """Execute full held-out S4d campaign on clean frozen commit F4d."""
    import cupy as cp

    check_seed_freshness()
    sha, status = s4_base.git_head_and_status()
    if status:
        raise SystemExit(f"Refusing campaign on dirty worktree:\n{status}")
    manifest_path = frozen_dir / "freeze_manifest.json"
    if not manifest_path.exists():
        raise SystemExit(f"Missing freeze manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest["source_sha256"] != source_digests():
        raise SystemExit("Frozen source SHA-256 mismatch; code changed after preflight")
    res_path = frozen_dir / "results.json"
    if res_path.exists():
        raise SystemExit(f"Refusing to overwrite existing confirmatory {res_path}")

    p_sha = manifest["preflight_code_version"]
    anc = subprocess.run(["git", "merge-base", "--is-ancestor", p_sha, sha], cwd=ROOT)
    if anc.returncode != 0:
        raise SystemExit(f"Preflight commit {p_sha} is not an ancestor of {sha}")

    jobs = build_jobs()
    runs_by_key: dict[tuple[str, int], dict] = {}
    if ckpt_path.exists():
        saved = json.loads(ckpt_path.read_text(encoding="utf-8"))
        for row in saved.get("runs", []):
            runs_by_key[(row["arm"], int(row["seed"]))] = row
        print(f"Resuming S4d from checkpoint with {len(runs_by_key)}/{len(jobs)} done")

    ckpt_path.parent.mkdir(parents=True, exist_ok=True)
    t_all = time.perf_counter()
    for idx, job in enumerate(jobs):
        key = (job["arm"], int(job["seed"]))
        if key in runs_by_key:
            continue
        row = (
            s4_base._run_spectral_one(job)
            if job["kind"] == "spectral"
            else s4_base._run_valley_one(job)
        )
        # Fail-closed guard on G0: abort immediately and write incident if viols > 0
        if row["arm"] != "M_shear_q4" and (
            int(row["viols"]) != 0
            or min(float(row["tip_min"][0]), float(row["tip_min"][1])) <= 0.0
        ):
            inc_path = frozen_dir / "incident.json"
            inc_path.write_text(
                json.dumps(
                    {
                        "status": "FAIL_CLOSED_G0_ABORT",
                        "scientific_verdict": None,
                        "code_version": sha,
                        "failing_job": row,
                    },
                    indent=2,
                )
                + "\n",
                encoding="utf-8",
            )
            raise SystemExit(
                f"fail-closed: G0 violated on {row['arm']} s={row['seed']} "
                f"(viols={row['viols']}, tip_min={row['tip_min']})"
            )

        runs_by_key[key] = row
        ordered = [
            runs_by_key[(j["arm"], int(j["seed"]))]
            for j in jobs
            if (j["arm"], int(j["seed"])) in runs_by_key
        ]
        tmp = ckpt_path.with_suffix(".tmp")
        tmp.write_text(json.dumps({"runs": ordered}, indent=2), encoding="utf-8")
        tmp.replace(ckpt_path)

        if row["kind"] == "spectral":
            print(
                f"[{idx + 1:3d}/{len(jobs)} {row['arm']:10s} s={row['seed']}] "
                f"v={row['viols']} Z={row['z_scan']:.2f}@{row['f_scan']:.0f} "
                f"(MLE={row['z_mle']:.2f}@{row['f_mle']:.0f}) "
                f"qh={row['q_hat']:.3f} dt={row['total_seconds']:.1f}s",
                flush=True,
            )
        else:
            print(
                f"[{idx + 1:3d}/{len(jobs)} {row['arm']:10s} s={row['seed']}] "
                f"N={row['n_actual']:4d} v={row['viols']} u_rms={row['u_rms']:.2e} "
                f"chord_v={row['v_mid_chord']} dt={row['total_seconds']:.1f}s",
                flush=True,
            )

    ordered_runs = [runs_by_key[(j["arm"], int(j["seed"]))] for j in jobs]
    summary = evaluate_gates(ordered_runs)
    dev = cp.cuda.runtime.getDeviceProperties(0)["name"].decode("utf-8", "replace")
    out = {
        "code_version": sha,
        "preflight_code_version": p_sha,
        "freeze_manifest_sha256": manifest["manifest_sha256"],
        "gpu_device": dev,
        "elapsed_seconds": time.perf_counter() - t_all,
        "summary": summary,
        "runs": ordered_runs,
    }
    res_path.write_text(json.dumps(out, indent=2), encoding="utf-8", newline="\n")
    print(f"Wrote S4d confirmatory results ({summary['verdict']}) to {res_path}")
    return res_path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mode", choices=("preflight", "campaign", "evaluate"), required=True
    )
    parser.add_argument("--frozen-dir", type=Path, default=DEFAULT_FROZEN_DIR)
    parser.add_argument("--ckpt", type=Path, default=DEFAULT_CKPT)
    args = parser.parse_args()

    if args.mode == "preflight":
        run_preflight(args.frozen_dir)
    elif args.mode == "campaign":
        run_campaign(args.frozen_dir, args.ckpt)
    else:
        data = json.loads((args.frozen_dir / "results.json").read_text("utf-8"))
        summary = evaluate_gates(data["runs"])
        print(
            json.dumps(
                {"verdict": summary["verdict"], "gates": summary["gates"]}, indent=2
            )
        )


if __name__ == "__main__":
    main()
