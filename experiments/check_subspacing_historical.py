"""Historical provenance audit and isolated replay for frozen subspacing campaigns.

Separates historical verification and replay of frozen S1-S4d campaigns from the
current working tree without altering any frozen manifest, result, receipt, or
verifier script. Each campaign is verified against its ``preflight_code_version``
(and ``campaign_commit`` for completed runs) directly from Git object history,
applying the exact historical byte serialization (LF vs CRLF) recorded when that
campaign was frozen. Isolated verifier execution runs the untouched historical
verifier script inside a detached Git worktree at ``campaign_commit`` against a
read-only scratch copy of ``freeze_manifest.json`` and ``results.json``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]

CAMPAIGNS: dict[str, dict[str, Any]] = {
    "subspacing_confirmatory": {
        "artifact": "results.json",
        "verifier": "experiments/check_subspacing_confirmatory.py",
        "crlf_paths": frozenset(
            {
                "experiments/exploratory/subspacing_observer.py",
                "experiments/exploratory/subspacing_wave_sim.py",
            }
        ),
    },
    "subspacing_s2": {
        "artifact": "results.json",
        "verifier": "experiments/check_subspacing_s2_confirmatory.py",
        "crlf_paths": frozenset(
            {
                "experiments/exploratory/subspacing_observer.py",
                "experiments/exploratory/subspacing_wave_sim.py",
            }
        ),
    },
    "subspacing_s3": {
        "artifact": "results.json",
        "verifier": "experiments/check_subspacing_s3_confirmatory.py",
        "crlf_paths": frozenset(
            {
                "experiments/exploratory/subspacing_observer.py",
                "experiments/exploratory/subspacing_wave_sim.py",
            }
        ),
    },
    "subspacing_s4": {
        "artifact": "incident.json",
        "verifier": None,
        "crlf_paths": frozenset(
            {"docs/paper/subspacing_wave/data/exploratory_s4_cone_pilot.json"}
        ),
    },
    "subspacing_s4b": {
        "artifact": "incident.json",
        "verifier": None,
        "crlf_paths": frozenset(
            {"docs/paper/subspacing_wave/data/exploratory_s4_cone_pilot.json"}
        ),
    },
    "subspacing_s4c": {
        "artifact": "incident.json",
        "verifier": None,
        "crlf_paths": frozenset(
            {"docs/paper/subspacing_wave/data/exploratory_s4_cone_pilot.json"}
        ),
    },
    "subspacing_s4d": {
        "artifact": "results.json",
        "verifier": "experiments/check_subspacing_s4d_confirmatory.py",
        "crlf_paths": frozenset(
            {"docs/paper/subspacing_wave/data/exploratory_s4_cone_pilot.json"}
        ),
    },
}


def serialize_historical_bytes(blob: bytes, campaign: str, rel_path: str) -> bytes:
    """Serialize a Git blob using the exact historical EOL rule for a campaign."""
    if campaign not in CAMPAIGNS:
        raise KeyError(f"Unknown historical campaign: {campaign}")
    lf_bytes = blob.replace(b"\r\n", b"\n")
    if rel_path in CAMPAIGNS[campaign]["crlf_paths"]:
        return lf_bytes.replace(b"\n", b"\r\n")
    return lf_bytes


def _git_bytes(args: list[str], cwd: Path) -> bytes:
    return subprocess.check_output(["git", *args], cwd=cwd)


def _git_text(args: list[str], cwd: Path) -> str:
    return subprocess.check_output(["git", *args], cwd=cwd, text=True).strip()


def _assert_ancestor(ancestor: str, descendant: str, cwd: Path) -> None:
    rc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", ancestor, descendant],
        cwd=cwd,
        check=False,
    ).returncode
    if rc != 0:
        raise AssertionError(
            f"Git ancestry violated: {ancestor} is not ancestor of {descendant}"
        )


def verify_campaign(campaign: str, repo_root: Path = ROOT) -> dict[str, Any]:
    """Verify frozen manifest, artifact binding, Git ancestry, and historical blobs."""
    if campaign not in CAMPAIGNS:
        raise KeyError(f"Unknown historical campaign: {campaign}")
    spec = CAMPAIGNS[campaign]
    frozen_dir = repo_root / "docs" / "prereg" / "frozen" / campaign
    manifest = json.loads((frozen_dir / "freeze_manifest.json").read_text("utf-8"))
    body = {k: v for k, v in manifest.items() if k != "manifest_sha256"}
    expected_msha = hashlib.sha256(
        json.dumps(body, indent=2, sort_keys=True).encode("utf-8")
    ).hexdigest()
    if manifest.get("manifest_sha256") != expected_msha:
        raise AssertionError(f"{campaign}: freeze_manifest canonical SHA-256 mismatch")

    artifact_name = spec["artifact"]
    artifact = json.loads((frozen_dir / artifact_name).read_text("utf-8"))
    if "freeze_manifest_sha256" in artifact:
        if artifact["freeze_manifest_sha256"] != expected_msha:
            raise AssertionError(
                f"{campaign}: {artifact_name} freeze_manifest_sha256 mismatch"
            )

    head_sha = _git_text(["rev-parse", "HEAD"], repo_root)
    p_sha = manifest["preflight_code_version"]
    c_sha = artifact.get("code_version") or artifact.get("freeze_commit")
    if c_sha:
        _assert_ancestor(p_sha, c_sha, repo_root)
        _assert_ancestor(c_sha, head_sha, repo_root)
    else:
        _assert_ancestor(p_sha, head_sha, repo_root)

    crlf_count = 0
    lf_count = 0
    for rel, expected_sha in manifest["source_sha256"].items():
        blob = _git_bytes(["show", f"{p_sha}:{rel}"], repo_root)
        if artifact_name == "results.json" and c_sha:
            campaign_blob = _git_bytes(["show", f"{c_sha}:{rel}"], repo_root)
            if campaign_blob != blob:
                raise AssertionError(
                    f"{campaign}: {rel} changed between preflight {p_sha} and {c_sha}"
                )
        serialized = serialize_historical_bytes(blob, campaign, rel)
        actual_sha = hashlib.sha256(serialized).hexdigest()
        if actual_sha != expected_sha:
            raise AssertionError(
                f"{campaign}: historical source digest mismatch for {rel} at {p_sha}"
            )
        if rel in spec["crlf_paths"]:
            crlf_count += 1
        else:
            lf_count += 1

    verdict = (
        artifact.get("summary", {}).get("verdict")
        if artifact_name == "results.json"
        else artifact.get("status")
    )
    return {
        "campaign": campaign,
        "artifact": artifact_name,
        "manifest_sha256": expected_msha,
        "preflight_commit": p_sha,
        "campaign_commit": c_sha,
        "head_commit": head_sha,
        "files_verified": len(manifest["source_sha256"]),
        "crlf_files": crlf_count,
        "lf_files": lf_count,
        "verdict": verdict,
    }


def verify_all(
    campaigns: list[str] | None = None, repo_root: Path = ROOT
) -> list[dict[str, Any]]:
    """Verify all (or selected) frozen subspacing campaigns from Git history."""
    selected = list(CAMPAIGNS) if campaigns is None else list(campaigns)
    return [verify_campaign(name, repo_root=repo_root) for name in selected]


def materialize_historical_worktree(
    campaign: str, worktree_dir: Path, repo_root: Path = ROOT
) -> dict[str, Any]:
    """Check out a detached historical worktree with exact frozen byte serialization."""
    info = verify_campaign(campaign, repo_root=repo_root)
    target_rev = info["campaign_commit"] or info["preflight_commit"]
    worktree_dir = worktree_dir.resolve()
    subprocess.run(
        ["git", "worktree", "add", "--detach", str(worktree_dir), target_rev],
        cwd=repo_root,
        check=True,
        capture_output=True,
    )
    frozen_dir = repo_root / "docs" / "prereg" / "frozen" / campaign
    manifest = json.loads((frozen_dir / "freeze_manifest.json").read_text("utf-8"))
    for rel, expected_sha in manifest["source_sha256"].items():
        blob = _git_bytes(["show", f"{target_rev}:{rel}"], repo_root)
        serialized = serialize_historical_bytes(blob, campaign, rel)
        dest = worktree_dir / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(serialized)
        if hashlib.sha256(dest.read_bytes()).hexdigest() != expected_sha:
            raise AssertionError(
                f"{campaign}: materialized digest mismatch for {rel} in {worktree_dir}"
            )
    return {
        **info,
        "materialized_commit": target_rev,
        "worktree": str(worktree_dir),
    }


def _remove_worktree(worktree_dir: Path, repo_root: Path) -> None:
    res = subprocess.run(
        ["git", "worktree", "remove", "--force", str(worktree_dir)],
        cwd=repo_root,
        check=False,
        capture_output=True,
    )
    if res.returncode != 0:
        shutil.rmtree(worktree_dir, ignore_errors=True)
        subprocess.run(
            ["git", "worktree", "prune"],
            cwd=repo_root,
            check=False,
            capture_output=True,
        )


def run_historical_verifier(
    campaign: str,
    *,
    skip_replay: bool = True,
    materialize_dir: Path | None = None,
    repo_root: Path = ROOT,
) -> dict[str, Any]:
    """Run a campaign's untouched frozen verifier inside an isolated worktree."""
    if campaign not in CAMPAIGNS:
        raise KeyError(f"Unknown historical campaign: {campaign}")
    verifier_rel = CAMPAIGNS[campaign]["verifier"]
    if verifier_rel is None:
        raise ValueError(
            f"{campaign} is an aborted incident record with no verifier script"
        )
    info = verify_campaign(campaign, repo_root=repo_root)
    frozen_src = repo_root / "docs" / "prereg" / "frozen" / campaign
    keep_worktree = materialize_dir is not None

    with tempfile.TemporaryDirectory(prefix=f"subspacing_hist_{campaign}_") as tmp_str:
        tmp_root = Path(tmp_str)
        wt_dir = (
            materialize_dir.resolve()
            if materialize_dir is not None
            else (tmp_root / "wt")
        )
        scratch_frozen = tmp_root / "frozen"
        scratch_frozen.mkdir(parents=True, exist_ok=True)
        for fname in ("freeze_manifest.json", "results.json"):
            shutil.copy2(frozen_src / fname, scratch_frozen / fname)

        materialize_historical_worktree(campaign, wt_dir, repo_root=repo_root)
        try:
            cmd = [
                sys.executable,
                str(wt_dir / verifier_rel),
                "--frozen-dir",
                str(scratch_frozen),
            ]
            if skip_replay:
                cmd.append("--skip-replay")
            proc = subprocess.run(
                cmd,
                cwd=wt_dir,
                check=False,
                text=True,
                capture_output=True,
            )
            if proc.returncode != 0:
                raise RuntimeError(
                    f"Historical verifier failed for {campaign} (rc={proc.returncode}):"
                    f"\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
                )
            receipt = json.loads(
                (scratch_frozen / "audit_receipt.json").read_text("utf-8")
            )
            if receipt.get("audit_passed") is not True:
                raise AssertionError(f"{campaign}: historical audit_passed != True")
            if receipt.get("recomputed_gates", {}).get("verdict") != info["verdict"]:
                raise AssertionError(
                    f"{campaign}: recomputed verdict mismatch against frozen results"
                )
            return {
                "campaign": campaign,
                "historical_provenance": info,
                "verifier_script": verifier_rel,
                "skip_replay": skip_replay,
                "audit_passed": True,
                "verdict": receipt["recomputed_gates"]["verdict"],
                "verifier_head_commit": receipt["head_commit"],
            }
        finally:
            if not keep_worktree:
                _remove_worktree(wt_dir, repo_root)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Verify frozen S1-S4d subspacing campaigns from Git history and "
            "optionally execute their untouched historical verifiers in isolation."
        )
    )
    parser.add_argument(
        "--campaign",
        action="append",
        choices=sorted(CAMPAIGNS),
        help="Specific campaign(s) to verify (defaults to all 7 subspacing campaigns).",
    )
    parser.add_argument(
        "--run-verifier",
        action="store_true",
        help="Run the untouched historical verifier in an isolated detached worktree.",
    )
    parser.add_argument(
        "--full-replay",
        action="store_true",
        help="With --run-verifier, run GPU spot-replay instead of --skip-replay.",
    )
    parser.add_argument(
        "--materialize-dir",
        type=Path,
        default=None,
        help="Materialize a single campaign's historical worktree at this path.",
    )
    parser.add_argument("--json", action="store_true", help="Emit JSON output.")
    args = parser.parse_args()

    if args.materialize_dir is not None and (
        not args.campaign or len(args.campaign) != 1
    ):
        parser.error("--materialize-dir requires exactly one --campaign")

    if args.materialize_dir is not None and not args.run_verifier:
        out: Any = materialize_historical_worktree(
            args.campaign[0], args.materialize_dir
        )
    elif args.run_verifier:
        selected = args.campaign or [
            name for name, spec in CAMPAIGNS.items() if spec["verifier"] is not None
        ]
        out = [
            run_historical_verifier(
                name,
                skip_replay=not args.full_replay,
                materialize_dir=args.materialize_dir,
            )
            for name in selected
        ]
    else:
        out = verify_all(args.campaign)

    if args.json:
        print(json.dumps(out, indent=2))
        return

    if isinstance(out, dict):
        print(
            f"Materialized {out['campaign']} @ {out['materialized_commit'][:10]} "
            f"({out['files_verified']} files) -> {out['worktree']}"
        )
        return

    for row in out:
        if "verifier_script" in row:
            print(
                f"HISTORICAL VERIFIER PASS {row['campaign']:24s} "
                f"commit={row['verifier_head_commit'][:10]} "
                f"verdict={row['verdict']} skip_replay={row['skip_replay']}"
            )
        else:
            print(
                f"HISTORICAL PROVENANCE PASS {row['campaign']:24s} "
                f"preflight={row['preflight_commit'][:10]} "
                f"files={row['files_verified']} "
                f"(lf={row['lf_files']}, crlf={row['crlf_files']}) "
                f"verdict={row['verdict']}"
            )


if __name__ == "__main__":
    main()
