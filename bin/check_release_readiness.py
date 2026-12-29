#!/usr/bin/env python3
"""Pre-release readiness checks.

Currently verifies that the real-data reference baseline
(`tests/reference/real_atlant_2026/baseline.json`) is fresh relative to HEAD
under its recorded refresh policy: baseline commit is HEAD (or no
workflow/report/annotation-pipeline files changed since it) and the baseline
is not older than `max_age_days`.

Exit code 1 when stale and `--require-fresh` is passed (or on invalid input).
"""

from __future__ import annotations

import argparse
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

DEFAULT_BASELINE = "tests/reference/real_atlant_2026/baseline.json"
DEFAULT_POLICY = {
    "max_age_days": 180,
    "workflow_paths": ["workflow/", "reports/", "bin/", "config/config.yaml"],
}


def _git(repo: Path, args: list[str]) -> tuple[int, str]:
    proc = subprocess.run(
        ["git", "-C", str(repo), *args], capture_output=True, text=True
    )
    return proc.returncode, (proc.stdout or "").strip()


def _parse_time(value: str) -> datetime | None:
    if not value:
        return None
    try:
        return datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError:
        return None


def _matches_any(path: str, prefixes: list[str]) -> bool:
    clean = path.lstrip("./")
    for prefix in prefixes:
        p = str(prefix).lstrip("./")
        if clean == p or clean.startswith(p.rstrip("/") + "/") or clean.startswith(p):
            return True
    return False


def check_baseline_freshness(
    baseline_path: Path,
    repo: Path,
    *,
    now: datetime | None = None,
    workflow_paths: list[str] | None = None,
) -> dict[str, Any]:
    baseline = json.loads(baseline_path.read_text(encoding="utf-8"))
    policy = dict(DEFAULT_POLICY)
    policy.update(baseline.get("baseline_policy") or {})
    paths = list(workflow_paths) if workflow_paths is not None else list(policy.get("workflow_paths") or [])
    reasons: list[str] = []
    baseline_commit = str((baseline.get("provenance") or {}).get("code_commit") or "")
    head_rc, head_commit = _git(repo, ["rev-parse", "HEAD"])
    head_commit = head_commit if head_rc == 0 else ""
    ancestor_ok = False
    changed_workflow: list[str] = []
    if not baseline_commit:
        reasons.append("baseline provenance.code_commit is missing")
    elif not head_commit:
        reasons.append("git HEAD is unavailable; cannot verify baseline freshness")
    elif baseline_commit == head_commit:
        ancestor_ok = True
    else:
        anc_rc, _ = _git(repo, ["merge-base", "--is-ancestor", baseline_commit, head_commit])
        ancestor_ok = anc_rc == 0
        if not ancestor_ok:
            reasons.append(
                f"baseline commit {baseline_commit[:12]} is not an ancestor of HEAD "
                f"{head_commit[:12]} (or git history is incomplete)"
            )
        else:
            diff_rc, diff_out = _git(
                repo, ["diff", "--name-only", f"{baseline_commit}..{head_commit}"]
            )
            if diff_rc == 0:
                changed = [line.strip() for line in diff_out.splitlines() if line.strip()]
                changed_workflow = [f for f in changed if _matches_any(f, paths)]
                if changed_workflow:
                    reasons.append(
                        "workflow/reporting paths changed since baseline "
                        f"({len(changed_workflow)} file(s): "
                        + ", ".join(changed_workflow[:8])
                        + ("..." if len(changed_workflow) > 8 else "")
                        + ")"
                    )
            else:
                reasons.append("cannot diff baseline commit against HEAD (shallow history?)")
    generated = _parse_time(
        str((baseline.get("provenance") or {}).get("generated_at_utc") or "")
    )
    now = now or datetime.now(timezone.utc)
    if generated is not None and generated.tzinfo is None:
        generated = generated.replace(tzinfo=timezone.utc)
    age_days = None
    if generated is not None:
        age_days = round((now - generated).total_seconds() / 86400.0, 2)
        max_age = policy.get("max_age_days")
        if max_age is not None and age_days > float(max_age):
            reasons.append(
                f"baseline age {age_days} day(s) exceeds policy max_age_days={max_age}"
            )
    status = "fresh" if not reasons else "stale"
    return {
        "status": status,
        "baseline_path": str(baseline_path),
        "baseline_commit": baseline_commit,
        "head_commit": head_commit,
        "ancestor": ancestor_ok,
        "age_days": age_days,
        "max_age_days": policy.get("max_age_days"),
        "refresh_policy": policy.get("refresh_policy"),
        "workflow_paths": paths,
        "changed_workflow_files": changed_workflow,
        "reasons": reasons,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", default=".")
    ap.add_argument("--baseline", default=DEFAULT_BASELINE)
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--require-fresh", action="store_true")
    ap.add_argument("--now", default="", help="override current UTC time (ISO-8601, testing)")
    args = ap.parse_args(argv)
    repo = Path(args.repo).resolve()
    baseline = Path(args.baseline)
    if not baseline.is_absolute():
        baseline = repo / baseline
    now = datetime.fromisoformat(args.now.replace("Z", "+00:00")) if args.now else None
    result = check_baseline_freshness(baseline, repo, now=now)
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
    else:
        print(f"real-data reference baseline: {result['status']}")
        print(
            f"  baseline commit: {result['baseline_commit'] or '<missing>'}; "
            f"HEAD: {result['head_commit'] or '<unavailable>'}; "
            f"age: {result['age_days']} day(s)"
        )
        for reason in result["reasons"]:
            print(f"  - {reason}")
        if result["status"] == "stale":
            print(
                "Refresh with tests/reference/refresh_real_atlant_baseline.py "
                "on the server (see tests/reference/real_atlant_2026/README.md)."
            )
    if args.require_fresh and result["status"] != "fresh":
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
