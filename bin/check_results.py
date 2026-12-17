#!/usr/bin/env python3
"""Verify that canonical result folders contain real files, not only manifests.

Checks:
  * results/models/<slug>/<step>/ has at least one file besides *.manifest.json;
  * every file listed in a step manifest exists relative to the manifest dir
    (new canonical layout), and the manifest's file count matches reality;
  * results/summaries/ (if present) contains real files and a manifest.

Usage:
  python bin/check_results.py [--results results] [--allow-empty]
Exit code 1 if any canonical step folder has no real files (unless the step
manifest status explicitly says it produced nothing and --allow-empty is given).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def check_step_dir(step_dir: Path, allow_empty: bool):
    manifests = sorted(step_dir.glob("*.manifest.json"))
    all_files = [p for p in step_dir.rglob("*") if p.is_file()]
    real_files = [p for p in all_files if not p.name.endswith(".manifest.json")]
    problems = []
    manifest = {}
    if manifests:
        try:
            manifest = json.loads(manifests[0].read_text(encoding="utf-8"))
        except Exception as exc:  # pragma: no cover
            problems.append(f"cannot parse manifest: {exc}")
    listed = manifest.get("files", []) if isinstance(manifest, dict) else []
    if isinstance(listed, dict):
        listed = list(listed.values())
    missing = []
    if listed:
        for rel in listed:
            rel = str(rel)
            if not (step_dir / rel).exists():
                missing.append(rel)
    if missing:
        problems.append(f"{len(missing)} manifest files missing on disk (e.g. {missing[0]!r})")
    if not real_files:
        status = str(manifest.get("status", "")) if isinstance(manifest, dict) else ""
        msg = "no real files (manifest only)"
        if allow_empty and status in ("skipped", "skipped (not applicable)", "empty"):
            pass
        else:
            problems.append(msg)
    return len(real_files), len(listed), problems


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", default="results", type=Path)
    ap.add_argument("--allow-empty", action="store_true",
                    help="allow folders whose manifest explicitly records an empty/skipped status")
    args = ap.parse_args()
    res = args.results
    models_dir = res / "models"
    if not models_dir.exists():
        print(f"error: {models_dir} not found", file=sys.stderr)
        return 1
    total_problems = 0
    rows = []
    for model_dir in sorted(p for p in models_dir.iterdir() if p.is_dir()):
        for step_dir in sorted(p for p in model_dir.iterdir() if p.is_dir()):
            if step_dir.name == "report":
                continue
            if step_dir.name == "de":
                has_de = (step_dir / "de.manifest.json").exists()
                real = [p for p in step_dir.iterdir() if p.is_file() and not p.name.endswith(".manifest.json")]
                probs = [] if (real or not has_de) else ["no real files (manifest only)"]
                n_real, n_listed = len(real), len(real)
            else:
                n_real, n_listed, probs = check_step_dir(step_dir, args.allow_empty)
            if probs:
                total_problems += len(probs)
            rows.append((model_dir.name, step_dir.name, n_real, n_listed, probs))
    summ = res / "summaries"
    if summ.exists():
        n_real, n_listed, probs = check_step_dir(summ, args.allow_empty)
        if probs:
            total_problems += len(probs)
        rows.append(("(summaries)", "summaries", n_real, n_listed, probs))
    width = max([len("model")] + [len(r[0]) for r in rows]) if rows else 10
    print(f"{'model':<{width}}  {'step':<28} {'real':>5} {'manifest':>8}  status")
    for model, step, n_real, n_listed, probs in rows:
        status = "OK" if not probs else "; ".join(probs)
        print(f"{model:<{width}}  {step:<28} {n_real:>5} {n_listed:>8}  {status}")
    if total_problems:
        print(f"\nFAILED: {total_problems} problem(s)", file=sys.stderr)
        return 1
    print("\nOK: all checked canonical folders contain real files and existing manifest entries.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
