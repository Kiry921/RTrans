#!/usr/bin/env python3
"""Verify run manifest artifact integrity and optionally export an RO-Crate.

Checks a versioned run manifest (``<results>/run_manifest.json`` or an
archived ``<results>/runs/<run_id>/run_manifest.json``) against the files on
disk:

  * missing artifacts;
  * artifacts whose size changed;
  * artifacts modified with the same byte size (SHA-256 mismatch, not only
    size comparison);
  * optionally extra files not listed in the manifest (``--check-extras``).

Also lists archived runs (``--list-runs``) and can export an optional minimal
valid RO-Crate 1.1 (``ro-crate-metadata.json`` + payload files) without any
external dependencies.

Usage:
  python bin/check_run.py [--results results] [--run-id RUN_ID]
      [--run-manifest PATH] [--check-extras] [--json]
      [--list-runs] [--export-rocrate OUT_DIR] [--rocrate-skip-artifacts]
Exit code 1 if verification/export fails or the manifest is invalid.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
_SCRIPTS_DIR = REPO_ROOT / "workflow" / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from run_manifest import (  # noqa: E402
    RUN_MANIFEST_FILENAME,
    RUNS_DIRNAME,
    export_rocrate,
    load_run_manifest,
    verify_manifest_integrity,
)


def _infer_results_dir(args) -> Path:
    if args.results is not None:
        return Path(args.results)
    if args.run_manifest is not None:
        mp = Path(args.run_manifest)
        # results/runs/<id>/run_manifest.json -> results
        if mp.parent.parent.name == RUNS_DIRNAME:
            return mp.parent.parent.parent
        return mp.parent
    if args.run_id:
        return Path("results")
    return Path("results")


def _print_runs(results_dir: Path, as_json: bool) -> int:
    index_path = results_dir / RUNS_DIRNAME / "index.json"
    if not index_path.exists():
        if as_json:
            print(json.dumps({"results_dir": str(results_dir), "runs": []}, ensure_ascii=False, indent=2))
        else:
            print(f"No archived runs found in {index_path.parent}")
        return 0
    try:
        index = json.loads(index_path.read_text(encoding="utf-8"))
    except Exception as exc:
        print(f"error: cannot read run index {index_path}: {exc}", file=sys.stderr)
        return 1
    runs = index.get("runs", []) if isinstance(index, dict) else []
    if as_json:
        print(json.dumps({"results_dir": str(results_dir), "runs": runs},
                         ensure_ascii=False, indent=2, default=str))
        return 0
    print(f"{'run_id':<34} {'status':<11} {'mode':<7} {'parent':<34} {'artifacts':>9}  created")
    for rec in runs:
        if not isinstance(rec, dict):
            continue
        print(
            f"{str(rec.get('run_id', '')):<34} {str(rec.get('status', '')):<11} "
            f"{str(rec.get('mode', '')):<7} {str(rec.get('parent_run_id') or '-'):<34} "
            f"{int(rec.get('artifact_count') or 0):>9}  {rec.get('created_at', '')}"
        )
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", default=None, type=Path,
                    help="Results directory (default: results)")
    ap.add_argument("--run-manifest", default=None, type=Path,
                    help="Explicit run_manifest.json path")
    ap.add_argument("--run-id", default=None,
                    help="Verify a specific archived run under results/runs/<run_id>/")
    ap.add_argument("--check-extras", action="store_true",
                    help="Also report files not listed in the manifest")
    ap.add_argument("--list-runs", action="store_true",
                    help="List archived runs from results/runs/index.json")
    ap.add_argument("--export-rocrate", "--rocrate", dest="export_rocrate",
                    default=None, type=Path, metavar="OUT_DIR",
                    help="Export an RO-Crate (ro-crate-metadata.json + payload) to OUT_DIR")
    ap.add_argument("--rocrate-skip-artifacts", action="store_true",
                    help="Export RO-Crate provenance files only (do not copy artifacts)")
    ap.add_argument("--json", action="store_true", help="Print machine-readable JSON")
    args = ap.parse_args(argv)

    results_dir = _infer_results_dir(args)
    if args.list_runs:
        return _print_runs(results_dir, args.json)

    try:
        manifest = load_run_manifest(
            results_dir,
            run_id=args.run_id,
            manifest_path=args.run_manifest,
        )
    except Exception as exc:
        if args.json:
            print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False, indent=2))
        else:
            print(f"error: {exc}", file=sys.stderr)
        return 1

    integrity = verify_manifest_integrity(
        manifest, results_dir, check_extras=args.check_extras
    )
    rocrate = None
    export_error = None
    if args.export_rocrate is not None:
        try:
            rocrate = export_rocrate(
                manifest, results_dir, args.export_rocrate,
                include_artifacts=not args.rocrate_skip_artifacts,
            )
        except Exception as exc:
            export_error = str(exc)

    ok = bool(integrity["ok"]) and export_error is None
    if args.json:
        print(json.dumps({
            "ok": ok,
            "results_dir": str(results_dir),
            "run_id": manifest.get("run_id"),
            "status": manifest.get("status"),
            "mode": manifest.get("mode"),
            "integrity": integrity,
            "rocrate": rocrate,
            "export_error": export_error,
        }, ensure_ascii=False, indent=2, default=str))
    else:
        print(
            f"Run {manifest.get('run_id')} ({manifest.get('status')}, "
            f"mode={manifest.get('mode')}): {integrity['unchanged']}/"
            f"{integrity['checked']} artifacts unchanged"
        )
        if integrity["problems"]:
            for problem in integrity["problems"]:
                print(f"  FAIL: {problem}")
        if rocrate is not None:
            print(
                f"Exported RO-Crate: {rocrate['metadata_path']} "
                f"({len(rocrate['files'])} file(s)"
                + (f", {len(rocrate['missing_artifacts'])} missing artifact(s) not copied"
                   if rocrate["missing_artifacts"] else "")
                + ")"
            )
        if export_error is not None:
            print(f"  FAIL: RO-Crate export failed: {export_error}")
        if ok:
            print("OK: run manifest artifacts are intact.")
        else:
            print(f"FAILED: {len(integrity['problems'])} integrity problem(s)"
                  + (" + RO-Crate export error" if export_error else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
