"""``rtrans status`` command (read-only results/plan/counts/run summary)."""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path
from typing import Any

from rtrans_core.cache_adapter import resolve_counts_cache_dir, scan_counts_cache

from .common import (
    ACTIVE_RUN_FILENAME,
    EXIT_ERROR,
    EXIT_OK,
    PLAN_FILENAME,
    RUN_INDEX_FILENAME,
    RUN_MANIFEST_FILENAME,
    RUNS_DIRNAME,
    _REPO_ROOT,
    _ArgumentParser,
    _COMMON_CONFIGFILE_HELP,
    _COMMON_ORGANISM_HELP,
    _emit_error,
    _json_print,
    _load_merged_config,
    _override_paths_with_organism,
    _project_root_for_config,
    _read_json_dict,
    _resolve_results_dir_from_config,
)


def _organism_summary(organism) -> dict:
    if not isinstance(organism, dict):
        return {
            "profile_key": None,
            "code": None,
            "name": None,
            "legacy": None,
            "unresolved": False,
        }
    return {
        "profile_key": organism.get("profile_key"),
        "code": organism.get("code"),
        "name": organism.get("name"),
        "legacy": organism.get("legacy"),
        "unresolved": bool(organism.get("unresolved", False)),
    }


def _output_progress(plan: dict, results: Path) -> dict:
    eo = plan.get("expected_outputs")
    if not isinstance(eo, dict):
        eo = {}

    def model_entries():
        mm = eo.get("model_manifests")
        if not isinstance(mm, dict):
            return []
        out = []
        for slug, steps in mm.items():
            if not isinstance(steps, dict):
                continue
            for step, rel in steps.items():
                if isinstance(rel, str):
                    out.append((f"{slug}/{step}", rel))
        return out

    def labeled_entries(key):
        items = eo.get(key)
        if not isinstance(items, list):
            return []
        out = []
        for item in items:
            if isinstance(item, dict) and isinstance(item.get("path"), str):
                label = str(item.get("label") or item.get("step") or item.get("path"))
                out.append((label, item["path"]))
        return out

    def summarize(entries):
        missing = []
        for _label, rel in entries:
            candidate = Path(rel)
            if not candidate.is_absolute():
                candidate = results / rel
            if not candidate.is_file():
                missing.append(rel)
        return {
            "expected": len(entries),
            "present": len(entries) - len(missing),
            "missing": missing,
        }

    return {
        "model_manifests": summarize(model_entries()),
        "top_manifests": summarize(labeled_entries("top_manifests")),
        "reports": summarize(labeled_entries("reports")),
    }


def _counts_summary(plan, cfg, root: Path, cache_dir_override=None) -> dict:
    counts_cfg = {}
    resolved_inputs = []
    if isinstance(plan, dict):
        inputs = plan.get("inputs")
        if isinstance(inputs, dict) and isinstance(inputs.get("counts"), dict):
            counts = inputs["counts"]
            counts_cfg = {
                key: counts.get(key)
                for key in (
                    "dir",
                    "suffix",
                    "table",
                    "fractional_policy",
                    "cache",
                    "merge_samples_separator",
                )
                if key in counts
            }
            resolved = counts.get("resolved_inputs")
            if isinstance(resolved, list):
                resolved_inputs = [str(x) for x in resolved]
    if not counts_cfg and isinstance(cfg, dict) and isinstance(cfg.get("counts"), dict):
        counts = cfg["counts"]
        counts_cfg = {
            key: counts.get(key)
            for key in ("dir", "suffix", "table", "fractional_policy", "cache")
            if key in counts
        }
    if not resolved_inputs and counts_cfg:
        table = counts_cfg.get("table")
        if table:
            resolved_inputs = [str(table)]
        else:
            cdir = str(counts_cfg.get("dir", "counts_data") or "counts_data")
            cdir = cdir.replace("\\", "/").rstrip("/")
            suffix = counts_cfg.get("suffix")
            suffix = ".txt" if suffix is None else str(suffix)
            resolved_inputs = [f"{cdir}/*{suffix}"]

    input_report = []
    found = 0
    for pattern in resolved_inputs:
        p = Path(pattern)
        if not p.is_absolute():
            p = root / p
        text = str(p)
        if any(ch in text for ch in "*?["):
            matches = (
                sorted(q for q in p.parent.glob(p.name) if q.is_file()) if p.parent.is_dir() else []
            )
            input_report.append({"pattern": pattern, "kind": "glob", "found": len(matches)})
            found += len(matches)
        else:
            present = p.is_file()
            input_report.append({"pattern": pattern, "kind": "file", "found": 1 if present else 0})
            found += 1 if present else 0

    cache_dir = resolve_counts_cache_dir(root, cache_dir_override)
    scan = scan_counts_cache(cache_dir, root, verify_checksum=False)
    cache_summary = {
        "cache_dir": str(cache_dir),
        "cache_dir_display": scan["cache_dir_display"],
        "exists": scan["exists"],
        **scan["totals"],
    }
    return {
        "config": counts_cfg,
        "resolved_inputs": resolved_inputs,
        "inputs": input_report,
        "input_files_found": found,
        "cache": cache_summary,
    }


def _manifest_summary(payload: dict, path: Path) -> dict:
    artifacts_raw = payload.get("artifacts")
    artifacts: dict[str, Any] = artifacts_raw if isinstance(artifacts_raw, dict) else {}
    files_raw = artifacts.get("files")
    files: list[Any] | None = files_raw if isinstance(files_raw, list) else None
    git_raw = payload.get("git")
    git: dict[str, Any] = git_raw if isinstance(git_raw, dict) else {}
    plan_raw = payload.get("analysis_plan")
    analysis_plan: dict[str, Any] = plan_raw if isinstance(plan_raw, dict) else {}
    warning_count = payload.get("warning_count")
    if not isinstance(warning_count, int):
        warnings = payload.get("warnings")
        warning_count = len(warnings) if isinstance(warnings, list) else 0
    fallback_count = payload.get("fallback_count")
    if not isinstance(fallback_count, int):
        fallbacks = payload.get("fallbacks")
        fallback_count = len(fallbacks) if isinstance(fallbacks, list) else 0
    return {
        "path": str(path),
        "run_id": payload.get("run_id"),
        "status": payload.get("status"),
        "mode": payload.get("mode"),
        "initial_mode": payload.get("initial_mode"),
        "parent_run_id": payload.get("parent_run_id"),
        "created_at": payload.get("created_at"),
        "updated_at": payload.get("updated_at"),
        "completed_at": payload.get("completed_at"),
        "artifact_count": len(files) if files is not None else artifacts.get("count"),
        "warning_count": warning_count,
        "fallback_count": fallback_count,
        "experiment_fingerprint": payload.get("experiment_fingerprint"),
        "git": {
            "sha": git.get("sha"),
            "branch": git.get("branch"),
            "dirty": git.get("dirty"),
        },
        "analysis_plan": {
            "sha256": analysis_plan.get("sha256"),
            "schema_version": analysis_plan.get("schema_version"),
        },
    }


def _read_run_status(results: Path) -> dict:
    from run_manifest import validate_run_manifest

    warnings: list[str] = []
    errors: list[str] = []
    canonical_path = results / RUN_MANIFEST_FILENAME
    canonical: dict[str, Any] = {
        "present": canonical_path.is_file(),
        "path": str(canonical_path),
        "error": None,
    }
    if canonical["present"]:
        try:
            payload = _read_json_dict(canonical_path)
            validate_run_manifest(payload)
            canonical.update(_manifest_summary(payload, canonical_path))
        except Exception as exc:
            canonical["error"] = str(exc)
            errors.append(f"run_manifest.json: {exc}")

    runs_dir = results / RUNS_DIRNAME
    active_path = runs_dir / ACTIVE_RUN_FILENAME
    active: dict[str, Any] = {
        "present": active_path.is_file(),
        "path": str(active_path),
        "error": None,
    }
    if active["present"]:
        try:
            payload = _read_json_dict(active_path)
            for key in (
                "run_id",
                "status",
                "mode",
                "parent_run_id",
                "created_at",
                "updated_at",
                "completed_at",
                "artifact_count",
                "warning_count",
                "fallback_count",
                "manifest",
                "archive_dir",
                "reason",
                "superseded_by",
            ):
                active[key] = payload.get(key)
            run_id = payload.get("run_id")
            active["archived_manifest_present"] = bool(
                isinstance(run_id, str)
                and run_id
                and (runs_dir / run_id / RUN_MANIFEST_FILENAME).is_file()
            )
        except Exception as exc:
            active["error"] = str(exc)
            errors.append(f"active_run.json: {exc}")

    index_path = runs_dir / RUN_INDEX_FILENAME
    archived: dict[str, Any] = {
        "present": index_path.is_file(),
        "path": str(index_path),
        "count": 0,
        "recent": [],
        "error": None,
    }
    if index_path.is_file():
        try:
            payload = _read_json_dict(index_path)
            runs = payload.get("runs")
            if not isinstance(runs, list):
                raise ValueError("`runs` must be a list")
            records = [r for r in runs if isinstance(r, dict)]
            archived["count"] = len(records)
            for record in records[-5:][::-1]:
                archived["recent"].append(
                    {
                        key: record.get(key)
                        for key in (
                            "run_id",
                            "status",
                            "mode",
                            "parent_run_id",
                            "created_at",
                            "completed_at",
                            "artifact_count",
                            "warning_count",
                            "fallback_count",
                            "superseded_by",
                        )
                    }
                )
        except Exception as exc:
            archived["error"] = str(exc)
            errors.append(f"runs/index.json: {exc}")

    return {
        "canonical_manifest": canonical,
        "active_run": active,
        "archived_runs": archived,
        "warnings": warnings,
        "errors": errors,
    }


def _select_status_config(args):
    if args.config:
        return Path(args.config)
    cwd_cfg = Path.cwd() / "config" / "config.yaml"
    if cwd_cfg.is_file():
        return cwd_cfg
    if args.results is None or args.configfile or args.organism:
        repo_cfg = _REPO_ROOT / "config" / "config.yaml"
        if repo_cfg.is_file():
            return repo_cfg
    return None


def _print_status(payload: dict) -> None:
    state = "found" if payload["results_exists"] else "not found"
    print(f"Results: {payload['results_dir']} ({state})")
    if payload["config"]["path"]:
        config_state = "found" if payload["config"]["present"] else "not found"
        print(f"Config: {payload['config']['path']} ({config_state})")
    plan = payload["plan"]
    if plan.get("present"):
        org = plan.get("organism") or {}
        skip_reasons = plan.get("skip_reasons") or {}
        enabled = plan.get("enabled_steps") or []
        print(
            f"Analysis plan: {plan['path']} (schema v{plan.get('schema_version')}, "
            f"{len(enabled)} enabled steps, {len(skip_reasons)} skipped)"
        )
        print(f"Organism: {org.get('profile_key')} ({org.get('code')}), legacy={org.get('legacy')}")
        slugs = plan.get("model_slugs") or []
        print(f"Models: {', '.join(slugs) if slugs else '(none)'}")
    else:
        message = f"Analysis plan: not found ({plan['path']})"
        if plan.get("error"):
            message += f" [error: {plan['error']}]"
        print(message)

    counts = payload.get("counts") or {}
    counts_cfg = counts.get("config") or {}
    print(
        "Counts: dir={!r}, suffix={!r}, table={!r}, cache={!r}; input files found: {}".format(
            counts_cfg.get("dir"),
            counts_cfg.get("suffix"),
            counts_cfg.get("table"),
            counts_cfg.get("cache"),
            counts.get("input_files_found", 0),
        )
    )
    cache = counts.get("cache") or {}
    print(
        f"Counts cache: {cache.get('cache_dir')} entries={cache.get('entries', 0)} "
        f"(ok {cache.get('valid_entries', 0)}, invalid/incomplete "
        f"{cache.get('invalid_entries', 0)}, hidden {cache.get('hidden_entries', 0)}), "
        f"bytes={cache.get('bytes', 0)}"
    )
    outputs = payload.get("outputs")
    if isinstance(outputs, dict):

        def _fmt(key):
            item = outputs.get(key) or {}
            return f"{item.get('present', 0)}/{item.get('expected', 0)}"

        print(
            "Expected outputs present: model_manifests={}, top_manifests={}, reports={}".format(
                _fmt("model_manifests"), _fmt("top_manifests"), _fmt("reports")
            )
        )

    run = payload.get("run") or {}
    canonical = run.get("canonical_manifest") or {}
    if canonical.get("present") and not canonical.get("error"):
        print(
            f"Run manifest: {canonical.get('run_id')} status={canonical.get('status')} "
            f"mode={canonical.get('mode')} artifacts={canonical.get('artifact_count')} "
            f"warnings={canonical.get('warning_count')} fallbacks={canonical.get('fallback_count')}"
        )
    elif canonical.get("error"):
        print(f"Run manifest: ERROR {canonical['error']}")
    else:
        print(f"Run manifest: not found ({canonical.get('path')})")

    active = run.get("active_run") or {}
    if active.get("present") and not active.get("error"):
        print(
            f"Active run: {active.get('run_id')} status={active.get('status')} "
            f"mode={active.get('mode')} "
            f"archived_manifest={active.get('archived_manifest_present')}"
        )
    elif active.get("error"):
        print(f"Active run: ERROR {active['error']}")

    archived = run.get("archived_runs") or {}
    if archived.get("present") and not archived.get("error"):
        latest = ""
        recent = archived.get("recent") or []
        if recent:
            latest = f" (latest: {recent[0].get('run_id')} {recent[0].get('status')})"
        print(f"Archived runs: {archived.get('count', 0)}{latest}")
    elif archived.get("error"):
        print(f"Archived runs: ERROR {archived['error']}")

    for warning in payload.get("warnings") or []:
        sys.stderr.write(f"warning: {warning}\n")
    for error in payload.get("errors") or []:
        sys.stderr.write(f"error: {error}\n")


def cmd_status(argv) -> int:
    ap = _ArgumentParser(
        prog="rtrans status",
        description=(
            "Show a read-only summary of a results directory: analysis_plan.json, "
            "counts inputs + counts cache, run_manifest.json and archived/active runs."
        ),
    )
    ap.add_argument(
        "--results",
        default=None,
        metavar="DIR",
        help="Results directory (default: results_dir from config, else ./results)",
    )
    ap.add_argument(
        "--config",
        default=None,
        metavar="FILE",
        help="Base config YAML used to resolve results_dir/counts when --results is omitted",
    )
    ap.add_argument(
        "--configfile", action="append", default=[], metavar="FILE", help=_COMMON_CONFIGFILE_HELP
    )
    ap.add_argument("--organism", default=None, metavar="PROFILE", help=_COMMON_ORGANISM_HELP)
    ap.add_argument(
        "--root",
        default=None,
        metavar="DIR",
        help="Project root for relative counts paths (default: inferred from config/results)",
    )
    ap.add_argument(
        "--cache-dir",
        default=None,
        metavar="DIR",
        help="Explicit counts cache directory (overrides RTRANS_COUNTS_CACHE_DIR)",
    )
    ap.add_argument("--json", action="store_true", help="Print machine-readable JSON")
    args = ap.parse_args(argv)
    try:
        config_path = _select_status_config(args)
        cfg = None
        if config_path is not None:
            if not config_path.is_file():
                raise FileNotFoundError(f"config not found: {config_path}")
            with tempfile.TemporaryDirectory(prefix="rtrans-status-") as td:
                override_paths = _override_paths_with_organism(
                    args.configfile, args.organism, Path(td)
                )
                cfg = _load_merged_config(config_path, override_paths)
        elif args.configfile or args.organism:
            raise ValueError("--configfile/--organism require --config")

        if args.results:
            results = Path(args.results)
        elif cfg is not None and config_path is not None:
            results = _resolve_results_dir_from_config(config_path, cfg)
        else:
            results = Path("results")

        if args.root:
            root = Path(args.root).resolve()
        elif config_path is not None:
            root = _project_root_for_config(config_path)
        else:
            root = results.resolve().parent

        warnings = []
        errors = []
        results_exists = results.is_dir()
        if not results_exists:
            warnings.append(f"results directory not found: {results}")

        plan_path = results / PLAN_FILENAME
        plan_summary = {"present": False, "path": str(plan_path), "error": None}
        plan = None
        if plan_path.is_file():
            try:
                from analysis_plan import validate_analysis_plan

                payload = _read_json_dict(plan_path)
                validate_analysis_plan(payload)
                plan = payload
                plan_summary.update(
                    {
                        "present": True,
                        "schema_version": payload.get("schema_version"),
                        "species": payload.get("species"),
                        "results_dir": payload.get("results_dir"),
                        "organism": _organism_summary(payload.get("organism")),
                        "models": payload.get("models") or [],
                        "model_slugs": payload.get("model_slugs") or [],
                        "enabled_steps": payload.get("enabled_steps") or [],
                        "skip_reasons": payload.get("skip_reasons") or {},
                    }
                )
            except Exception as exc:
                plan_summary["error"] = str(exc)
                errors.append(f"analysis_plan.json: {exc}")
        elif results_exists:
            warnings.append(f"analysis plan not found: {plan_path}")

        counts = _counts_summary(plan, cfg, root, args.cache_dir)
        outputs = _output_progress(plan, results) if plan is not None else None
        run = _read_run_status(results)
        errors.extend(run["errors"])
        if (
            results_exists
            and not run["canonical_manifest"]["present"]
            and not run["active_run"]["present"]
            and not run["archived_runs"]["present"]
        ):
            warnings.append(
                "run manifest / archived runs not found "
                "(steps.run_manifest may be disabled or not yet run)"
            )

        payload = {
            "ok": not errors,
            "command": "status",
            "results_dir": str(results),
            "results_exists": results_exists,
            "root": str(root),
            "config": {
                "path": str(config_path) if config_path is not None else None,
                "present": bool(config_path is not None and config_path.is_file()),
            },
            "plan": plan_summary,
            "counts": counts,
            "outputs": outputs,
            "run": run,
            "warnings": warnings,
            "errors": errors,
        }
        if args.json:
            _json_print(payload)
        else:
            _print_status(payload)
        return EXIT_OK if not errors else EXIT_ERROR
    except Exception as exc:
        return _emit_error(str(exc), command="status", as_json=args.json)
