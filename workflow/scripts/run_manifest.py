"""Versioned run manifest, provenance capture and artifact integrity checks.

A run manifest records enough information to reproduce and audit an RTrans
Snakemake run after inputs, software or annotation resources change:

* a unique ``run_id`` and lineage (``parent_run_id``, new run vs resume),
* the resolved effective configuration and its SHA-256,
* the analysis plan reference/SHA-256 and an archived snapshot,
* Git SHA and dirty state (or an explicit ``unavailable`` status),
* the environment lock (path, SHA-256, content), the pinned explicit conda
  lockfile (path, SHA-256, package/platform summary) and runtime versions
  (Python/R/package versions with explicit unavailable/not-installed status),
* input checksums and annotation/package versions,
* SHA-256 checksums for every artifact under ``results_dir``,
* timings (manifest generation plus Snakemake metadata when available),
* warnings, fallbacks and skipped-step reasons (validation waivers, plan
  skip reasons, QC warnings, annotation issues, DESeq2 shrinkage fallback).

Runs are archived under ``<results_dir>/runs/<run_id>/`` (manifest,
resolved config, analysis plan snapshot, environment lock) and indexed in
``<results_dir>/runs/index.json``; previous run directories are never
overwritten by a new run.  ``<results_dir>/runs/active_run.json`` records the
active run so a retry of an interrupted/incomplete run resumes the same run
ID, while a new invocation after a completed run creates a new run ID.
``mode="auto"`` implements that distinction; explicit ``mode="new"`` or
``mode="resume"`` (optionally with ``run_id``) override it.  A resume with a
different experiment fingerprint is rejected instead of silently mixing
results from different experiments.

All functions are independent of Snakemake so they are shared by the
Snakemake rule (``workflow/rules/run_manifest.smk``), ``bin/check_run.py``
(integrity verification and optional RO-Crate export) and unit tests.
"""
from __future__ import annotations

import argparse
import copy
import csv
import glob
import importlib.metadata
import json
import os
import platform
import secrets
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml

from rtrans_core.cache import summarize_cache_usage
from rtrans_core.env_lock import parse_explicit_lock
from rtrans_core.hashing import sha256_bytes, sha256_file
from rtrans_core.io import (
    atomic_write_json as _atomic_write_json_core,
    atomic_write_text as _write_text_atomic_core,
    read_json_strict as _read_json,
)
from rtrans_core.lock_parse import parse_conda_lock_dependencies
from rtrans_core.paths import default_project_root
from rtrans_core.time import utc_now_iso

RUN_MANIFEST_SCHEMA_VERSION = 1
RUN_MANIFEST_KIND = "rtrans_run_manifest"
RUN_MANIFEST_FILENAME = "run_manifest.json"
RUNS_DIRNAME = "runs"
INDEX_FILENAME = "index.json"
ACTIVE_RUN_FILENAME = "active_run.json"
ARCHIVED_PLAN_FILENAME = "analysis_plan.json"
ARCHIVED_CONFIG_FILENAME = "resolved_config.json"
ARCHIVED_ENV_FILENAME = "environment.lock.yaml"
ARCHIVED_PINNED_LOCK_FILENAME = "environment.pinned.lock.txt"
DEFAULT_ENV_REL = "workflow/envs/rtrans.yaml"
DEFAULT_PINNED_LOCK_REL = "workflow/envs/rtrans.lock.linux-64.txt"

# Key R packages used by workflow scripts.  Versions are queried through
# packageVersion(); missing packages / missing R are recorded with an explicit
# status, never as NA.
R_PACKAGE_NAMES = [
    "AnnotationDbi",
    "DESeq2",
    "DOSE",
    "GO.db",
    "GSVA",
    "ReactomePA",
    "WGCNA",
    "apeglm",
    "base64enc",
    "clusterProfiler",
    "data.table",
    "digest",
    "edgeR",
    "enrichplot",
    "fgsea",
    "ggplot2",
    "jsonlite",
    "limma",
    "msigdbr",
    "org.At.tair.db",
    "org.Hs.eg.db",
    "org.Sc.sgd.db",
    "pathview",
    "topGO",
    "yaml",
]
PYTHON_PACKAGE_NAMES = [
    "snakemake", "pandas", "numpy", "openpyxl", "xlsxwriter",
    "pyyaml", "jsonschema", "psutil",
]


# ---------------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------------
def _default_root() -> Path:
    return default_project_root(anchor=__file__)


def _now_iso(moment: datetime | None = None) -> str:
    return utc_now_iso(moment)


def _abs_path(path, root) -> Path:
    p = Path(str(path))
    if not p.is_absolute():
        p = Path(root) / p
    return p


def _rel_path(path, base) -> str:
    p = Path(str(path))
    base = Path(str(base))
    try:
        return p.resolve().relative_to(base.resolve()).as_posix()
    except Exception:
        try:
            return p.resolve().as_posix()
        except Exception:
            return p.as_posix().replace("\\", "/")


def canonical_json(obj: Any) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True,
                      separators=(",", ":"), default=str)


def sha256_text(text: str) -> str:
    return sha256_bytes(text.encode("utf-8"))


def _write_json_atomic(path, payload, indent: int = 2, sort_keys: bool = False) -> Path:
    return _atomic_write_json_core(
        path, payload, indent=indent, sort_keys=sort_keys, default=str
    )


def _write_text_atomic(path, text: str) -> Path:
    return _write_text_atomic_core(path, text)


def _read_json_if_exists(path):
    try:
        p = Path(path)
        if p.exists() and p.is_file():
            return _read_json(p)
    except Exception:
        return None
    return None


# ---------------------------------------------------------------------------
# Git provenance
# ---------------------------------------------------------------------------
def collect_git_info(root) -> dict:
    """Collect Git SHA and dirty state; explicit unavailable/status on failure.

    Works in normal repositories and in Git worktrees/trial checkouts.  When
    git is missing or ``root`` is not inside a work tree, returns an explicit
    unavailable status with a reason instead of pretending there is a SHA.
    """
    root = Path(root)
    info = {
        "available": False,
        "status": "unavailable",
        "sha": None,
        "dirty": None,
        "branch": None,
        "toplevel": None,
        "is_worktree": None,
        "git_dir": None,
        "git_common_dir": None,
        "dirty_files": None,
        "dirty_file_count": None,
        "reason": None,
    }
    env = dict(os.environ)
    env["GIT_OPTIONAL_LOCKS"] = "0"

    def run_git(args):
        return subprocess.run(
            ["git", "-C", str(root), *args],
            capture_output=True, text=True, timeout=20, env=env,
        )

    try:
        r = run_git(["rev-parse", "--is-inside-work-tree"])
    except FileNotFoundError:
        info["reason"] = "git executable not found"
        return info
    except subprocess.TimeoutExpired:
        info["reason"] = "git invocation timed out"
        return info
    except Exception as exc:  # pragma: no cover - platform specific
        info["reason"] = f"git invocation failed: {exc}"
        return info
    if r.returncode != 0 or r.stdout.strip().lower() != "true":
        detail = (r.stderr or r.stdout or "").strip()
        info["reason"] = detail or "not inside a git work tree"
        return info

    info["available"] = True
    try:
        top = run_git(["rev-parse", "--show-toplevel"])
        if top.returncode == 0 and top.stdout.strip():
            info["toplevel"] = top.stdout.strip()
        head = run_git(["rev-parse", "HEAD"])
        if head.returncode == 0 and head.stdout.strip():
            info["sha"] = head.stdout.strip()
        else:
            info["status"] = "no_commit"
            detail = (head.stderr or "").strip()
            if detail:
                info["reason"] = detail
        branch = run_git(["rev-parse", "--abbrev-ref", "HEAD"])
        if branch.returncode == 0 and branch.stdout.strip():
            info["branch"] = branch.stdout.strip()
        git_dir = run_git(["rev-parse", "--git-dir"])
        common_dir = run_git(["rev-parse", "--git-common-dir"])
        if git_dir.returncode == 0:
            info["git_dir"] = git_dir.stdout.strip()
        if common_dir.returncode == 0:
            info["git_common_dir"] = common_dir.stdout.strip()
        if info["git_dir"] and info["git_common_dir"]:
            info["is_worktree"] = (
                os.path.abspath(str(_abs_path(info["git_dir"], root)))
                != os.path.abspath(str(_abs_path(info["git_common_dir"], root)))
            )
        status = run_git(["status", "--porcelain", "--untracked-files=normal"])
        if status.returncode == 0:
            lines = [line for line in status.stdout.splitlines() if line.strip()]
            info["dirty"] = bool(lines)
            info["dirty_file_count"] = len(lines)
            info["dirty_files"] = lines[:200]
            if len(lines) > 200:
                info["dirty_files_truncated"] = True
        else:
            detail = (status.stderr or "").strip()
            info["reason"] = detail or "git status failed"
        if info["sha"] is not None:
            info["status"] = "ok"
    except Exception as exc:  # pragma: no cover - defensive
        info["reason"] = f"git provenance collection failed: {exc}"
    return info


# ---------------------------------------------------------------------------
# Environment lock, runtime and package versions
# ---------------------------------------------------------------------------
def _parse_lock_dependencies(text: str) -> list:
    return parse_conda_lock_dependencies(text, dict_format="json")


def _python_package_versions(names=None) -> dict:
    names = names or PYTHON_PACKAGE_NAMES
    versions = {}
    for name in names:
        try:
            versions[name] = {
                "status": "available",
                "version": importlib.metadata.version(name),
            }
        except importlib.metadata.PackageNotFoundError:
            versions[name] = {"status": "not_installed", "version": None}
        except Exception as exc:  # pragma: no cover - metadata edge cases
            versions[name] = {
                "status": "unavailable", "version": None,
                "reason": str(exc),
            }
    return versions


def _collect_r_versions(timeout: float = 60.0) -> tuple[dict, dict]:
    rscript = shutil.which("Rscript")
    if not rscript:
        reason = "Rscript executable not found"
        return (
            {"status": "unavailable", "version": None, "reason": reason},
            {"status": "unavailable", "packages": {}, "reason": reason},
        )
    pkgs_literal = ", ".join(
        '"' + str(p).replace("\\", "\\\\").replace('"', '\\"') + '"'
        for p in R_PACKAGE_NAMES
    )
    code = (
        'cat("R\\t", as.character(getRversion()), "\\n", sep=""); '
        f'for (p in c({pkgs_literal})) {{ '
        'v <- tryCatch(as.character(packageVersion(p)), '
        'error = function(e) NA_character_); '
        'if (is.na(v)) cat("PKG\\t", p, "\\tNOT_INSTALLED\\n", sep="") '
        'else cat("PKG\\t", p, "\\t", v, "\\n", sep=""); }'
    )
    try:
        res = subprocess.run(
            [rscript, "--vanilla", "-e", code],
            capture_output=True, text=True, timeout=timeout,
        )
    except subprocess.TimeoutExpired:
        reason = f"Rscript packageVersion query timed out after {timeout}s"
        return (
            {"status": "unavailable", "version": None, "reason": reason},
            {"status": "unavailable", "packages": {}, "reason": reason},
        )
    except Exception as exc:
        reason = f"Rscript invocation failed: {exc}"
        return (
            {"status": "unavailable", "version": None, "reason": reason},
            {"status": "unavailable", "packages": {}, "reason": reason},
        )
    r_info = {"status": "available", "version": None, "reason": None}
    packages = {}
    for line in res.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) >= 2 and parts[0] == "R":
            r_info["version"] = parts[1].strip()
        elif len(parts) >= 3 and parts[0] == "PKG":
            name, version = parts[1], parts[2].strip()
            if version == "NOT_INSTALLED":
                packages[name] = {"status": "not_installed", "version": None}
            else:
                packages[name] = {"status": "available", "version": version}
    if res.returncode != 0 or r_info["version"] is None:
        detail = (res.stderr or "").strip()
        reason = detail or f"Rscript exited with code {res.returncode}"
        return (
            {"status": "unavailable", "version": None, "reason": reason},
            {"status": "unavailable", "packages": {}, "reason": reason},
        )
    return r_info, {"status": "available", "packages": packages, "reason": None}


def collect_environment(root, env_rel: str = DEFAULT_ENV_REL,
                        collect_r_packages: bool = True,
                        rscript_timeout: float = 60.0,
                        include_content: bool = True,
                        pinned_lock_rel: str = DEFAULT_PINNED_LOCK_REL) -> dict:
    """Capture environment spec, explicit conda lockfile and runtime versions."""
    root = Path(root)
    env_path = _abs_path(env_rel, root)
    lock = {
        "path": _rel_path(env_path, root),
        "available": False,
        "sha256": None,
        "size": None,
        "dependencies": [],
        "content": None,
        "reason": None,
    }
    if env_path.exists() and env_path.is_file():
        raw = env_path.read_bytes()
        text = raw.decode("utf-8", errors="replace")
        lock.update({
            "available": True,
            "sha256": sha256_bytes(raw),
            "size": len(raw),
            "dependencies": _parse_lock_dependencies(text),
            "content": text if include_content else None,
            "reason": None,
        })
    else:
        lock["reason"] = f"environment lock file not found: {lock['path']}"

    pinned_path = _abs_path(pinned_lock_rel, root)
    pinned = {
        "path": _rel_path(pinned_path, root),
        "available": False,
        "format": None,
        "platform": None,
        "package_count": 0,
        "channels": [],
        "subdirs": [],
        "sha256": None,
        "size": None,
        "content": None,
        "errors": [],
        "reason": None,
    }
    if pinned_path.exists() and pinned_path.is_file():
        raw_pinned = pinned_path.read_bytes()
        text_pinned = raw_pinned.decode("utf-8", errors="replace")
        parsed = parse_explicit_lock(text_pinned)
        pinned.update({
            "available": True,
            "format": parsed.get("format"),
            "platform": parsed.get("platform"),
            "package_count": parsed.get("package_count", 0),
            "channels": parsed.get("channels", []),
            "subdirs": parsed.get("subdirs", []),
            "sha256": sha256_bytes(raw_pinned),
            "size": len(raw_pinned),
            "content": text_pinned if include_content else None,
            "errors": parsed.get("errors", []),
            "reason": (
                "; ".join(parsed.get("errors", []))
                if parsed.get("errors") else None
            ),
        })
    else:
        pinned["reason"] = f"pinned lockfile not found: {pinned['path']}"

    python_info = {
        "status": "available",
        "version": platform.python_version(),
        "implementation": platform.python_implementation(),
        "executable": sys.executable,
        "platform": platform.platform(),
    }
    py_packages = _python_package_versions()
    if collect_r_packages:
        r_info, r_packages = _collect_r_versions(timeout=rscript_timeout)
    else:
        r_info = {
            "status": "not_collected",
            "version": None,
            "reason": "R package collection disabled by configuration",
        }
        r_packages = {
            "status": "not_collected",
            "packages": {},
            "reason": "R package collection disabled by configuration",
        }
    runtime = {
        "python": python_info,
        "python_packages": py_packages,
        "r": r_info,
        "r_packages": r_packages,
    }
    return {
        "lock": lock,
        "pinned_lock": pinned,
        "runtime": runtime,
        "status": "ok" if lock["available"] else "partial (lock unavailable)",
    }


# ---------------------------------------------------------------------------
# Workflow code, inputs and annotation versions
# ---------------------------------------------------------------------------
_WORKFLOW_CODE_GLOBS = [
    "Snakefile",
    "workflow/rules/*.smk",
    "workflow/scripts/*.py",
    "workflow/scripts/*.R",
    "workflow/schemas/*.yaml",
    "workflow/envs/*.yaml",
    "workflow/envs/*.txt",
    "workflow/organisms.yaml",
    "config/organisms.yaml",
    "reports/*.qmd",
    "bin/*.py",
]


def collect_workflow_code(root) -> dict:
    """Hashes of workflow code/config files (SHA-256 + aggregate)."""
    root = Path(root)
    seen = {}
    for pattern in _WORKFLOW_CODE_GLOBS:
        for match in sorted(glob.glob(str(root / pattern))):
            p = Path(match)
            if not p.is_file():
                continue
            rel = _rel_path(p, root)
            if rel not in seen:
                seen[rel] = {
                    "path": rel,
                    "size": p.stat().st_size,
                    "sha256": sha256_file(p),
                }
    files = [seen[k] for k in sorted(seen)]
    aggregate = sha256_text(canonical_json([
        {"path": f["path"], "sha256": f["sha256"]} for f in files
    ]))
    return {"files": files, "count": len(files), "sha256": aggregate}


def _input_entry(root, role: str, path_value, *, config_file: bool = False) -> dict | None:
    if path_value is None:
        return None
    s = str(path_value).strip()
    if not s or s.lower() == "null":
        return None
    p = _abs_path(s, root)
    rel = _rel_path(p, root)
    entry = {
        "role": role,
        "path": rel,
        "configured_path": s.replace("\\", "/"),
        "exists": False,
        "size": None,
        "sha256": None,
    }
    if p.exists() and p.is_file():
        entry.update({
            "exists": True,
            "size": p.stat().st_size,
            "sha256": sha256_file(p),
        })
    if config_file:
        entry["source"] = "config_file"
    return entry


def collect_input_snapshot(root, config: dict, plan: dict, config_files=None) -> dict:
    """SHA-256 snapshot of configured inputs and config files."""
    root = Path(root)
    entries = []
    missing = []
    seen = set()

    def add(entry):
        if entry is None:
            return
        key = (entry["role"], entry["path"])
        if key in seen:
            return
        seen.add(key)
        entries.append(entry)
        if not entry["exists"]:
            missing.append({"role": entry["role"], "path": entry["path"]})

    for cfg_path in config_files or []:
        add(_input_entry(root, "config_file", cfg_path, config_file=True))
    if (root / "config" / "config.yaml").exists():
        add(_input_entry(root, "config_file", "config/config.yaml", config_file=True))

    for role, key in (
        ("samples", "samples"),
        ("parameters_file", "parameters_file"),
        ("annotations", "annotations"),
        ("analyses_groups", "analyses_groups"),
        ("wgcna_groups", "wgcna_groups"),
    ):
        add(_input_entry(root, role, config.get(key)))

    counts = config.get("counts") if isinstance(config.get("counts"), dict) else {}
    if counts.get("table"):
        add(_input_entry(root, "counts_table", counts.get("table")))
    else:
        resolved = (((plan or {}).get("inputs") or {}).get("counts") or {}).get(
            "resolved_inputs", []
        )
        for item in resolved or []:
            s = str(item)
            p = _abs_path(s, root)
            if "*" in s or "?" in s or "[" in s:
                matches = sorted(glob.glob(str(p)))
                if matches:
                    for m in matches:
                        add(_input_entry(root, "counts", _rel_path(m, root)))
                else:
                    pat_rel = _rel_path(p, root)
                    entries.append({
                        "role": "counts",
                        "path": pat_rel,
                        "configured_path": s.replace("\\", "/"),
                        "exists": False,
                        "size": None,
                        "sha256": None,
                        "pattern": True,
                    })
                    missing.append({"role": "counts", "path": pat_rel, "pattern": True})
                    seen.add(("counts", pat_rel))
            else:
                add(_input_entry(root, "counts", s))

    profile = ((plan or {}).get("profile_source") or {}).get("path")
    if profile:
        add(_input_entry(root, "organism_profile", profile))

    res = (plan or {}).get("resources") or {}
    ann = res.get("annotation") or {}
    if ann.get("path"):
        add(_input_entry(root, "annotation_manifest", ann.get("path")))
    wp = res.get("wikipathways") or {}
    if wp.get("gmt_file"):
        add(_input_entry(root, "wikipathways_gmt", wp.get("gmt_file")))
    if wp.get("meta_file"):
        add(_input_entry(root, "wikipathways_meta", wp.get("meta_file")))
    try:
        from analysis_plan import custom_annotation_local_inputs
        for cp in custom_annotation_local_inputs((plan or {}).get("organism") or {}, root):
            add(_input_entry(root, "custom_annotation", _rel_path(cp, root)))
    except Exception:
        pass
    try:
        from input_mode import mirna_annotation_local_inputs
        for cp in mirna_annotation_local_inputs(config, root):
            add(_input_entry(root, "mirna_annotation", _rel_path(cp, root)))
    except Exception:
        pass

    entries.sort(key=lambda e: (e["role"], e["path"]))
    return {
        "files": entries,
        "count": len(entries),
        "missing": missing,
        "missing_count": len(missing),
    }


def collect_annotation_versions(plan: dict, root) -> dict:
    """Annotation/profile versions and collection statuses from the plan."""
    plan = plan or {}
    resources = plan.get("resources") or {}
    ann = resources.get("annotation") or {}
    manifest = ann.get("manifest")
    collections = {}
    if isinstance(manifest, dict):
        raw_collections = manifest.get("collections")
        if isinstance(raw_collections, dict):
            for key in sorted(raw_collections):
                value = raw_collections[key]
                if isinstance(value, dict):
                    collections[key] = copy.deepcopy(value)
                else:
                    collections[key] = {"status": value}
    organism = plan.get("organism") or {}
    input_mode = plan.get("input_mode") or {}
    mirna_annotation = (plan.get("resources") or {}).get("mirna_annotation") or (
        input_mode.get("annotation") or {}
    )
    return {
        "organism": {
            "profile_key": organism.get("profile_key"),
            "code": organism.get("code"),
            "name": organism.get("name"),
            "kingdom": organism.get("kingdom"),
            "legacy": organism.get("legacy"),
        },
        "input_mode": {
            "mode": input_mode.get("mode"),
            "source": input_mode.get("source"),
            "detection": copy.deepcopy(input_mode.get("detection") or {}),
            "labels": copy.deepcopy(input_mode.get("labels") or {}),
            "skipped_mrna_only_resources": copy.deepcopy(
                (plan.get("resources") or {}).get("skipped_mrna_only_resources") or []
            ),
        },
        "mirna_annotation": copy.deepcopy(mirna_annotation),
        "profile_source": copy.deepcopy(plan.get("profile_source")),
        "annotation_manifest": {
            "path": ann.get("path"),
            "exists": bool(ann.get("exists")),
            "sha256": ann.get("sha256"),
            "manifest": copy.deepcopy(manifest) if isinstance(manifest, dict) else None,
        },
        "collections": collections,
        "profile_sources": copy.deepcopy(ann.get("expected_profile_sources") or {}),
        "wikipathways": copy.deepcopy(resources.get("wikipathways") or {}),
    }


# ---------------------------------------------------------------------------
# Artifacts, timings, warnings and fallbacks
# ---------------------------------------------------------------------------
def _artifact_excluded(rel: str) -> bool:
    if rel == RUN_MANIFEST_FILENAME:
        return True
    if rel == RUNS_DIRNAME or rel.startswith(RUNS_DIRNAME + "/"):
        return True
    # Publication materials are derived from the completed run manifests and
    # are written after run_manifest.json; they are validated separately by
    # publication.manifest.json / check_results.py.
    if rel == "publication" or rel.startswith("publication/"):
        return True
    base = rel.rsplit("/", 1)[-1]
    if ".tmp." in base or base.endswith(".tmp"):
        return True
    return False


def collect_artifacts(results_dir) -> dict:
    """SHA-256 checksums for all files under results_dir (excluding runs/)."""
    results_dir = Path(results_dir)
    files = []
    if results_dir.exists() and results_dir.is_dir():
        for p in sorted(results_dir.rglob("*")):
            if not p.is_file():
                continue
            rel = p.relative_to(results_dir).as_posix()
            if _artifact_excluded(rel):
                continue
            files.append({
                "path": rel,
                "size": p.stat().st_size,
                "sha256": sha256_file(p),
            })
    return {
        "root": _rel_path(results_dir, results_dir.parent),
        "count": len(files),
        "total_size": sum(f["size"] for f in files),
        "files": files,
        "excluded": [RUN_MANIFEST_FILENAME, RUNS_DIRNAME + "/**"],
    }


def _collect_snakemake_timings(root) -> dict:
    """Read step timings from .snakemake/metadata when Snakemake wrote it."""
    root = Path(root)
    meta_root = root / ".snakemake" / "metadata"
    info = {
        "available": False,
        "path": ".snakemake/metadata",
        "reason": None,
        "jobs": [],
        "rules": {},
        "parsed_files": 0,
        "skipped_files": 0,
    }
    if not meta_root.exists() or not meta_root.is_dir():
        info["reason"] = "Snakemake metadata directory not found"
        return info
    jobs = []
    skipped = 0
    parsed = 0
    candidates = sorted(p for p in meta_root.rglob("*") if p.is_file())
    for p in candidates:
        try:
            if p.stat().st_size > 5 * 1024 * 1024:
                skipped += 1
                continue
            raw = p.read_text(encoding="utf-8").strip()
            if not raw.startswith("{"):
                skipped += 1
                continue
            data = json.loads(raw)
        except Exception:
            skipped += 1
            continue
        if not isinstance(data, dict):
            skipped += 1
            continue
        parsed += 1
        start = data.get("starttime")
        end = data.get("endtime")
        if start is None and end is None:
            continue
        duration = None
        if isinstance(start, (int, float)) and isinstance(end, (int, float)):
            duration = float(end) - float(start)
        rule = data.get("rule")
        jobs.append({
            "rule": rule,
            "jobid": data.get("jobid"),
            "starttime": start,
            "endtime": end,
            "duration_seconds": duration,
            "outputs": data.get("output") if isinstance(data.get("output"), list)
            else ([data.get("output")] if data.get("output") else []),
            "status": data.get("status"),
        })
    info["parsed_files"] = parsed
    info["skipped_files"] = skipped
    info["jobs"] = jobs
    if not jobs:
        info["reason"] = (
            "no timing records found in Snakemake metadata"
            if candidates else "Snakemake metadata is empty"
        )
        return info
    rules = {}
    for job in jobs:
        rule = job.get("rule") or "<unknown>"
        dur = job.get("duration_seconds")
        entry = rules.setdefault(rule, {
            "rule": rule,
            "job_count": 0,
            "total_seconds": 0.0,
            "max_seconds": 0.0,
            "durations": [],
            "timing_missing_jobs": 0,
        })
        entry["job_count"] += 1
        if isinstance(dur, (int, float)):
            entry["total_seconds"] += max(0.0, float(dur))
            entry["max_seconds"] = max(entry["max_seconds"], max(0.0, float(dur)))
            entry["durations"].append(round(max(0.0, float(dur)), 3))
        else:
            entry["timing_missing_jobs"] += 1
    for entry in rules.values():
        entry["total_seconds"] = round(entry["total_seconds"], 3)
        entry["max_seconds"] = round(entry["max_seconds"], 3)
    info["rules"] = {k: rules[k] for k in sorted(rules)}
    info["available"] = True
    info["reason"] = None
    return info


def collect_timings(root, results_dir, started_at: str, completed_at: str,
                    manifest_seconds: float) -> dict:
    root = Path(root)
    results_dir = Path(results_dir)
    snakemake_info = _collect_snakemake_timings(root)
    artifact_mtimes = []
    if results_dir.exists():
        for p in results_dir.rglob("*"):
            if not p.is_file():
                continue
            rel = p.relative_to(results_dir).as_posix()
            if _artifact_excluded(rel):
                continue
            try:
                artifact_mtimes.append((p.stat().st_mtime, rel))
            except OSError:
                pass
    latest_mtime = max((m for m, _ in artifact_mtimes), default=None)
    latest_artifact = None
    if latest_mtime is not None:
        latest_iso = datetime.fromtimestamp(latest_mtime, tz=timezone.utc).strftime(
            "%Y-%m-%dT%H:%M:%SZ"
        )
        latest_artifact = max(artifact_mtimes, key=lambda x: x[0])[1]
    else:
        latest_iso = None
    return {
        "started_at": started_at,
        "completed_at": completed_at,
        "manifest_generation_seconds": round(float(manifest_seconds), 6),
        "artifact_mtime_latest": latest_iso,
        "artifact_mtime_latest_path": latest_artifact,
        "snakemake": snakemake_info,
    }


def _add_warning(out: list, code: str, source: str, message: str,
                 severity: str = "warning", **details):
    entry = {"code": code, "source": source, "severity": severity,
             "message": message}
    if details:
        entry["details"] = details
    out.append(entry)


def _add_fallback(out: list, code: str, source: str, message: str, **details):
    entry = {"code": code, "source": source, "message": message}
    if details:
        entry["details"] = details
    out.append(entry)


def _tsv_rows(path: Path, limit: int | None = None):
    try:
        with open(path, "r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            rows = []
            for idx, row in enumerate(reader):
                if limit is not None and idx >= limit:
                    break
                rows.append(row)
            return rows
    except Exception:
        return []


def collect_warnings_and_fallbacks(root, config: dict, plan: dict,
                                   validation_report, results_abs: Path) -> dict:
    """Collect validation waivers, plan skips, QC/annotation warnings and fallbacks."""
    root = Path(root)
    results_abs = Path(results_abs)
    warnings: list = []
    fallbacks: list = []
    plan = plan or {}

    # Reporting redaction awareness (issue #52): explicit configured policy
    # that is not enabled leaves local reports unredacted; warn in run manifest.
    reporting = config.get("reporting") if isinstance(config.get("reporting"), dict) else {}
    redaction_cfg = reporting.get("redaction") if isinstance(
        reporting.get("redaction"), dict
    ) else {}
    redaction_keys = [
        k for k in (
            "sensitive_columns", "mask_columns", "identifier_columns",
            "enabled", "mode", "share_mode",
        )
        if k in reporting or k in redaction_cfg
    ]
    if redaction_keys:
        mode_val = redaction_cfg.get("mode", reporting.get("mode", "local"))
        enabled_val = redaction_cfg.get("enabled", reporting.get("enabled"))
        share_flag = bool(
            (isinstance(mode_val, str) and str(mode_val).strip().lower() == "share")
            or redaction_cfg.get("share_mode") is True
            or reporting.get("share_mode") is True
            or enabled_val is True
        )
        if not share_flag:
            _add_warning(
                warnings, "reporting_redaction_disabled", "reporting",
                "reporting.redaction is configured but disabled (local mode): "
                "generated reports remain unredacted; enable mode: share or "
                "enabled: true before sharing report copies",
                severity="warning",
                mode=mode_val if isinstance(mode_val, str) else "local",
            )

    # Input mode detection/unsupported-organism warnings (issue #91).
    input_mode_meta = plan.get("input_mode") or {}
    for item in input_mode_meta.get("warnings") or []:
        if isinstance(item, dict):
            code = str(item.get("code") or "input_mode_warning")
            msg = str(item.get("message") or code)
        else:
            code, msg = "input_mode_warning", str(item)
        _add_warning(
            warnings, code, "input_mode", msg,
            severity="warning", mode=input_mode_meta.get("mode"),
            mode_source=input_mode_meta.get("source"),
        )
    if input_mode_meta.get("mode") == "mirna":
        _add_warning(
            warnings, "input_mode_mirna", "input_mode",
            "miRNA input mode active: mRNA annotation/GO/gene-set/orthology "
            "resources are explicitly skipped/not applicable; requested label "
            "convention is 'gene -> miRNA'",
            severity="info",
            mode="mirna",
            mode_source=input_mode_meta.get("source"),
            detection_reason=(input_mode_meta.get("detection") or {}).get("reason"),
            annotation_status=(input_mode_meta.get("annotation") or {}).get("status"),
        )

    # Analysis plan skip reasons.
    for sid, reason in sorted((plan.get("skip_reasons") or {}).items()):
        if isinstance(reason, dict):
            code = reason.get("code")
            detail = reason.get("detail")
        else:
            code, detail = reason, None
        _add_warning(
            warnings, "step_skipped", "analysis_plan",
            f"step {sid} skipped: {code}" + (f" ({detail})" if detail else ""),
            severity="info", step=sid, skip_code=code, detail=detail,
        )

    # Configuration validation report: overrides/waivers/failed checks.
    if isinstance(validation_report, dict):
        override = validation_report.get("override") or {}
        if isinstance(override, dict) and override.get("mode") == "replacement_experiment":
            _add_warning(
                warnings, "replacement_experiment_override", "config_validation",
                "effective experiment replaced by --configfile override "
                f"({', '.join(str(x) for x in (override.get('experiment_override_files') or []))})",
                severity="info", mode=override.get("mode"),
                changed_experiment_keys=override.get("changed_experiment_keys"),
            )
        for waiver in validation_report.get("waivers") or []:
            if isinstance(waiver, dict):
                scope = waiver.get("scope")
                reason = waiver.get("reason")
            else:
                scope, reason = None, waiver
            msg = f"validation waiver ({scope}): {reason}"
            _add_warning(warnings, "validation_waiver", "config_validation", msg,
                         scope=scope, reason=reason)
            _add_fallback(fallbacks, "validation_waiver", "config_validation",
                          msg, scope=scope, reason=reason)
        for check in validation_report.get("checks") or []:
            if not isinstance(check, dict):
                continue
            status = check.get("status")
            if status in ("waived", "failed", "missing"):
                name = check.get("name")
                detail = check.get("detail")
                if status == "waived" and any(
                    isinstance(w, dict) and w.get("scope") == "consistency"
                    for w in (validation_report.get("waivers") or [])
                ) and str(name).startswith("consistency"):
                    # Already represented by the consistency waiver entries.
                    continue
                _add_warning(
                    warnings, f"validation_{status}", "config_validation",
                    f"validation check {name!r} status={status}" +
                    (f": {detail}" if detail else ""),
                    severity="warning" if status != "waived" else "info",
                    check=name, status=status, detail=detail,
                )
        for item in validation_report.get("warnings") or []:
            if isinstance(item, dict):
                code = str(item.get("code") or "validation_warning")
                msg = str(item.get("message") or "")
                extra = {k: v for k, v in item.items() if k not in ("code", "message")}
            else:
                code, msg, extra = "validation_warning", str(item), {}
            _add_warning(
                warnings, code, str(extra.get("component") or "config_validation"),
                msg or code, severity="warning", **{
                    k: v for k, v in extra.items() if k != "component"
                },
            )

    # Survival metadata/analysis warnings (explicit issues/diagnostics).
    survival_manifest = _read_json_if_exists(results_abs / "survival" / "survival.manifest.json")
    if isinstance(survival_manifest, dict):
        for item in survival_manifest.get("warnings") or []:
            if isinstance(item, dict):
                code = str(item.get("code") or "survival_warning")
                msg = str(item.get("message") or "")
                sev = str(item.get("severity") or "warning")
            else:
                code, msg, sev = "survival_warning", str(item), "warning"
            _add_warning(warnings, code, "survival", msg or code, severity=sev)
        gsum = survival_manifest.get("gene_summary")
        if isinstance(gsum, dict) and int(gsum.get("n_genes_tested") or 0) == 0:
            _add_warning(
                warnings, "survival_no_tested_genes", "survival",
                "survival step tested zero genes (all skipped/error); see survival_gene_associations.tsv",
                severity="warning",
            )

    # Time-course metadata/analysis warnings (explicit issues/diagnostics).
    time_course_manifest = _read_json_if_exists(
        results_abs / "time_course" / "time_course.manifest.json"
    )
    if isinstance(time_course_manifest, dict):
        for item in time_course_manifest.get("warnings") or []:
            if isinstance(item, dict):
                code = str(item.get("code") or "time_course_warning")
                msg = str(item.get("message") or "")
                sev = str(item.get("severity") or "warning")
            else:
                code, msg, sev = "time_course_warning", str(item), "warning"
            _add_warning(warnings, code, "time_course", msg or code, severity=sev)
        tsum = time_course_manifest.get("metadata_summary")
        if isinstance(tsum, dict):
            if int(tsum.get("n_missing_timepoints") or 0) > 0:
                _add_warning(
                    warnings, "time_course_missing_timepoints", "time_course",
                    "requested timepoint(s) have no valid samples: "
                    f"{tsum.get('missing_timepoints')}",
                    severity="warning",
                )
            if int(tsum.get("n_sparse_timepoints") or 0) > 0:
                _add_warning(
                    warnings, "time_course_sparse_timepoints", "time_course",
                    "sparse timepoint(s) below min_samples_per_timepoint: "
                    f"{tsum.get('sparse_timepoints')}",
                    severity="warning",
                )

    # Batch-effect sensitivity warnings/guards (issue #45; counts are never
    # modified - record explicit flags/warnings and any accidental modification).
    batch_manifest = _read_json_if_exists(
        results_abs / "batch_sensitivity" / "batch_sensitivity.manifest.json"
    )
    if isinstance(batch_manifest, dict):
        for item in batch_manifest.get("warnings") or []:
            if isinstance(item, dict):
                code = str(item.get("code") or "batch_sensitivity_warning")
                msg = str(item.get("message") or "")
                sev = str(item.get("severity") or "warning")
            else:
                code, msg, sev = "batch_sensitivity_warning", str(item), "warning"
            _add_warning(warnings, code, "batch_sensitivity", msg or code, severity=sev)
        if batch_manifest.get("counts_modified") is True:
            _add_warning(
                warnings, "batch_sensitivity_counts_modified", "batch_sensitivity",
                "batch_sensitivity manifest reports counts_modified=true; counts must "
                "never be modified silently - review batch_sensitivity outputs",
                severity="warning",
            )
        surr = batch_manifest.get("surrogates")
        if isinstance(surr, dict) and surr.get("enabled") and surr.get("status") != "ok":
            _add_warning(
                warnings, "batch_sensitivity_surrogates_not_applied", "batch_sensitivity",
                f"batch_sensitivity surrogate estimation status={surr.get('status')}: "
                f"{surr.get('reason') or 'not applied'}",
                severity="warning", status=surr.get("status"),
            )

    # Advanced sample clustering warnings/skips (issue #84).  The step is
    # opt-in; explicit skipped/warning scope states are surfaced here.
    ac_manifest = _read_json_if_exists(
        results_abs / "advanced_clustering" / "advanced_clustering.manifest.json"
    )
    if isinstance(ac_manifest, dict):
        for item in ac_manifest.get("warnings") or []:
            if isinstance(item, dict):
                code = str(item.get("code") or "advanced_clustering_warning")
                msg = str(item.get("message") or "")
                sev = str(item.get("severity") or "warning")
            else:
                code, msg, sev = "advanced_clustering_warning", str(item), "warning"
            _add_warning(
                warnings, code, "advanced_clustering", msg or code, severity=sev
            )
        if str(ac_manifest.get("status") or "") == "skipped":
            _add_warning(
                warnings, "advanced_clustering_all_scopes_skipped",
                "advanced_clustering",
                "advanced_clustering step completed with all scopes skipped; "
                "see advanced_clustering_diagnostics.tsv and manifest",
                severity="warning",
            )

    # Unwanted-variation factor correction warnings/guards (issue #81; canonical
    # counts/default DE are never modified - corrected branch is isolated).
    uv_manifest = _read_json_if_exists(
        results_abs / "unwanted_variation" / "unwanted_variation.manifest.json"
    )
    if isinstance(uv_manifest, dict):
        for item in uv_manifest.get("warnings") or []:
            if isinstance(item, dict):
                code = str(item.get("code") or "unwanted_variation_warning")
                msg = str(item.get("message") or "")
                sev = str(item.get("severity") or "warning")
            else:
                code, msg, sev = "unwanted_variation_warning", str(item), "warning"
            _add_warning(warnings, code, "unwanted_variation", msg or code, severity=sev)
        if (
            uv_manifest.get("counts_modified") is True
            or uv_manifest.get("canonical_de_modified") is True
            or (uv_manifest.get("corrected_branch") or {}).get(
                "canonical_counts_modified"
            ) is True
            or (uv_manifest.get("corrected_branch") or {}).get(
                "canonical_de_modified"
            ) is True
        ):
            _add_warning(
                warnings, "unwanted_variation_canonical_modified", "unwanted_variation",
                "unwanted_variation manifest reports canonical counts/default DE "
                "modified; corrected outputs must stay isolated under "
                "results/unwanted_variation/",
                severity="warning",
            )
        uv_status = uv_manifest.get("status")
        if uv_status not in (None, "ok"):
            _add_warning(
                warnings, "unwanted_variation_status", "unwanted_variation",
                f"unwanted_variation status={uv_status}: "
                f"{uv_manifest.get('status_detail') or 'no detail recorded'}",
                severity="warning" if uv_status not in ("skipped",) else "info",
                status=uv_status,
            )
        uv_de = uv_manifest.get("corrected_de")
        if isinstance(uv_de, dict) and uv_de.get("enabled") is True:
            de_status = uv_de.get("status")
            if de_status not in (None, "ok"):
                _add_warning(
                    warnings, "unwanted_variation_corrected_de_not_applied",
                    "unwanted_variation",
                    f"unwanted_variation corrected DE status={de_status}: "
                    f"{uv_de.get('status_detail') or uv_de.get('reason') or 'not applied'}",
                    severity="warning", status=de_status,
                )
        if isinstance(uv_manifest.get("revert_count"), (int, float)) and int(
            uv_manifest.get("revert_count") or 0
        ) > 0:
            _add_warning(
                warnings, "unwanted_variation_reverted_genes", "unwanted_variation",
                f"unwanted_variation reverted {int(uv_manifest.get('revert_count'))} "
                "gene(s) under the revert-if-worse guard",
                severity="info", revert_count=int(uv_manifest.get("revert_count")),
            )

    # Bias diagnostics warnings/report guards (issue #87): diagnostics are
    # opt-in and read-only; any adjusted branch is exploratory and isolated.
    bias_manifest = _read_json_if_exists(
        results_abs / "bias_diagnostics" / "bias_diagnostics.manifest.json"
    )
    if isinstance(bias_manifest, dict):
        for item in bias_manifest.get("warnings") or []:
            if isinstance(item, dict):
                code = str(item.get("code") or "bias_diagnostics_warning")
                msg = str(item.get("message") or "")
                sev = str(item.get("severity") or "warning")
                extra_bias = {
                    k: v for k, v in item.items()
                    if k not in ("code", "message", "severity")
                }
            else:
                code, msg, sev, extra_bias = (
                    "bias_diagnostics_warning", str(item), "warning", {}
                )
            _add_warning(
                warnings, code, "bias_diagnostics", msg or code,
                severity=sev, **extra_bias,
            )
        if bias_manifest.get("counts_modified") is True:
            _add_warning(
                warnings, "bias_diagnostics_counts_modified", "bias_diagnostics",
                "bias_diagnostics manifest reports counts_modified=true; counts "
                "must never be modified silently - review bias_diagnostics outputs",
                severity="warning",
            )
        if bias_manifest.get("default_de_modified") is True:
            _add_warning(
                warnings, "bias_diagnostics_default_de_modified", "bias_diagnostics",
                "bias_diagnostics manifest reports default_de_modified=true; "
                "canonical DE tables must never be modified - review outputs",
                severity="warning",
            )
        adj_branch = bias_manifest.get("adjusted_branch")
        if isinstance(adj_branch, dict) and adj_branch.get("enabled") is True:
            if adj_branch.get("variant") != "transcript_length_adjusted":
                _add_warning(
                    warnings, "bias_diagnostics_variant_invalid", "bias_diagnostics",
                    "bias_diagnostics adjusted_branch must use variant="
                    "transcript_length_adjusted",
                    severity="warning",
                )
            if adj_branch.get("exploratory") is not True:
                _add_warning(
                    warnings, "bias_diagnostics_adjusted_not_exploratory",
                    "bias_diagnostics",
                    "bias_diagnostics adjusted_branch must be marked exploratory=true",
                    severity="warning",
                )
            adj_status = str(adj_branch.get("status") or "")
            if adj_status.startswith("skipped"):
                _add_warning(
                    warnings, "bias_diagnostics_adjusted_skipped", "bias_diagnostics",
                    f"exploratory transcript_length_adjusted branch status={adj_status}"
                    + (f" ({adj_branch.get('reason')})"
                       if adj_branch.get("reason") else ""),
                    severity="warning", status=adj_status,
                )

    # Annotation resource manifest statuses.
    ann = ((plan.get("resources") or {}).get("annotation") or {})
    ann_manifest = ann.get("manifest") if isinstance(ann.get("manifest"), dict) else None
    if ann_manifest:
        cols = ann_manifest.get("collections")
        if isinstance(cols, dict):
            for name in sorted(cols):
                val = cols[name]
                status = val.get("status") if isinstance(val, dict) else val
                if status is None:
                    continue
                if not (isinstance(status, str) and status.lower().startswith("ok")):
                    _add_warning(
                        warnings, "annotation_resource_status", "annotation_resources",
                        f"annotation collection {name}: {status}",
                        collection=name, status=status,
                        source_url=(val.get("source_url") if isinstance(val, dict) else None),
                    )

    # Per-model manifests: DESeq2 shrinkage fallback, fractional counts notes.
    expected_models = ((plan.get("expected_outputs") or {}).get("model_manifests") or {})
    for slug in sorted(expected_models):
        rel = (expected_models.get(slug) or {}).get("modern")
        if not rel:
            continue
        manifest = _read_json_if_exists(results_abs / rel)
        if not isinstance(manifest, dict):
            continue
        shrinkage = manifest.get("deseq2_shrinkage")
        if isinstance(shrinkage, dict) and shrinkage.get("fallback") is True:
            reason = shrinkage.get("reason") or "unspecified fallback reason"
            msg = (
                f"DESeq2 shrinkage fallback for model {slug}: "
                f"requested={shrinkage.get('requested')}, actual={shrinkage.get('actual') or shrinkage.get('estimate')}; "
                f"{reason}"
            )
            _add_fallback(
                fallbacks, "deseq2_shrinkage_mle", "modern_de", msg,
                model=slug, requested=shrinkage.get("requested"),
                actual=shrinkage.get("actual") or shrinkage.get("estimate"),
                output_file=shrinkage.get("output_file"), reason=reason,
            )
        cv = manifest.get("counts_validation")
        if isinstance(cv, dict):
            frac = cv.get("fractional_counts")
            if isinstance(frac, dict) and (
                frac.get("policy") == "round" or int(frac.get("n_values") or 0) > 0
            ) and int(frac.get("n_values") or 0) > 0:
                _add_warning(
                    warnings, "fractional_counts_rounded", "modern_de",
                    f"model {slug}: fractional counts rounded "
                    f"(n={frac.get('n_values')}, policy={frac.get('policy')})",
                    model=slug, n_values=frac.get("n_values"),
                    policy=frac.get("policy"),
                )
        cache_info = manifest.get("counts_cache")
        if isinstance(cache_info, dict) and cache_info.get("status") == "fallback":
            reason = cache_info.get("reason") or "unspecified cache fallback reason"
            _add_fallback(
                fallbacks, "counts_cache_fallback", "modern_de",
                f"model {slug}: validated counts cache fallback ({reason})",
                model=slug, reason=reason, cache_key=cache_info.get("cache_key"),
                mode=cache_info.get("mode"),
            )

    # de_excel workbooks (issue #27): ingest explicit warnings/fallbacks from
    # per-model and joint manifests (e.g. legacy CPMs.tsv fallback, missing DE
    # methods, max_models/max_genes truncation, descriptive-only models).
    def _ingest_de_excel_manifest(manifest, source_slug=None):
        if not isinstance(manifest, dict):
            return
        for entry in manifest.get("warnings") or []:
            if not isinstance(entry, dict):
                continue
            code = entry.get("code") or "de_excel_warning"
            details = entry.get("details") if isinstance(entry.get("details"), dict) else {}
            if source_slug and "model" not in details:
                details = {**details, "model": source_slug}
            _add_warning(
                warnings, f"de_excel_{code}", "de_excel",
                entry.get("message") or f"de_excel warning {code}",
                severity=entry.get("severity") or "warning",
                **({"details": details} if details else {}),
            )
        for entry in manifest.get("fallbacks") or []:
            if not isinstance(entry, dict):
                continue
            code = entry.get("code") or "de_excel_fallback"
            details = entry.get("details") if isinstance(entry.get("details"), dict) else {}
            model_key = details.get("model") or source_slug
            if any(
                isinstance(fb, dict) and fb.get("code") == code
                and (fb.get("details") or {}).get("model") == model_key
                for fb in fallbacks
            ):
                continue
            if model_key and "model" not in details:
                details = {**details, "model": model_key}
            _add_fallback(
                fallbacks, code, "de_excel",
                entry.get("message") or f"de_excel fallback {code}",
                **({"details": details} if details else {}),
            )

    for slug in sorted(expected_models):
        de_excel_rel = (expected_models.get(slug) or {}).get("de_excel")
        if not de_excel_rel:
            continue
        de_excel_manifest = _read_json_if_exists(results_abs / de_excel_rel)
        _ingest_de_excel_manifest(de_excel_manifest, source_slug=slug)
    joint_de_excel = _read_json_if_exists(results_abs / "de_excel" / "de_excel.manifest.json")
    _ingest_de_excel_manifest(joint_de_excel, source_slug=None)

    # QC warnings from qc.manifest.json and warning_summary.tsv.
    qc_manifest = _read_json_if_exists(results_abs / "qc" / "qc.manifest.json")
    qc_rows = _tsv_rows(results_abs / "qc" / "warning_summary.tsv")
    if qc_rows:
        for row in qc_rows:
            code = (row.get("warning_code") or "qc_warning").strip()
            sev = (row.get("severity") or "warning").strip()
            msg = (row.get("message") or "").strip()
            _add_warning(
                warnings, f"qc_{code}", "qc", msg or f"QC warning {code}",
                severity=sev, target=row.get("target"),
                category=row.get("category"), metric=row.get("metric"),
                value=row.get("value"), threshold=row.get("threshold"),
            )
    elif isinstance(qc_manifest, dict):
        by_code = qc_manifest.get("warnings_by_code")
        if isinstance(by_code, dict):
            for code in sorted(by_code):
                _add_warning(
                    warnings, f"qc_{code}", "qc.manifest",
                    f"QC warning {code}: count={by_code[code]}",
                    severity="warning", count=by_code[code],
                )
    if isinstance(qc_manifest, dict):
        flagged = qc_manifest.get("samples_flagged")
        if flagged:
            _add_warning(
                warnings, "qc_flagged_samples", "qc.manifest",
                "samples flagged for review: " + ", ".join(str(x) for x in flagged),
                severity="info", samples=list(flagged),
                removal_policy=qc_manifest.get("removal_policy"),
            )
        qc_cache = qc_manifest.get("counts_cache")
        if isinstance(qc_cache, dict) and qc_cache.get("status") == "fallback":
            reason = qc_cache.get("reason") or "unspecified cache fallback reason"
            _add_fallback(
                fallbacks, "counts_cache_fallback", "qc",
                f"QC validated counts cache fallback ({reason})",
                reason=reason, cache_key=qc_cache.get("cache_key"),
                mode=qc_cache.get("mode"),
            )
    wgcna_manifest = _read_json_if_exists(results_abs / "wgcna" / "wgcna.manifest.json")
    if isinstance(wgcna_manifest, dict):
        wg_cache = wgcna_manifest.get("counts_cache")
        if isinstance(wg_cache, dict) and wg_cache.get("status") == "fallback":
            reason = wg_cache.get("reason") or "unspecified cache fallback reason"
            _add_fallback(
                fallbacks, "counts_cache_fallback", "wgcna",
                f"WGCNA validated counts cache fallback ({reason})",
                reason=reason, cache_key=wg_cache.get("cache_key"),
                mode=wg_cache.get("mode"),
            )

    # Gene-family source warnings/statuses (issue #60).
    gf_manifest = _read_json_if_exists(
        results_abs / "gene_families" / "gene_families.manifest.json"
    )
    if isinstance(gf_manifest, dict):
        for w in gf_manifest.get("warnings") or []:
            msg = str(w or "").strip()
            if msg:
                _add_warning(
                    warnings, "gene_families_warning", "gene_families", msg,
                    severity="warning",
                )
        for src in gf_manifest.get("sources") or []:
            if not isinstance(src, dict):
                continue
            st = str(src.get("status") or "").strip()
            if st and st != "ok":
                _add_warning(
                    warnings, "gene_families_source_unavailable", "gene_families",
                    f"gene-family source {src.get('source')}: {st} "
                    f"({src.get('status_detail') or 'no detail'})",
                    severity="warning" if st == "error" else "info",
                    source_name=src.get("source"), status=st,
                    status_reason=src.get("status_detail"),
                )

    # Gene-panel export warnings/statuses (opt-in thematic Excel panels).
    gp_manifest = _read_json_if_exists(
        results_abs / "gene_panels" / "gene_panels.manifest.json"
    )
    if isinstance(gp_manifest, dict):
        for w in gp_manifest.get("warnings") or []:
            if isinstance(w, dict):
                code = w.get("code") or "gene_panels_warning"
                msg = w.get("message") or f"gene_panels warning {code}"
                sev = w.get("severity") or "warning"
                details = w.get("details") if isinstance(w.get("details"), dict) else {}
                _add_warning(
                    warnings, f"gene_panels_{code}", "gene_panels", msg,
                    severity=sev, **({"details": details} if details else {}),
                )
            elif str(w or "").strip():
                _add_warning(
                    warnings, "gene_panels_warning", "gene_panels", str(w),
                    severity="warning",
                )
        for entry in gp_manifest.get("fallbacks") or []:
            if not isinstance(entry, dict):
                continue
            code = entry.get("code") or "gene_panels_fallback"
            _add_fallback(
                fallbacks, code, "gene_panels",
                entry.get("message") or f"gene_panels fallback {code}",
                **({"details": entry.get("details")} if isinstance(entry.get("details"), dict) else {}),
            )

    # Opt-in enrichment summary (issue #85): surface explicit empty/unmatched
    # statuses and warnings recorded by the step manifest.
    es_manifest = _read_json_if_exists(
        results_abs / "enrichment_summary" / "enrichment_summary.manifest.json"
    )
    if isinstance(es_manifest, dict):
        es_status = str(es_manifest.get("status") or "").strip()
        if es_status and es_status != "ok":
            _add_warning(
                warnings, "enrichment_summary_status", "enrichment_summary",
                f"enrichment_summary status={es_status}: "
                f"{es_manifest.get('status_detail') or ''}".strip(),
                severity="warning",
                status=es_status,
            )
        for entry in es_manifest.get("warnings") or []:
            if not isinstance(entry, dict):
                continue
            code = entry.get("code") or "enrichment_summary_warning"
            details = {
                k: entry.get(k) for k in ("collection_id", "model", "status")
                if entry.get(k) is not None
            }
            _add_warning(
                warnings, f"enrichment_summary_{code}", "enrichment_summary",
                entry.get("message") or f"enrichment_summary warning {code}",
                severity=entry.get("severity") or "warning",
                **({"details": details} if details else {}),
            )

    # Advanced interpretation step warnings (generic manifest ingestion).
    for adv_step in (
        "de_uncertainty", "enrichment_modules", "pathway_activity_de",
        "plant_annotation", "regulator_activity", "contrast_meta",
        "robustness", "isoform_dtu", "external_validation",
        "reporting_checklist",
    ):
        adv_manifest = _read_json_if_exists(
            results_abs / adv_step / f"{adv_step}.manifest.json"
        )
        if not isinstance(adv_manifest, dict):
            continue
        for w in adv_manifest.get("warnings") or []:
            if isinstance(w, dict):
                code = w.get("code") or f"{adv_step}_warning"
                msg = w.get("message") or f"{adv_step} warning {code}"
                sev = w.get("severity") or "warning"
                details = w.get("details") if isinstance(w.get("details"), dict) else {}
                _add_warning(
                    warnings, f"{adv_step}_{code}", adv_step, msg,
                    severity=sev, **({"details": details} if details else {}),
                )
            elif str(w or "").strip():
                _add_warning(
                    warnings, f"{adv_step}_warning", adv_step, str(w),
                    severity="warning",
                )
        adv_status = str(adv_manifest.get("status") or "").strip().lower()
        if adv_status and adv_status != "ok":
            adv_severity = {
                "error": "error",
                "skipped": "info",
            }.get(adv_status, "warning")
            _add_warning(
                warnings, f"{adv_step}_{adv_status}", adv_step,
                adv_manifest.get("status_detail") or f"{adv_step} status={adv_status}",
                severity=adv_severity, status=adv_status,
            )

    # Merged-model consensus warnings/status (issue #82): aggregate manifest
    # plus per-group manifests declared under results/merged_models/<id>/.
    mm_dir = results_abs / "merged_models"
    mm_manifest = _read_json_if_exists(mm_dir / "merged_models.manifest.json")
    if isinstance(mm_manifest, dict):
        for w in mm_manifest.get("warnings") or []:
            if isinstance(w, dict):
                code = w.get("code") or "merged_models_warning"
                msg = w.get("message") or f"merged_models warning {code}"
                sev = w.get("severity") or "warning"
                details = w.get("details") if isinstance(w.get("details"), dict) else {}
                if w.get("group"):
                    details = {**details, "group": w.get("group")}
                _add_warning(
                    warnings, f"merged_models_{code}", "merged_models", msg,
                    severity=sev, **({"details": details} if details else {}),
                )
            elif str(w or "").strip():
                _add_warning(
                    warnings, "merged_models_warning", "merged_models", str(w),
                    severity="warning",
                )
        mm_status = str(mm_manifest.get("status") or "").strip().lower()
        if mm_status and mm_status != "ok":
            mm_severity = {
                "error": "error",
                "skipped": "info",
                "empty": "info",
            }.get(mm_status, "warning")
            _add_warning(
                warnings, f"merged_models_{mm_status}", "merged_models",
                mm_manifest.get("status_detail")
                or f"merged_models status={mm_status}",
                severity=mm_severity, status=mm_status,
            )
        for group in mm_manifest.get("groups") or []:
            if not isinstance(group, dict):
                continue
            gid = str(group.get("id") or "")
            manifest_rel = group.get("manifest")
            if not manifest_rel:
                continue
            rel = str(manifest_rel)
            if rel.startswith("merged_models/"):
                rel = rel[len("merged_models/"):]
            gm = _read_json_if_exists(mm_dir / rel)
            if not isinstance(gm, dict):
                continue
            for w in gm.get("warnings") or []:
                if not isinstance(w, dict):
                    continue
                code = w.get("code") or "warning"
                sev = w.get("severity") or "warning"
                # Aggregate warnings already include per-group entries; avoid
                # duplicating exact code/message pairs.
                msg = w.get("message") or f"merged_models group {gid} warning {code}"
                if any(
                    x.get("code") == f"merged_models_{code}"
                    and x.get("source") == "merged_models"
                    and x.get("message") == msg
                    for x in warnings
                ):
                    continue
                _add_warning(
                    warnings, f"merged_models_{code}", "merged_models", msg,
                    severity=sev, group=gid,
                )

    # Peak-level DE / peak-to-gene aggregation warnings/status (issue #89).
    pd_dir = results_abs / "peaks_de"
    pd_manifest = _read_json_if_exists(pd_dir / "peaks_de.manifest.json")
    if isinstance(pd_manifest, dict):
        for w in pd_manifest.get("warnings") or []:
            if isinstance(w, dict):
                code = w.get("code") or "peaks_de_warning"
                msg = w.get("message") or f"peaks_de warning {code}"
                sev = w.get("severity") or "warning"
                details = w.get("details") if isinstance(w.get("details"), dict) else {}
                _add_warning(
                    warnings, f"peaks_de_{code}", "peaks_de", msg,
                    severity=sev, **({"details": details} if details else {}),
                )
            elif str(w or "").strip():
                _add_warning(
                    warnings, "peaks_de_warning", "peaks_de", str(w),
                    severity="warning",
                )
        pd_status = str(pd_manifest.get("status") or "").strip().lower()
        if pd_status and pd_status != "ok":
            pd_severity = {
                "error": "error",
                "skipped": "info",
                "empty": "info",
                "unavailable": "info",
            }.get(pd_status, "warning")
            _add_warning(
                warnings, f"peaks_de_{pd_status}", "peaks_de",
                pd_manifest.get("status_detail") or f"peaks_de status={pd_status}",
                severity=pd_severity, status=pd_status,
            )
        for model in pd_manifest.get("models") or []:
            if not isinstance(model, dict):
                continue
            model_manifest = model.get("manifest")
            if not model_manifest:
                continue
            rel = str(model_manifest)
            if rel.startswith("peaks_de/"):
                rel = rel[len("peaks_de/"):]
            mm = _read_json_if_exists(pd_dir / rel)
            if not isinstance(mm, dict):
                continue
            for w in mm.get("warnings") or []:
                if not isinstance(w, dict):
                    continue
                code = w.get("code") or "warning"
                sev = w.get("severity") or "warning"
                msg = w.get("message") or f"peaks_de model {model.get('model')} warning {code}"
                if any(
                    x.get("code") == f"peaks_de_{code}"
                    and x.get("source") == "peaks_de"
                    and x.get("message") == msg
                    for x in warnings
                ):
                    continue
                _add_warning(
                    warnings, f"peaks_de_{code}", "peaks_de", msg,
                    severity=sev, model=model.get("model"),
                )

    # Annotation coverage unavailable statuses.
    cov_dir = results_abs / "annotation_coverage"
    cov_manifest = _read_json_if_exists(cov_dir / "annotation_coverage.manifest.json")
    if isinstance(cov_manifest, dict):
        unavailable = cov_manifest.get("unavailable_sources")
        if unavailable:
            for name in unavailable:
                _add_warning(
                    warnings, "annotation_source_unavailable", "annotation_coverage",
                    f"annotation source/collection unavailable: {name}",
                    source_name=name,
                )
        iu_status = cov_manifest.get("input_universe_status")
        if isinstance(iu_status, str) and not iu_status.lower().startswith("ok"):
            _add_warning(
                warnings, "annotation_coverage_input_universe", "annotation_coverage",
                f"annotation coverage input universe status: {iu_status}",
                status=iu_status,
                input_universe_source=cov_manifest.get("input_universe_source"),
            )
    cov_rows = _tsv_rows(cov_dir / "annotation_coverage.tsv", limit=500)
    seen_statuses = set()
    for row in cov_rows:
        status = (row.get("status") or "").strip()
        if not status:
            continue
        low = status.lower()
        if low.startswith("ok") or low.startswith("empty"):
            continue
        key = (row.get("source"), row.get("collection"), status)
        if key in seen_statuses:
            continue
        seen_statuses.add(key)
        _add_warning(
            warnings, "annotation_coverage_status", "annotation_coverage",
            f"{row.get('source')}/{row.get('collection')}: {status}",
            source_name=row.get("source"), collection=row.get("collection"),
            status=status, status_reason=row.get("status_reason"),
        )

    summary = {}
    for entry in warnings:
        summary[entry["code"]] = summary.get(entry["code"], 0) + 1
    return {
        "warnings": warnings,
        "fallbacks": fallbacks,
        "warnings_by_code": summary,
        "warning_count": len(warnings),
        "fallback_count": len(fallbacks),
        "skip_reasons": copy.deepcopy(plan.get("skip_reasons") or {}),
    }


# ---------------------------------------------------------------------------
# Run state: new run vs resume, archives and index
# ---------------------------------------------------------------------------
def _runs_paths(results_abs: Path):
    runs_dir = results_abs / RUNS_DIRNAME
    return {
        "runs_dir": runs_dir,
        "index": runs_dir / INDEX_FILENAME,
        "active": runs_dir / ACTIVE_RUN_FILENAME,
    }


def _load_index(results_abs: Path) -> dict:
    path = _runs_paths(results_abs)["index"]
    data = _read_json_if_exists(path)
    if not isinstance(data, dict) or not isinstance(data.get("runs"), list):
        return {"schema_version": 1, "runs": []}
    return data


def _load_active(results_abs: Path):
    data = _read_json_if_exists(_runs_paths(results_abs)["active"])
    return data if isinstance(data, dict) else None


def _new_run_id(results_abs: Path, index: dict) -> str:
    existing = {str(r.get("run_id")) for r in index.get("runs", []) if isinstance(r, dict)}
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    for _ in range(100):
        candidate = f"run-{stamp}-{secrets.token_hex(3)}"
        if candidate not in existing and not (
            (results_abs / RUNS_DIRNAME / candidate).exists()
        ):
            return candidate
    raise RuntimeError("Unable to generate a unique run_id")


def _make_record(reg: dict, fingerprint: str, artifacts: dict,
                 warnings: dict, now_iso: str) -> dict:
    sid = reg["run_id"]
    return {
        "run_id": sid,
        "status": reg["status"],
        "mode": reg["mode"],
        "initial_mode": reg.get("initial_mode", reg["mode"]),
        "parent_run_id": reg.get("parent_run_id"),
        "resume_count": reg.get("resume_count", 0),
        "reason": reg.get("reason"),
        "experiment_fingerprint": fingerprint,
        "created_at": reg["created_at"],
        "updated_at": now_iso,
        "completed_at": reg.get("completed_at"),
        "archive_dir": f"{RUNS_DIRNAME}/{sid}",
        "manifest": f"{RUNS_DIRNAME}/{sid}/run_manifest.json",
        "resolved_config": f"{RUNS_DIRNAME}/{sid}/{ARCHIVED_CONFIG_FILENAME}",
        "analysis_plan_snapshot": f"{RUNS_DIRNAME}/{sid}/{ARCHIVED_PLAN_FILENAME}",
        "environment_lock_snapshot": f"{RUNS_DIRNAME}/{sid}/{ARCHIVED_ENV_FILENAME}",
        "artifact_count": int(artifacts.get("count", 0)),
        "warning_count": int(warnings.get("warning_count", 0)),
        "fallback_count": int(warnings.get("fallback_count", 0)),
    }


def register_run(results_abs: Path, fingerprint: str, *, mode: str = "auto",
                 run_id: str | None = None, status: str = "completed",
                 now_iso: str | None = None) -> dict:
    """Resolve new-run vs resume and update index/active run state.

    ``mode='auto'``:
      * no active run -> new run;
      * active run incomplete/failed with the same fingerprint -> resume;
      * active run completed with the same fingerprint -> new run;
      * active run with a different fingerprint -> new run (old active record
        gets ``superseded_by``; its archived manifest is not modified).
    Explicit ``mode='resume'`` (optionally with ``run_id``) always resumes an
    existing run, but only if the experiment fingerprint matches.  Explicit
    ``mode='new'`` always creates a new run ID (fails if an existing run_id is
    reused).
    """
    now_iso = now_iso or _now_iso()
    results_abs = Path(results_abs)
    paths = _runs_paths(results_abs)
    index = _load_index(results_abs)
    runs = index["runs"]
    by_id = {str(r.get("run_id")): r for r in runs if isinstance(r, dict)}
    active = _load_active(results_abs)
    status = str(status)
    if status not in ("completed", "in_progress", "failed"):
        raise ValueError("status must be 'completed', 'in_progress' or 'failed'")
    if mode not in ("auto", "new", "resume"):
        raise ValueError("mode must be 'auto', 'new' or 'resume'")

    target = None
    reason = None
    if mode == "resume":
        if run_id:
            target = by_id.get(str(run_id))
            if target is None:
                raise ValueError(f"Cannot resume unknown run_id {run_id!r}")
        elif active and active.get("run_id") in by_id:
            target = by_id.get(active["run_id"])
        elif active and active.get("run_id"):
            target = active
        else:
            raise ValueError("Cannot resume: no active run found")
        if target.get("experiment_fingerprint") != fingerprint:
            raise ValueError(
                f"Cannot resume run {target.get('run_id')!r}: experiment fingerprint changed "
                f"(run={target.get('experiment_fingerprint')}, current={fingerprint}); "
                "start a new run instead"
            )
        reason = "explicit_resume"
    elif mode == "auto" and run_id:
        target = by_id.get(str(run_id)) or (
            active if active and active.get("run_id") == str(run_id) else None
        )
        if target is None:
            raise ValueError(f"Cannot resume unknown run_id {run_id!r}")
        if target.get("experiment_fingerprint") != fingerprint:
            raise ValueError(
                f"Cannot resume run {target.get('run_id')!r}: experiment fingerprint changed "
                f"(run={target.get('experiment_fingerprint')}, current={fingerprint})"
            )
        reason = "explicit_resume"
    elif mode == "new":
        if run_id and str(run_id) in by_id:
            raise ValueError(f"run_id {run_id!r} already exists; use resume mode")
        reason = "explicit_new_run"
    else:  # auto without explicit run_id
        if active and active.get("experiment_fingerprint") == fingerprint:
            if active.get("status") != "completed":
                target = by_id.get(active.get("run_id")) or active
                reason = "resume_incomplete"
            else:
                reason = "previous_run_completed"
        elif active:
            reason = "experiment_changed"
        elif runs:
            reason = "new_run"
        else:
            reason = "initial"

    if target is not None:
        sid = str(target["run_id"])
        existing = by_id.get(sid, {})
        created_at = existing.get("created_at") or target.get("created_at") or now_iso
        reg = {
            "run_id": sid,
            "mode": "resume",
            "initial_mode": existing.get("initial_mode", target.get("initial_mode", "new")),
            "parent_run_id": existing.get("parent_run_id", target.get("parent_run_id")),
            "resume_count": int(existing.get("resume_count", target.get("resume_count", 0)) or 0) + 1,
            "reason": reason,
            "created_at": created_at,
            "status": status,
            "completed_at": now_iso if status == "completed" else existing.get("completed_at"),
            "superseded_by": None,
        }
    else:
        if run_id:
            sid = str(run_id)
            if sid in by_id:
                raise ValueError(f"run_id {sid!r} already exists; use resume mode")
        else:
            sid = _new_run_id(results_abs, index)
        parent = None
        if active and active.get("run_id") and str(active.get("run_id")) != sid:
            parent = str(active.get("run_id"))
        elif runs:
            for previous in reversed(runs):
                if isinstance(previous, dict) and previous.get("run_id") != sid:
                    parent = str(previous.get("run_id"))
                    break
        reg = {
            "run_id": sid,
            "mode": "new",
            "initial_mode": "new",
            "parent_run_id": parent,
            "resume_count": 0,
            "reason": reason,
            "created_at": now_iso,
            "status": status,
            "completed_at": now_iso if status == "completed" else None,
            "superseded_by": None,
        }
        # Mark an older incomplete active run as superseded (archive preserved).
        if active and active.get("status") != "completed" and active.get("run_id") != sid:
            old_id = str(active.get("run_id"))
            old_rec = by_id.get(old_id)
            if old_rec is not None:
                old_rec["superseded_by"] = sid
                old_rec["superseded_at"] = now_iso
                old_rec["updated_at"] = now_iso

    record = _make_record(reg, fingerprint, {"count": 0},
                          {"warning_count": 0, "fallback_count": 0}, now_iso)
    record_idx = None
    for i, existing in enumerate(runs):
        if isinstance(existing, dict) and str(existing.get("run_id")) == record["run_id"]:
            merged = {**existing, **record}
            for keep in ("superseded_by", "superseded_at"):
                if keep in existing:
                    merged[keep] = existing[keep]
            runs[i] = merged
            record_idx = i
            break
    if record_idx is None:
        runs.append(record)
        record_idx = len(runs) - 1
    paths["runs_dir"].mkdir(parents=True, exist_ok=True)
    _write_json_atomic(paths["index"], index)
    _write_json_atomic(paths["active"], runs[record_idx])
    return {**runs[record_idx], "now_iso": now_iso, "paths": paths}


# ---------------------------------------------------------------------------
# Manifest assembly and writing
# ---------------------------------------------------------------------------
def _collect_config_sources(root, config_files) -> list:
    root = Path(root)
    out = []
    seen = set()
    for raw in config_files or []:
        p = _abs_path(raw, root)
        rel = _rel_path(p, root)
        key = os.path.normcase(str(p.resolve())) if p.exists() else rel
        if key in seen:
            continue
        seen.add(key)
        entry = {"path": rel, "available": False, "size": None, "sha256": None}
        if p.exists() and p.is_file():
            entry.update({
                "available": True,
                "size": p.stat().st_size,
                "sha256": sha256_file(p),
            })
        out.append(entry)
    return out


def _runtime_fingerprint(runtime: dict) -> dict:
    py_pkgs = runtime.get("python_packages") or {}
    r_pkgs = runtime.get("r_packages") or {}
    return {
        "python_version": (runtime.get("python") or {}).get("version"),
        "r_status": (runtime.get("r") or {}).get("status"),
        "r_version": (runtime.get("r") or {}).get("version"),
        "python_packages": {
            k: (v.get("version") if isinstance(v, dict) else v)
            for k, v in sorted(py_pkgs.items())
        },
        "r_packages": {
            k: (v.get("version") if isinstance(v, dict) else v)
            for k, v in sorted((r_pkgs.get("packages") or {}).items())
        },
    }


def build_run_manifest(root, config=None, results_dir=None, plan=None,
                       validation_report=None, config_files=None,
                       options=None, collect_r_packages=None,
                       rscript_timeout=None) -> dict:
    """Collect provenance and build the run-manifest context.

    Returns a context dictionary with collected provenance, snapshot payloads
    and the derived experiment fingerprint/components.
    """
    root = Path(root).resolve()
    config = copy.deepcopy(config or {})
    options = options or {}
    if results_dir is None:
        results_dir = config.get("results_dir", "results")
    results_abs = _abs_path(results_dir, root)
    if plan is None:
        from analysis_plan import build_analysis_plan
        plan = build_analysis_plan(config, root)
    plan = copy.deepcopy(plan)
    model_overrides_summary = plan.get("model_overrides")
    if model_overrides_summary is None:
        has_cfg_overrides = (
            isinstance(config, dict)
            and "model_overrides" in config
            and config.get("model_overrides") not in (None, {})
        )
        if has_cfg_overrides:
            from model_overrides import resolution_summary, resolve_model_overrides
            resolution = resolve_model_overrides(
                config,
                profile=plan.get("organism") if isinstance(plan.get("organism"), dict) else None,
                strict=False,
            )
            if resolution.get("errors"):
                raise ValueError(
                    "Invalid model_overrides configuration: "
                    + "; ".join(resolution["errors"])
                )
            model_overrides_summary = resolution_summary(
                resolution, include_whitelist=True
            )
    plan_model_overrides = plan.get("model_overrides")
    if (
        plan_model_overrides is not None
        and model_overrides_summary is None
    ):
        model_overrides_summary = copy.deepcopy(plan_model_overrides)

    env_rel = options.get("env_file", DEFAULT_ENV_REL)
    if collect_r_packages is None:
        collect_r_packages = options.get("collect_r_packages", True)
    if rscript_timeout is None:
        rscript_timeout = options.get("rscript_timeout_seconds", 60.0)
    env = collect_environment(
        root, env_rel=env_rel,
        collect_r_packages=bool(collect_r_packages),
        rscript_timeout=float(rscript_timeout),
        include_content=True,
        pinned_lock_rel=options.get("pinned_lock_file", DEFAULT_PINNED_LOCK_REL),
    )
    git = collect_git_info(root)
    code = collect_workflow_code(root)
    inputs = collect_input_snapshot(root, config, plan, config_files)
    annotation_versions = collect_annotation_versions(plan, root)
    config_sources = _collect_config_sources(root, config_files)
    resolved_config_sha = sha256_text(canonical_json(config))
    plan_sha = sha256_text(canonical_json(plan))
    inputs_sha = sha256_text(canonical_json(inputs.get("files") or []))
    env_sha = sha256_text(canonical_json({
        "lock_sha256": env["lock"].get("sha256"),
        "pinned_lock_sha256": (env.get("pinned_lock") or {}).get("sha256"),
        "runtime": _runtime_fingerprint(env.get("runtime") or {}),
    }))
    components = {
        "resolved_config_sha256": resolved_config_sha,
        "analysis_plan_sha256": plan_sha,
        "inputs_sha256": inputs_sha,
        "environment_sha256": env_sha,
        "workflow_code_sha256": code.get("sha256"),
        "git_sha": git.get("sha"),
    }
    if model_overrides_summary is not None:
        components["model_overrides_sha256"] = sha256_text(
            canonical_json(model_overrides_summary)
        )
    fingerprint = sha256_text(canonical_json(components))
    context = {
        "root": root,
        "results_abs": results_abs,
        "env": env,
        "git": git,
        "code": code,
        "inputs": inputs,
        "annotation_versions": annotation_versions,
        "config_sources": config_sources,
        "resolved_config_sha256": resolved_config_sha,
        "analysis_plan_sha256": plan_sha,
        "fingerprint_components": components,
        "fingerprint": fingerprint,
        "plan": plan,
        "config": config,
        "model_overrides": model_overrides_summary,
    }
    return context


def _collect_large_dataset_info(root_abs, results_abs, plan):
    """Resolve large_dataset state and aggregate reporting records for provenance."""
    from large_dataset import (
        large_dataset_manifest_block,
        resolve_state_for_reporting,
    )

    plan = plan if isinstance(plan, dict) else {}
    config = None
    config_path = root_abs / "config" / "config.yaml"
    if config_path.is_file():
        try:
            config = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}
        except Exception:
            config = None
    if isinstance(plan.get("large_dataset"), dict):
        state = copy.deepcopy(plan["large_dataset"])
    else:
        state = resolve_state_for_reporting(
            plan=plan, config=config, root=root_abs
        )
    expected = plan.get("expected_outputs") or {}
    candidates = []
    for slug in sorted((expected.get("model_manifests") or {})):
        rel = ((expected.get("model_manifests") or {}).get(slug) or {}).get("de_excel")
        if rel and rel not in candidates:
            candidates.append(rel)
    for item in expected.get("top_manifests") or []:
        if not isinstance(item, dict):
            continue
        if item.get("step") not in ("de_excel", "dashboard", "overview"):
            continue
        rel = item.get("path")
        if rel and rel not in candidates:
            candidates.append(rel)
    reporting = []
    aggregate = {
        "n_records": 0,
        "by_action": {},
        "by_reason_code": {},
        "total_omitted": 0,
        "artifacts": [],
    }
    artifacts = set()
    for rel in candidates:
        manifest = _read_json_if_exists(results_abs / rel)
        if not isinstance(manifest, dict):
            continue
        block = manifest.get("large_dataset")
        if not isinstance(block, dict):
            continue
        summary = block.get("summary") if isinstance(block.get("summary"), dict) else {}
        reporting.append(
            {
                "manifest": rel,
                "step": manifest.get("step"),
                "scope": manifest.get("scope"),
                "model": manifest.get("model"),
                "slug": manifest.get("slug"),
                "active": bool(block.get("active")),
                "mode": block.get("mode"),
                "reason_code": block.get("reason_code"),
                "n_records": len(block.get("records") or []),
                "summary": copy.deepcopy(summary),
            }
        )
        aggregate["n_records"] += len(block.get("records") or [])
        aggregate["total_omitted"] += int(summary.get("total_omitted") or 0)
        for action, count in (summary.get("by_action") or {}).items():
            aggregate["by_action"][action] = (
                aggregate["by_action"].get(action, 0) + int(count or 0)
            )
        for reason, count in (summary.get("by_reason_code") or {}).items():
            aggregate["by_reason_code"][reason] = (
                aggregate["by_reason_code"].get(reason, 0) + int(count or 0)
            )
        for artifact in summary.get("artifacts") or []:
            artifacts.add(str(artifact))
    aggregate["by_action"] = {
        k: aggregate["by_action"][k] for k in sorted(aggregate["by_action"])
    }
    aggregate["by_reason_code"] = {
        k: aggregate["by_reason_code"][k] for k in sorted(aggregate["by_reason_code"])
    }
    aggregate["artifacts"] = sorted(artifacts)
    aggregate["n_reporting_manifests"] = len(reporting)
    block = large_dataset_manifest_block(
        state,
        [],
        extra={
            "reporting_manifests": reporting,
            "reporting_records_total": aggregate["n_records"],
            "reporting_summary": aggregate,
        },
    )
    return block, state


def write_run_manifest(root, config=None, results_dir=None, plan=None,
                       validation_report=None, config_files=None,
                       mode: str = "auto", run_id: str | None = None,
                       status: str = "completed", output_path=None,
                       options=None, collect_r_packages=None,
                       rscript_timeout=None) -> dict:
    """Create/resume a run and write manifest, snapshots and run archives."""
    import time

    t0 = time.monotonic()
    started_at = _now_iso()
    options = options or {}
    ctx = build_run_manifest(
        root, config=config, results_dir=results_dir, plan=plan,
        validation_report=validation_report, config_files=config_files,
        options=options, collect_r_packages=collect_r_packages,
        rscript_timeout=rscript_timeout,
    )
    root_abs = ctx["root"]
    results_abs = ctx["results_abs"]
    results_abs.mkdir(parents=True, exist_ok=True)

    artifacts = collect_artifacts(results_abs)
    warnings = collect_warnings_and_fallbacks(
        root_abs, ctx["config"], ctx["plan"], validation_report, results_abs
    )
    large_dataset_block, large_dataset_state = _collect_large_dataset_info(
        root_abs, results_abs, ctx["plan"]
    )
    if large_dataset_state.get("configured"):
        active = bool(large_dataset_state.get("active"))
        _add_warning(
            warnings["warnings"],
            "large_dataset_reporting_active" if active
            else "large_dataset_reporting_inactive",
            "large_dataset",
            (
                f"large_dataset mode={large_dataset_state.get('mode')} "
                f"active={active}: {large_dataset_state.get('reason')}; "
                f"reporting manifests with records="
                f"{large_dataset_block.get('reporting_summary', {}).get('n_reporting_manifests', 0)}, "
                f"total records="
                f"{large_dataset_block.get('reporting_records_total', 0)}"
            ),
            severity="info",
            mode=large_dataset_state.get("mode"),
            active=active,
            reason_code=large_dataset_state.get("reason_code"),
            records=large_dataset_block.get("reporting_records_total", 0),
        )
        summary_by_code = {}
        for entry in warnings["warnings"]:
            summary_by_code[entry["code"]] = summary_by_code.get(entry["code"], 0) + 1
        warnings["warnings_by_code"] = summary_by_code
        warnings["warning_count"] = len(warnings["warnings"])
    reg = register_run(
        results_abs, ctx["fingerprint"], mode=mode, run_id=run_id,
        status=status, now_iso=started_at,
    )
    sid = reg["run_id"]
    archive_dir = results_abs / RUNS_DIRNAME / sid
    archive_dir.mkdir(parents=True, exist_ok=True)

    completed_at = _now_iso() if status == "completed" else None
    updated_at = completed_at or started_at
    # Snapshot files are written next to the archived manifest.
    _write_json_atomic(archive_dir / ARCHIVED_CONFIG_FILENAME, ctx["config"],
                       indent=2, sort_keys=True)
    _write_json_atomic(archive_dir / ARCHIVED_PLAN_FILENAME, ctx["plan"],
                       indent=2, sort_keys=True)
    env_lock = ctx["env"]["lock"]
    if env_lock.get("available") and env_lock.get("content") is not None:
        _write_text_atomic(archive_dir / ARCHIVED_ENV_FILENAME, env_lock["content"])
    pinned_lock = ctx["env"].get("pinned_lock") or {}
    if pinned_lock.get("available") and pinned_lock.get("content") is not None:
        _write_text_atomic(
            archive_dir / ARCHIVED_PINNED_LOCK_FILENAME, pinned_lock["content"]
        )

    env_view = copy.deepcopy(ctx["env"])
    # Content is included in the manifest itself and the archive snapshot; keep
    # the object compact while preserving the full lock content in both places.
    env_view["lock"]["archived_snapshot"] = (
        f"{RUNS_DIRNAME}/{sid}/{ARCHIVED_ENV_FILENAME}"
        if env_lock.get("available") and env_lock.get("content") is not None else None
    )
    if "pinned_lock" in env_view:
        env_view["pinned_lock"]["archived_snapshot"] = (
            f"{RUNS_DIRNAME}/{sid}/{ARCHIVED_PINNED_LOCK_FILENAME}"
            if pinned_lock.get("available") and pinned_lock.get("content") is not None
            else None
        )

    timings = collect_timings(
        root_abs, results_abs, started_at, completed_at or _now_iso(),
        time.monotonic() - t0,
    )
    cache_infos = []
    expected_models = ((ctx["plan"].get("expected_outputs") or {}).get("model_manifests") or {})
    for slug in sorted(expected_models):
        rel = (expected_models.get(slug) or {}).get("modern")
        if not rel:
            continue
        manifest_probe = _read_json_if_exists(results_abs / rel)
        if isinstance(manifest_probe, dict) and isinstance(
            manifest_probe.get("counts_cache"), dict
        ):
            cache_infos.append(manifest_probe["counts_cache"])
    for rel in ("qc/qc.manifest.json", "wgcna/wgcna.manifest.json"):
        probe = _read_json_if_exists(results_abs / rel)
        if isinstance(probe, dict) and isinstance(probe.get("counts_cache"), dict):
            cache_infos.append(probe["counts_cache"])
    cache_summary = summarize_cache_usage(
        cache_infos,
        cache_root=Path(root_abs) / "resources" / "cache" / "counts",
    )
    merged_models_summary = None
    mm_manifest_probe = _read_json_if_exists(
        results_abs / "merged_models" / "merged_models.manifest.json"
    )
    if isinstance(mm_manifest_probe, dict):
        merged_models_summary = {
            "manifest_path": "merged_models/merged_models.manifest.json",
            "summary_table": mm_manifest_probe.get("summary_table"),
            "status": mm_manifest_probe.get("status"),
            "status_detail": mm_manifest_probe.get("status_detail"),
            "n_groups": mm_manifest_probe.get("n_groups"),
            "n_groups_ok": mm_manifest_probe.get("n_groups_ok"),
            "n_groups_incompatible": mm_manifest_probe.get("n_groups_incompatible"),
            "interpretation": mm_manifest_probe.get("interpretation"),
            "merge_rules": mm_manifest_probe.get("merge_rules"),
            "groups": [
                {
                    "id": g.get("id"),
                    "status": g.get("status"),
                    "compatibility_status": g.get("compatibility_status"),
                    "n_genes_intersection": g.get("n_genes_intersection"),
                    "merged_de": g.get("merged_de"),
                    "merged_de_sha256": g.get("merged_de_sha256"),
                    "manifest": g.get("manifest"),
                    "manifest_sha256": g.get("manifest_sha256"),
                }
                for g in (mm_manifest_probe.get("groups") or [])
                if isinstance(g, dict)
            ],
            "warnings": mm_manifest_probe.get("warnings") or [],
        }
    peaks_de_summary = None
    pd_manifest_probe = _read_json_if_exists(
        results_abs / "peaks_de" / "peaks_de.manifest.json"
    )
    if isinstance(pd_manifest_probe, dict):
        peaks_de_summary = {
            "manifest_path": "peaks_de/peaks_de.manifest.json",
            "summary_table": pd_manifest_probe.get("summary_table", "peaks_de_summary.tsv"),
            "status": pd_manifest_probe.get("status"),
            "status_detail": pd_manifest_probe.get("status_detail"),
            "engine": pd_manifest_probe.get("engine"),
            "de_methods": pd_manifest_probe.get("de_methods"),
            "primary_de_method": pd_manifest_probe.get("primary_de_method"),
            "parameters": pd_manifest_probe.get("parameters"),
            "aggregation_rules": pd_manifest_probe.get("aggregation_rules"),
            "inputs": pd_manifest_probe.get("inputs"),
            "mapping": pd_manifest_probe.get("mapping"),
            "n_models": pd_manifest_probe.get("n_models"),
            "n_models_ok": pd_manifest_probe.get("n_models_ok"),
            "models": [
                {
                    "model": m.get("model"),
                    "status": m.get("status"),
                    "engine": m.get("engine"),
                    "methods_run": m.get("methods_run"),
                    "primary_method": m.get("primary_method"),
                    "n_samples_used": m.get("n_samples_used"),
                    "n_peaks_tested": m.get("n_peaks_tested"),
                    "n_genes_aggregated": m.get("n_genes_aggregated"),
                    "aggregation": m.get("aggregation"),
                    "enrichment_cut": m.get("enrichment_cut"),
                    "enrichment_by_peaks_total": m.get("enrichment_by_peaks_total"),
                    "enrichment_by_peaks_up": m.get("enrichment_by_peaks_up"),
                    "enrichment_by_peaks_down": m.get("enrichment_by_peaks_down"),
                    "enrichment_by_genes_total": m.get("enrichment_by_genes_total"),
                    "enrichment_by_genes_up": m.get("enrichment_by_genes_up"),
                    "enrichment_by_genes_down": m.get("enrichment_by_genes_down"),
                    "manifest": m.get("manifest"),
                }
                for m in (pd_manifest_probe.get("models") or [])
                if isinstance(m, dict)
            ],
            "warnings": pd_manifest_probe.get("warnings") or [],
            "interpretation": pd_manifest_probe.get("interpretation"),
        }
    validation_report = validation_report if isinstance(validation_report, dict) else None
    validation_summary = None
    if validation_report is not None:
        validation_summary = {
            "valid": validation_report.get("valid"),
            "override": validation_report.get("override"),
            "waivers": validation_report.get("waivers"),
            "checks": validation_report.get("checks"),
            "report": validation_report,
        }

    model_overrides_summary = ctx.get("model_overrides")
    if model_overrides_summary is not None:
        analysis_plan_block = {
            "path": "analysis_plan.json",
            "sha256": ctx["analysis_plan_sha256"],
            "schema_version": ctx["plan"].get("schema_version"),
            "snapshot_path": f"{RUNS_DIRNAME}/{sid}/{ARCHIVED_PLAN_FILENAME}",
            "enabled_steps": ctx["plan"].get("enabled_steps", []),
            "skip_reasons": ctx["plan"].get("skip_reasons", {}),
            "model_manifests": (ctx["plan"].get("expected_outputs") or {}).get(
                "model_manifests", {}
            ),
            "top_manifests": (ctx["plan"].get("expected_outputs") or {}).get(
                "top_manifests", []
            ),
            "reports": (ctx["plan"].get("expected_outputs") or {}).get(
                "reports", []
            ),
            "model_overrides": ctx["plan"].get("model_overrides", model_overrides_summary),
        }
    else:
        analysis_plan_block = {
            "path": "analysis_plan.json",
            "sha256": ctx["analysis_plan_sha256"],
            "schema_version": ctx["plan"].get("schema_version"),
            "snapshot_path": f"{RUNS_DIRNAME}/{sid}/{ARCHIVED_PLAN_FILENAME}",
            "enabled_steps": ctx["plan"].get("enabled_steps", []),
            "skip_reasons": ctx["plan"].get("skip_reasons", {}),
            "model_manifests": (ctx["plan"].get("expected_outputs") or {}).get(
                "model_manifests", {}
            ),
            "top_manifests": (ctx["plan"].get("expected_outputs") or {}).get(
                "top_manifests", []
            ),
            "reports": (ctx["plan"].get("expected_outputs") or {}).get(
                "reports", []
            ),
        }

    manifest = {
        "schema_version": RUN_MANIFEST_SCHEMA_VERSION,
        "kind": RUN_MANIFEST_KIND,
        "run_id": sid,
        "mode": reg["mode"],
        "initial_mode": reg.get("initial_mode", reg["mode"]),
        "status": status,
        "parent_run_id": reg.get("parent_run_id"),
        "resume_count": reg.get("resume_count", 0),
        "reason": reg.get("reason"),
        "created_at": reg["created_at"],
        "updated_at": updated_at,
        "completed_at": completed_at,
        "experiment_fingerprint": ctx["fingerprint"],
        "fingerprint_components": ctx["fingerprint_components"],
        "resolved_config": ctx["config"],
        "resolved_config_sha256": ctx["resolved_config_sha256"],
        "config_sources": ctx["config_sources"],
        "input_mode": {
            "mode": (ctx["plan"].get("input_mode") or {}).get("mode"),
            "source": (ctx["plan"].get("input_mode") or {}).get("source"),
            "detection": copy.deepcopy(
                (ctx["plan"].get("input_mode") or {}).get("detection") or {}
            ),
            "labels": copy.deepcopy(
                (ctx["plan"].get("input_mode") or {}).get("labels") or {}
            ),
            "annotation": copy.deepcopy(
                (ctx["plan"].get("input_mode") or {}).get("annotation") or {}
            ),
            "annotation_source": copy.deepcopy(
                (ctx["plan"].get("resources") or {}).get("mirna_annotation") or {}
            ),
            "skipped_mrna_only_resources": copy.deepcopy(
                (ctx["plan"].get("resources") or {}).get(
                    "skipped_mrna_only_resources"
                ) or []
            ),
        },
        "analysis_plan": analysis_plan_block,
        "git": ctx["git"],
        "environment": env_view,
        "package_versions": {
            "python": copy.deepcopy(ctx["env"]["runtime"]["python_packages"]),
            "r": copy.deepcopy(ctx["env"]["runtime"]["r_packages"]),
        },
        "annotation_versions": ctx["annotation_versions"],
        "software": {
            "workflow_code_sha256": ctx["code"].get("sha256"),
            "workflow_code_count": ctx["code"].get("count"),
            "workflow_code": ctx["code"].get("files"),
            "manifest_generator": "workflow/scripts/run_manifest.py",
        },
        "inputs": ctx["inputs"],
        "artifacts": artifacts,
        "timings": timings,
        "cache_summary": cache_summary,
        "warnings": warnings["warnings"],
        "warnings_by_code": warnings["warnings_by_code"],
        "warning_count": warnings["warning_count"],
        "fallbacks": warnings["fallbacks"],
        "fallback_count": warnings["fallback_count"],
        "skip_reasons": warnings["skip_reasons"],
        "large_dataset": large_dataset_block,
        "merged_models": merged_models_summary,
        "peaks_de": peaks_de_summary,
        "validation": validation_summary,
        "archive": {
            "run_dir": f"{RUNS_DIRNAME}/{sid}",
            "run_manifest": f"{RUNS_DIRNAME}/{sid}/run_manifest.json",
            "resolved_config": f"{RUNS_DIRNAME}/{sid}/{ARCHIVED_CONFIG_FILENAME}",
            "analysis_plan": f"{RUNS_DIRNAME}/{sid}/{ARCHIVED_PLAN_FILENAME}",
            "environment_lock": (
                f"{RUNS_DIRNAME}/{sid}/{ARCHIVED_ENV_FILENAME}"
                if env_lock.get("available") and env_lock.get("content") is not None
                else None
            ),
            "pinned_lock": (
                f"{RUNS_DIRNAME}/{sid}/{ARCHIVED_PINNED_LOCK_FILENAME}"
                if pinned_lock.get("available")
                and pinned_lock.get("content") is not None
                else None
            ),
        },
    }
    if model_overrides_summary is not None:
        manifest["model_overrides"] = model_overrides_summary

    if output_path is None:
        output_path = results_abs / RUN_MANIFEST_FILENAME
    output_path = Path(output_path)
    if not output_path.is_absolute():
        output_path = root_abs / output_path
    # Archive first, then canonical latest manifest.
    _write_json_atomic(archive_dir / RUN_MANIFEST_FILENAME, manifest)
    _write_json_atomic(output_path, manifest)

    # Update index/active records with final artifact/warning counts.
    paths = _runs_paths(results_abs)
    index = _load_index(results_abs)
    final_record = _make_record(
        {
            "run_id": sid,
            "mode": reg["mode"],
            "initial_mode": reg.get("initial_mode", reg["mode"]),
            "parent_run_id": reg.get("parent_run_id"),
            "resume_count": reg.get("resume_count", 0),
            "reason": reg.get("reason"),
            "created_at": reg["created_at"],
            "status": status,
            "completed_at": completed_at,
        },
        ctx["fingerprint"], artifacts, warnings, updated_at,
    )
    for i, rec in enumerate(index["runs"]):
        if isinstance(rec, dict) and str(rec.get("run_id")) == sid:
            preserved = {
                k: rec[k] for k in ("superseded_by", "superseded_at")
                if k in rec
            }
            index["runs"][i] = {**rec, **final_record, **{
                k: v for k, v in preserved.items() if k == "superseded_by"
            }}
            break
    else:
        index["runs"].append(final_record)
    _write_json_atomic(paths["index"], index)
    _write_json_atomic(paths["active"], index["runs"][
        [r.get("run_id") for r in index["runs"]].index(sid)
    ])
    return {
        "manifest": manifest,
        "output_path": str(output_path),
        "archive_dir": str(archive_dir),
        "index_path": str(paths["index"]),
        "active_path": str(paths["active"]),
    }


# ---------------------------------------------------------------------------
# Manifest validation, integrity verification and run loading
# ---------------------------------------------------------------------------
def validate_run_manifest(payload) -> dict:
    """Validate the structural contract of run_manifest.json."""
    if not isinstance(payload, dict):
        raise ValueError("Run manifest must be a JSON object")
    version = payload.get("schema_version")
    if isinstance(version, bool) or not isinstance(version, int) or version != RUN_MANIFEST_SCHEMA_VERSION:
        raise ValueError(
            f"Run manifest schema_version must be integer {RUN_MANIFEST_SCHEMA_VERSION}"
        )
    if payload.get("kind") != RUN_MANIFEST_KIND:
        raise ValueError(f"Run manifest kind must be {RUN_MANIFEST_KIND!r}")
    run_id = payload.get("run_id")
    if not isinstance(run_id, str) or not run_id.strip():
        raise ValueError("Run manifest requires a non-empty string run_id")
    status = payload.get("status")
    if status not in ("completed", "in_progress", "failed"):
        raise ValueError(f"Run manifest status must be completed/in_progress/failed, got {status!r}")
    fp = payload.get("experiment_fingerprint")
    if not isinstance(fp, str) or len(fp) != 64:
        raise ValueError("Run manifest requires a 64-char experiment_fingerprint")
    for key in (
        "resolved_config", "analysis_plan", "git", "environment",
        "package_versions", "annotation_versions", "inputs", "artifacts",
        "timings", "warnings", "fallbacks",
    ):
        if key not in payload:
            raise ValueError(f"Run manifest is missing required field {key!r}")
    if not isinstance(payload["resolved_config"], dict):
        raise ValueError("Run manifest resolved_config must be an object")
    if not isinstance(payload["analysis_plan"], dict) or not isinstance(
        payload["analysis_plan"].get("sha256"), str
    ):
        raise ValueError("Run manifest analysis_plan must record sha256")
    if "large_dataset" in payload and not isinstance(payload["large_dataset"], dict):
        raise ValueError("Run manifest large_dataset must be an object")
    if "model_overrides" in payload and payload["model_overrides"] is not None:
        mo = payload["model_overrides"]
        if not isinstance(mo, dict):
            raise ValueError("Run manifest model_overrides must be an object")
        version = mo.get("whitelist_version")
        if isinstance(version, bool) or not isinstance(version, int) or version < 1:
            raise ValueError(
                "Run manifest model_overrides.whitelist_version must be a positive integer"
            )
        models = mo.get("models")
        if not isinstance(models, dict):
            raise ValueError("Run manifest model_overrides.models must be an object")
        for slug, meta in models.items():
            if not isinstance(slug, str) or not slug:
                raise ValueError("Run manifest model_overrides.models keys must be slugs")
            if not isinstance(meta, dict):
                raise ValueError(
                    f"Run manifest model_overrides.models.{slug} must be an object"
                )
            for key in (
                "effective_config_sha256",
                "base_config_sha256",
                "provenance_sha256",
            ):
                val = meta.get(key)
                if not isinstance(val, str) or len(val) != 64:
                    raise ValueError(
                        f"Run manifest model_overrides.models.{slug}.{key} must be a "
                        "64-char SHA-256"
                    )
    if not isinstance(payload["warnings"], list):
        raise ValueError("Run manifest warnings must be a list")
    if not isinstance(payload["fallbacks"], list):
        raise ValueError("Run manifest fallbacks must be a list")
    artifacts = payload["artifacts"]
    if not isinstance(artifacts, dict) or not isinstance(artifacts.get("files"), list):
        raise ValueError("Run manifest artifacts must contain a files list")
    seen = set()
    for i, entry in enumerate(artifacts["files"]):
        if not isinstance(entry, dict):
            raise ValueError(f"Run manifest artifacts.files[{i}] must be an object")
        rel = entry.get("path")
        if not isinstance(rel, str) or not rel.strip():
            raise ValueError(f"Run manifest artifacts.files[{i}] requires a non-empty path")
        if rel in seen:
            raise ValueError(f"Run manifest lists duplicate artifact path {rel!r}")
        seen.add(rel)
        sha = entry.get("sha256")
        if not isinstance(sha, str) or len(sha) != 64:
            raise ValueError(f"Run manifest artifact {rel!r} requires a 64-char sha256")
        size = entry.get("size")
        if isinstance(size, bool) or not isinstance(size, int) or size < 0:
            raise ValueError(f"Run manifest artifact {rel!r} requires a non-negative integer size")
    return payload


def load_run_manifest(results_dir, run_id: str | None = None,
                      manifest_path=None) -> dict:
    """Load canonical or archived run manifest and validate its structure."""
    results_abs = Path(results_dir)
    if manifest_path is not None:
        path = Path(manifest_path)
    elif run_id:
        path = results_abs / RUNS_DIRNAME / str(run_id) / RUN_MANIFEST_FILENAME
    else:
        path = results_abs / RUN_MANIFEST_FILENAME
    if not path.exists():
        raise FileNotFoundError(f"run manifest not found: {path}")
    payload = _read_json(path)
    validate_run_manifest(payload)
    return payload


def _safe_artifact_path(results_abs: Path, rel: str) -> Path:
    p = Path(rel)
    if p.is_absolute() or any(part == ".." for part in p.parts):
        raise ValueError(f"unsafe artifact path: {rel!r}")
    return results_abs / p


def verify_manifest_integrity(manifest: dict, results_dir,
                              check_extras: bool = False) -> dict:
    """Verify artifacts against recorded SHA-256 and sizes.

    Detects missing files, size changes, and same-size content modifications
    (SHA-256 differs while the byte size is unchanged).  With
    ``check_extras=True`` also reports files under ``results_dir`` that are not
    listed in the manifest (excluding ``run_manifest.json`` and ``runs/``).
    """
    validate_run_manifest(manifest)
    results_abs = Path(results_dir)
    files = manifest["artifacts"]["files"]
    result = {
        "ok": True,
        "checked": len(files),
        "unchanged": 0,
        "missing": [],
        "size_changed": [],
        "same_size_modified": [],
        "extra": [],
        "problems": [],
    }
    listed = set()
    for entry in files:
        rel = entry["path"]
        listed.add(rel)
        try:
            fp = _safe_artifact_path(results_abs, rel)
        except ValueError as exc:
            result["problems"].append(str(exc))
            continue
        if not fp.exists() or fp.is_dir():
            result["missing"].append({
                "path": rel, "expected_size": entry["size"],
                "expected_sha256": entry["sha256"],
            })
            result["problems"].append(f"missing artifact: {rel}")
            continue
        actual_size = fp.stat().st_size
        actual_sha = sha256_file(fp)
        if actual_size != entry["size"]:
            result["size_changed"].append({
                "path": rel, "expected_size": entry["size"],
                "actual_size": actual_size,
                "expected_sha256": entry["sha256"],
                "actual_sha256": actual_sha,
            })
            result["problems"].append(
                f"artifact changed size: {rel} "
                f"(expected {entry['size']}, got {actual_size})"
            )
        elif actual_sha != entry["sha256"]:
            result["same_size_modified"].append({
                "path": rel, "size": actual_size,
                "expected_sha256": entry["sha256"],
                "actual_sha256": actual_sha,
            })
            result["problems"].append(
                f"artifact content modified with same size ({actual_size} bytes): {rel} "
                f"(expected sha256 {entry['sha256']}, got {actual_sha})"
            )
        else:
            result["unchanged"] += 1
    if check_extras and results_abs.exists():
        extras = []
        for p in sorted(results_abs.rglob("*")):
            if not p.is_file():
                continue
            rel = p.relative_to(results_abs).as_posix()
            if _artifact_excluded(rel):
                continue
            if rel not in listed:
                extras.append(rel)
        result["extra"] = extras
        for rel in extras:
            result["problems"].append(f"artifact not listed in run manifest: {rel}")
    result["ok"] = not result["problems"]
    return result


# ---------------------------------------------------------------------------
# Optional RO-Crate export
# ---------------------------------------------------------------------------
_ROCRATE_CONTEXT = "https://w3id.org/ro/crate/1.1/context"
_ROCRATE_SPEC = "https://w3id.org/ro/crate/1.1"


def _detect_encoding(path: Path) -> str:
    suffix = path.suffix.lower()
    return {
        ".json": "application/json",
        ".yaml": "application/yaml",
        ".yml": "application/yaml",
        ".tsv": "text/tab-separated-values",
        ".csv": "text/csv",
        ".txt": "text/plain",
        ".md": "text/markdown",
        ".html": "text/html",
        ".png": "image/png",
        ".pdf": "application/pdf",
        ".rds": "application/octet-stream",
    }.get(suffix, "application/octet-stream")


def _rocrate_file_entity(out_dir: Path, rel: str, name: str | None = None) -> dict:
    p = out_dir / rel
    entity = {
        "@id": rel,
        "@type": "File",
        "name": name or p.name,
        "encodingFormat": _detect_encoding(p),
        "contentSize": p.stat().st_size,
        "sha256": sha256_file(p),
    }
    return entity


def export_rocrate(manifest: dict, results_dir, out_dir,
                   include_artifacts: bool = True) -> dict:
    """Export a minimal valid RO-Crate 1.1 with manifest, config, plan and payload.

    No external dependencies are required.  The output directory contains
    ``ro-crate-metadata.json``, provenance files (run_manifest.json,
    resolved_config.json, analysis_plan.json, environment.lock.yaml,
    environment.pinned.lock.txt) and,
    unless ``include_artifacts=False``, existing artifacts copied under
    ``artifacts/<relative path>``.  Missing artifacts are recorded as warnings
    rather than silently dropped.
    """
    validate_run_manifest(manifest)
    results_abs = Path(results_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    exported = []
    missing_artifacts = []

    # Core provenance files.
    _write_json_atomic(out_dir / "run_manifest.json", manifest)
    exported.append("run_manifest.json")
    _write_json_atomic(out_dir / "resolved_config.json",
                       manifest.get("resolved_config") or {},
                       indent=2, sort_keys=True)
    exported.append("resolved_config.json")

    plan_payload = None
    run_id = manifest.get("run_id")
    archive_plan = results_abs / RUNS_DIRNAME / str(run_id) / ARCHIVED_PLAN_FILENAME
    if archive_plan.exists():
        try:
            plan_payload = _read_json(archive_plan)
        except Exception:
            plan_payload = None
    if plan_payload is None:
        runtime_plan = results_abs / "analysis_plan.json"
        if runtime_plan.exists():
            try:
                plan_payload = _read_json(runtime_plan)
            except Exception:
                plan_payload = None
    if plan_payload is not None:
        _write_json_atomic(out_dir / "analysis_plan.json", plan_payload,
                           indent=2, sort_keys=True)
        exported.append("analysis_plan.json")

    env_lock = ((manifest.get("environment") or {}).get("lock") or {})
    if env_lock.get("content"):
        _write_text_atomic(out_dir / "environment.lock.yaml", env_lock["content"])
        exported.append("environment.lock.yaml")
    pinned_lock = ((manifest.get("environment") or {}).get("pinned_lock") or {})
    if pinned_lock.get("content"):
        _write_text_atomic(
            out_dir / ARCHIVED_PINNED_LOCK_FILENAME, pinned_lock["content"]
        )
        exported.append(ARCHIVED_PINNED_LOCK_FILENAME)

    # Artifact payload.
    if include_artifacts:
        for entry in manifest["artifacts"]["files"]:
            rel = entry["path"]
            try:
                src = _safe_artifact_path(results_abs, rel)
            except ValueError:
                missing_artifacts.append(rel)
                continue
            if not src.exists() or not src.is_file():
                missing_artifacts.append(rel)
                continue
            dest_rel = f"artifacts/{rel}"
            dest = out_dir / dest_rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dest)
            exported.append(dest_rel)

    files_meta = []
    for rel in sorted(set(exported)):
        if (out_dir / rel).is_file():
            files_meta.append(_rocrate_file_entity(out_dir, rel))

    created = manifest.get("completed_at") or manifest.get("updated_at") or manifest.get("created_at")
    graph = [
        {
            "@id": "ro-crate-metadata.json",
            "@type": "CreativeWork",
            "about": {"@id": "./"},
            "conformsTo": {"@id": _ROCRATE_SPEC},
            "description": "RO-Crate metadata for an RTrans Snakemake run",
        },
        {
            "@id": "./",
            "@type": "Dataset",
            "identifier": run_id,
            "name": f"RTrans run {run_id}",
            "description": (
                "Reproducible RTrans Snakemake run: resolved configuration, "
                "analysis plan, provenance, checksums and artifacts."
            ),
            "datePublished": created,
            "experimentFingerprint": manifest.get("experiment_fingerprint"),
            "runStatus": manifest.get("status"),
            "hasPart": [{"@id": e["@id"]} for e in files_meta],
        },
    ]
    graph.extend(files_meta)
    metadata = {
        "@context": _ROCRATE_CONTEXT,
        "@graph": graph,
    }
    metadata_path = _write_json_atomic(out_dir / "ro-crate-metadata.json", metadata)
    return {
        "metadata_path": str(metadata_path),
        "out_dir": str(out_dir),
        "files": sorted(set(exported)),
        "missing_artifacts": missing_artifacts,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _load_config_for_cli(args, root: Path) -> tuple[dict, list]:
    config_path = Path(args.config) if args.config else root / "config" / "config.yaml"
    if not config_path.is_absolute():
        config_path = Path.cwd() / config_path
    if not config_path.exists():
        raise ValueError(f"config not found: {config_path}")
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}
    if not isinstance(cfg, dict):
        raise ValueError("config file must contain a YAML mapping")
    config_files = [str(config_path.resolve())]
    if args.configfile:
        scripts_dir = root / "workflow" / "scripts"
        if str(scripts_dir) not in sys.path:
            sys.path.insert(0, str(scripts_dir))
        from config_validation import merge_config_dicts
        for raw in args.configfile:
            op = Path(raw)
            if not op.is_absolute():
                op = Path.cwd() / op
            if not op.exists():
                raise ValueError(f"override config not found: {op}")
            override = yaml.safe_load(op.read_text(encoding="utf-8")) or {}
            if not isinstance(override, dict):
                raise ValueError(f"override config {op} must contain a YAML mapping")
            cfg = merge_config_dicts(cfg, override)
            config_files.append(str(op.resolve()))
    return cfg, config_files


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Write/update the RTrans run manifest and archive the run"
    )
    ap.add_argument("--root", default=None, help="Project root (default: repo root)")
    ap.add_argument("--config", default=None, help="Config YAML (default: <root>/config/config.yaml)")
    ap.add_argument("--configfile", action="append", default=[],
                    help="Override YAML merged over --config (repeatable)")
    ap.add_argument("--results-dir", default=None,
                    help="Results directory (default: results_dir from config)")
    ap.add_argument("--out", default=None,
                    help="Canonical manifest path (default: <results_dir>/run_manifest.json)")
    ap.add_argument("--mode", choices=["auto", "new", "resume"], default="auto")
    ap.add_argument("--run-id", default=None, help="Existing run ID to resume/update")
    ap.add_argument("--status", choices=["completed", "in_progress", "failed"],
                    default="completed")
    ap.add_argument("--no-r-packages", action="store_true",
                    help="Do not query R/Rscript for package versions")
    ap.add_argument("--no-validation", action="store_true",
                    help="Do not compute the configuration validation report")
    ap.add_argument("--json", action="store_true", help="Print result JSON")
    args = ap.parse_args(argv)

    root = Path(args.root).resolve() if args.root else _default_root()
    try:
        cfg, config_files = _load_config_for_cli(args, root)
        validation_report = None
        if not args.no_validation:
            scripts_dir = root / "workflow" / "scripts"
            if str(scripts_dir) not in sys.path:
                sys.path.insert(0, str(scripts_dir))
            from config_validation import validate_workflow_config
            try:
                validation_report = validate_workflow_config(
                    cfg, root,
                    configfiles=args.configfile or None,
                    base_config_path=str(root / "config" / "config.yaml"),
                )
            except ValueError as exc:
                report = getattr(exc, "report", None)
                if report is not None:
                    validation_report = report
                    raise
                validation_report = None
        cfg_options = cfg.get("run_manifest") if isinstance(cfg.get("run_manifest"), dict) else {}
        rm_options = dict(cfg_options)
        if args.no_r_packages:
            rm_options["collect_r_packages"] = False
        result = write_run_manifest(
            root=root,
            config=cfg,
            results_dir=args.results_dir,
            validation_report=validation_report,
            config_files=config_files,
            mode=args.mode,
            run_id=args.run_id,
            status=args.status,
            output_path=args.out,
            options=rm_options,
        )
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    manifest = result["manifest"]
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2, default=str))
    else:
        print(
            f"Wrote {result['output_path']} (run_id={manifest['run_id']}, "
            f"mode={manifest['mode']}, status={manifest['status']}, "
            f"parent={manifest.get('parent_run_id')}, "
            f"artifacts={manifest['artifacts']['count']}, "
            f"warnings={manifest['warning_count']}, fallbacks={manifest['fallback_count']})"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
