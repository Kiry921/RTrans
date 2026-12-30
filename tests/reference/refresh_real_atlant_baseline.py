#!/usr/bin/env python3
"""Rebuild the compact real-data Atlant reference baseline from a results dir.

Usage (on the server with the pinned environment and completed run):

    python tests/reference/real_atlant_2026/refresh_baseline.py \
      --repo /tmp/rtrans_ref_code \
      --results /local/klimovKA/rtrans_trials/atlant_ref/results \
      --config /local/klimovKA/rtrans_trials/atlant_ref/config.yaml \
      --project-dir /local/klimovKA/rtrans_trials/atlant_ref \
      --code-commit <40-char-sha> \
      --output tests/reference/real_atlant_2026/baseline.json \
      --previous-baseline /path/to/old_baseline.json \
      --comparison-json /tmp/baseline_comparison.json

The script runs `check_config.py`, `check_results.py` and `check_run.py` with
the current interpreter, recomputes model/DE summaries and manifest checksums,
and records refresh policy metadata. Raw counts/annotation tables are never
copied into the repository.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml

_SCRIPT_PATH = Path(__file__).resolve()
REPO_ROOT_DEFAULT = _SCRIPT_PATH.parents[2] if len(_SCRIPT_PATH.parents) >= 3 else Path.cwd()
DEFAULT_LOCK_REL = "workflow/envs/rtrans.lock.linux-64.txt"
DEFAULT_LIMITATIONS = [
    "survival and time_course are opt-in and were not run: the reference sample sheet has no explicit event/censoring or numeric time columns; their contracts are covered by synthetic templates/fixtures.",
    "paired/repeated-measures models use fixed subject effects (one dummy per PairBlock); no random-effects or duplicateCorrelation model is fitted.",
    "annotation cache was reused from the server cache for the reference run; per-collection provenance/pins are recorded in the annotation manifest and a checksummed offline bundle can be created with bin/rtrans-annotation-bundle.py (issue #37).",
]
DEFAULT_REFRESH_POLICY = {
    "refresh_policy": (
        "Refresh the baseline on every release tag, before a release candidate after "
        "workflow/reporting/annotation-pipeline changes, and at least every 180 days; "
        "keep raw data out of git."
    ),
    "refresh_on": ["release_tag", "workflow_or_report_change"],
    "max_age_days": 180,
    "workflow_paths": [
        "workflow/",
        "reports/",
        "bin/",
        "config/config.yaml",
        "tests/reference/real_atlant_2026/config.yaml",
    ],
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def run_check(cmd: list[str], log_path: Path | None) -> dict[str, Any]:
    proc = subprocess.run(cmd, capture_output=True, text=True)
    out = (proc.stdout or "") + (proc.stderr or "")
    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(out, encoding="utf-8")
    return {"rc": int(proc.returncode), "ok": proc.returncode == 0, "output_tail": out[-2000:]}


def _float_or_none(value: Any) -> float | None:
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    return out if math.isfinite(out) else None


def summarize_de_table(path: Path, lfc_col: str, padj_col: str) -> dict[str, Any]:
    rows = 0
    tested = 0
    significant = 0
    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rows += 1
            padj = _float_or_none(row.get(padj_col))
            lfc = _float_or_none(row.get(lfc_col))
            if padj is not None:
                tested += 1
                if lfc is not None and padj < 0.05 and abs(lfc) >= 1.0:
                    significant += 1
    return {"rows": rows, "tested": tested, "significant": significant}


def model_summary(results: Path, cfg_model: dict[str, Any]) -> dict[str, Any]:
    slug = str(cfg_model["slug"])
    modern = results / "models" / slug / "modern"
    manifest_path = modern / "modern_de.manifest.json"
    manifest = load_json(manifest_path)
    declared = {str(x) for x in (manifest.get("files") or [])}
    de_counts: dict[str, Any] = {}
    candidates = [
        ("deseq2_apeglm", "de_deseq2_apeglm.tsv", "log2FoldChange"),
        ("limma_voom", "de_limma_voom.tsv", "logFC"),
        ("limma_trend", "de_limma_trend.tsv", "logFC"),
    ]
    for key, fname, lfc_col in candidates:
        table = modern / fname
        if key == "deseq2_apeglm":
            declared_for_method = manifest.get("deseq2_output_file") == fname
        else:
            declared_for_method = True
        if declared_for_method and fname in declared and table.is_file():
            counts = summarize_de_table(table, lfc_col, "padj")
            de_counts[key] = {
                "status": "ok",
                "log2fc_column": lfc_col,
                "padj_column": "padj",
                **counts,
            }
        else:
            de_counts[key] = {
                "status": "unavailable",
                "log2fc_column": lfc_col,
                "padj_column": "padj",
                "rows": 0,
                "tested": 0,
                "significant": 0,
            }
    paired_info = manifest.get("paired")
    if isinstance(paired_info, dict):
        paired_diag = paired_info.get("diagnostics")
        if isinstance(paired_diag, dict) and "warnings" in paired_diag:
            paired_info = dict(paired_info)
    return {
        "name": cfg_model.get("name") or manifest.get("model") or slug,
        "slug": slug,
        "design_formula": manifest.get("design_formula"),
        "design_formula_used": manifest.get("design_formula_used"),
        "method": manifest.get("method"),
        "n_samples_used": manifest.get("n_samples_used"),
        "n_genes_tested": manifest.get("n_genes_tested"),
        "n_declared_files": len(manifest.get("files") or []),
        "manifest_sha256": sha256_file(manifest_path),
        "paired": paired_info,
        "de_counts": de_counts,
    }


def _safe_manifest(results: Path, rel: str) -> dict[str, Any] | None:
    path = results / rel
    if not path.is_file():
        return None
    try:
        return load_json(path)
    except Exception:
        return None


def summarize_steps(results: Path, config: dict[str, Any]) -> dict[str, Any]:
    plan = load_json(results / "analysis_plan.json")
    enabled = list(plan.get("enabled_steps") or [])
    skip_reasons = plan.get("skip_reasons") or {}
    optional: dict[str, Any] = {}
    for sid, step in (plan.get("steps") or {}).items():
        if sid in enabled or not isinstance(step, dict):
            continue
        if step.get("enabled", False):
            continue
        reason = skip_reasons.get(sid) or step.get("skip_reason") or step.get("reason")
        optional[sid] = {"enabled": False, "reason": reason}
    return {"enabled": enabled, "optional_steps": optional}


def summarize_results(results: Path, config: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    qc = _safe_manifest(results, "qc/qc.manifest.json")
    if qc is not None:
        out["qc"] = {
            "n_samples_total": qc.get("n_samples_total"),
            "n_samples_preserved": qc.get("n_samples_preserved"),
            "n_samples_flagged": qc.get("n_samples_flagged"),
            "n_genes": qc.get("n_genes"),
            "n_variable_genes": qc.get("n_variable_genes"),
            "n_genes_selected": qc.get("n_genes_selected"),
            "warning_count": qc.get("warning_count"),
            "paired": qc.get("paired"),
        }
    ann = _safe_manifest(results, "annotation_coverage/annotation_coverage.manifest.json")
    if ann is not None:
        out["annotation_coverage"] = {
            "input_universe_genes": ann.get("input_universe_genes"),
            "n_annotation_genes": ann.get("n_annotation_genes"),
            "n_annotation_rows": ann.get("n_annotation_rows"),
            "profile_gene_sets": ann.get("profile_gene_sets"),
        }
    cm = _safe_manifest(results, "cross_model/cross_model.manifest.json")
    if cm is not None:
        comp = cm.get("comparability") if isinstance(cm.get("comparability"), dict) else {}
        out["cross_model"] = {
            "status": cm.get("status"),
            "n_models_configured": cm.get("n_models_configured"),
            "n_models_inferential": cm.get("n_models_inferential"),
            "n_models_descriptive": cm.get("n_models_descriptive"),
            "n_models_unavailable": cm.get("n_models_unavailable"),
            "comparability_policy": cm.get("comparability_policy") or comp.get("pair_policy"),
            "comparability_schema": cm.get("comparability_schema") or comp.get("fingerprint_schema"),
        }
    dex = _safe_manifest(results, "de_excel/de_excel.manifest.json")
    if dex is not None:
        out["de_excel"] = {
            "status": dex.get("status"),
            "files": dex.get("files"),
            "models_configured": dex.get("models_configured"),
            "models_included": dex.get("models_included"),
            "ranking_counts": dex.get("ranking_counts"),
        }
    dash = _safe_manifest(results, "dashboard/dashboard.manifest.json")
    if dash is not None:
        out["dashboard"] = {
            "status": dash.get("status"),
            "n_models": dash.get("n_models"),
            "n_inferential": dash.get("n_inferential"),
            "n_descriptive": dash.get("n_descriptive"),
            "n_tables": dash.get("n_tables"),
            "n_gene_search_genes": dash.get("n_gene_search_genes"),
        }
    gl = _safe_manifest(results, "gene_lookup/gene_lookup.manifest.json")
    if gl is not None:
        out["gene_lookup"] = {
            "status": gl.get("status"),
            "n_models": gl.get("n_models"),
            "n_genes": gl.get("n_genes"),
            "n_genes_with_any_de": gl.get("n_genes_with_any_de"),
        }
    pub = _safe_manifest(results, "publication/publication.manifest.json")
    if pub is not None:
        out["publication"] = {"status": pub.get("status"), "files": pub.get("files")}
    gf = _safe_manifest(results, "gene_families/gene_families.manifest.json")
    if gf is not None:
        out["gene_families"] = {
            "status": gf.get("status"),
            "n_families": gf.get("n_families"),
            "n_memberships": gf.get("n_memberships"),
            "n_genes": gf.get("n_genes"),
            "resolved_sources": gf.get("resolved_sources"),
        }
    ov = _safe_manifest(results, "overview/overview.manifest.json")
    if ov is not None:
        out["overview"] = {
            "status": ov.get("status"),
            "n_findings": ov.get("n_findings"),
            "n_models": ov.get("n_models"),
        }
    params_path = results / "reports" / "summary_report_params.json"
    if params_path.is_file():
        params = load_json(params_path)
        models = params.get("models") or []
        out["summary_report"] = {
            "schema_version": params.get("schema_version"),
            "n_models": len(models) if isinstance(models, list) else None,
        }
    return out


def manifest_checksum_entries(results: Path) -> list[dict[str, Any]]:
    selected: list[Path] = []
    for path in results.rglob("*"):
        if not path.is_file():
            continue
        rel = path.relative_to(results).as_posix()
        if rel.endswith(".manifest.json") or rel in {
            "analysis_plan.json",
            "run_manifest.json",
            "reports/summary_report_params.json",
            "runs/index.json",
        }:
            selected.append(path)
    entries = []
    for path in sorted(selected, key=lambda p: p.relative_to(results).as_posix()):
        rel = path.relative_to(results).as_posix()
        entries.append(
            {"path": rel, "sha256": sha256_file(path), "size": path.stat().st_size}
        )
    return entries


def _git_commit(repo: Path) -> str:
    try:
        proc = subprocess.run(
            ["git", "-C", str(repo), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        )
        return proc.stdout.strip()
    except Exception:
        return ""


def build_baseline(
    *,
    repo_root: Path,
    results: Path,
    config_path: Path,
    project_dir: str = "",
    code_commit: str = "",
    generated_at: str = "",
    data_location: str = "",
    workflow_runner: str = "Snakemake all --cores 16 in clean pinned environment",
    limitations: list[str] | None = None,
    check_log_dir: Path | None = None,
    refresh_policy: dict[str, Any] | None = None,
) -> dict[str, Any]:
    repo_root = repo_root.resolve()
    results = results.resolve()
    config = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}
    plan = load_json(results / "analysis_plan.json")
    run_manifest = load_json(results / "run_manifest.json")
    cfg_models = list(config.get("models") or [])
    models = [model_summary(results, m) for m in cfg_models]
    checks: dict[str, Any] = {}
    check_config_cmd = [
        sys.executable,
        str(repo_root / "bin" / "check_config.py"),
        str(config_path),
    ]
    check_results_cmd = [
        sys.executable,
        str(repo_root / "bin" / "check_results.py"),
        "--results",
        str(results),
        "--config",
        str(config_path),
    ]
    check_run_cmd = [
        sys.executable,
        str(repo_root / "bin" / "check_run.py"),
        "--results",
        str(results),
    ]
    cc = run_check(check_config_cmd, (check_log_dir / "check_config.log") if check_log_dir else None)
    cr = run_check(check_results_cmd, (check_log_dir / "check_results.log") if check_log_dir else None)
    crun = run_check(check_run_cmd, (check_log_dir / "check_run.log") if check_log_dir else None)
    checks = {
        "check_config_rc": cc["rc"],
        "check_results_rc": cr["rc"],
        "check_results_ok": bool(cr["ok"]),
        "check_run_rc": crun["rc"],
        "check_run_ok": bool(crun["ok"]),
    }
    qc = _safe_manifest(results, "qc/qc.manifest.json") or {}
    organism_cfg = config.get("organism") or {}
    paired_cfg = config.get("paired") or {}
    if isinstance(paired_cfg, dict):
        paired_models = [
            m["slug"] for m in models if isinstance(m.get("paired"), dict) and m["paired"].get("configured")
        ]
    else:
        paired_models = []
    if not paired_models and isinstance(paired_cfg, dict) and paired_cfg.get("subject_column"):
        paired_models = [m["slug"] for m in models]
    dataset = {
        "name": "Linum usitatissimum cv. Atlant RNA-Seq reference",
        "organism_code": organism_cfg.get("code") or plan.get("organism", {}).get("code"),
        "organism_name": organism_cfg.get("name") or plan.get("organism", {}).get("name"),
        "organism_profile": f"{organism_cfg.get('profile') or config.get('species', 'custom')}/{organism_cfg.get('code')}",
        "n_samples": qc.get("n_samples_total"),
        "n_models": len(cfg_models),
        "n_genes_qc": qc.get("n_genes"),
        "raw_data_committed": False,
        "data_location": data_location
        or "server data inputs declared in config.yaml; raw data not committed",
        "paired_design": {
            "subject_column": paired_cfg.get("subject_column") if isinstance(paired_cfg, dict) else None,
            "condition_column": paired_cfg.get("condition_column") if isinstance(paired_cfg, dict) else None,
            "subject_effect": paired_cfg.get("subject_effect") if isinstance(paired_cfg, dict) else None,
            "paired_models": paired_models,
        },
    }
    env = run_manifest.get("environment") or {}
    pinned = env.get("pinned_lock") or {}
    runtime = env.get("runtime") or {}
    lock_path = repo_root / DEFAULT_LOCK_REL
    lock_sha = sha256_file(lock_path) if lock_path.is_file() else None
    lock_count = pinned.get("package_count")
    if lock_count is None and lock_path.is_file():
        lock_count = sum(
            1
            for line in lock_path.read_text(encoding="utf-8", errors="replace").splitlines()
            if line.strip() and not line.startswith("#") and not line.startswith("@")
        )
    environment = {
        "lockfile_path": pinned.get("path") or DEFAULT_LOCK_REL,
        "lockfile_sha256": pinned.get("sha256") or lock_sha,
        "lockfile_sha256_in_run_manifest": pinned.get("sha256") or lock_sha,
        "lockfile_package_count": lock_count,
        "platform": (runtime.get("python") or {}).get("platform"),
        "python": (runtime.get("python") or {}).get("version") or sys.version.split()[0],
        "r": (runtime.get("r") or {}).get("version"),
    }
    code_commit = code_commit or _git_commit(repo_root)
    generated_at = generated_at or datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    try:
        config_rel = config_path.resolve().relative_to(repo_root).as_posix()
    except ValueError:
        config_rel = str(config_path)
    provenance = {
        "code_commit": code_commit,
        "config_path": config_rel,
        "config_sha256": sha256_file(config_path),
        "generated_at_utc": generated_at,
        "server_project_dir": project_dir,
        "workflow_runner": workflow_runner,
    }
    rm_plan = run_manifest.get("analysis_plan") or {}
    rm_artifacts = run_manifest.get("artifacts") or {}
    run_manifest_summary = {
        "status": run_manifest.get("status"),
        "experiment_fingerprint": run_manifest.get("experiment_fingerprint"),
        "resolved_config_sha256": run_manifest.get("resolved_config_sha256"),
        "analysis_plan_sha256": rm_plan.get("sha256")
        or sha256_file(results / "analysis_plan.json"),
        "artifact_count": rm_artifacts.get("count")
        if isinstance(rm_artifacts, dict)
        else len(rm_artifacts),
        "warning_count": run_manifest.get("warning_count"),
        "fallback_count": run_manifest.get("fallback_count"),
    }
    baseline = {
        "schema_version": 1,
        "kind": "rtrans_real_reference_run",
        "provenance": provenance,
        "baseline_policy": refresh_policy or dict(DEFAULT_REFRESH_POLICY),
        "environment": environment,
        "dataset": dataset,
        "checks": checks,
        "run_manifest": run_manifest_summary,
        "steps": summarize_steps(results, config),
        "models": models,
        "summaries": summarize_results(results, config),
        "manifest_checksums": manifest_checksum_entries(results),
        "known_limitations": limitations if limitations is not None else list(DEFAULT_LIMITATIONS),
    }
    return baseline


def compare_baselines(old: dict[str, Any], new: dict[str, Any]) -> dict[str, Any]:
    report: dict[str, Any] = {
        "provenance": {
            "old_code_commit": old.get("provenance", {}).get("code_commit"),
            "new_code_commit": new.get("provenance", {}).get("code_commit"),
        },
        "dataset": {},
        "environment": {},
        "checks": {"old": old.get("checks"), "new": new.get("checks")},
        "summaries": {},
        "models": {},
        "steps": {
            "added_enabled": sorted(
                set(new.get("steps", {}).get("enabled") or [])
                - set(old.get("steps", {}).get("enabled") or [])
            ),
            "removed_enabled": sorted(
                set(old.get("steps", {}).get("enabled") or [])
                - set(new.get("steps", {}).get("enabled") or [])
            ),
        },
        "manifest_checksums": {
            "old_count": len(old.get("manifest_checksums") or []),
            "new_count": len(new.get("manifest_checksums") or []),
            "added_paths": sorted(
                {e["path"] for e in new.get("manifest_checksums") or []}
                - {e["path"] for e in old.get("manifest_checksums") or []}
            )[:100],
            "removed_paths": sorted(
                {e["path"] for e in old.get("manifest_checksums") or []}
                - {e["path"] for e in new.get("manifest_checksums") or []}
            )[:100],
        },
    }
    for key in ("n_samples", "n_models", "n_genes_qc"):
        report["dataset"][key] = {
            "old": old.get("dataset", {}).get(key),
            "new": new.get("dataset", {}).get(key),
        }
    for key in ("lockfile_sha256", "lockfile_package_count", "python", "r", "platform"):
        report["environment"][key] = {
            "old": old.get("environment", {}).get(key),
            "new": new.get("environment", {}).get(key),
        }
    old_s = old.get("summaries") or {}
    new_s = new.get("summaries") or {}
    for key in sorted(set(old_s) | set(new_s)):
        if key not in old_s or key not in new_s:
            report["summaries"][key] = {"old": old_s.get(key), "new": new_s.get(key)}
            continue
        o, n = old_s[key], new_s[key]
        if not isinstance(o, dict) or not isinstance(n, dict):
            if o != n:
                report["summaries"][key] = {"old": o, "new": n}
            continue
        diffs = {k: {"old": o.get(k), "new": n.get(k)} for k in sorted(set(o) | set(n)) if o.get(k) != n.get(k)}
        if diffs:
            report["summaries"][key] = diffs
    old_models = {m["slug"]: m for m in old.get("models") or []}
    new_models = {m["slug"]: m for m in new.get("models") or []}
    for slug in sorted(set(old_models) | set(new_models)):
        om, nm = old_models.get(slug), new_models.get(slug)
        if om is None or nm is None:
            report["models"][slug] = {"old": om is not None, "new": nm is not None}
            continue
        diffs: dict[str, Any] = {}
        for key in ("n_samples_used", "n_genes_tested", "n_declared_files", "design_formula_used", "method"):
            if om.get(key) != nm.get(key):
                diffs[key] = {"old": om.get(key), "new": nm.get(key)}
        old_de = om.get("de_counts") or {}
        new_de = nm.get("de_counts") or {}
        for method in sorted(set(old_de) | set(new_de)):
            if old_de.get(method) != new_de.get(method):
                od, nd = old_de.get(method) or {}, new_de.get(method) or {}
                mdiffs = {
                    k: {"old": od.get(k), "new": nd.get(k)}
                    for k in ("status", "rows", "tested", "significant")
                    if od.get(k) != nd.get(k)
                }
                if mdiffs:
                    diffs.setdefault("de_counts", {})[method] = mdiffs
        if diffs:
            report["models"][slug] = diffs
    return report


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", default=str(REPO_ROOT_DEFAULT))
    ap.add_argument("--results", required=True)
    ap.add_argument("--config", required=True)
    ap.add_argument("--project-dir", default="")
    ap.add_argument("--code-commit", default="")
    ap.add_argument("--generated-at", default="")
    ap.add_argument("--data-location", default="")
    ap.add_argument("--workflow-runner", default="Snakemake all --cores 16 in clean pinned environment")
    ap.add_argument("--limitations-json", default="", help="optional JSON list overriding known_limitations")
    ap.add_argument("--check-log-dir", default="")
    ap.add_argument("--output", required=True)
    ap.add_argument("--previous-baseline", default="")
    ap.add_argument("--comparison-json", default="")
    args = ap.parse_args(argv)
    limitations = None
    if args.limitations_json:
        limitations = json.loads(Path(args.limitations_json).read_text(encoding="utf-8"))
    baseline = build_baseline(
        repo_root=Path(args.repo),
        results=Path(args.results),
        config_path=Path(args.config),
        project_dir=args.project_dir,
        code_commit=args.code_commit,
        generated_at=args.generated_at,
        data_location=args.data_location,
        workflow_runner=args.workflow_runner,
        limitations=limitations,
        check_log_dir=Path(args.check_log_dir) if args.check_log_dir else None,
    )
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(out.suffix + ".part")
    tmp.write_text(json.dumps(baseline, ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    tmp.replace(out)
    if args.previous_baseline:
        previous = load_json(Path(args.previous_baseline))
        comparison = compare_baselines(previous, baseline)
        text = json.dumps(comparison, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
        if args.comparison_json:
            Path(args.comparison_json).write_text(text, encoding="utf-8")
        else:
            print(text)
    print(f"Baseline written: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
