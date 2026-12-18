#!/usr/bin/env python3
"""Verify canonical RTrans results and manifest integrity.

Checks:
  * every manifest-listed file exists and matches the recorded size
    (`file_sizes` in manifests written by workflow scripts);
  * canonical step folders contain no files that are not listed in the manifest
    (stale/foreign files from previous runs or configs);
  * report HTML files exist and are non-empty;
  * with --config: builds the full expected list of manifests/reports from the
    configuration (models + enabled steps) and reports completely missing
    directories/manifests as errors too.

Usage:
  python bin/check_results.py [--results results] [--config config/config.yaml] [--allow-empty]
Exit code 1 if any problem is found.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ENRICHMENT_DBS = ["go", "kegg", "reactome", "disease_ontology", "wikipathways", "disgenet", "ncg"]
PROFILE_DBS = ["go", "kegg", "reactome", "topgo", "topgo_enriched"]


def _as_list(value):
    if value is None:
        return []
    if isinstance(value, dict):
        return [str(v) for v in value.values()]
    if isinstance(value, list):
        return [str(v) for v in value]
    return [str(value)]


def check_manifest_files(manifest_path: Path, base_dir: Path, allow_empty: bool, check_extras: bool = True):
    """Validate one step manifest and its files relative to base_dir."""
    problems = []
    manifest = {}
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:
        return 0, 0, [f"cannot parse manifest {manifest_path}: {exc}"], {}
    listed = _as_list(manifest.get("files"))
    sizes = manifest.get("file_sizes") if isinstance(manifest.get("file_sizes"), dict) else {}
    listed_set = set(listed)
    missing = []
    size_mismatch = []
    for rel in listed:
        fp = base_dir / rel
        if not fp.exists() or fp.is_dir():
            missing.append(rel)
            continue
        if rel in sizes:
            try:
                expected = int(float(sizes[rel]))
                actual = fp.stat().st_size
                if actual != expected:
                    size_mismatch.append(f"{rel} ({actual} != {expected})")
            except Exception:
                pass
    if missing:
        problems.append(f"{len(missing)} manifest files missing on disk (e.g. {missing[0]!r})")
    if size_mismatch:
        problems.append(f"{len(size_mismatch)} manifest files changed size (e.g. {size_mismatch[0]!r})")
    real_files = []
    if base_dir.exists():
        real_files = [p for p in base_dir.rglob("*") if p.is_file()
                      and not p.name.endswith(".manifest.json")]
    if check_extras:
        extras = sorted(
            p.relative_to(base_dir).as_posix()
            for p in real_files
            if p.relative_to(base_dir).as_posix() not in listed_set
        )
        if extras:
            problems.append(f"{len(extras)} files not listed in manifest (stale/foreign): e.g. {extras[0]!r}")
    n_listed_existing = sum(1 for rel in listed if (base_dir / rel).exists() and not (base_dir / rel).is_dir())
    if not real_files:
        status = str(manifest.get("status", ""))
        if not (allow_empty and status in ("skipped", "skipped (not applicable)", "empty")):
            problems.append("no real files (manifest only)")
    return len(real_files), len(listed), problems, manifest


def check_step_dir(step_dir: Path, allow_empty: bool):
    manifests = sorted(step_dir.glob("*.manifest.json"))
    problems = []
    if len(manifests) > 1:
        problems.append(f"multiple manifests: {[m.name for m in manifests]}")
    if not manifests:
        # No manifest at all: fall back to checking real files exist.
        real_files = [p for p in step_dir.rglob("*") if p.is_file()
                      and not p.name.endswith(".manifest.json")]
        if not real_files and not (allow_empty and step_dir.name in ("report",)):
            return 0, 0, ["no manifest and no real files"], {}
        return len(real_files), 0, [], {}
    manifest_path = manifests[0]
    n_real, n_listed, probs, manifest = check_manifest_files(manifest_path, step_dir, allow_empty)
    return n_real, n_listed, problems + probs, manifest


def check_html(path: Path):
    if not path.exists():
        return ["missing report HTML"]
    if path.stat().st_size <= 0:
        return ["report HTML is empty"]
    return []


def _read_config(config_path: Path):
    try:
        import yaml
    except ImportError as exc:  # pragma: no cover
        raise SystemExit(f"error: PyYAML is required for --config: {exc}")
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}
    if not isinstance(cfg, dict):
        raise SystemExit(f"error: config must be a mapping: {config_path}")
    return cfg


def _step_flag(steps, path, default=True):
    node = steps
    for key in path.split("."):
        if not isinstance(node, dict) or key not in node:
            return default
        node = node[key]
    if node is None:
        return default
    return bool(node)


def expected_from_config(cfg):
    """Return (models_steps, top_manifests, reports) expected from cfg.

    models_steps: {slug: {step_key: manifest_path_relative_to_results}}
    top_manifests: [(label, rel_path)]
    reports: [(label, rel_path)]
    """
    steps = cfg.get("steps", {}) or {}
    models = cfg.get("models", []) or []

    modern_enabled = _step_flag(steps, "modern_de", True)
    enrichplot_enabled = _step_flag(steps, "enrichplot_viz", True)
    reports_enabled = _step_flag(steps, "reports", True)
    annotation_coverage_enabled = _step_flag(steps, "annotation_coverage", True)

    model_steps = {}
    for m in models:
        slug = m["slug"]
        mp = {}
        if modern_enabled:
            mp["modern"] = f"models/{slug}/modern/modern_de.manifest.json"
        # enrichplot_viz reads inputs only from the active modern_de manifest,
        # so it is expected only when modern_de is also enabled.
        if modern_enabled and enrichplot_enabled:
            mp["enrichplot"] = f"models/{slug}/enrichplot/enrichplot.manifest.json"
        if _step_flag(steps, "de", True):
            mp["de"] = f"models/{slug}/de/de.manifest.json"
        for key in ("heatmaps", "indetails", "kegg_viz"):
            if _step_flag(steps, key, True):
                mp[key] = f"models/{slug}/{key}/{key}.manifest.json"
        for db in ENRICHMENT_DBS:
            for kind in ("classic", "trends"):
                if _step_flag(steps, f"enrichment.{db}_{kind}", False):
                    key = f"enrichment_{db}_{kind}"
                    mp[key] = f"models/{slug}/{key}/{key}.manifest.json"
        if _step_flag(steps, "enrichment.topgo", False):
            mp["enrichment_topgo"] = f"models/{slug}/enrichment_topgo/enrichment_topgo.manifest.json"
        for db in PROFILE_DBS:
            if _step_flag(steps, f"expression_profiles.{db}", False):
                key = f"profile_{db}"
                mp[key] = f"models/{slug}/{key}/{key}.manifest.json"
        model_steps[slug] = mp

    top_manifests = []
    if _step_flag(steps, "prepare", True):
        top_manifests.append(("(prepare)", "prepare.manifest.json"))
    if _step_flag(steps, "summaries", True):
        top_manifests.append(("(summaries)", "summaries/summaries.manifest.json"))
    if _step_flag(steps, "wgcna", False) and cfg.get("wgcna_groups"):
        top_manifests.append(("(wgcna)", "wgcna/wgcna.manifest.json"))
    if annotation_coverage_enabled:
        top_manifests.append(("(annotation_coverage)",
                              "annotation_coverage/annotation_coverage.manifest.json"))

    reports = []
    if reports_enabled:
        for m in models:
            reports.append((m["slug"], f"models/{m['slug']}/report/model_report.html"))
        reports.append(("(summary)", "reports/summary_report.html"))
    return model_steps, top_manifests, reports


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", default=None, type=Path)
    ap.add_argument("--config", default=None, type=Path,
                    help="config.yaml: also check the full expected list of manifests/reports")
    ap.add_argument("--allow-empty", action="store_true",
                    help="allow folders whose manifest explicitly records an empty/skipped status")
    args = ap.parse_args()

    cfg = None
    if args.config is not None:
        if not args.config.exists():
            print(f"error: config not found: {args.config}", file=sys.stderr)
            return 1
        cfg = _read_config(args.config)

    res = args.results
    if res is None:
        if cfg is not None:
            rdir = Path(str(cfg.get("results_dir", "results")))
            if rdir.is_absolute():
                res = rdir
            else:
                candidates = [args.config.parent.parent / rdir, args.config.parent / rdir, rdir]
                res = next((c for c in candidates if c.exists()), candidates[0])
        else:
            res = Path("results")

    total_problems = 0
    rows = []
    checked_dirs = set()
    expected_dirs = set()

    if cfg is not None:
        model_steps, top_manifests, reports = expected_from_config(cfg)
        expected_report_paths = set()
        for slug, steps_map in model_steps.items():
            for step_key, rel in steps_map.items():
                manifest_path = res / rel
                step_dir = manifest_path.parent
                expected_dirs.add(step_dir.resolve())
                if not manifest_path.exists():
                    rows.append((slug, step_key, 0, 0, [f"expected manifest missing: {rel}"]))
                    total_problems += 1
                    continue
                n_real, n_listed, probs, _ = check_step_dir(step_dir, args.allow_empty)
                checked_dirs.add(step_dir.resolve())
                total_problems += len(probs)
                rows.append((slug, step_key, n_real, n_listed, probs))
        for label, rel in top_manifests:
            manifest_path = res / rel
            if not manifest_path.exists():
                rows.append((label, manifest_path.parent.name if manifest_path.parent != res else "(root)",
                             0, 0, [f"expected manifest missing: {rel}"]))
                total_problems += 1
                continue
            step_dir = manifest_path.parent
            # prepare manifest lives in the results root: check listed files only
            check_extras = step_dir.resolve() != res.resolve()
            n_real, n_listed, probs, _ = check_manifest_files(
                manifest_path, step_dir, args.allow_empty, check_extras=check_extras)
            if check_extras:
                checked_dirs.add(step_dir.resolve())
            total_problems += len(probs)
            rows.append((label, step_dir.name, n_real, n_listed, probs))
        for label, rel in reports:
            rp = res / rel
            probs = check_html(rp)
            expected_report_paths.add(rp.resolve())
            total_problems += len(probs)
            rows.append((label, "report", 1 if rp.exists() and rp.stat().st_size > 0 else 0, 0, probs))

    models_dir = res / "models"
    if models_dir.exists():
        for model_dir in sorted(p for p in models_dir.iterdir() if p.is_dir()):
            for step_dir in sorted(p for p in model_dir.iterdir() if p.is_dir()):
                if step_dir.resolve() in checked_dirs:
                    continue
                if cfg is not None and step_dir.resolve() in expected_dirs:
                    # Expected step whose manifest was already reported missing.
                    continue
                if step_dir.name == "report":
                    html = step_dir / "model_report.html"
                    if cfg is not None and html.resolve() in expected_report_paths:
                        continue
                    probs = check_html(html)
                    if probs:
                        total_problems += len(probs)
                    rows.append((model_dir.name, "report", 1 if html.exists() else 0, 0, probs))
                    continue
                if cfg is not None:
                    # Existing canonical dir not expected under current config.
                    n_real, n_listed, probs, _ = check_step_dir(step_dir, args.allow_empty)
                    probs = ["directory not expected by current config (stale step?)"] + probs
                    total_problems += len(probs)
                    rows.append((model_dir.name, step_dir.name, n_real, n_listed, probs))
                    continue
                n_real, n_listed, probs, _ = check_step_dir(step_dir, args.allow_empty)
                total_problems += len(probs)
                rows.append((model_dir.name, step_dir.name, n_real, n_listed, probs))
    elif cfg is None:
        print(f"error: {models_dir} not found", file=sys.stderr)
        return 1

    if cfg is None:
        summ = res / "summaries"
        if summ.exists():
            n_real, n_listed, probs, _ = check_step_dir(summ, args.allow_empty)
            total_problems += len(probs)
            rows.append(("(summaries)", "summaries", n_real, n_listed, probs))
        prep = res / "prepare.manifest.json"
        if prep.exists():
            n_real, n_listed, probs, _ = check_manifest_files(prep, res, args.allow_empty, check_extras=False)
            total_problems += len(probs)
            rows.append(("(prepare)", "(root)", n_real, n_listed, probs))
        srep = res / "reports" / "summary_report.html"
        if srep.exists() or (res / "reports").exists():
            probs = check_html(srep) if srep.exists() else []
            if probs:
                total_problems += len(probs)
            rows.append(("(summary)", "report", 1 if srep.exists() else 0, 0, probs))
        ann_cov_dir = res / "annotation_coverage"
        if ann_cov_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(ann_cov_dir, args.allow_empty)
            total_problems += len(probs)
            rows.append(("(annotation_coverage)", "annotation_coverage",
                         n_real, n_listed, probs))

    width = max([len("model")] + [len(str(r[0])) for r in rows]) if rows else 10
    print(f"{'model':<{width}}  {'step':<38} {'real':>5} {'manifest':>8}  status")
    for model, step, n_real, n_listed, probs in rows:
        status = "OK" if not probs else "; ".join(probs)
        print(f"{str(model):<{width}}  {str(step):<38} {n_real:>5} {n_listed:>8}  {status}")
    if total_problems:
        print(f"\nFAILED: {total_problems} problem(s)", file=sys.stderr)
        return 1
    print("\nOK: all checked canonical folders contain valid manifest-listed files.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
