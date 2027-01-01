#!/usr/bin/env python3
"""Verify canonical RTrans results and manifest integrity.

Checks:
  * every manifest-listed file exists and matches the recorded size
    (`file_sizes` in manifests written by workflow scripts);
  * canonical step folders contain no files that are not listed in the manifest
    (stale/foreign files from previous runs or configs);
  * report HTML files exist and are non-empty;
  * run_manifest.json (when steps.run_manifest is enabled) is structurally
    valid and its artifact sizes/SHA-256 checksums match the files on disk,
    including same-size content modifications;
  * with --config: builds the full expected list of manifests/reports from the
    configuration (models + enabled steps) and reports completely missing
    directories/manifests as errors too.

Usage:
  python bin/check_results.py [--results results] [--config config/config.yaml]
      [--configfile override.yaml ...] [--allow-empty]
`--configfile` overrides are merged recursively over `--config` (as Snakemake
does); when `--config` is omitted the repository `config/config.yaml` is used
as the base config.
Exit code 1 if any problem is found.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
_SCRIPTS_DIR = REPO_ROOT / "workflow" / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from analysis_plan import build_analysis_plan  # noqa: E402
from run_manifest import (  # noqa: E402
    verify_manifest_integrity,
    validate_run_manifest,
)

ENRICHMENT_DBS = ["go", "kegg", "reactome", "disease_ontology", "wikipathways", "disgenet", "ncg"]
PROFILE_DBS = ["go", "kegg", "reactome", "topgo", "topgo_enriched"]


MODERN_DE_STAGE_NAMES = ("design", "de", "genesets", "plots")


def _as_list(value):
    if value is None:
        return []
    if isinstance(value, dict):
        return [str(v) for v in value.values()]
    if isinstance(value, list):
        return [str(v) for v in value]
    return [str(value)]


def _safe_stage_rel(rel):
    """Validate a stage-manifest entry as a relative path inside modern/."""
    s = str(rel)
    if not s:
        return None
    norm = s.replace("\\", "/")
    if norm.startswith("/") or (len(norm) > 1 and norm[1] == ":"):
        return None
    parts = norm.split("/")
    if any(part in ("", "..", ".") for part in parts):
        return None
    return "/".join(parts)


def check_modern_stage_manifests(base_dir: Path, final_manifest: dict):
    """Validate modern/stages/*.manifest.json consistency (issue #9).

    Older/manual modern manifests without a stages/ directory remain valid
    (backward compatibility); once stage manifests are present, all four
    stages, their listed files/sizes and the final manifest `stages` block
    must agree with the modern_de.manifest.json contract.
    """
    problems = []
    stage_dir = base_dir / "stages"
    declared_stages = final_manifest.get("stages") if isinstance(final_manifest, dict) else None
    if not stage_dir.exists() and declared_stages is None:
        return problems
    if not stage_dir.is_dir():
        problems.append("modern_de manifest declares stages but stages/ directory is missing")
        return problems
    expected = {
        stage: stage_dir / f"modern_de_{stage}.manifest.json"
        for stage in MODERN_DE_STAGE_NAMES
    }
    expected_names = {p.name for p in expected.values()}
    for extra_mp in sorted(stage_dir.glob("*.manifest.json")):
        if extra_mp.name not in expected_names:
            problems.append(f"unexpected modern_de stage manifest: stages/{extra_mp.name}")
    final_files = {
        _safe_stage_rel(x) for x in _as_list(final_manifest.get("files"))
    }
    final_files.discard(None)
    final_slug = final_manifest.get("slug")
    final_model = final_manifest.get("model")
    found = {}
    for stage in MODERN_DE_STAGE_NAMES:
        mp = expected[stage]
        if not mp.exists() or not mp.is_file():
            problems.append(f"modern_de stage manifest missing: stages/{mp.name}")
            continue
        try:
            sm = json.loads(mp.read_text(encoding="utf-8"))
        except Exception as exc:
            problems.append(f"cannot parse modern_de stage manifest {mp.name}: {exc}")
            continue
        if not isinstance(sm, dict):
            problems.append(f"modern_de stage manifest {mp.name} must be a JSON object")
            continue
        if sm.get("step") != f"modern_de_{stage}" or sm.get("stage") != stage:
            problems.append(f"modern_de stage manifest {mp.name} has wrong step/stage identifiers")
        if not isinstance(sm.get("status"), str) or not sm.get("status").strip():
            problems.append(f"modern_de stage manifest {mp.name} missing status")
        if final_slug is not None and sm.get("slug") != final_slug:
            problems.append(f"modern_de stage manifest {mp.name} slug mismatch")
        if final_model is not None and sm.get("model") != final_model:
            problems.append(f"modern_de stage manifest {mp.name} model mismatch")
        sizes = sm.get("file_sizes") if isinstance(sm.get("file_sizes"), dict) else {}
        stage_files = []
        for rel in _as_list(sm.get("files")):
            safe = _safe_stage_rel(rel)
            if safe is None:
                problems.append(f"modern_de stage manifest {mp.name} lists unsafe path {rel!r}")
                continue
            stage_files.append(safe)
            fp = base_dir / safe
            if not fp.exists() or fp.is_dir():
                problems.append(
                    f"modern_de stage manifest {mp.name} lists missing file: {rel}"
                )
                continue
            sz_key = rel if rel in sizes else safe
            if sz_key in sizes:
                try:
                    expected_sz = int(float(sizes[sz_key]))
                    actual_sz = fp.stat().st_size
                    if actual_sz != expected_sz:
                        problems.append(
                            f"modern_de stage manifest {mp.name} file size mismatch: "
                            f"{rel} ({actual_sz} != {expected_sz})"
                        )
                except Exception:
                    pass
            if safe not in final_files:
                problems.append(
                    f"modern_de stage manifest {mp.name} lists file not declared in "
                    f"modern_de.manifest.json: {rel}"
                )
        found[stage] = (sm, stage_files)

    if declared_stages is None:
        problems.append("modern_de manifest missing `stages` metadata block")
        return problems
    if not isinstance(declared_stages, list):
        problems.append("modern_de manifest `stages` must be a list")
        return problems
    entries = {}
    for idx, entry in enumerate(declared_stages):
        if not isinstance(entry, dict):
            problems.append(f"modern_de manifest stages[{idx}] must be an object")
            continue
        st = entry.get("stage")
        if st not in MODERN_DE_STAGE_NAMES:
            problems.append(f"modern_de manifest stages[{idx}] has unknown stage {st!r}")
            continue
        if st in entries:
            problems.append(f"modern_de manifest stages has duplicate stage {st!r}")
        entries[st] = entry
        expected_manifest = f"stages/modern_de_{st}.manifest.json"
        if entry.get("manifest") != expected_manifest:
            problems.append(
                f"modern_de manifest stages[{idx}].manifest should be {expected_manifest!r}"
            )
    if set(entries) != set(MODERN_DE_STAGE_NAMES):
        problems.append(
            "modern_de manifest stages must declare "
            f"{list(MODERN_DE_STAGE_NAMES)}, got {sorted(entries)}"
        )
    for stage, entry in entries.items():
        if stage not in found:
            continue
        sm, stage_files = found[stage]
        declared_files = {
            _safe_stage_rel(x) for x in _as_list(entry.get("files"))
        }
        declared_files.discard(None)
        if declared_files != set(stage_files):
            problems.append(
                f"modern_de manifest stages.{stage}.files differs from stage manifest file list"
            )
        if entry.get("status") != sm.get("status"):
            problems.append(
                f"modern_de manifest stages.{stage}.status differs from stage manifest status"
            )
    return problems


def check_modern_correlation_manifest(base_dir: Path, manifest: dict):
    """Validate correlation-mode manifest metadata and de_correlation.tsv (issue #88)."""
    problems = []
    if not isinstance(manifest, dict):
        return problems
    from de_method_registry import correlation_method_specs, is_correlation_key

    method = str(manifest.get("method") or "").strip()
    block = manifest.get("correlation")
    block_enabled = isinstance(block, dict) and block.get("enabled") is True
    if not is_correlation_key(method) and not block_enabled:
        return problems
    if not is_correlation_key(method):
        problems.append(
            f"correlation mode block enabled but manifest method {method!r} is not a registry correlation key"
        )
    if not block_enabled:
        problems.append(
            f"manifest method {method!r} is a correlation key but correlation block is missing/disabled"
        )
        return problems
    cs = correlation_method_specs().get(method, {})
    if block.get("method_key") != method:
        problems.append(
            f"correlation.method_key {block.get('method_key')!r} does not match manifest method {method!r}"
        )
    variant = str(cs.get("variant") or "")
    if variant and block.get("method") != variant:
        problems.append(
            f"correlation.method {block.get('method')!r} does not match registry variant {variant!r}"
        )
    if block.get("padj_method") != "BH":
        problems.append(
            f"correlation.padj_method must be 'BH', got {block.get('padj_method')!r}"
        )
    if block.get("missing_policy") != "listwise":
        problems.append(
            f"correlation.missing_policy must be 'listwise', got {block.get('missing_policy')!r}"
        )
    min_n = block.get("min_n")
    if isinstance(min_n, bool) or not isinstance(min_n, int) or min_n < 3:
        problems.append(f"correlation.min_n must be an integer >= 3, got {min_n!r}")
    source_type = block.get("source_type")
    if source_type not in ("computed", "precomputed"):
        problems.append(f"correlation.source_type must be computed/precomputed, got {source_type!r}")
    if source_type == "precomputed":
        pc = block.get("precomputed")
        if not isinstance(pc, dict):
            problems.append("correlation.precomputed metadata missing for precomputed source")
        else:
            if not pc.get("source_hash"):
                problems.append("correlation.precomputed.source_hash is missing")
            if pc.get("source_hash_algorithm") not in ("sha256", "md5"):
                problems.append(
                    "correlation.precomputed.source_hash_algorithm must be sha256/md5"
                )
            if not (pc.get("path_declared") or pc.get("path")):
                problems.append("correlation.precomputed source path is missing")
    else:
        if block.get("method") == "log_pearson" and not isinstance(block.get("log_pearson"), dict):
            problems.append("correlation.log_pearson options missing for log_pearson")
    expected_file = str(block.get("output_file") or cs.get("output_file") or "de_correlation.tsv")
    declared = set(_as_list(manifest.get("files")))
    if expected_file not in declared:
        problems.append(
            f"correlation result table {expected_file!r} is not declared in manifest files"
        )
        return problems
    fp = base_dir / expected_file
    if not fp.exists() or fp.is_dir():
        problems.append(f"correlation result table missing on disk: {expected_file}")
        return problems
    required = ["gene_id", "corr_r", "p_value", "padj", "n", "method"]
    try:
        with open(fp, "r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            fields = [str(f).strip() for f in (reader.fieldnames or [])]
            missing = [c for c in required if c not in fields]
            if missing:
                problems.append(
                    f"{expected_file} missing required correlation column(s): {', '.join(missing)}"
                )
                return problems
            seen = set()
            bad_rows = 0
            for row in reader:
                gid = str(row.get("gene_id") or "").strip()
                if not gid:
                    bad_rows += 1
                    continue
                if gid in seen:
                    problems.append(f"{expected_file} contains duplicate gene_id {gid!r}")
                    return problems
                seen.add(gid)
                mval = str(row.get("method") or "").strip()
                if variant and mval.lower() != variant.lower():
                    problems.append(
                        f"{expected_file} method column value {mval!r} does not match manifest method variant {variant!r}"
                    )
                    return problems
                for col, lo, hi in (("corr_r", -1.0, 1.0), ("p_value", 0.0, 1.0), ("padj", 0.0, 1.0)):
                    raw = str(row.get(col) or "").strip()
                    if raw.upper() in ("", "NA", "NAN", "NULL", "N/A"):
                        continue
                    try:
                        val = float(raw)
                    except ValueError:
                        bad_rows += 1
                        continue
                    if not math.isfinite(val) or val < lo or val > hi:
                        bad_rows += 1
            if bad_rows:
                problems.append(
                    f"{expected_file} contains {bad_rows} non-numeric/out-of-range correlation value(s)"
                )
    except OSError as exc:
        problems.append(f"cannot read correlation result table {expected_file}: {exc}")
    return problems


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
    if manifest.get("step") == "modern_de":
        problems.extend(check_modern_stage_manifests(base_dir, manifest))
        problems.extend(check_modern_correlation_manifest(base_dir, manifest))
    redaction = manifest.get("redaction")
    if redaction is not None:
        if not isinstance(redaction, dict):
            problems.append("redaction metadata must be a JSON object")
        else:
            status_r = redaction.get("status")
            if redaction.get("enabled") is True and status_r not in (None, "redacted"):
                problems.append(
                    f"redaction enabled but status is {status_r!r} (expected 'redacted')"
                )
            if redaction.get("enabled") is False and status_r not in (None, "disabled"):
                problems.append(
                    f"redaction disabled but status is {status_r!r} (expected 'disabled')"
                )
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


def check_run_manifest_file(manifest_path: Path, results_dir: Path):
    """Validate run_manifest.json and verify artifact checksums/sizes."""
    try:
        payload = json.loads(manifest_path.read_text(encoding="utf-8"))
        validate_run_manifest(payload)
    except Exception as exc:
        return 0, 0, [f"invalid run manifest {manifest_path}: {exc}"], {}
    try:
        result = verify_manifest_integrity(payload, results_dir, check_extras=False)
    except Exception as exc:
        return 0, 0, [f"run manifest verification failed: {exc}"], payload
    problems = list(result["problems"])
    files = payload["artifacts"]["files"]
    n_real = sum(1 for e in files if (results_dir / e["path"]).is_file())
    return n_real, len(files), problems, payload


def _read_config(config_path: Path):
    try:
        import yaml
    except ImportError as exc:  # pragma: no cover
        raise SystemExit(f"error: PyYAML is required for --config: {exc}")
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}
    if not isinstance(cfg, dict):
        raise SystemExit(f"error: config must be a mapping: {config_path}")
    return cfg


def expected_from_plan(plan):
    """Return (models_steps, top_manifests, reports) from an analysis plan."""
    eo = plan.get("expected_outputs", {}) or {}
    model_steps = eo.get("model_manifests", {}) or {}
    top_manifests = [
        (item.get("label"), item.get("path"))
        for item in (eo.get("top_manifests", []) or [])
    ]
    reports = [
        (item.get("label"), item.get("path"))
        for item in (eo.get("reports", []) or [])
    ]
    return model_steps, top_manifests, reports


def expected_from_config(cfg, root=None, return_plan=False):
    """Return (models_steps, top_manifests, reports) expected from cfg.

    Uses the shared organism-aware analysis plan, so legacy steps are not
    expected for legacy=false organisms (arabidopsis/custom/...) even when
    their flags are omitted, enrichplot requires modern_de and WGCNA is
    expected for any organism when steps.wgcna and wgcna_groups are set.
    With return_plan=True a fourth element (the built plan) is returned.
    """
    plan = build_analysis_plan(
        cfg,
        Path(root) if root is not None else REPO_ROOT,
        allow_unresolved_organism=True,
    )
    result = expected_from_plan(plan)
    return (*result, plan) if return_plan else result


def _validate_large_dataset_block(block, plan_state, label):
    problems = []
    if not isinstance(block, dict):
        problems.append(f"large_dataset: {label} has no large_dataset status block")
        return problems
    if bool(block.get("active")) != bool(plan_state.get("active")):
        problems.append(
            f"large_dataset: {label} active={block.get('active')} differs from "
            f"analysis plan active={plan_state.get('active')}"
        )
    if block.get("mode") != plan_state.get("mode"):
        problems.append(
            f"large_dataset: {label} mode={block.get('mode')!r} differs from "
            f"analysis plan mode={plan_state.get('mode')!r}"
        )
    if block.get("reason_code") != plan_state.get("reason_code"):
        problems.append(
            f"large_dataset: {label} reason_code={block.get('reason_code')!r} "
            f"differs from analysis plan {plan_state.get('reason_code')!r}"
        )
    records = block.get("records")
    if not isinstance(records, list):
        problems.append(f"large_dataset: {label} records must be a list")
        return problems
    for idx, rec in enumerate(records):
        if not isinstance(rec, dict):
            problems.append(f"large_dataset: {label} records[{idx}] must be an object")
            continue
        for key in (
            "artifact", "action", "reason_code", "reason",
            "original", "shown", "omitted",
        ):
            if key not in rec:
                problems.append(
                    f"large_dataset: {label} records[{idx}] missing field {key!r}"
                )
        action = rec.get("action")
        if action == "downsample" and rec.get("seed") is None:
            problems.append(
                f"large_dataset: {label} records[{idx}] downsample requires seed"
            )
        original = rec.get("original")
        shown = rec.get("shown")
        omitted = rec.get("omitted")
        if (
            isinstance(original, int) and isinstance(shown, int)
            and isinstance(omitted, int) and omitted != max(0, original - shown)
        ):
            problems.append(
                f"large_dataset: {label} records[{idx}] omitted={omitted} != "
                f"original({original})-shown({shown})"
            )
    return problems


def check_large_dataset_manifests(results_dir, plan):
    """Check visible large_dataset status/records in reporting manifests."""
    problems = []
    if not isinstance(plan, dict):
        return problems
    state = plan.get("large_dataset")
    if not isinstance(state, dict):
        return problems
    configured = bool(state.get("configured"))
    active = bool(state.get("active"))
    if not configured and not active:
        return problems
    res = Path(results_dir)
    expected = plan.get("expected_outputs") or {}
    candidates = []
    for slug in sorted(expected.get("model_manifests") or {}):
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
    checked = 0
    for rel in candidates:
        path = res / rel
        if not path.is_file():
            continue
        try:
            manifest = json.loads(path.read_text(encoding="utf-8"))
        except Exception as exc:
            problems.append(f"large_dataset: {rel} cannot parse manifest: {exc}")
            continue
        checked += 1
        problems.extend(
            _validate_large_dataset_block(manifest.get("large_dataset"), state, rel)
        )
    rm_path = res / "run_manifest.json"
    if rm_path.is_file():
        try:
            rm = json.loads(rm_path.read_text(encoding="utf-8"))
        except Exception:
            rm = None
        if isinstance(rm, dict):
            if "large_dataset" not in rm:
                problems.append(
                    "large_dataset: run_manifest.json has no large_dataset status block"
                )
            else:
                checked += 1
                problems.extend(
                    _validate_large_dataset_block(
                        rm.get("large_dataset"), state, "run_manifest.json"
                    )
                )
    return problems



def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", default=None, type=Path)
    ap.add_argument("--config", default=None, type=Path,
                    help="config.yaml: also check the full expected list of manifests/reports")
    ap.add_argument("--configfile", action="append", default=[],
                    help="Override config YAML merged over --config (repeatable)")
    ap.add_argument("--allow-empty", action="store_true",
                    help="allow folders whose manifest explicitly records an empty/skipped status")
    args = ap.parse_args()

    cfg = None
    plan_root = REPO_ROOT
    if args.configfile and args.config is None:
        default_cfg = REPO_ROOT / "config" / "config.yaml"
        if not default_cfg.exists():
            print(f"error: config not found: {default_cfg}", file=sys.stderr)
            return 1
        args.config = default_cfg
    if args.config is not None:
        if not args.config.exists():
            print(f"error: config not found: {args.config}", file=sys.stderr)
            return 1
        cfg = _read_config(args.config)
        if args.configfile:
            from config_validation import merge_config_dicts
            for override_raw in args.configfile:
                override_path = Path(override_raw)
                if not override_path.exists():
                    print(f"error: override config not found: {override_path}", file=sys.stderr)
                    return 1
                override_cfg = _read_config(override_path)
                cfg = merge_config_dicts(cfg, override_cfg)
        # Use the project root containing the config's profile definitions
        # when the config belongs to a copied/trial project tree.
        cfg_abs = args.config.resolve()
        for candidate in (cfg_abs.parent.parent, cfg_abs.parent):
            if ((candidate / "workflow" / "organisms.yaml").exists()
                    or (candidate / "config" / "organisms.yaml").exists()):
                plan_root = candidate
                break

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
    plan_for_checks = None

    if cfg is not None:
        try:
            model_steps, top_manifests, reports, plan_for_checks = expected_from_config(
                cfg, root=plan_root, return_plan=True
            )
        except ValueError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 1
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
            if rel == "run_manifest.json" or label == "(run_manifest)":
                n_real, n_listed, probs, _ = check_run_manifest_file(manifest_path, res)
                total_problems += len(probs)
                rows.append((label, "run_manifest", n_real, n_listed, probs))
                continue
            step_dir = manifest_path.parent
            # prepare manifest lives in the results root: check listed files only
            check_extras = step_dir.resolve() != res.resolve()
            n_real, n_listed, probs, _ = check_manifest_files(
                manifest_path, step_dir, args.allow_empty, check_extras=check_extras)
            if check_extras:
                checked_dirs.add(step_dir.resolve())
            if label == "(dashboard)":
                dash_html = step_dir / "dashboard.html"
                if dash_html.exists():
                    probs = probs + check_html(dash_html)
            if label == "(overview)":
                index_html = res / "index.html"
                probs = probs + check_html(index_html)
            if label == "(time_course)":
                for tc_html_name in ("time_course_trajectories.html", "time_course.html"):
                    tc_html = step_dir / tc_html_name
                    if tc_html.exists():
                        probs = probs + check_html(tc_html)
            if label == "(batch_sensitivity)":
                bs_html = step_dir / "batch_sensitivity.html"
                if bs_html.exists():
                    probs = probs + check_html(bs_html)
            if label == "(advanced_clustering)":
                ac_html = step_dir / "advanced_clustering.html"
                if ac_html.exists():
                    probs = probs + check_html(ac_html)
            if label == "(unwanted_variation)":
                uv_html = step_dir / "unwanted_variation.html"
                if uv_html.exists():
                    probs = probs + check_html(uv_html)
            if label == "(bias_diagnostics)":
                bd_html = step_dir / "bias_diagnostics.html"
                if bd_html.exists():
                    probs = probs + check_html(bd_html)
            total_problems += len(probs)
            rows.append((label, step_dir.name, n_real, n_listed, probs))
        for label, rel in reports:
            rp = res / rel
            probs = check_html(rp)
            expected_report_paths.add(rp.resolve())
            total_problems += len(probs)
            rows.append((label, "report", 1 if rp.exists() and rp.stat().st_size > 0 else 0, 0, probs))

    if plan_for_checks is None:
        plan_path = res / "analysis_plan.json"
        if plan_path.is_file():
            try:
                loaded = json.loads(plan_path.read_text(encoding="utf-8"))
                if isinstance(loaded, dict):
                    plan_for_checks = loaded
            except Exception:
                plan_for_checks = None
    if plan_for_checks is not None:
        ld_state = plan_for_checks.get("large_dataset")
        ld_probs = check_large_dataset_manifests(res, plan_for_checks)
        if (
            isinstance(ld_state, dict)
            and (ld_state.get("configured") or ld_probs)
        ):
            total_problems += len(ld_probs)
            rows.append(("(large_dataset)", "large_dataset", 0, 0, ld_probs))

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
        qc_dir = res / "qc"
        if qc_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(qc_dir, args.allow_empty)
            total_problems += len(probs)
            rows.append(("(qc)", "qc", n_real, n_listed, probs))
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
        rm_path = res / "run_manifest.json"
        if rm_path.exists():
            n_real, n_listed, probs, _ = check_run_manifest_file(rm_path, res)
            total_problems += len(probs)
            rows.append(("(run_manifest)", "run_manifest", n_real, n_listed, probs))
        cm_dir = res / "cross_model"
        if cm_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(cm_dir, args.allow_empty)
            cm_html = cm_dir / "cross_model.html"
            if cm_html.exists():
                probs = probs + check_html(cm_html)
            total_problems += len(probs)
            rows.append(("(cross_model)", "cross_model", n_real, n_listed, probs))
        gl_dir = res / "gene_lookup"
        if gl_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(gl_dir, args.allow_empty)
            gl_html = gl_dir / "gene_lookup.html"
            if gl_html.exists():
                probs = probs + check_html(gl_html)
            total_problems += len(probs)
            rows.append(("(gene_lookup)", "gene_lookup", n_real, n_listed, probs))
        gf_dir = res / "gene_families"
        if gf_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(gf_dir, args.allow_empty)
            total_problems += len(probs)
            rows.append(("(gene_families)", "gene_families", n_real, n_listed, probs))
        gp_dir = res / "gene_panels"
        if gp_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(gp_dir, args.allow_empty)
            total_problems += len(probs)
            rows.append(("(gene_panels)", "gene_panels", n_real, n_listed, probs))
        for adv_step in (
            "de_uncertainty", "enrichment_modules", "pathway_activity_de",
            "plant_annotation", "regulator_activity", "contrast_meta",
            "robustness", "isoform_dtu", "external_validation",
            "reporting_checklist",
        ):
            adv_dir = res / adv_step
            if adv_dir.exists():
                n_real, n_listed, probs, _ = check_step_dir(adv_dir, args.allow_empty)
                total_problems += len(probs)
                rows.append((f"({adv_step})", adv_step, n_real, n_listed, probs))
        pub_dir = res / "publication"
        if pub_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(pub_dir, args.allow_empty)
            total_problems += len(probs)
            rows.append(("(publication)", "publication", n_real, n_listed, probs))
        dash_dir = res / "dashboard"
        if dash_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(dash_dir, args.allow_empty)
            dash_html = dash_dir / "dashboard.html"
            if dash_html.exists():
                probs = probs + check_html(dash_html)
            total_problems += len(probs)
            rows.append(("(dashboard)", "dashboard", n_real, n_listed, probs))
        ov_dir = res / "overview"
        if ov_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(ov_dir, args.allow_empty)
            index_html = res / "index.html"
            if index_html.exists():
                probs = probs + check_html(index_html)
            total_problems += len(probs)
            rows.append(("(overview)", "overview", n_real, n_listed, probs))
        de_excel_dir = res / "de_excel"
        if de_excel_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(de_excel_dir, args.allow_empty)
            total_problems += len(probs)
            rows.append(("(de_excel)", "de_excel", n_real, n_listed, probs))
        enrichment_summary_dir = res / "enrichment_summary"
        if enrichment_summary_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(
                enrichment_summary_dir, args.allow_empty
            )
            total_problems += len(probs)
            rows.append(("(enrichment_summary)", "enrichment_summary",
                         n_real, n_listed, probs))
        sv_dir = res / "survival"
        if sv_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(sv_dir, args.allow_empty)
            sv_html = sv_dir / "survival.html"
            if sv_html.exists():
                probs = probs + check_html(sv_html)
            total_problems += len(probs)
            rows.append(("(survival)", "survival", n_real, n_listed, probs))
        tc_dir = res / "time_course"
        if tc_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(tc_dir, args.allow_empty)
            for tc_html_name in ("time_course_trajectories.html", "time_course.html"):
                tc_html = tc_dir / tc_html_name
                if tc_html.exists():
                    probs = probs + check_html(tc_html)
            total_problems += len(probs)
            rows.append(("(time_course)", "time_course", n_real, n_listed, probs))
        bs_dir = res / "batch_sensitivity"
        if bs_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(bs_dir, args.allow_empty)
            bs_html = bs_dir / "batch_sensitivity.html"
            if bs_html.exists():
                probs = probs + check_html(bs_html)
            total_problems += len(probs)
            rows.append(("(batch_sensitivity)", "batch_sensitivity", n_real, n_listed, probs))
        mm_dir = res / "merged_models"
        if mm_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(mm_dir, args.allow_empty)
            total_problems += len(probs)
            rows.append(("(merged_models)", "merged_models", n_real, n_listed, probs))
        ac_dir = res / "advanced_clustering"
        if ac_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(ac_dir, args.allow_empty)
            ac_html = ac_dir / "advanced_clustering.html"
            if ac_html.exists():
                probs = probs + check_html(ac_html)
            total_problems += len(probs)
            rows.append(("(advanced_clustering)", "advanced_clustering", n_real, n_listed, probs))
        uv_dir = res / "unwanted_variation"
        if uv_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(uv_dir, args.allow_empty)
            uv_html = uv_dir / "unwanted_variation.html"
            if uv_html.exists():
                probs = probs + check_html(uv_html)
            total_problems += len(probs)
            rows.append(("(unwanted_variation)", "unwanted_variation", n_real, n_listed, probs))
        pd_dir = res / "peaks_de"
        if pd_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(pd_dir, args.allow_empty)
            total_problems += len(probs)
            rows.append(("(peaks_de)", "peaks_de", n_real, n_listed, probs))
        bd_dir = res / "bias_diagnostics"
        if bd_dir.exists():
            n_real, n_listed, probs, _ = check_step_dir(bd_dir, args.allow_empty)
            bd_html = bd_dir / "bias_diagnostics.html"
            if bd_html.exists():
                probs = probs + check_html(bd_html)
            total_problems += len(probs)
            rows.append(("(bias_diagnostics)", "bias_diagnostics", n_real, n_listed, probs))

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
