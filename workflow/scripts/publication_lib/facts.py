"""Fact collection from active manifests, config, plan and env lock."""

from __future__ import annotations

import csv
import re
from pathlib import Path

from analysis_plan import build_analysis_plan, validate_analysis_plan
from de_method_registry import (
    descriptive_keys as _descriptive_de_keys,
    get_method as _get_de_method,
    inferential_keys as _inferential_de_keys,
    method_specs as _de_method_specs,
)
from rtrans_core.io import read_json_or_none as _read_json

from .citations import CITATIONS, METHOD_CITATIONS, METHOD_PACKAGES
from .constants import PUBLICATION_SCHEMA_VERSION, PUBLICATION_STEP
from .helpers import (
    _as_list,
    _bool_str,
    _first_str,
    _is_missing_value,
    _parse_lock_dependencies,
    _rel,
    _resolve,
    _status_is_failed,
    _status_is_skipped,
)
from .software import _build_bibtex, _build_software_rows


def _manifest_de_method_presence(manifest):
    """Resolve declared DE methods from a modern_de manifest via the registry."""
    method_field = _first_str(manifest.get("method")).lower()
    files = _manifest_files(manifest)
    files_lower = [f.replace("\\", "/").lower() for f in files]
    descriptive_keys = _descriptive_de_keys()
    descriptive_key = descriptive_keys[0] if descriptive_keys else "two_sample_log2fc_only"
    descriptive_file = _get_de_method(descriptive_key)["output_file"]
    descriptive = method_field == descriptive_key.lower() or any(
        f.endswith(descriptive_file.lower()) for f in files_lower
    )
    de_methods_run = {x.lower() for x in _as_list(manifest.get("de_methods_run"))}
    deseq_specs = [s for s in _de_method_specs().values() if s.get("family") == "deseq2"]
    deseq_files = [s["output_file"].lower() for s in deseq_specs]
    has_deseq = (
        "deseq2" in de_methods_run
        or any(f.endswith(name) for name in deseq_files for f in files_lower)
        or any(f.endswith("de_deseq2.tsv") for f in files_lower)
        or isinstance(manifest.get("deseq2_shrinkage"), dict)
    )
    method_presence = {}
    for key in _inferential_de_keys():
        spec = _get_de_method(key)
        if spec.get("family") == "deseq2":
            continue
        token = str(spec.get("run_token") or spec.get("feature") or key).lower()
        fname = spec["output_file"].lower()
        method_presence[key] = bool(
            token in de_methods_run or any(f.endswith(fname) for f in files_lower)
        )
    if descriptive:
        has_deseq = False
        method_presence = {k: False for k in method_presence}
    return {
        "method_field": method_field,
        "files": files,
        "files_lower": files_lower,
        "descriptive_key": descriptive_key,
        "descriptive_file": descriptive_file,
        "descriptive": descriptive,
        "de_methods_run": de_methods_run,
        "deseq_files": deseq_files,
        "has_deseq": has_deseq,
        "method_presence": method_presence,
    }


def _model_predictors(model):
    """Predictor columns for a configured model (same intent as plan/R)."""
    if not isinstance(model, dict):
        return []
    preds = []
    contrast = model.get("contrast")
    if isinstance(contrast, dict):
        f = _first_str(contrast.get("factor"))
        if f:
            preds.append(f)
    elif isinstance(contrast, (list, tuple)) and len(contrast) >= 3:
        f = _first_str(contrast[0])
        if f:
            preds.append(f)
    formula = model.get("formula")
    if isinstance(formula, str) and formula.strip():
        f = formula.strip()
        if f.startswith("~"):
            f = f[1:].strip()
        tokens = [t.strip() for t in re.split(r"[+*:]+", f) if t.strip()]
        for tok in tokens:
            if "(" in tok or any(ch in tok for ch in "%^"):
                continue
            if re.fullmatch(r"[-+]?\d+(?:\.\d+)?", tok):
                continue
            if tok.startswith("`") and tok.endswith("`") and len(tok) >= 2:
                tok = tok[1:-1].strip()
            if tok and tok not in preds:
                preds.append(tok)
    if not preds:
        name = _first_str(model.get("name"))
        if "+" in name:
            preds = [p.strip() for p in name.split("+") if p.strip()]
        elif name:
            preds = [name]
    return preds


def _read_samples(root, config):
    cfg_path = _resolve(root, config.get("samples"))
    info = {
        "configured_path": _rel(cfg_path, root) if cfg_path else None,
        "abs_path": cfg_path,
        "available": False,
        "reason": None,
        "header": [],
        "metadata_columns": [],
        "rows": [],
        "sample_ids": [],
        "n_samples": 0,
        "error": None,
    }
    if cfg_path is None:
        info["reason"] = "samples path not configured"
        return info
    if not cfg_path.exists() or not cfg_path.is_file():
        info["reason"] = f"samples file not found: {_rel(cfg_path, root)}"
        return info
    try:
        with open(cfg_path, "r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            rows = list(reader)
    except Exception as exc:
        info["reason"] = f"cannot read samples file: {exc}"
        info["error"] = str(exc)
        return info
    if not rows:
        info["reason"] = "samples file is empty"
        return info
    header = [str(h).strip() for h in rows[0]]
    sample_idx = None
    for idx, name in enumerate(header):
        if name.lower() in ("sample names", "sample name", "sample_id", "sample"):
            sample_idx = idx
            break
    if sample_idx is None:
        info["reason"] = "samples table has no 'Sample names' column"
        info["header"] = header
        return info
    meta_cols = [h for i, h in enumerate(header) if i != sample_idx and h]
    data_rows = []
    sample_ids = []
    for row in rows[1:]:
        if len(row) <= sample_idx:
            continue
        sid = str(row[sample_idx]).strip()
        if not sid:
            continue
        values = {}
        for idx, col in enumerate(header):
            if idx == sample_idx or not col:
                continue
            values[col] = str(row[idx]).strip() if idx < len(row) else ""
        data_rows.append({"sample_id": sid, **values})
        sample_ids.append(sid)
    info.update(
        {
            "available": True,
            "header": header,
            "metadata_columns": meta_cols,
            "rows": data_rows,
            "sample_ids": sample_ids,
            "n_samples": len(sample_ids),
        }
    )
    return info


class _MaybeDict(dict):
    pass


def collect_facts(root, config, results_dir=None, plan=None):
    root = Path(root).resolve()
    config = config if isinstance(config, dict) else {}
    if results_dir is None:
        results_dir = config.get("results_dir", "results") or "results"
    results_abs = _resolve(root, results_dir)
    if plan is None:
        try:
            plan = build_analysis_plan(config, root, allow_unresolved_organism=True)
        except ValueError:
            plan = build_analysis_plan(config, root)
    validate_analysis_plan(plan)

    facts = {
        "schema_version": PUBLICATION_SCHEMA_VERSION,
        "root": root,
        "results_dir": _rel(results_abs, root),
        "results_abs": results_abs,
        "config": config,
        "plan": plan,
        "organism": plan.get("organism") or {},
        "steps": {},
        "models": [],
        "samples": _read_samples(root, config),
        "sample_groups": [],
        "methods": [],
        "descriptive": [],
        "skipped": [],
        "fallbacks": [],
        "warnings": [],
        "used_packages": {},
        "used_citations": set(),
        "annotation_resources": None,
        "annotation_coverage": None,
        "qc": None,
        "de_comparison": [],
        "enrichplot": [],
        "cross_model": None,
        "wgcna": None,
        "legacy": {},
        "reports": {"performed": False, "files": []},
        "run_manifest": {
            "path": _rel(results_abs / "run_manifest.json", root),
            "available": False,
            "data": None,
            "reason": None,
        },
        "env_lock": {
            "path": None,
            "available": False,
            "dependencies": [],
            "reason": None,
        },
        "thresholds": {},
        "resources": config.get("resources", {})
        if isinstance(config.get("resources"), dict)
        else {},
        "software": [],
        "references": [],
        "input_files": [],
    }

    # ---- plan steps / skip reasons -------------------------------------
    steps = plan.get("steps", {}) or {}
    for sid, st in steps.items():
        if sid == PUBLICATION_STEP:
            continue
        enabled = bool(st.get("enabled"))
        facts["steps"][sid] = {
            "enabled": enabled,
            "kind": st.get("kind"),
            "scope": st.get("scope"),
            "skip_reason": st.get("skip_reason"),
        }
        if not enabled:
            reason = st.get("skip_reason") or (plan.get("skip_reasons") or {}).get(sid) or {}
            if not isinstance(reason, dict):
                reason = {"code": "skipped", "detail": str(reason)}
            facts["skipped"].append(
                {
                    "category": "skipped",
                    "scope": "analysis_plan",
                    "model": "NA",
                    "step": sid,
                    "code": reason.get("code") or "skipped",
                    "status": reason.get("code") or "skipped",
                    "detail": reason.get("detail") or "",
                    "source": "analysis_plan.json",
                }
            )

    def add_fallback(code, detail, *, step="NA", model="NA", source="manifest", status="fallback"):
        key = (code, step, model, detail)
        existing = {(x["code"], x["step"], x["model"], x["detail"]) for x in facts["fallbacks"]}
        if key in existing:
            return
        facts["fallbacks"].append(
            {
                "category": "fallback",
                "scope": "analysis",
                "model": model or "NA",
                "step": step or "NA",
                "code": code,
                "status": status,
                "detail": detail or "",
                "source": source,
            }
        )

    def add_skip(
        code,
        detail,
        *,
        step="NA",
        model="NA",
        source="manifest",
        category="skipped",
        status="skipped",
    ):
        key = (code, step, model, detail)
        existing = {(x["code"], x["step"], x["model"], x["detail"]) for x in facts["skipped"]}
        if key in existing:
            return
        facts["skipped"].append(
            {
                "category": category,
                "scope": "analysis",
                "model": model or "NA",
                "step": step or "NA",
                "code": code,
                "status": status,
                "detail": detail or "",
                "source": source,
            }
        )

    def add_warning(code, detail, *, step="NA", model="NA", source="run_manifest"):
        key = (code, step, model, detail)
        existing = {(x["code"], x["step"], x["model"], x["detail"]) for x in facts["warnings"]}
        if key in existing:
            return
        facts["warnings"].append(
            {
                "category": "warning",
                "scope": "analysis",
                "model": model or "NA",
                "step": step or "NA",
                "code": code,
                "status": "warning",
                "detail": detail or "",
                "source": source,
            }
        )

    def use_package(name, runtime, role):
        if not name:
            return
        key = (str(name), str(runtime))
        cur = facts["used_packages"].setdefault(key, {"roles": []})
        if role and role not in cur["roles"]:
            cur["roles"].append(role)

    def use_citation(key):
        if key in CITATIONS:
            facts["used_citations"].add(key)

    def credit_method(method_key, runtime="R"):
        for cite_key in METHOD_CITATIONS.get(method_key, [method_key]):
            use_citation(cite_key)
        for pkg_name, pkg_runtime, pkg_role in METHOD_PACKAGES.get(method_key, []):
            use_package(pkg_name, runtime if runtime else pkg_runtime, pkg_role)

    # Base workflow citations / packages.  Python is used by this generator,
    # Snakemake by the workflow engine.
    use_citation("snakemake")
    use_citation("python")
    use_package("pyyaml", "Python", "workflow configuration")
    use_package("jsonschema", "Python", "configuration validation")
    use_package("snakemake", "Python", "workflow engine")

    # ---- environment lock ----------------------------------------------
    rm_opts = config.get("run_manifest") if isinstance(config.get("run_manifest"), dict) else {}
    env_rel = rm_opts.get("env_file", "workflow/envs/rtrans.yaml")
    env_path = _resolve(root, env_rel) or (root / "workflow" / "envs" / "rtrans.yaml")
    facts["env_lock"]["path"] = _rel(env_path, root)
    if env_path.exists() and env_path.is_file():
        try:
            deps = _parse_lock_dependencies(env_path.read_text(encoding="utf-8"))
            facts["env_lock"].update(
                {
                    "available": True,
                    "dependencies": deps,
                    "reason": None,
                }
            )
            facts["input_files"].append(env_path)
        except Exception as exc:
            facts["env_lock"]["reason"] = f"cannot read environment lock: {exc}"
    else:
        facts["env_lock"]["reason"] = f"environment lock not found: {facts['env_lock']['path']}"

    # ---- run manifest (fresh provenance snapshot, when enabled) --------
    rm_enabled = bool(steps.get("run_manifest", {}).get("enabled", True))
    rm_abs = results_abs / "run_manifest.json"
    if rm_enabled:
        if rm_abs.exists():
            data = _read_json(rm_abs)
            if isinstance(data, dict):
                facts["run_manifest"].update(
                    {
                        "available": True,
                        "data": data,
                        "reason": None,
                    }
                )
                facts["input_files"].append(rm_abs)
            else:
                facts["run_manifest"]["reason"] = "run_manifest.json is not valid JSON"
        else:
            facts["run_manifest"]["reason"] = "run_manifest.json not found"
    else:
        facts["run_manifest"]["reason"] = "steps.run_manifest is disabled"
    rm_data = facts["run_manifest"]["data"] or {}

    # Use run manifest fallbacks/warnings (deduplicated against manifest scan).
    if isinstance(rm_data.get("fallbacks"), list):
        for item in rm_data["fallbacks"]:
            if isinstance(item, dict):
                code = _first_str(item.get("code"), "run_manifest_fallback")
                step = _first_str(item.get("source") or item.get("step"), "NA")
                model = _first_str(item.get("model"), "NA")
                detail = _first_str(
                    item.get("message") or item.get("detail") or item.get("reason"), ""
                )
            else:
                code, step, model, detail = "run_manifest_fallback", "NA", "NA", str(item)
            add_fallback(code, detail, step=step, model=model, source="run_manifest.fallbacks")
    if isinstance(rm_data.get("warnings"), list):
        for item in rm_data["warnings"]:
            if isinstance(item, dict):
                code = _first_str(item.get("code"), "run_manifest_warning")
                step = _first_str(item.get("source") or item.get("step"), "NA")
                model = _first_str(item.get("model"), "NA")
                detail = _first_str(item.get("message") or item.get("detail"), "")
            else:
                code, step, model, detail = "run_manifest_warning", "NA", "NA", str(item)
            add_warning(code, detail, step=step, model=model, source="run_manifest.warnings")

    # ---- configuration public facts / thresholds ------------------------
    for key in ("qc", "de_comparison", "cross_model"):
        val = config.get(key)
        if isinstance(val, dict):
            facts["thresholds"][key] = dict(val)

    # ---- annotation resources manifest ---------------------------------
    organism = facts["organism"] or {}
    ann_path = None
    ann_from_plan = ((plan.get("resources") or {}).get("annotation") or {}).get("path")
    if ann_from_plan:
        ann_path = _resolve(root, ann_from_plan)
    elif organism.get("code"):
        ann_path = (
            root
            / "resources"
            / "annotation_cache"
            / str(organism["code"])
            / "annotation.manifest.json"
        )
    ann_enabled = bool(steps.get("annotation_resources", {}).get("enabled", False))
    if ann_enabled and ann_path is not None:
        facts["input_files"].append(ann_path)
        if ann_path.exists():
            ann_manifest = _read_json(ann_path)
            if isinstance(ann_manifest, dict):
                facts["annotation_resources"] = {
                    "path": _rel(ann_path, root),
                    "available": True,
                    "manifest": ann_manifest,
                }
                cols = ann_manifest.get("collections")
                if isinstance(cols, dict):
                    for cname in sorted(cols):
                        val = cols[cname]
                        st = val.get("status") if isinstance(val, dict) else val
                        if st is None:
                            continue
                        if not str(st).lower().startswith("ok"):
                            if "fallback" in str(st).lower():
                                add_fallback(
                                    f"annotation_collection_{cname}_fallback",
                                    f"annotation collection {cname}: {st}",
                                    step="annotation_resources",
                                    source=facts["annotation_resources"]["path"],
                                )
                            else:
                                cat = "skipped" if _status_is_skipped(st) else "unavailable"
                                add_skip(
                                    f"annotation_collection_{cname}",
                                    f"annotation collection {cname}: {st}",
                                    step="annotation_resources",
                                    source=facts["annotation_resources"]["path"],
                                    category=cat,
                                    status=str(st),
                                )
                _scan_generic_fallbacks(
                    ann_manifest,
                    "annotation_resources",
                    "NA",
                    facts["annotation_resources"]["path"],
                    add_fallback,
                )
            else:
                facts["annotation_resources"] = {
                    "path": _rel(ann_path, root),
                    "available": False,
                    "reason": "cannot parse annotation manifest",
                }
        else:
            facts["annotation_resources"] = {
                "path": _rel(ann_path, root),
                "available": False,
                "reason": "annotation manifest not found",
            }
    elif not ann_enabled:
        facts["annotation_resources"] = {
            "path": _rel(ann_path, root) if ann_path else None,
            "available": False,
            "reason": "annotation_resources step disabled/skipped",
        }
    else:
        facts["annotation_resources"] = {
            "path": None,
            "available": False,
            "reason": "annotation cache path unavailable",
        }

    # ---- samples/groups ------------------------------------------------
    samples = facts["samples"]
    models_cfg = plan.get("models") or config.get("models") or []
    if isinstance(models_cfg, list):
        for m in models_cfg:
            if isinstance(m, dict) and _first_str(m.get("slug")):
                facts["models"].append(
                    {
                        "name": _first_str(m.get("name"), _first_str(m.get("slug"))),
                        "slug": _first_str(m.get("slug")),
                        "config": m,
                    }
                )
    sample_lookup = {}
    if samples["available"]:
        for row in samples["rows"]:
            sample_lookup[row["sample_id"]] = row

    for model in facts["models"]:
        predictors = _model_predictors(model["config"])
        contrast = model["config"].get("contrast")
        c_num = c_den = c_factor = ""
        if isinstance(contrast, dict):
            c_factor = _first_str(contrast.get("factor"))
            c_num = _first_str(contrast.get("numerator"))
            c_den = _first_str(contrast.get("denominator"))
        elif isinstance(contrast, (list, tuple)) and len(contrast) >= 3:
            c_factor = _first_str(contrast[0])
            c_num = _first_str(contrast[1])
            c_den = _first_str(contrast[2])
        ref_levels = model["config"].get("reference_levels")
        if not isinstance(ref_levels, dict):
            ref_levels = {}
        if not predictors:
            facts["sample_groups"].append(
                {
                    "model": model["name"],
                    "slug": model["slug"],
                    "predictor": "NA",
                    "level": "NA",
                    "n_samples": "NA",
                    "n_missing": "NA",
                    "configured_reference_level": "not configured",
                    "is_reference": "not configured",
                    "contrast_numerator": c_num or "NA",
                    "contrast_denominator": c_den or "NA",
                    "status": "no_predictor_configured",
                    "detail": "model has no explicit or derived predictor",
                }
            )
            continue
        for pred in predictors:
            if not samples["available"]:
                facts["sample_groups"].append(
                    {
                        "model": model["name"],
                        "slug": model["slug"],
                        "predictor": pred,
                        "level": "NA",
                        "n_samples": "NA",
                        "n_missing": "NA",
                        "configured_reference_level": _first_str(
                            ref_levels.get(pred), "not configured"
                        ),
                        "is_reference": "not configured",
                        "contrast_numerator": c_num or "NA",
                        "contrast_denominator": c_den or "NA",
                        "status": "samples_not_available",
                        "detail": samples.get("reason") or "",
                    }
                )
                continue
            if pred not in samples["metadata_columns"] and not any(
                pred in row for row in samples["rows"]
            ):
                facts["sample_groups"].append(
                    {
                        "model": model["name"],
                        "slug": model["slug"],
                        "predictor": pred,
                        "level": "NA",
                        "n_samples": "NA",
                        "n_missing": "NA",
                        "configured_reference_level": _first_str(
                            ref_levels.get(pred), "not configured"
                        ),
                        "is_reference": "not configured",
                        "contrast_numerator": c_num or "NA",
                        "contrast_denominator": c_den or "NA",
                        "status": "predictor_not_in_samples",
                        "detail": f"column {pred!r} not found in sample table",
                    }
                )
                continue
            vals = [row.get(pred, "") for row in samples["rows"]]
            missing = sum(1 for v in vals if _is_missing_value(v))
            counts = {}
            for v in vals:
                if _is_missing_value(v):
                    continue
                key = str(v).strip()
                counts[key] = counts.get(key, 0) + 1
            configured_ref = _first_str(ref_levels.get(pred), "not configured")
            if not counts:
                facts["sample_groups"].append(
                    {
                        "model": model["name"],
                        "slug": model["slug"],
                        "predictor": pred,
                        "level": "NA",
                        "n_samples": "NA",
                        "n_missing": missing,
                        "configured_reference_level": configured_ref,
                        "is_reference": "not configured",
                        "contrast_numerator": c_num if pred == c_factor else "NA",
                        "contrast_denominator": c_den if pred == c_factor else "NA",
                        "status": "all_missing",
                        "detail": "no non-missing values for predictor",
                    }
                )
                continue
            for level in sorted(counts):
                is_ref = "not configured"
                if configured_ref != "not configured":
                    is_ref = "yes" if level == configured_ref else "no"
                facts["sample_groups"].append(
                    {
                        "model": model["name"],
                        "slug": model["slug"],
                        "predictor": pred,
                        "level": level,
                        "n_samples": counts[level],
                        "n_missing": missing,
                        "configured_reference_level": configured_ref,
                        "is_reference": is_ref,
                        "contrast_numerator": c_num if pred == c_factor else "NA",
                        "contrast_denominator": c_den if pred == c_factor else "NA",
                        "status": "ok",
                        "detail": "",
                    }
                )

    # ---- model manifests ------------------------------------------------
    model_manifests = (plan.get("expected_outputs") or {}).get("model_manifests") or {}
    modern_enabled = bool(steps.get("modern_de", {}).get("enabled", False))
    de_comp_enabled = bool(steps.get("de_comparison", {}).get("enabled", False))
    enrichplot_enabled = bool(steps.get("enrichplot_viz", {}).get("enabled", False))
    legacy_de_enabled = bool(steps.get("de", {}).get("enabled", False))

    enriched_models = []
    for model in facts["models"]:
        slug = model["slug"]
        model_info = {
            **model,
            "modern": None,
            "modern_status": "not_checked",
            "performed": False,
            "descriptive": False,
            "de_methods": [],
            "de_comparison": None,
            "enrichplot": None,
            "n_samples_used": None,
            "effect_description": "",
            "design_formula_used": "",
            "design_formula_display": "",
            "coefficient": "",
            "contrast": "",
            "reference_levels": None,
        }
        model_map = model_manifests.get(slug) or {}
        if modern_enabled:
            rel = model_map.get("modern") or f"models/{slug}/modern/modern_de.manifest.json"
            mp = results_abs / rel
            if mp.exists():
                facts["input_files"].append(mp)
            manifest = _read_json(mp)
            if not isinstance(manifest, dict):
                model_info["modern_status"] = "missing_manifest"
                add_skip(
                    "modern_manifest_missing",
                    f"modern_de manifest missing or unreadable: {rel}",
                    step="modern_de",
                    model=slug,
                    source=rel,
                    category="unavailable",
                    status="missing",
                )
            else:
                model_info["modern"] = {
                    "path": rel,
                    "manifest": manifest,
                }
                m_status = manifest.get("status")
                model_info["n_samples_used"] = manifest.get("n_samples_used")
                model_info["effect_description"] = _first_str(manifest.get("effect_description"))
                model_info["design_formula_used"] = _first_str(manifest.get("design_formula_used"))
                model_info["design_formula_display"] = _first_str(manifest.get("design_formula"))
                model_info["coefficient"] = _first_str(manifest.get("coefficient"))
                model_info["contrast"] = manifest.get("contrast")
                model_info["reference_levels"] = manifest.get("reference_levels")
                presence = _manifest_de_method_presence(manifest)
                files = presence["files"]
                files_lower = presence["files_lower"]
                descriptive_file = presence["descriptive_file"]
                descriptive = presence["descriptive"]
                has_deseq = presence["has_deseq"]
                method_presence = presence["method_presence"]
                deseq_files = presence["deseq_files"]
                # Presence is only credited if actually listed in the manifest
                # files/de_methods_run (never just configured).
                if descriptive:
                    # Never credit inferential methods in two-sample mode.
                    model_info["descriptive"] = True
                    groups = manifest.get("two_sample_groups")
                    if isinstance(groups, dict):
                        group_txt = "%s vs %s" % (
                            _first_str(groups.get("numerator"), "numerator_not_recorded"),
                            _first_str(groups.get("denominator"), "denominator_not_recorded"),
                        )
                    else:
                        group_txt = "groups not recorded"
                    model_info["descriptive_detail"] = {
                        "groups": group_txt,
                        "effect_description": model_info["effect_description"],
                        "n_samples_used": manifest.get("n_samples_used"),
                        "output_file": next(
                            (
                                f
                                for f in files
                                if f.replace("\\", "/").lower().endswith(descriptive_file.lower())
                            ),
                            descriptive_file,
                        ),
                        "collections": _collections_from_manifest(manifest),
                    }
                    facts["descriptive"].append(
                        {
                            "slug": slug,
                            "name": model["name"],
                            **model_info["descriptive_detail"],
                        }
                    )
                    add_skip(
                        "descriptive_two_sample_model",
                        f"model {slug} used descriptive two-sample log2FC-only mode "
                        f"({group_txt}); no inferential p-values were computed",
                        step="modern_de",
                        model=slug,
                        source=rel,
                        category="descriptive",
                        status="descriptive",
                    )
                if _status_is_skipped(m_status) or _status_is_failed(m_status):
                    add_skip(
                        "modern_de_manifest_status",
                        f"modern_de manifest status: {m_status}",
                        step="modern_de",
                        model=slug,
                        source=rel,
                        category="unavailable" if _status_is_failed(m_status) else "skipped",
                        status=str(m_status),
                    )
                    model_info["modern_status"] = str(m_status)
                elif not descriptive or any(
                    f.startswith("plots/") or f.startswith("plots\\") for f in files
                ):
                    model_info["modern_status"] = str(m_status) if m_status else "ok"

                # DESeq2 shrinkage / fallback
                if has_deseq:
                    shrink = manifest.get("deseq2_shrinkage")
                    output_file = _first_str(manifest.get("deseq2_output_file"))
                    if not output_file:
                        for cand in deseq_files:
                            if any(f.lower().endswith(cand) for f in files_lower):
                                output_file = cand
                                break
                    applied_apeglm = False
                    is_fallback = False
                    shrink_label = ""
                    shrink_reason = ""
                    actual = ""
                    if isinstance(shrink, dict):
                        applied = bool(shrink.get("applied"))
                        fallback_flag = bool(shrink.get("fallback"))
                        actual = _first_str(shrink.get("actual") or shrink.get("estimate"))
                        method_label = _first_str(shrink.get("method_label"))
                        shrink_reason = _first_str(shrink.get("reason"))
                        applied_apeglm = (
                            applied
                            and not fallback_flag
                            and ("apeglm" in actual.lower() or "apeglm" in method_label.lower())
                        )
                        is_fallback = fallback_flag or (not applied)
                        shrink_label = method_label
                    elif deseq_files and any(f.endswith(deseq_files[0]) for f in files_lower):
                        applied_apeglm = True
                        actual = "apeglm"
                    elif len(deseq_files) > 1 and any(
                        f.endswith(deseq_files[1]) for f in files_lower
                    ):
                        is_fallback = True
                        actual = "MLE"
                    method_key = "deseq2_apeglm" if applied_apeglm else "deseq2_mle"
                    label = (
                        _get_de_method("deseq2_apeglm")["label"]
                        if applied_apeglm
                        else (shrink_label or _get_de_method("deseq2_mle")["label"])
                    )
                    entry = {
                        "model": model["name"],
                        "slug": slug,
                        "method_key": method_key,
                        "method_label": label,
                        "role": "inferential",
                        "status": "fallback" if is_fallback else "ok",
                        "shrinkage_applied": _bool_str(applied_apeglm),
                        "fallback": _bool_str(is_fallback),
                        "output_file": output_file or "NA",
                        "detail": shrink_reason if is_fallback else "",
                        "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method("deseq2")
                    if applied_apeglm:
                        credit_method("apeglm")
                    if is_fallback:
                        add_fallback(
                            "deseq2_shrinkage_mle",
                            "DESeq2 could not apply apeglm LFC shrinkage"
                            + (f": {shrink_reason}" if shrink_reason else "")
                            + "; unshrunken MLE log2FoldChange was used"
                            + (f" ({output_file})" if output_file else ""),
                            step="modern_de",
                            model=slug,
                            source=rel,
                        )
                for method_key, present in method_presence.items():
                    if not present:
                        continue
                    spec = _get_de_method(method_key)
                    entry = {
                        "model": model["name"],
                        "slug": slug,
                        "method_key": method_key,
                        "method_label": spec["label"],
                        "role": "inferential",
                        "status": "ok",
                        "shrinkage_applied": "true" if spec.get("is_shrunken") else "false",
                        "fallback": "false",
                        "output_file": spec["output_file"],
                        "detail": "",
                        "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method(str(spec.get("family") or method_key))

                # Gene-set outputs (only actually present files/statuses)
                collections = _collections_from_manifest(manifest)
                for coll in collections:
                    st = _first_str(coll.get("status"))
                    if st and not st.lower().startswith("ok"):
                        if "fallback" in st.lower():
                            add_fallback(
                                "geneset_collection_fallback",
                                f"{coll.get('analysis') or 'geneset'} collection "
                                f"{coll.get('collection') or '?'}: {st}",
                                step="modern_de",
                                model=slug,
                                source=rel,
                            )
                        else:
                            cat = "skipped" if _status_is_skipped(st) else "unavailable"
                            add_skip(
                                "geneset_collection_status",
                                f"{coll.get('analysis') or 'geneset'} collection "
                                f"{coll.get('collection') or '?'}: {st}",
                                step="modern_de",
                                model=slug,
                                source=rel,
                                category=cat,
                                status=st,
                            )
                fgsea_files = [f for f in files if re.match(r"^fgsea_.*\.tsv$", f, re.I)]
                gsva_files = [f for f in files if re.match(r"^gsva_.*\.tsv$", f, re.I)]
                ssgsea_files = [f for f in files if re.match(r"^ssgsea_.*\.tsv$", f, re.I)]
                fgsea_ok = [
                    c
                    for c in collections
                    if _first_str(c.get("analysis")).lower() == "fgsea"
                    and _first_str(c.get("status")).lower().startswith("ok")
                ]
                gsva_ok = [
                    c
                    for c in collections
                    if _first_str(c.get("analysis")).lower() == "gsva"
                    and _first_str(c.get("status")).lower().startswith("ok")
                ]
                correlation_methods = ("camera", "fry", "roast")
                ora_methods = ("kegga", "goana")
                corr_files = {
                    m: [f for f in files if re.match(rf"^{m}_.*\.tsv$", f, re.I)]
                    for m in correlation_methods + ora_methods
                }
                corr_ok = {
                    m: [
                        c
                        for c in collections
                        if _first_str(c.get("analysis")).lower() == m
                        and _first_str(c.get("status")).lower().startswith("ok")
                    ]
                    for m in correlation_methods + ora_methods
                }
                if descriptive:
                    # Two-sample log2FC-only mode skips gene-set analyses;
                    # never credit them even if stale files/collections exist.
                    fgsea_files, gsva_files, ssgsea_files = [], [], []
                    fgsea_ok, gsva_ok = [], []
                    corr_files = {m: [] for m in corr_files}
                    corr_ok = {m: [] for m in corr_ok}
                if fgsea_files or fgsea_ok:
                    entry = {
                        "model": model["name"],
                        "slug": slug,
                        "method_key": "fgsea",
                        "method_label": "fgsea",
                        "role": "gene_set_enrichment",
                        "status": "ok",
                        "shrinkage_applied": "false",
                        "fallback": "false",
                        "output_file": "; ".join(fgsea_files)
                        if fgsea_files
                        else "declared_in_manifest_collections",
                        "detail": f"collections_ok={len(fgsea_ok)}" if fgsea_ok else "",
                        "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method("fgsea")
                if gsva_files or gsva_ok:
                    entry = {
                        "model": model["name"],
                        "slug": slug,
                        "method_key": "gsva",
                        "method_label": "GSVA",
                        "role": "gene_set_variation",
                        "status": "ok",
                        "shrinkage_applied": "false",
                        "fallback": "false",
                        "output_file": "; ".join(gsva_files)
                        if gsva_files
                        else "declared_in_manifest_collections",
                        "detail": f"collections_ok={len(gsva_ok)}" if gsva_ok else "",
                        "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method("gsva")
                if ssgsea_files:
                    model_info.setdefault("ssgsea_files", ssgsea_files)
                    entry = {
                        "model": model["name"],
                        "slug": slug,
                        "method_key": "ssgsea",
                        "method_label": "ssGSEA",
                        "role": "gene_set_variation",
                        "status": "ok",
                        "shrinkage_applied": "false",
                        "fallback": "false",
                        "output_file": "; ".join(ssgsea_files),
                        "detail": "",
                        "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method("gsva")
                for method_key in correlation_methods + ora_methods:
                    method_files = corr_files.get(method_key) or []
                    method_ok = corr_ok.get(method_key) or []
                    if not method_files and not method_ok:
                        continue
                    role = (
                        "gene_set_enrichment_correlation_aware"
                        if method_key in correlation_methods
                        else "gene_set_ora"
                    )
                    entry = {
                        "model": model["name"],
                        "slug": slug,
                        "method_key": method_key,
                        "method_label": method_key,
                        "role": role,
                        "status": "ok",
                        "shrinkage_applied": "false",
                        "fallback": "false",
                        "output_file": "; ".join(method_files)
                        if method_files
                        else "declared_in_manifest_collections",
                        "detail": f"collections_ok={len(method_ok)}" if method_ok else "",
                        "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method("limma")
                    if method_key == "goana":
                        use_package("GO.db", "R", "GO annotation database")
                        use_package("AnnotationDbi", "R", "GO/OrgDb annotation")
                        settings = manifest.get("geneset_settings")
                        if isinstance(settings, dict):
                            go_settings = settings.get("goana")
                            if isinstance(go_settings, dict):
                                org_pkg = _first_str(go_settings.get("orgdb_package"))
                                if org_pkg:
                                    use_package(org_pkg, "R", "organism OrgDb annotation")
                if any(f.startswith("plots/") or f.startswith("plots\\") for f in files):
                    use_package("ggplot2", "R", "diagnostic plots")
                cv = manifest.get("counts_validation")
                if isinstance(cv, dict):
                    frac = cv.get("fractional_counts")
                    if (
                        isinstance(frac, dict)
                        and int(frac.get("n_values") or frac.get("n_affected") or 0) > 0
                    ):
                        add_warning(
                            "fractional_counts",
                            f"model {slug}: fractional counts policy={frac.get('policy')}, "
                            f"n_values={frac.get('n_values')}",
                            step="modern_de",
                            model=slug,
                            source=rel,
                        )
                cache_info = manifest.get("counts_cache")
                if (
                    isinstance(cache_info, dict)
                    and _first_str(cache_info.get("status")).lower() == "fallback"
                ):
                    add_fallback(
                        "counts_cache_fallback",
                        f"model {slug}: validated counts cache fallback: "
                        f"{_first_str(cache_info.get('reason'), 'reason not recorded')}",
                        step="modern_de",
                        model=slug,
                        source=rel,
                    )
                if cache_info is not None and isinstance(cache_info, dict):
                    model_info["counts_cache"] = cache_info
                if isinstance(manifest.get("legacy_cpm_alignment"), (dict, str)) and manifest.get(
                    "legacy_cpm_alignment"
                ):
                    add_warning(
                        "legacy_cpm_alignment",
                        f"model {slug}: legacy Prepare CPMs.tsv aligned with raw counts",
                        step="modern_de",
                        model=slug,
                        source=rel,
                    )
                _scan_generic_fallbacks(
                    manifest,
                    "modern_de",
                    slug,
                    rel,
                    add_fallback,
                )
                # Gene-set collection statuses for skipped collections
                # were added above from manifest collections.
                has_any_inferential = bool(has_deseq or any(method_presence.values()))
                if not descriptive and not has_any_inferential:
                    if _first_str(manifest.get("features")) or manifest.get("features"):
                        add_skip(
                            "no_de_method_outputs",
                            f"model {slug}: no DE method output tables listed in manifest",
                            step="modern_de",
                            model=slug,
                            source=rel,
                            category="unavailable",
                            status="no_outputs",
                        )
                model_info["performed"] = bool(not descriptive and has_any_inferential)
        else:
            reason = (plan.get("skip_reasons") or {}).get("modern_de") or {}
            model_info["modern_status"] = "skipped"
            # Plan skip for modern_de already recorded; no model methods credited.

        # Legacy DE manifest (only if enabled)
        if legacy_de_enabled:
            rel = model_map.get("de") or f"models/{slug}/de/de.manifest.json"
            mp = results_abs / rel
            if mp.exists():
                facts["input_files"].append(mp)
            manifest = _read_json(mp)
            if isinstance(manifest, dict):
                st = _first_str(manifest.get("status"))
                files = _manifest_files(manifest)
                performed = (
                    not _status_is_skipped(st)
                    and not _status_is_failed(st)
                    and (bool(files) or "de_results.tsv" in files)
                )
                if performed:
                    pkg = _first_str(manifest.get("de_package"), "").lower()
                    main_test = _first_str(manifest.get("main_test"), "")
                    method_key = ""
                    if "deseq" in pkg:
                        method_key = "deseq2"
                    elif "edger" in pkg:
                        method_key = "edger"
                    elif "limma" in pkg:
                        method_key = "limma"
                    if method_key:
                        credit_method(method_key)
                    facts["legacy"].setdefault("de", []).append(
                        {
                            "model": model["name"],
                            "slug": slug,
                            "de_package": _first_str(manifest.get("de_package"), "not recorded"),
                            "main_test": main_test or "not recorded",
                            "analysis_name": _first_str(manifest.get("analysis_name"), ""),
                            "output_files": "; ".join(files) if files else "NA",
                        }
                    )
                    model_info["legacy_de"] = facts["legacy"]["de"][-1]
                else:
                    add_skip(
                        "legacy_de_manifest_status",
                        f"legacy de manifest status={st or 'empty'}",
                        step="de",
                        model=slug,
                        source=rel,
                        category="skipped",
                        status=st or "empty",
                    )
            elif mp.exists() is False:
                add_skip(
                    "legacy_de_manifest_missing",
                    f"legacy de manifest missing: {rel}",
                    step="de",
                    model=slug,
                    source=rel,
                    category="unavailable",
                    status="missing",
                )

        # de_comparison manifest per model
        if de_comp_enabled:
            rel = (
                model_map.get("de_comparison")
                or f"models/{slug}/de_comparison/de_comparison.manifest.json"
            )
            mp = results_abs / rel
            if mp.exists():
                facts["input_files"].append(mp)
            manifest = _read_json(mp)
            if isinstance(manifest, dict):
                st_txt = _first_str(manifest.get("status"))
                st_code = _first_str(manifest.get("status_code"))
                performed = bool(manifest.get("comparison_performed")) and not (
                    _status_is_skipped(st_code) or _status_is_failed(st_code)
                )
                entry = {
                    "slug": slug,
                    "model": model["name"],
                    "path": rel,
                    "status": st_txt or st_code or "not recorded",
                    "status_code": st_code or "not recorded",
                    "comparison_performed": _bool_str(manifest.get("comparison_performed")),
                    "usable_methods": "; ".join(_as_list(manifest.get("usable_methods"))) or "NA",
                    "missing_methods": "; ".join(_as_list(manifest.get("missing_methods"))) or "NA",
                    "n_methods_usable": manifest.get("n_methods_usable"),
                    "n_methods_candidates": manifest.get("n_methods_candidates"),
                    "thresholds": manifest.get("thresholds"),
                    "effect_description": _first_str(manifest.get("effect_description")),
                    "detail": _first_str(manifest.get("status_reason")),
                }
                facts["de_comparison"].append(entry)
                model_info["de_comparison"] = entry
                if not performed:
                    add_skip(
                        "de_comparison_not_performed",
                        f"model {slug}: de_comparison not performed ({st_txt or st_code})",
                        step="de_comparison",
                        model=slug,
                        source=rel,
                        category="skipped"
                        if _status_is_skipped(st_code or st_txt)
                        else "unavailable",
                        status=st_code or st_txt or "not_performed",
                    )
                _scan_generic_fallbacks(manifest, "de_comparison", slug, rel, add_fallback)
            elif mp.exists() is False:
                add_skip(
                    "de_comparison_manifest_missing",
                    f"de_comparison manifest missing: {rel}",
                    step="de_comparison",
                    model=slug,
                    source=rel,
                    category="unavailable",
                    status="missing",
                )
        else:
            # plan skip already recorded for de_comparison globally
            pass

        # enrichplot manifest per model
        if enrichplot_enabled:
            rel = (
                model_map.get("enrichplot") or f"models/{slug}/enrichplot/enrichplot.manifest.json"
            )
            mp = results_abs / rel
            if mp.exists():
                facts["input_files"].append(mp)
            manifest = _read_json(mp)
            if isinstance(manifest, dict):
                st = _first_str(manifest.get("status"))
                files = _manifest_files(manifest)
                skip_reason = _first_str(manifest.get("skip_reason"))
                performed = not _status_is_skipped(st) and not _status_is_failed(st) and bool(files)
                entry = {
                    "slug": slug,
                    "model": model["name"],
                    "path": rel,
                    "status": st or "not recorded",
                    "skip_reason": skip_reason,
                    "de_method_key": _first_str(manifest.get("de_method_key")),
                    "de_method": _first_str(manifest.get("de_method")),
                    "gene_sets": "; ".join(_as_list(manifest.get("gene_sets"))) or "NA",
                    "padj_cutoff": manifest.get("padj_cutoff"),
                    "lfc_cutoff": manifest.get("lfc_cutoff"),
                    "min_ora_genes": manifest.get("min_ora_genes"),
                    "n_significant_strict": manifest.get("n_significant_strict"),
                    "ora": manifest.get("ora"),
                    "gsea_status": _first_str(manifest.get("gsea_status")),
                    "fgsea_used": _as_list(manifest.get("fgsea_used")),
                    "files": files,
                }
                facts["enrichplot"].append(entry)
                model_info["enrichplot"] = entry
                if performed:
                    credit_method("clusterprofiler")
                    use_package("enrichplot", "R", "enrichment visualization")
                    ora = manifest.get("ora")
                    ora_rows = _records(ora)
                    for row in ora_rows:
                        st_ora = _first_str(row.get("status"))
                        db = _first_str(row.get("database")).lower()
                        if st_ora and not st_ora.lower().startswith("ok"):
                            cat = "skipped" if _status_is_skipped(st_ora) else "unavailable"
                            add_skip(
                                "ora_status",
                                f"model {slug}: ORA {row.get('database')}: {st_ora}",
                                step="enrichplot_viz",
                                model=slug,
                                source=rel,
                                category=cat,
                                status=st_ora,
                            )
                            continue
                        if db and "reactome" in db:
                            credit_method("reactomepa")
                        if db and any(x in db for x in ("do", "dose", "disgenet", "disease")):
                            credit_method("dose")
                else:
                    add_skip(
                        "enrichplot_not_performed",
                        f"model {slug}: enrichplot status={st or 'no files'}"
                        + (f" ({skip_reason})" if skip_reason else ""),
                        step="enrichplot_viz",
                        model=slug,
                        source=rel,
                        category="skipped" if _status_is_skipped(st) else "unavailable",
                        status=st or "not_performed",
                    )
                _scan_generic_fallbacks(manifest, "enrichplot_viz", slug, rel, add_fallback)
            elif mp.exists() is False:
                add_skip(
                    "enrichplot_manifest_missing",
                    f"enrichplot manifest missing: {rel}",
                    step="enrichplot_viz",
                    model=slug,
                    source=rel,
                    category="unavailable",
                    status="missing",
                )
        enriched_models.append(model_info)
    facts["models"] = enriched_models

    # ---- global step manifests (only when enabled; never stale disabled) -
    # QC
    if steps.get("qc", {}).get("enabled"):
        qp = results_abs / "qc" / "qc.manifest.json"
        if qp.exists():
            facts["input_files"].append(qp)
            qm = _read_json(qp)
            if isinstance(qm, dict):
                q_status = _first_str(qm.get("status"))
                performed = not (_status_is_skipped(q_status) or _status_is_failed(q_status))
                facts["qc"] = {
                    "path": _rel(qp, root),
                    "available": True,
                    "performed": performed,
                    "manifest": qm,
                }
                if not performed:
                    add_skip(
                        "qc_manifest_status",
                        f"QC manifest status: {q_status}",
                        step="qc",
                        source=_rel(qp, root),
                        category="skipped",
                        status=q_status,
                    )
                if isinstance(qm.get("thresholds"), dict):
                    facts["thresholds"]["qc_manifest"] = qm["thresholds"]
                if (
                    isinstance(qm.get("counts_cache"), dict)
                    and _first_str(qm["counts_cache"].get("status")).lower() == "fallback"
                ):
                    add_fallback(
                        "counts_cache_fallback",
                        f"QC validated counts cache fallback: "
                        f"{_first_str(qm['counts_cache'].get('reason'), 'reason not recorded')}",
                        step="qc",
                        source=_rel(qp, root),
                    )
                _scan_generic_fallbacks(qm, "qc", "NA", _rel(qp, root), add_fallback)
            else:
                facts["qc"] = {
                    "path": _rel(qp, root),
                    "available": False,
                    "performed": False,
                    "reason": "unreadable QC manifest",
                }
        else:
            facts["qc"] = {
                "path": _rel(qp, root),
                "available": False,
                "performed": False,
                "reason": "QC manifest missing",
            }
            add_skip(
                "qc_manifest_missing",
                f"QC manifest missing: {_rel(qp, root)}",
                step="qc",
                source=_rel(qp, root),
                category="unavailable",
                status="missing",
            )
    else:
        facts["qc"] = {
            "available": False,
            "performed": False,
            "reason": "steps.qc disabled/skipped",
        }

    # annotation coverage
    if steps.get("annotation_coverage", {}).get("enabled"):
        cp = results_abs / "annotation_coverage" / "annotation_coverage.manifest.json"
        if cp.exists():
            facts["input_files"].append(cp)
            cm = _read_json(cp)
            if isinstance(cm, dict):
                c_status = _first_str(cm.get("status"))
                performed = not (_status_is_skipped(c_status) or _status_is_failed(c_status))
                facts["annotation_coverage"] = {
                    "path": _rel(cp, root),
                    "available": True,
                    "performed": performed,
                    "manifest": cm,
                }
                if not performed:
                    add_skip(
                        "annotation_coverage_status",
                        f"annotation_coverage status={c_status or 'not recorded'}",
                        step="annotation_coverage",
                        source=_rel(cp, root),
                        category="unavailable",
                        status=c_status or "not_performed",
                    )
                unav = _as_list(cm.get("unavailable_sources"))
                for item in unav:
                    add_skip(
                        "annotation_source_unavailable",
                        f"annotation coverage source/collection unavailable: {item}",
                        step="annotation_coverage",
                        source=_rel(cp, root),
                        category="unavailable",
                        status="unavailable",
                    )
                _scan_generic_fallbacks(
                    cm, "annotation_coverage", "NA", _rel(cp, root), add_fallback
                )
            else:
                facts["annotation_coverage"] = {
                    "path": _rel(cp, root),
                    "available": False,
                    "performed": False,
                    "reason": "unreadable manifest",
                }
        else:
            facts["annotation_coverage"] = {
                "path": _rel(cp, root),
                "available": False,
                "performed": False,
                "reason": "manifest missing",
            }
            add_skip(
                "annotation_coverage_manifest_missing",
                f"annotation_coverage manifest missing: {_rel(cp, root)}",
                step="annotation_coverage",
                source=_rel(cp, root),
                category="unavailable",
                status="missing",
            )
    else:
        facts["annotation_coverage"] = {
            "available": False,
            "performed": False,
            "reason": "steps.annotation_coverage disabled/skipped",
        }

    # cross_model
    if steps.get("cross_model", {}).get("enabled"):
        xp = results_abs / "cross_model" / "cross_model.manifest.json"
        if xp.exists():
            facts["input_files"].append(xp)
            xm = _read_json(xp)
            if isinstance(xm, dict):
                x_status = _first_str(xm.get("status"))
                performed = not (_status_is_skipped(x_status) or _status_is_failed(x_status))
                facts["cross_model"] = {
                    "path": _rel(xp, root),
                    "available": True,
                    "performed": performed,
                    "manifest": xm,
                }
                if not performed:
                    add_skip(
                        "cross_model_status",
                        f"cross_model status={x_status or 'not recorded'}",
                        step="cross_model",
                        source=_rel(xp, root),
                        category="skipped" if _status_is_skipped(x_status) else "unavailable",
                        status=x_status or "not_performed",
                    )
                _scan_generic_fallbacks(xm, "cross_model", "NA", _rel(xp, root), add_fallback)
            else:
                facts["cross_model"] = {
                    "path": _rel(xp, root),
                    "available": False,
                    "performed": False,
                    "reason": "unreadable manifest",
                }
        else:
            facts["cross_model"] = {
                "path": _rel(xp, root),
                "available": False,
                "performed": False,
                "reason": "manifest missing",
            }
            add_skip(
                "cross_model_manifest_missing",
                f"cross_model manifest missing: {_rel(xp, root)}",
                step="cross_model",
                source=_rel(xp, root),
                category="unavailable",
                status="missing",
            )
    else:
        facts["cross_model"] = {
            "available": False,
            "performed": False,
            "reason": "steps.cross_model disabled/skipped",
        }

    # wgcna
    if steps.get("wgcna", {}).get("enabled"):
        wp = results_abs / "wgcna" / "wgcna.manifest.json"
        if wp.exists():
            facts["input_files"].append(wp)
            wm = _read_json(wp)
            if isinstance(wm, dict):
                w_status = _first_str(wm.get("status"))
                files = _manifest_files(wm)
                performed = (
                    not _status_is_skipped(w_status)
                    and not _status_is_failed(w_status)
                    and bool(files)
                )
                facts["wgcna"] = {
                    "path": _rel(wp, root),
                    "available": True,
                    "performed": performed,
                    "manifest": wm,
                }
                if performed:
                    credit_method("wgcna")
                else:
                    add_skip(
                        "wgcna_not_performed",
                        f"wgcna status={w_status or 'no files'}"
                        + (f" ({_first_str(wm.get('reason'))})" if wm.get("reason") else ""),
                        step="wgcna",
                        source=_rel(wp, root),
                        category="skipped" if _status_is_skipped(w_status) else "unavailable",
                        status=w_status or "not_performed",
                    )
                if (
                    isinstance(wm.get("counts_cache"), dict)
                    and _first_str(wm["counts_cache"].get("status")).lower() == "fallback"
                ):
                    add_fallback(
                        "counts_cache_fallback",
                        f"WGCNA validated counts cache fallback: "
                        f"{_first_str(wm['counts_cache'].get('reason'), 'reason not recorded')}",
                        step="wgcna",
                        source=_rel(wp, root),
                    )
                _scan_generic_fallbacks(wm, "wgcna", "NA", _rel(wp, root), add_fallback)
            else:
                facts["wgcna"] = {
                    "path": _rel(wp, root),
                    "available": False,
                    "performed": False,
                    "reason": "unreadable manifest",
                }
        else:
            facts["wgcna"] = {
                "path": _rel(wp, root),
                "available": False,
                "performed": False,
                "reason": "manifest missing",
            }
            add_skip(
                "wgcna_manifest_missing",
                f"wgcna manifest missing: {_rel(wp, root)}",
                step="wgcna",
                source=_rel(wp, root),
                category="unavailable",
                status="missing",
            )
    else:
        facts["wgcna"] = {
            "available": False,
            "performed": False,
            "reason": "steps.wgcna disabled/skipped",
        }

    # Other legacy global/per-model steps (only if enabled & manifest exists)
    legacy_global = ["prepare", "summaries"]
    for sid in legacy_global:
        if not steps.get(sid, {}).get("enabled"):
            continue
        rel = "prepare.manifest.json" if sid == "prepare" else "summaries/summaries.manifest.json"
        mp = results_abs / rel
        if not mp.exists():
            add_skip(
                f"{sid}_manifest_missing",
                f"{sid} manifest missing: {rel}",
                step=sid,
                source=rel,
                category="unavailable",
                status="missing",
            )
            continue
        facts["input_files"].append(mp)
        m = _read_json(mp)
        if not isinstance(m, dict):
            add_skip(
                f"{sid}_manifest_unreadable",
                f"{sid} manifest unreadable: {rel}",
                step=sid,
                source=rel,
                category="unavailable",
                status="unreadable",
            )
            continue
        st = _first_str(m.get("status"))
        files = _manifest_files(m)
        performed = (
            not _status_is_skipped(st)
            and not _status_is_failed(st)
            and bool(files or sid == "prepare")
        )
        facts["legacy"][sid] = {
            "path": rel,
            "performed": performed,
            "status": st or "ok",
            "manifest": m,
        }
        if not performed:
            add_skip(
                f"{sid}_status",
                f"{sid} status={st or 'empty'}",
                step=sid,
                source=rel,
                category="skipped",
                status=st or "empty",
            )
        _scan_generic_fallbacks(m, sid, "NA", rel, add_fallback)

    for m in facts["models"]:
        slug = m["slug"]
        model_map = model_manifests.get(slug) or {}
        for sid in ("heatmaps", "indetails", "kegg_viz"):
            if not steps.get(sid, {}).get("enabled"):
                continue
            rel = model_map.get(sid) or f"models/{slug}/{sid}/{sid}.manifest.json"
            mp = results_abs / rel
            if not mp.exists():
                add_skip(
                    f"{sid}_manifest_missing",
                    f"{sid} manifest missing: {rel}",
                    step=sid,
                    model=slug,
                    source=rel,
                    category="unavailable",
                    status="missing",
                )
                continue
            facts["input_files"].append(mp)
            man = _read_json(mp)
            if not isinstance(man, dict):
                add_skip(
                    f"{sid}_manifest_unreadable",
                    f"{sid} manifest unreadable: {rel}",
                    step=sid,
                    model=slug,
                    source=rel,
                    category="unavailable",
                    status="unreadable",
                )
                continue
            st = _first_str(man.get("status"))
            files = _manifest_files(man)
            performed = not _status_is_skipped(st) and not _status_is_failed(st) and bool(files)
            facts["legacy"].setdefault(sid, []).append(
                {
                    "slug": slug,
                    "model": m["name"],
                    "path": rel,
                    "performed": performed,
                    "status": st or "ok",
                    "files": files,
                }
            )
            if performed:
                if sid == "kegg_viz":
                    credit_method("pathview")
            else:
                add_skip(
                    f"{sid}_status",
                    f"{sid} status={st or 'empty'}",
                    step=sid,
                    model=slug,
                    source=rel,
                    category="skipped",
                    status=st or "empty",
                )
            _scan_generic_fallbacks(man, sid, slug, rel, add_fallback)

        # Legacy enrichment / expression profile manifests
        for sid in list(steps):
            if not (sid.startswith("enrichment_") or sid.startswith("profile_")):
                continue
            if not steps.get(sid, {}).get("enabled"):
                continue
            rel = model_map.get(sid) or f"models/{slug}/{sid}/{sid}.manifest.json"
            mp = results_abs / rel
            if not mp.exists():
                add_skip(
                    f"{sid}_manifest_missing",
                    f"{sid} manifest missing: {rel}",
                    step=sid,
                    model=slug,
                    source=rel,
                    category="unavailable",
                    status="missing",
                )
                continue
            facts["input_files"].append(mp)
            man = _read_json(mp)
            if not isinstance(man, dict):
                continue
            st = _first_str(man.get("status"))
            files = _manifest_files(man)
            performed = not _status_is_skipped(st) and not _status_is_failed(st) and bool(files)
            facts["legacy"].setdefault(sid, []).append(
                {
                    "slug": slug,
                    "model": m["name"],
                    "path": rel,
                    "performed": performed,
                    "status": st or "ok",
                    "files": files,
                }
            )
            if performed:
                credit_method("clusterprofiler")
                if "reactome" in sid:
                    credit_method("reactomepa")
                if "disease_ontology" in sid or "disgenet" in sid:
                    credit_method("dose")
                if "topgo" in sid:
                    credit_method("topgo")
            else:
                add_skip(
                    f"{sid}_status",
                    f"{sid} status={st or 'empty'}",
                    step=sid,
                    model=slug,
                    source=rel,
                    category="skipped",
                    status=st or "empty",
                )
            _scan_generic_fallbacks(man, sid, slug, rel, add_fallback)

    # reports (only verbally mention Quarto if reports actually generated)
    if steps.get("reports", {}).get("enabled"):
        report_paths = [
            results_abs / "models" / m["slug"] / "report" / "model_report.html"
            for m in facts["models"]
        ] + [results_abs / "reports" / "summary_report.html"]
        existing = [p for p in report_paths if p.exists() and p.is_file() and p.stat().st_size > 0]
        facts["reports"]["performed"] = bool(existing)
        facts["reports"]["files"] = [_rel(p, root) for p in existing]
        if existing:
            facts["used_citations"].add("quarto")
        else:
            # Not a skipped step (reports enabled), but no outputs available.
            add_skip(
                "reports_outputs_unavailable",
                "reports step is enabled but no report HTML outputs were found",
                step="reports",
                source="results/reports",
                category="unavailable",
                status="missing",
            )

    # Use R citation when any R-based step was actually observed.
    r_used = bool(
        facts["methods"]
        or facts["descriptive"]
        or any(v.get("performed") for v in facts["legacy"].values() if isinstance(v, dict))
        or any(
            isinstance(v, list) and any(x.get("performed") for x in v if isinstance(x, dict))
            for v in facts["legacy"].values()
        )
        or (facts.get("qc") or {}).get("performed")
        or (facts.get("annotation_coverage") or {}).get("performed")
        or (facts.get("cross_model") or {}).get("performed")
        or (facts.get("wgcna") or {}).get("performed")
        or any(x.get("performed") for x in facts.get("enrichplot") or [])
    )
    if r_used:
        use_citation("r")

    # ---- software versions + references --------------------------------
    facts["software"] = _build_software_rows(facts)
    facts["references"] = _build_bibtex(facts["used_citations"])
    facts["skipped_all"] = facts["skipped"] + facts["fallbacks"] + facts["warnings"]
    return facts


def _records(value):
    if isinstance(value, list):
        return [v for v in value if isinstance(v, dict)]
    if isinstance(value, dict):
        if all(isinstance(v, dict) for v in value.values()):
            return list(value.values())
        return [value] if value else []
    return []


def _manifest_files(manifest):
    if not isinstance(manifest, dict):
        return []
    files = manifest.get("files")
    if files is None:
        files = manifest.get("created_files")
    return [str(f).replace("\\", "/") for f in _as_list(files) if str(f).strip()]


def _collections_from_manifest(manifest):
    if not isinstance(manifest, dict):
        return []
    cols = manifest.get("collections")
    return _records(cols)


def _scan_generic_fallbacks(manifest, step, model, source, add_fallback):
    if not isinstance(manifest, dict):
        return
    for key, value in manifest.items():
        lk = str(key).lower()
        if lk.endswith("fallback") and lk != "fallback":
            truthy = False
            if isinstance(value, bool):
                truthy = value
            elif isinstance(value, (str, list, dict)):
                truthy = bool(value) and str(value).strip().lower() not in (
                    "false",
                    "none",
                    "null",
                    "0",
                )
            if truthy:
                add_fallback(
                    str(key),
                    f"{step}: {key}={value}",
                    step=step,
                    model=model,
                    source=source,
                )
        elif lk == "fallback":
            if value is True or (
                isinstance(value, str)
                and value.strip()
                and value.strip().lower() not in ("false", "none")
            ):
                add_fallback(
                    "manifest_fallback",
                    f"{step}: fallback={value}",
                    step=step,
                    model=model,
                    source=source,
                )
