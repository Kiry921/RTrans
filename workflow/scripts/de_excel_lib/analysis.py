"""Per-model analysis aggregation for de_excel workbooks."""

from __future__ import annotations

from pathlib import Path

from .configuration import (
    declared_files,
    declared_file_problem,
    extract_direction,
    manifest_file_sizes,
    validate_modern_manifest,
)
from .constants import DESCRIPTIVE_NOTE
from de_method_registry import (  # noqa: E402
    descriptive_keys as _descriptive_keys,
    get_method as _get_de_method,
    inferential_keys as _inferential_keys,
    method_specs as _method_specs,
)
from .helpers import _scalar, _string_list, read_json_file
from .tables import (
    _log2cpm_value,
    _method_record,
    load_de_table,
    parse_cpm_matrix,
    read_samples_table,
    row_has_valid_inferential_stats,
    row_is_significant,
)


def _deseq2_files():
    return [s["output_file"] for s in _method_specs().values() if s.get("family") == "deseq2"]


def _resolve_deseq2_file(manifest, features):
    declared = declared_files(manifest)
    named = _scalar(manifest.get("deseq2_output_file"))
    if not named:
        shrink = manifest.get("deseq2_shrinkage")
        if isinstance(shrink, dict):
            named = _scalar(shrink.get("output_file"))
    if named:
        return named, "manifest"
    files = _deseq2_files()
    ape_file = files[0] if files else "de_deseq2_apeglm.tsv"
    mle_file = files[1] if len(files) > 1 else "de_deseq2_mle.tsv"
    candidates = [f for f in files if f in declared]
    if len(candidates) == 1:
        return candidates[0], "declared"
    if len(candidates) == 2:
        shrink = manifest.get("deseq2_shrinkage")
        if isinstance(shrink, dict) and shrink.get("fallback") is True:
            return mle_file, "declared_fallback"
        if isinstance(shrink, dict) and shrink.get("applied") is True:
            return ape_file, "declared_applied"
        return ape_file, "declared_default"
    return None, None


def _resolve_expression(
    manifest, modern_dir, results_dir, legacy_cpm, legacy_prepare_manifest, warnings, fallbacks
):
    declared = declared_files(manifest)
    result = {
        "status": "not_available",
        "source": None,
        "path": None,
        "reason": None,
        "legacy_fallback": False,
        "samples": [],
        "genes": [],
        "cpm": {},
        "log2cpm": {},
        "n_genes": 0,
        "n_samples": 0,
        "legacy_cpm_alignment": manifest.get("legacy_cpm_alignment"),
        "prepare_manifest": str(legacy_prepare_manifest) if legacy_prepare_manifest else None,
    }
    if "cpm_matrix.tsv" in declared:
        problem = declared_file_problem(manifest, modern_dir, "cpm_matrix.tsv")
        if problem:
            result["reason"] = problem
            warnings.append(
                {
                    "code": "cpm_source_unavailable",
                    "severity": "warning",
                    "message": f"expression CPM matrix unavailable: {problem}",
                }
            )
            return result
        try:
            mat = parse_cpm_matrix(Path(modern_dir) / "cpm_matrix.tsv", legacy=False)
        except Exception as exc:
            result["reason"] = str(exc)
            warnings.append(
                {
                    "code": "cpm_source_invalid",
                    "severity": "warning",
                    "message": f"expression CPM matrix invalid: {exc}",
                }
            )
            return result
        result.update(
            {
                "status": "ok",
                "source": "modern cpm_matrix.tsv (declared in active modern_de.manifest.json)",
                "path": str(Path(modern_dir) / "cpm_matrix.tsv"),
                "reason": None,
                "legacy_fallback": False,
                "samples": mat["samples"],
                "genes": mat["genes"],
                "cpm": mat["cpm"],
                "log2cpm": {g: [_log2cpm_value(v) for v in vals] for g, vals in mat["cpm"].items()},
                "n_genes": mat["n_genes"],
                "n_samples": mat["n_samples"],
            }
        )
        return result

    # Explicit legacy fallback: only when cpm_matrix.tsv is not declared.
    if legacy_cpm is not None:
        legacy_cpm = Path(legacy_cpm)
        prep_problem = None
        if legacy_prepare_manifest is not None:
            prep_path = Path(legacy_prepare_manifest)
            if not prep_path.exists():
                prep_problem = f"legacy prepare manifest missing: {prep_path}"
            else:
                try:
                    prep = read_json_file(prep_path)
                except Exception as exc:
                    prep_problem = f"cannot parse legacy prepare manifest: {exc}"
                else:
                    if isinstance(prep, dict) and "CPMs.tsv" in declared_files(prep):
                        sizes = manifest_file_sizes(prep)
                        if "CPMs.tsv" in sizes and legacy_cpm.exists():
                            if legacy_cpm.stat().st_size != sizes["CPMs.tsv"]:
                                prep_problem = (
                                    "legacy results/CPMs.tsv changed size vs prepare.manifest.json"
                                )
                    else:
                        prep_problem = "prepare.manifest.json does not declare CPMs.tsv"
        if not legacy_cpm.exists():
            prep_problem = prep_problem or f"legacy CPMs.tsv missing: {legacy_cpm}"
        if prep_problem:
            result["reason"] = prep_problem
            warnings.append(
                {
                    "code": "legacy_cpm_unavailable",
                    "severity": "warning",
                    "message": f"legacy CPMs.tsv fallback unavailable: {prep_problem}",
                }
            )
            return result
        if legacy_prepare_manifest is None:
            warnings.append(
                {
                    "code": "legacy_cpm_unverified",
                    "severity": "warning",
                    "message": "legacy results/CPMs.tsv used without prepare.manifest.json verification",
                }
            )
        try:
            mat = parse_cpm_matrix(legacy_cpm, legacy=True)
        except Exception as exc:
            result["reason"] = str(exc)
            warnings.append(
                {
                    "code": "legacy_cpm_invalid",
                    "severity": "warning",
                    "message": f"legacy CPMs.tsv invalid: {exc}",
                }
            )
            return result
        if not isinstance(manifest.get("legacy_cpm_alignment"), dict):
            warnings.append(
                {
                    "code": "legacy_cpm_alignment_missing",
                    "severity": "warning",
                    "message": "legacy CPMs.tsv fallback used but modern manifest has no legacy_cpm_alignment record",
                }
            )
        result.update(
            {
                "status": "ok (legacy fallback)",
                "source": "legacy results/CPMs.tsv (explicit fallback; cpm_matrix.tsv not declared)",
                "path": str(legacy_cpm),
                "reason": None,
                "legacy_fallback": True,
                "samples": mat["samples"],
                "genes": mat["genes"],
                "cpm": mat["cpm"],
                "log2cpm": {g: [_log2cpm_value(v) for v in vals] for g, vals in mat["cpm"].items()},
                "n_genes": mat["n_genes"],
                "n_samples": mat["n_samples"],
            }
        )
        msg = (
            "legacy results/CPMs.tsv used for expression profiles because "
            "cpm_matrix.tsv is not declared in active modern_de.manifest.json"
        )
        warnings.append(
            {
                "code": "legacy_cpm_fallback",
                "severity": "info",
                "message": msg,
            }
        )
        fallbacks.append(
            {
                "code": "legacy_cpm_fallback",
                "message": msg,
                "details": {"source": str(legacy_cpm)},
            }
        )
        return result

    result["reason"] = (
        "unavailable: no cpm_matrix.tsv declared in active "
        "modern_de.manifest.json and no legacy results/CPMs.tsv provided"
    )
    warnings.append(
        {
            "code": "cpm_source_unavailable",
            "severity": "warning",
            "message": f"expression profiles unavailable: {result['reason']}",
        }
    )
    return result


def analyze_model(
    entry,
    results_dir,
    options,
    *,
    root=None,
    samples_path=None,
    legacy_cpm=None,
    legacy_prepare_manifest=None,
    expected_organism=None,
    strict=False,
    plan=None,
    config_path=None,
    manifest_path=None,
):
    """Analyse one model from its active modern_de manifest (no dir scans)."""
    if isinstance(entry, str):
        entry = {"name": entry, "slug": entry}
    if not isinstance(entry, dict):
        raise ValueError("model entry must be a mapping with name/slug")
    name = _scalar(entry.get("name")) or _scalar(entry.get("slug"))
    slug = _scalar(entry.get("slug")) or name
    if not name or not slug:
        raise ValueError("model entry must have non-empty name and slug")
    results_dir = Path(results_dir)
    if manifest_path is not None:
        manifest_path = Path(manifest_path)
        if not manifest_path.is_absolute() and root is not None:
            manifest_path = Path(root) / manifest_path
        modern_dir = manifest_path.parent
    else:
        modern_dir = results_dir / "models" / slug / "modern"
        manifest_path = modern_dir / "modern_de.manifest.json"
    analysis = {
        "name": name,
        "slug": slug,
        "status": "ok",
        "status_detail": None,
        "reason": None,
        "model_class": "unavailable",
        "method": None,
        "method_label": None,
        "manifest_path": str(manifest_path),
        "manifest": None,
        "features": [],
        "design": {
            "design_formula": None,
            "design_formula_used": None,
            "formula_source": None,
            "coefficient": None,
            "limma_effect": None,
            "deseq2_coefficient": None,
            "deseq2_contrast": None,
            "contrast": None,
            "contrast_text": "NA",
            "reference_levels": {},
            "reference_levels_text": "NA",
            "effect_description": None,
            "coefficient_sign": None,
            "direction": None,
            "direction_source": None,
            "direction_verified": False,
            "effect_units": "log2FC",
        },
        "counts_validation": None,
        "counts_cache": None,
        "counts_source": None,
        "legacy_cpm_alignment": None,
        "deseq2_shrinkage": None,
        "two_sample_groups": None,
        "n_genes_input": None,
        "n_genes_tested": None,
        "samples_used": [],
        "gene_sets": [],
        "organism": None,
        "methods": [],
        "missing_methods": [],
        "expression": {
            "status": "not_available",
            "source": None,
            "path": None,
            "reason": "model unavailable",
            "legacy_fallback": False,
            "samples": [],
            "genes": [],
            "cpm": {},
            "log2cpm": {},
            "n_genes": 0,
            "n_samples": 0,
        },
        "warnings": [],
        "fallbacks": [],
        "samples_table": None,
        "options": options,
        "config_path": str(config_path) if config_path else None,
        "plan_path": None,
        "skipped_steps": [],
        "input_mode": None,
        "root": str(root) if root else None,
    }
    if plan and isinstance(plan, dict):
        analysis["plan_path"] = analysis.get("plan_path")
        im = plan.get("input_mode")
        if isinstance(im, dict):
            analysis["input_mode"] = im
        for sid, reason in sorted((plan.get("skip_reasons") or {}).items()):
            if isinstance(reason, dict):
                analysis["skipped_steps"].append(
                    {
                        "step": sid,
                        "code": reason.get("code"),
                        "detail": reason.get("detail"),
                    }
                )
            else:
                analysis["skipped_steps"].append({"step": sid, "code": str(reason)})
    if not manifest_path.exists() or not manifest_path.is_file():
        reason = f"active modern_de.manifest.json is missing: {manifest_path}"
        if strict:
            raise ValueError(reason)
        analysis.update(
            {
                "status": "unavailable",
                "reason": reason,
                "model_class": "unavailable",
                "status_detail": reason,
            }
        )
        analysis["warnings"].append(
            {
                "code": "missing_manifest",
                "severity": "warning",
                "message": reason,
                "details": {"model": slug},
            }
        )
        return analysis
    try:
        manifest = read_json_file(manifest_path)
    except Exception as exc:
        reason = f"cannot parse modern_de.manifest.json: {exc}"
        if strict:
            raise ValueError(reason) from exc
        analysis.update(
            {
                "status": "unavailable",
                "reason": reason,
                "model_class": "unavailable",
                "status_detail": reason,
            }
        )
        analysis["warnings"].append(
            {
                "code": "invalid_manifest",
                "severity": "warning",
                "message": reason,
                "details": {"model": slug},
            }
        )
        return analysis
    try:
        validate_modern_manifest(
            manifest,
            expected_model=name,
            expected_slug=slug,
            expected_organism=expected_organism,
        )
    except ValueError as exc:
        reason = str(exc)
        if strict:
            raise ValueError(f"{manifest_path}: {reason}") from exc
        analysis.update(
            {
                "status": "unavailable",
                "reason": reason,
                "model_class": "unavailable",
                "status_detail": reason,
            }
        )
        analysis["warnings"].append(
            {
                "code": "manifest_identity_mismatch",
                "severity": "warning",
                "message": reason,
                "details": {"model": slug},
            }
        )
        return analysis
    analysis["manifest"] = manifest
    analysis["organism"] = _scalar(manifest.get("organism"))
    analysis["features"] = _string_list(manifest.get("features"))
    method = _scalar(manifest.get("method"))
    analysis["method"] = method
    if method is None:
        reason = "active modern_de.manifest.json has no method field"
        if strict:
            raise ValueError(f"{manifest_path}: {reason}")
        analysis.update(
            {
                "status": "unavailable",
                "reason": reason,
                "model_class": "unavailable",
                "status_detail": reason,
            }
        )
        analysis["warnings"].append(
            {
                "code": "invalid_manifest",
                "severity": "warning",
                "message": reason,
                "details": {"model": slug},
            }
        )
        return analysis
    direction = extract_direction(manifest)
    shrink = (
        manifest.get("deseq2_shrinkage")
        if isinstance(manifest.get("deseq2_shrinkage"), dict)
        else None
    )
    coeff_sign = None
    if shrink is not None:
        coeff_sign = shrink.get("coefficient_sign")
    if coeff_sign is None:
        coeff_sign = manifest.get("coefficient_sign")
    contrast = manifest.get("contrast") if isinstance(manifest.get("contrast"), dict) else None
    contrast_text = "NA"
    if contrast:
        contrast_text = (
            f"{_scalar(contrast.get('factor'))}:{_scalar(contrast.get('numerator'))}"
            f"_vs_{_scalar(contrast.get('denominator'))}"
        )
    ref_levels = manifest.get("reference_levels")
    if not isinstance(ref_levels, dict):
        ref_levels = {}
    ref_text = "; ".join(f"{k}={v}" for k, v in sorted(ref_levels.items())) if ref_levels else "NA"
    analysis["design"] = {
        "design_formula": manifest.get("design_formula"),
        "design_formula_used": manifest.get("design_formula_used"),
        "formula_source": manifest.get("formula_source"),
        "coefficient": manifest.get("coefficient"),
        "limma_effect": manifest.get("limma_effect"),
        "deseq2_coefficient": manifest.get("deseq2_coefficient"),
        "deseq2_contrast": manifest.get("deseq2_contrast"),
        "contrast": contrast,
        "contrast_text": contrast_text,
        "reference_levels": ref_levels,
        "reference_levels_text": ref_text,
        "effect_description": manifest.get("effect_description"),
        "coefficient_sign": coeff_sign,
        "direction": direction["direction"],
        "direction_source": direction["source"],
        "direction_verified": direction["verified"],
        "effect_units": "log2FC",
    }
    for key in (
        "counts_validation",
        "counts_cache",
        "counts_source",
        "legacy_cpm_alignment",
        "deseq2_shrinkage",
        "two_sample_groups",
        "n_genes_input",
        "n_genes_tested",
    ):
        if key in manifest:
            analysis[key] = manifest.get(key)
    analysis["samples_used"] = _string_list(manifest.get("samples_used"))
    analysis["gene_sets"] = _string_list(manifest.get("gene_sets"))
    if not analysis["gene_sets"]:
        analysis["gene_sets"] = _string_list(manifest.get("collections"))

    warnings = analysis["warnings"]
    fallbacks = analysis["fallbacks"]
    options_padj = options["padj_threshold"]
    options_lfc = options["lfc_threshold"]

    def load_method(rec):
        if rec["status"] != "ok" or not rec["de_file"]:
            analysis["methods"].append(rec)
            if rec["status"] in ("missing", "unavailable", "invalid"):
                analysis["missing_methods"].append(
                    {
                        "method_key": rec["method_key"],
                        "status": rec["status"],
                        "reason": rec["reason"],
                    }
                )
                warnings.append(
                    {
                        "code": f"de_method_{rec['status']}",
                        "severity": "warning",
                        "message": f"{rec['method_key']}: {rec['reason']}",
                        "details": {"model": slug, "method": rec["method_key"]},
                    }
                )
            return rec
        problem = declared_file_problem(manifest, modern_dir, rec["de_file"])
        if problem:
            rec["status"] = "unavailable"
            rec["reason"] = problem
            analysis["missing_methods"].append(
                {
                    "method_key": rec["method_key"],
                    "status": rec["status"],
                    "reason": problem,
                }
            )
            warnings.append(
                {
                    "code": "de_method_unavailable",
                    "severity": "warning",
                    "message": f"{rec['method_key']}: {problem}",
                    "details": {"model": slug, "method": rec["method_key"]},
                }
            )
            analysis["methods"].append(rec)
            return rec
        try:
            table = load_de_table(
                Path(modern_dir) / rec["de_file"],
                rec["method_key"],
                descriptive=rec["descriptive"],
            )
        except Exception as exc:
            rec["status"] = "invalid"
            rec["reason"] = str(exc)
            analysis["missing_methods"].append(
                {
                    "method_key": rec["method_key"],
                    "status": rec["status"],
                    "reason": rec["reason"],
                }
            )
            warnings.append(
                {
                    "code": "de_method_invalid",
                    "severity": "warning",
                    "message": f"{rec['method_key']}: {exc}",
                    "details": {"model": slug, "method": rec["method_key"]},
                }
            )
            analysis["methods"].append(rec)
            return rec
        rec["table"] = table
        rec["effect_col"] = table["effect_col"]
        rec["pvalue_col"] = table["pvalue_col"]
        rec["padj_col"] = table["padj_col"]
        rec["rows_total"] = table["n_rows_total"]
        rec["n_genes"] = table["n_rows_total"]
        rec["warnings"].extend(table["warnings"])
        for w in table["warnings"]:
            warnings.append(
                {
                    "code": "de_table_note",
                    "severity": "info",
                    "message": f"{rec['method_key']}: {w}",
                    "details": {"model": slug, "method": rec["method_key"]},
                }
            )
        if rec["descriptive"]:
            rec["n_valid_pvalue"] = 0
            rec["n_significant"] = 0
        else:
            rec["n_valid_pvalue"] = sum(
                1 for r in table["rows"] if row_has_valid_inferential_stats(r)
            )
            rec["n_significant"] = sum(
                1 for r in table["rows"] if row_is_significant(r, options_padj, options_lfc)
            )
        analysis["methods"].append(rec)
        return rec

    descriptive_key = _descriptive_keys()[0] if _descriptive_keys() else "two_sample_log2fc_only"
    if method == descriptive_key:
        analysis["model_class"] = "descriptive"
        analysis["status_detail"] = DESCRIPTIVE_NOTE
        dspec = _get_de_method(descriptive_key)
        rec = _method_record(
            descriptive_key,
            dspec["label"],
            file=dspec["output_file"],
            descriptive=True,
        )
        load_method(rec)
        not_applicable = [("deseq2", "DESeq2")]
        for key in _inferential_keys():
            spec = _get_de_method(key)
            if spec.get("family") == "deseq2":
                continue
            not_applicable.append((key, spec["label"]))
        for key, label in not_applicable:
            analysis["methods"].append(
                _method_record(
                    key,
                    label,
                    file=None,
                    status="not_applicable",
                    reason="descriptive two-sample (no p-values); inferential method skipped",
                    descriptive=True,
                )
            )
        analysis["method_label"] = rec["method_label"]
    elif method == "deseq2/limma":
        analysis["model_class"] = "inferential"
        deseq_files = _deseq2_files()
        ape_file = deseq_files[0] if deseq_files else "de_deseq2_apeglm.tsv"
        mle_file = deseq_files[1] if len(deseq_files) > 1 else "de_deseq2_mle.tsv"
        ape_label = _get_de_method("deseq2_apeglm")["label"]
        mle_label = _get_de_method("deseq2_mle")["label"]
        # DESeq2 active output file
        dfile, dsrc = _resolve_deseq2_file(manifest, analysis["features"])
        shrink = (
            analysis["deseq2_shrinkage"] if isinstance(analysis["deseq2_shrinkage"], dict) else None
        )
        if dfile is not None and dfile not in deseq_files:
            analysis["methods"].append(
                _method_record(
                    "deseq2",
                    "DESeq2",
                    file=dfile,
                    status="invalid",
                    reason=f"unsupported DESeq2 output file declared in manifest: {dfile}",
                )
            )
        elif dfile is not None:
            is_mle = dfile == mle_file
            fallback = bool(is_mle or (isinstance(shrink, dict) and shrink.get("fallback") is True))
            if isinstance(shrink, dict) and _scalar(shrink.get("method_label")):
                label = _scalar(shrink.get("method_label"))
            elif is_mle:
                label = mle_label
            else:
                label = ape_label
            rec = _method_record(
                "deseq2_mle" if is_mle else "deseq2_apeglm",
                label,
                file=dfile,
                fallback=fallback,
            )
            load_method(rec)
            if fallback:
                reason = _scalar(shrink.get("reason")) if isinstance(shrink, dict) else None
                msg = f"DESeq2 LFC shrinkage fallback to MLE for model {slug}" + (
                    f": {reason}" if reason else ""
                )
                warnings.append(
                    {
                        "code": "deseq2_shrinkage_mle",
                        "severity": "warning",
                        "message": msg,
                        "details": {"model": slug, "output_file": dfile, "reason": reason},
                    }
                )
                fallbacks.append(
                    {
                        "code": "deseq2_shrinkage_mle",
                        "message": msg,
                        "details": {"model": slug, "output_file": dfile, "reason": reason},
                    }
                )
        else:
            requested = (not analysis["features"]) or ("deseq2" in analysis["features"])
            status = "missing" if requested else "not_requested"
            reason = (
                "feature 'deseq2' requested but no DESeq2 table is declared in "
                "active modern_de.manifest.json"
                if requested
                else "feature 'deseq2' not requested in modern_de.features"
            )
            analysis["methods"].append(
                _method_record(
                    "deseq2",
                    "DESeq2 (apeglm/MLE)",
                    file=None,
                    status=status,
                    reason=reason,
                    expected_files=[ape_file, mle_file],
                )
            )
            if status == "missing":
                analysis["missing_methods"].append(
                    {
                        "method_key": "deseq2",
                        "status": status,
                        "reason": reason,
                    }
                )
                warnings.append(
                    {
                        "code": "de_method_missing",
                        "severity": "warning",
                        "message": f"deseq2: {reason}",
                        "details": {"model": slug, "method": "deseq2"},
                    }
                )
        declared = declared_files(manifest)
        for key in _inferential_keys():
            spec = _get_de_method(key)
            if spec.get("family") == "deseq2":
                continue
            label = spec["label"]
            fname = spec["output_file"]
            feature = spec["feature"]
            if fname in declared:
                load_method(_method_record(key, label, file=fname))
            else:
                requested = (not analysis["features"]) or (feature in analysis["features"])
                status = "missing" if requested else "not_requested"
                reason = (
                    f"feature '{feature}' requested but {fname} is not declared in "
                    "active modern_de.manifest.json"
                    if requested
                    else f"feature '{feature}' not requested in modern_de.features"
                )
                analysis["methods"].append(
                    _method_record(
                        key,
                        label,
                        file=None,
                        status=status,
                        reason=reason,
                        expected_files=[fname],
                    )
                )
                if status == "missing":
                    analysis["missing_methods"].append(
                        {
                            "method_key": key,
                            "status": status,
                            "reason": reason,
                        }
                    )
                    warnings.append(
                        {
                            "code": "de_method_missing",
                            "severity": "warning",
                            "message": f"{key}: {reason}",
                            "details": {"model": slug, "method": key},
                        }
                    )
        analysis["method_label"] = next(
            (
                m["method_label"]
                for m in analysis["methods"]
                if m["status"] == "ok" and not m["descriptive"]
            ),
            None,
        )
    else:
        reason = f"unsupported modern_de method '{method}'"
        if strict:
            raise ValueError(f"{manifest_path}: {reason}")
        analysis.update(
            {
                "status": "unavailable",
                "reason": reason,
                "model_class": "unavailable",
                "status_detail": reason,
            }
        )
        warnings.append(
            {
                "code": "unsupported_method",
                "severity": "warning",
                "message": reason,
                "details": {"model": slug},
            }
        )
        return analysis

    # Expression profiles
    analysis["expression"] = _resolve_expression(
        manifest,
        modern_dir,
        results_dir,
        legacy_cpm,
        legacy_prepare_manifest,
        warnings,
        fallbacks,
    )
    # Sample metadata
    if samples_path is not None:
        try:
            samples = read_samples_table(samples_path)
            analysis["samples_table"] = samples
        except Exception as exc:
            warnings.append(
                {
                    "code": "samples_metadata_invalid",
                    "severity": "warning",
                    "message": f"cannot read sample metadata: {exc}",
                }
            )
            if strict:
                raise
    else:
        warnings.append(
            {
                "code": "samples_metadata_missing",
                "severity": "warning",
                "message": "samples table path not provided; Sample_metadata sheet will contain NA",
            }
        )
    if analysis["status"] == "ok":
        detail = []
        if analysis["model_class"] == "descriptive":
            detail.append("descriptive; no p-values")
        if any(m["status"] in ("missing", "unavailable", "invalid") for m in analysis["methods"]):
            detail.append("partial: missing/unavailable DE methods")
        if analysis["expression"]["status"] != "ok" and not analysis["expression"][
            "status"
        ].startswith("ok"):
            detail.append("expression CPM unavailable")
        analysis["status_detail"] = "; ".join(detail) if detail else "ok"
    return analysis
