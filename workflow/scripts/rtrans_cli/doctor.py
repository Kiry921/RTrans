"""``rtrans doctor`` read-only preflight checks (issue #96).

The doctor validates the runtime environment and the project inputs before a
long Snakemake run.  It never downloads resources, never mutates project/input
files and never launches Snakemake.  Recommended preflight sequence:
``validate -> doctor -> plan -> run --dry-run``.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path

from config_validation import (
    _effective_model_predictors,
    _validate_counts_inputs,
    merge_config_dicts,
    upper_missing,
    validate_workflow_config,
    yaml_error_details,
)
from rtrans_core.paths import infer_project_root

from .common import (
    EXIT_ERROR,
    EXIT_OK,
    _REPO_ROOT,
    _ArgumentParser,
    _COMMON_CONFIGFILE_HELP,
    _COMMON_ORGANISM_HELP,
    _yaml_module,
)

PYTHON_REQUIRED_PACKAGES = (
    ("yaml", "PyYAML"),
    ("openpyxl", "openpyxl"),
    ("pandas", "pandas"),
    ("jsonschema", "jsonschema"),
    ("xlsxwriter", "xlsxwriter"),
)

# Always needed by the R runtime helpers; Bioconductor/analysis packages are
# probed and reported explicitly when missing.
R_REQUIRED_PACKAGES = (
    "data.table",
    "ggplot2",
    "jsonlite",
    "yaml",
    "DESeq2",
    "apeglm",
    "limma",
    "edgeR",
    "fgsea",
    "GSVA",
    "WGCNA",
    "survival",
    "sva",
    "enrichplot",
    "clusterProfiler",
    "ComplexHeatmap",
    "knitr",
    "rmarkdown",
)

# Configured opt-in local input files that are never download caches.
OPTIN_INPUT_KEYS = (
    ("de_excel", "gene_order_file"),
    ("gene_families", "custom_table"),
    ("gene_families", "import_orthogroups"),
    ("gene_families", "query_fasta"),
    ("unwanted_variation", "factors_file"),
    ("peaks_de", "peak_table"),
    ("peaks_de", "gtf"),
    ("isoform_dtu", "transcript_counts"),
    ("regulator_activity", "plantregmap_file"),
    ("external_validation", "shared_db"),
    ("bias_diagnostics", "path"),
    ("bias_diagnostics", "annotation_table"),
)


def _add_check(
    report: dict,
    name: str,
    category: str,
    status: str,
    detail: str,
    *,
    hint: str | None = None,
    file: str | None = None,
    value=None,
    expected: str | None = None,
) -> None:
    entry = {
        "name": name,
        "category": category,
        "status": status,
        "detail": str(detail),
    }
    if hint:
        entry["hint"] = hint
    if file:
        entry["file"] = str(file)
    if value is not None:
        entry["value"] = value
    if expected:
        entry["expected"] = expected
    report["checks"].append(entry)
    message = str(detail)
    if hint:
        message += f"; hint: {hint}"
    if status == "failed":
        report["errors"].append(f"{name}: {message}")
    elif status == "warning":
        report["warnings"].append(f"{name}: {message}")


def _default_package_checker(module_name: str) -> bool:
    try:
        return importlib.util.find_spec(module_name) is not None
    except Exception:
        return False


def _resolve_executable(name: str, env: dict, which) -> str | None:
    requested = name
    if name == "snakemake":
        requested = env.get("RTRANS_SNAKEMAKE") or "snakemake"
    p = Path(requested)
    has_separator = (
        p.is_absolute()
        or os.sep in requested
        or "/" in requested
        or (os.altsep is not None and os.altsep in requested)
    )
    if has_separator or p.is_file():
        return str(p) if p.is_file() else None
    return which(requested)


def _check_environment(
    report: dict,
    *,
    env: dict,
    which,
    package_checker,
    r_probe,
) -> None:
    py_version = platform.python_version()
    if sys.version_info >= (3, 12):
        _add_check(
            report,
            "environment.python",
            "environment",
            "passed",
            f"Python {py_version} ({sys.executable})",
        )
    else:
        _add_check(
            report,
            "environment.python",
            "environment",
            "failed",
            f"Python {py_version} is older than required 3.12 ({sys.executable})",
            hint="create/activate the pinned RTrans environment (Python 3.12)",
        )

    missing_py = []
    for module_name, display in PYTHON_REQUIRED_PACKAGES:
        if not package_checker(module_name):
            missing_py.append(f"{display} (import {module_name})")
    if missing_py:
        _add_check(
            report,
            "environment.python_packages",
            "environment",
            "failed",
            "missing required Python package(s): " + ", ".join(missing_py),
            hint=(
                "install the missing packages in the active environment "
                "(see workflow/envs/rtrans.yaml / README requirements)"
            ),
        )
    else:
        _add_check(
            report,
            "environment.python_packages",
            "environment",
            "passed",
            "required Python packages available: "
            + ", ".join(display for _, display in PYTHON_REQUIRED_PACKAGES),
        )

    snakemake_exe = _resolve_executable("snakemake", env, which)
    if snakemake_exe:
        _add_check(
            report,
            "environment.snakemake",
            "environment",
            "passed",
            f"snakemake executable found: {snakemake_exe}",
        )
    else:
        _add_check(
            report,
            "environment.snakemake",
            "environment",
            "failed",
            "snakemake executable not found on PATH"
            + (" (RTRANS_SNAKEMAKE is set)" if env.get("RTRANS_SNAKEMAKE") else ""),
            hint=(
                "activate the RTrans environment or install Snakemake 9 and add it to PATH "
                "(or set RTRANS_SNAKEMAKE)"
            ),
        )

    r_exe = _resolve_executable("Rscript", env, which)
    r_alt = _resolve_executable("R", env, which) if not r_exe else None
    if r_exe:
        _add_check(
            report,
            "environment.r",
            "environment",
            "passed",
            f"Rscript executable found: {r_exe}",
        )
        probe = r_probe or _probe_r_packages
        probe_result = probe(r_exe, R_REQUIRED_PACKAGES, env)
        status = probe_result.get("status", "passed")
        detail = probe_result.get("detail", "R package probe completed")
        if status == "failed":
            _add_check(
                report,
                "environment.r_packages",
                "environment",
                "failed",
                detail,
                hint=(
                    "install the missing R/Bioconductor packages (see "
                    "workflow/envs/rtrans.yaml) or use the pinned environment"
                ),
            )
        else:
            _add_check(
                report,
                "environment.r_packages",
                "environment",
                status,
                detail,
            )
    else:
        detail = "Rscript executable not found on PATH"
        if r_alt:
            detail += f" (found R at {r_alt}, but Rscript is required by workflow rules)"
        _add_check(
            report,
            "environment.r",
            "environment",
            "failed",
            detail,
            hint=(
                "activate the RTrans conda/micromamba environment (R 4.5 + Rscript) "
                "or add Rscript to PATH"
            ),
        )
        _add_check(
            report,
            "environment.r_packages",
            "environment",
            "skipped",
            "R packages not probed because Rscript is unavailable",
        )


def _probe_r_packages(executable: str, required: tuple[str, ...], env: dict) -> dict:
    """Read-only R package presence probe via ``Rscript -e`` (no installs)."""
    quoted = ", ".join(f'"{pkg}"' for pkg in required)
    expr = (
        f"pkgs <- c({quoted}); "
        "miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]; "
        'if (length(miss)) cat("RTRANS_DOCTOR_MISSING:", paste(miss, collapse = " "), "\\n") '
        'else cat("RTRANS_DOCTOR_OK\\n")'
    )
    try:
        proc = subprocess.run(
            [executable, "-e", expr],
            capture_output=True,
            text=True,
            timeout=30,
            env=env,
        )
    except Exception as exc:
        return {
            "status": "warning",
            "detail": f"R package probe could not run: {exc}",
        }
    if proc.returncode != 0:
        stderr = (proc.stderr or "").strip().splitlines()
        tail = stderr[-1] if stderr else "unknown error"
        return {
            "status": "warning",
            "detail": f"R package probe failed (exit {proc.returncode}): {tail}",
        }
    for line in (proc.stdout or "").splitlines():
        if line.startswith("RTRANS_DOCTOR_MISSING:"):
            missing = [tok for tok in line.split(":", 1)[1].split() if tok]
            return {
                "status": "failed",
                "missing": missing,
                "detail": "missing required R package(s): " + ", ".join(missing),
            }
        if line.strip() == "RTRANS_DOCTOR_OK":
            return {
                "status": "passed",
                "missing": [],
                "detail": f"required R packages available: {', '.join(required)}",
            }
    return {
        "status": "passed",
        "missing": [],
        "detail": "R package probe returned no missing-package marker",
    }


def _read_yaml_config(path: Path):
    yaml = _yaml_module()
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except Exception as exc:
        if isinstance(exc, yaml.YAMLError):
            return None, yaml_error_details(path, exc)
        return None, {
            "code": "config_unreadable",
            "message": (
                f"cannot read config {path}: {exc} [file={path}]; "
                "hint: check file permissions/encoding"
            ),
            "file": str(path),
            "expected": "readable UTF-8 YAML file",
            "hint": "check file permissions/encoding",
        }
    if data is None:
        data = {}
    if not isinstance(data, dict):
        return None, {
            "code": "config_not_mapping",
            "message": (
                f"config {path} must contain a YAML mapping [file={path}] "
                f"(got {type(data).__name__}); hint: use top-level key: value pairs"
            ),
            "file": str(path),
            "value": type(data).__name__,
            "expected": "YAML mapping (top-level key: value pairs)",
            "hint": "use top-level key: value pairs",
        }
    return data, None


def _resolve_doctor_root(config_path: Path, explicit_root) -> Path:
    if explicit_root:
        return Path(explicit_root).resolve()
    inferred = infer_project_root(config_path, fallback=_REPO_ROOT)
    if inferred == _REPO_ROOT:
        cfg_abs = config_path.resolve()
        try:
            cfg_abs.relative_to(_REPO_ROOT)
        except ValueError:
            return cfg_abs.parent.resolve()
    return inferred


def _load_config_for_doctor(config_path: Path, configfiles, organism):
    """Return (cfg or None, error_details or None, override_paths)."""
    cfg, error = _read_yaml_config(config_path)
    if error is not None:
        return None, error, []
    override_paths: list[str] = []
    for raw in configfiles or []:
        p = Path(raw)
        if not p.is_absolute():
            p = Path.cwd() / p
        if not p.is_file():
            return (
                None,
                {
                    "code": "override_not_found",
                    "message": (
                        f"override config not found: {p} [file={p}]; "
                        "hint: check the --configfile path"
                    ),
                    "file": str(p),
                    "expected": "existing YAML config override file",
                    "hint": "check the --configfile path",
                },
                override_paths,
            )
        ov, err = _read_yaml_config(p)
        if err is not None:
            err = dict(err)
            err["message"] = err["message"].replace("config", "override config", 1)
            return None, err, override_paths
        cfg = merge_config_dicts(cfg, ov)
        override_paths.append(str(p.resolve()))
    if organism:
        cfg = merge_config_dicts(cfg, {"organism": str(organism)})
    return cfg, None, override_paths


def _read_samples_for_doctor(cfg: dict, root: Path):
    samples_cfg = cfg.get("samples")
    if not isinstance(samples_cfg, str) or not samples_cfg.strip():
        return None, None, "`samples` is not configured as a path string"
    samples_path = Path(samples_cfg)
    if not samples_path.is_absolute():
        samples_path = root / samples_path
    if not samples_path.is_file():
        return None, samples_path, f"samples file not found: {samples_path}"
    try:
        with open(samples_path, "r", encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
    except Exception as exc:
        return None, samples_path, f"cannot read samples file {samples_path}: {exc}"
    if not rows:
        return None, samples_path, f"samples file is empty: {samples_path}"
    header = [h.strip() for h in rows[0]]
    return (header, rows[1:]), samples_path, None


def _check_samples_and_predictors(report: dict, cfg: dict, root: Path) -> None:
    parsed, samples_path, error = _read_samples_for_doctor(cfg, root)
    if error is not None:
        _add_check(
            report,
            "samples.file",
            "samples",
            "failed",
            error,
            file=str(samples_path) if samples_path else None,
            value=cfg.get("samples"),
            expected="existing TSV sample table with a 'Sample names' column",
            hint="fix `samples:` in config.yaml or generate samples.tsv from the workbook",
        )
        return
    header, rows = parsed
    if "Sample names" not in header:
        _add_check(
            report,
            "samples.file",
            "samples",
            "failed",
            f"samples file has no 'Sample names' column: {samples_path}",
            file=str(samples_path),
            value=header,
            expected="header column literally named 'Sample names'",
            hint="rename the sample ID column to 'Sample names' or regenerate samples.tsv",
        )
        return
    _add_check(
        report,
        "samples.file",
        "samples",
        "passed",
        f"samples table readable: {samples_path} ({len(rows)} rows, {len(header)} columns)",
    )

    si = header.index("Sample names")
    ids: list[str] = []
    id_rows: dict[str, list[int]] = {}
    empty_rows: list[int] = []
    for ri, row in enumerate(rows, start=2):
        val = row[si].strip() if si < len(row) else ""
        if not val:
            empty_rows.append(ri)
            continue
        ids.append(val)
        id_rows.setdefault(val, []).append(ri)
    dup = sorted({sid for sid in ids if len(id_rows.get(sid, [])) > 1})
    if dup or empty_rows:
        parts = []
        if dup:
            dup_rows = sorted(ri for sid in dup for ri in id_rows[sid])
            parts.append(f"duplicate sample IDs {dup[:5]} at rows {dup_rows[:10]}")
        if empty_rows:
            parts.append(f"empty sample IDs at rows {empty_rows[:10]}")
        _add_check(
            report,
            "samples.ids",
            "samples",
            "failed",
            "samples table problems: " + "; ".join(parts),
            file=str(samples_path),
            value=dup[:5] if dup else empty_rows[:10],
            expected="unique non-empty sample IDs in the 'Sample names' column",
            hint="remove/rename duplicate rows and fill empty sample IDs in samples.tsv",
        )
    else:
        _add_check(
            report,
            "samples.ids",
            "samples",
            "passed",
            f"{len(ids)} unique non-empty sample IDs",
        )

    try:
        paired_cfg = cfg.get("paired")
        raw_models = cfg.get("models")
        models = raw_models if isinstance(raw_models, list) else []
        missing_predictors = []
        constant_predictors = []
        all_missing_predictors = []
        partial_missing_predictors = []
        predictor_count = 0
        checked = set()
        for i, model in enumerate(models):
            if not isinstance(model, dict):
                continue
            model_ref = model.get("slug") or model.get("name") or f"models[{i}]"
            try:
                preds = _effective_model_predictors(model, paired_cfg)
            except ValueError as exc:
                _add_check(
                    report,
                    f"predictors.model:{model_ref}",
                    "model",
                    "failed",
                    f"model {model_ref!r}: {exc}",
                    hint="fix the model formula/paired configuration in config.yaml",
                )
                continue
            if not preds:
                continue
            for pred in preds:
                if pred in checked:
                    continue
                checked.add(pred)
                if pred not in header:
                    missing_predictors.append((model_ref, pred))
                    continue
                predictor_count += 1
                pi = header.index(pred)
                vals = [
                    (ri, row[pi].strip() if pi < len(row) else "")
                    for ri, row in enumerate(rows, start=2)
                ]
                present = [(ri, v) for ri, v in vals if not upper_missing(v)]
                if not present:
                    all_missing_predictors.append((model_ref, pred))
                else:
                    unique_vals = sorted({v for _, v in present})
                    if len(unique_vals) <= 1:
                        constant_predictors.append((model_ref, pred, unique_vals[0]))
                    if len(present) < len(vals):
                        partial_missing_predictors.append(
                            (model_ref, pred, len(vals) - len(present), len(vals))
                        )
        if missing_predictors:
            _add_check(
                report,
                "samples.predictors",
                "model",
                "failed",
                "predictor column(s) not found in samples table: "
                + ", ".join(f"{model}:{col}" for model, col in missing_predictors[:10]),
                file=str(samples_path),
                value=[col for _, col in missing_predictors[:10]],
                expected=f"predictor columns present in samples header {header}",
                hint="add the missing columns to samples.tsv or fix model names/formulas",
            )
        else:
            _add_check(
                report,
                "samples.predictors",
                "model",
                "passed",
                f"{predictor_count} model predictor column(s) present in samples table",
            )
        if all_missing_predictors or constant_predictors:
            msgs = []
            if all_missing_predictors:
                msgs.append(
                    "all values missing/NA for predictor(s): "
                    + ", ".join(f"{model}:{col}" for model, col in all_missing_predictors[:10])
                )
            if constant_predictors:
                msgs.append(
                    "constant predictor(s) (design not estimable): "
                    + ", ".join(
                        f"{model}:{col}={value!r}" for model, col, value in constant_predictors[:10]
                    )
                )
            _add_check(
                report,
                "predictors.values",
                "model",
                "failed",
                "; ".join(msgs),
                file=str(samples_path),
                value=[col for _, col in all_missing_predictors[:10]]
                + [col for _, col, _ in constant_predictors[:10]],
                expected="non-missing, non-constant predictor values across samples",
                hint=(
                    "fix the predictor column values or remove the model from models; "
                    "constant/all-NA predictors make the design non-estimable"
                ),
            )
        else:
            _add_check(
                report,
                "predictors.values",
                "model",
                "passed",
                "model predictors have non-missing, non-constant values",
            )
        if partial_missing_predictors:
            _add_check(
                report,
                "predictors.missing_values",
                "model",
                "warning",
                "predictor(s) have missing/NA values (complete-case rows will be used): "
                + ", ".join(
                    f"{model}:{col} ({missing}/{total} missing)"
                    for model, col, missing, total in partial_missing_predictors[:10]
                ),
                file=str(samples_path),
                expected="non-missing values (or intentional complete-case design)",
                hint=(
                    "check whether missing metadata is expected; rows with missing "
                    "predictors may be excluded from affected models"
                ),
            )
        else:
            _add_check(
                report,
                "predictors.missing_values",
                "model",
                "passed",
                "no partially missing predictor values",
            )
    except Exception as exc:  # defensive: doctor must report, not crash
        _add_check(
            report,
            "predictors.values",
            "model",
            "failed",
            f"cannot evaluate model predictor values: {exc}",
            hint="check models/samples configuration in config.yaml",
        )


def _check_counts(report: dict, cfg: dict, root: Path) -> None:
    try:
        counts_errors, counts_checks = _validate_counts_inputs(cfg, root)
    except Exception as exc:
        _add_check(
            report,
            "counts.inputs",
            "counts",
            "failed",
            f"cannot validate counts inputs: {exc}",
            hint="check counts/samples configuration in config.yaml",
        )
        return
    if counts_errors:
        _add_check(
            report,
            "counts.inputs",
            "counts",
            "failed",
            " | ".join(str(err) for err in counts_errors),
            hint=(
                "fix counts.dir/counts.suffix/counts.table and sample IDs so every "
                "sample has a matching counts input"
            ),
        )
        report.setdefault("diagnostics", []).extend(
            err.to_dict() if hasattr(err, "to_dict") else {"message": str(err)}
            for err in counts_errors
        )
    else:
        detail = next(
            (c.get("detail") for c in counts_checks if c.get("name") == "input.counts"),
            "counts inputs available",
        )
        _add_check(
            report,
            "counts.inputs",
            "counts",
            "passed",
            str(detail),
        )


def _check_annotations(report: dict, cfg: dict, root: Path) -> None:
    configured = []
    missing = []
    for key in ("annotations", "analyses_groups", "wgcna_groups", "parameters_file"):
        value = cfg.get(key)
        if not isinstance(value, str) or not value.strip():
            continue
        path = Path(value)
        if not path.is_absolute():
            path = root / path
        configured.append((key, value, path))
        if not path.is_file():
            missing.append(f"{key}={value} (expected file: {path})")
    # Organism local annotation/custom-set files declared in the profile.
    try:
        from analysis_plan import (
            annotation_pin_local_inputs,
            custom_annotation_local_inputs,
            resolve_organism_profile,
        )

        if cfg.get("organism") is not None or cfg.get("species") is not None:
            profile = resolve_organism_profile(cfg, root)
            local_files = list(custom_annotation_local_inputs(profile, root)) + list(
                annotation_pin_local_inputs(profile, root)
            )
            for path in local_files:
                if isinstance(path, Path):
                    if not path.is_file():
                        missing.append(f"organism local annotation file: {path}")
    except Exception:
        # Profile resolution/validation is reported by config.validation; do
        # not mask it with a secondary exception here.
        pass
    if missing:
        _add_check(
            report,
            "annotations.inputs",
            "annotations",
            "failed",
            "missing required annotation/input file(s): " + "; ".join(missing[:10]),
            value=[item.split("=", 1)[0] for item in missing[:10]],
            expected="existing TSV/XLSX annotation, group, or parameter files",
            hint=(
                "fix the configured annotation/group/workbook paths or generate them with "
                "bin/rtrans-params-to-yaml.py / bin/rtrans-annotation-bundle.py"
            ),
        )
    elif configured:
        _add_check(
            report,
            "annotations.inputs",
            "annotations",
            "passed",
            "annotation/input files present: " + ", ".join(key for key, _, _ in configured),
        )
    else:
        _add_check(
            report,
            "annotations.inputs",
            "annotations",
            "passed",
            "no optional annotation/group input files configured",
        )


def _iter_optin_paths(cfg: dict):
    for section, key in OPTIN_INPUT_KEYS:
        sec = cfg.get(section)
        if not isinstance(sec, dict):
            continue
        if section == "bias_diagnostics":
            tl = sec.get("transcript_lengths")
            if isinstance(tl, dict):
                for subkey in ("path", "annotation_table"):
                    val = tl.get(subkey)
                    if isinstance(val, str) and val.strip():
                        yield f"{section}.transcript_lengths.{subkey}", val.strip()
            elif isinstance(tl, str) and tl.strip():
                yield f"{section}.transcript_lengths", tl.strip()
            continue
        val = sec.get(key)
        if isinstance(val, str) and val.strip():
            yield f"{section}.{key}", val.strip()
    gf = cfg.get("gene_families")
    if isinstance(gf, dict):
        shared = gf.get("shared_db")
        if isinstance(shared, str) and shared.strip():
            yield "gene_families.shared_db", shared.strip()
        elif isinstance(shared, dict):
            val = shared.get("path")
            if isinstance(val, str) and val.strip():
                yield "gene_families.shared_db.path", val.strip()
    ext = cfg.get("external_validation")
    if isinstance(ext, dict) and isinstance(ext.get("replication_tables"), dict):
        for name, val in ext["replication_tables"].items():
            if isinstance(val, str) and val.strip():
                yield f"external_validation.replication_tables.{name}", val.strip()
    md = cfg.get("modern_de")
    if isinstance(md, dict):
        corr = md.get("correlation")
        if isinstance(corr, dict):
            pc = corr.get("precomputed")
            if isinstance(pc, dict) and isinstance(pc.get("path"), str):
                yield "modern_de.correlation.precomputed.path", pc["path"].strip()
    raw_models = cfg.get("models")
    models = raw_models if isinstance(raw_models, list) else []
    for idx, model in enumerate(models):
        if not isinstance(model, dict):
            continue
        corr = model.get("correlation")
        if isinstance(corr, dict):
            pc = corr.get("precomputed")
            if isinstance(pc, dict) and isinstance(pc.get("path"), str):
                yield f"models[{idx}].correlation.precomputed.path", pc["path"].strip()


def _check_optin_inputs(report: dict, cfg: dict, root: Path) -> None:
    configured = []
    missing = []
    for key, value in _iter_optin_paths(cfg):
        if value.lower().startswith(("http://", "https://")):
            continue
        path = Path(value)
        if not path.is_absolute():
            path = root / path
        configured.append((key, value, path))
        if not path.exists():
            missing.append(f"{key}={value} (expected: {path})")
    if missing:
        _add_check(
            report,
            "optin.inputs",
            "opt-in",
            "failed",
            "configured opt-in input file(s) not found: " + "; ".join(missing[:10]),
            value=[item.split("=", 1)[0] for item in missing[:10]],
            expected="existing local input file/directory for each configured opt-in block",
            hint=(
                "fix the configured path(s) in config.yaml, provide the files, or remove "
                "the optional block if the step is not used"
            ),
        )
    elif configured:
        _add_check(
            report,
            "optin.inputs",
            "opt-in",
            "passed",
            "configured opt-in input files present: " + ", ".join(key for key, _, _ in configured),
        )
    else:
        _add_check(
            report,
            "optin.inputs",
            "opt-in",
            "passed",
            "no configured opt-in local input files",
        )


def _check_results_writable(report: dict, cfg: dict, root: Path) -> None:
    results_value = cfg.get("results_dir", "results")
    if not isinstance(results_value, str) or not results_value.strip():
        _add_check(
            report,
            "results.writable",
            "results",
            "failed",
            "results_dir is not configured as a non-empty path string",
            value=results_value,
            expected="relative or absolute results directory path",
            hint="set `results_dir: results` in config.yaml",
        )
        return
    results_path = Path(results_value)
    if not results_path.is_absolute():
        results_path = root / results_path
    if results_path.exists():
        if not results_path.is_dir():
            _add_check(
                report,
                "results.writable",
                "results",
                "failed",
                f"results_dir exists but is not a directory: {results_path}",
                file=str(results_path),
                value=results_value,
                expected="writable directory (or a path that does not exist yet)",
                hint="point results_dir to a directory or remove the conflicting file",
            )
            return
        if os.access(results_path, os.W_OK):
            _add_check(
                report,
                "results.writable",
                "results",
                "passed",
                f"results directory is writable: {results_path}",
            )
        else:
            _add_check(
                report,
                "results.writable",
                "results",
                "failed",
                f"results directory is not writable: {results_path}",
                file=str(results_path),
                hint="check directory permissions or choose a writable results_dir",
            )
        return
    parent = results_path.parent
    while not parent.exists() and parent != parent.parent:
        parent = parent.parent
    if parent.is_dir() and os.access(parent, os.W_OK):
        _add_check(
            report,
            "results.writable",
            "results",
            "warning",
            f"results directory does not exist yet: {results_path} "
            f"(parent {parent} is writable; it will be created at run time)",
            file=str(results_path),
            expected="existing writable results directory or writable parent",
            hint="create the results directory before the run if it should already exist",
        )
    else:
        _add_check(
            report,
            "results.writable",
            "results",
            "failed",
            f"results directory parent is not writable: {parent} (target {results_path})",
            file=str(parent),
            expected="writable parent directory for results_dir",
            hint="choose a writable results_dir or fix directory permissions",
        )


def _finalize_report(report: dict, strict: bool) -> dict:
    status_counts = {"passed": 0, "warning": 0, "failed": 0, "skipped": 0}
    for check in report["checks"]:
        status = check.get("status")
        if status in status_counts:
            status_counts[status] += 1
    errors = list(report.get("errors") or [])
    warnings = list(report.get("warnings") or [])
    strict_failed = bool(strict and warnings and not errors)
    ok = not errors and not strict_failed
    report["strict"] = bool(strict)
    report["ok"] = ok
    report["strict_failed"] = strict_failed
    report["errors"] = errors
    report["warnings"] = warnings
    report["error_count"] = len(errors)
    report["warning_count"] = len(warnings)
    report["summary"] = {
        **status_counts,
        "errors": len(errors),
        "warnings": len(warnings),
        "checks": len(report["checks"]),
    }
    report["read_only"] = True
    return report


def run_doctor(
    config_path=None,
    *,
    root=None,
    configfiles=(),
    organism=None,
    strict=False,
    env=None,
    which=None,
    package_checker=None,
    r_probe=None,
) -> dict:
    """Run all read-only doctor checks and return a JSON-serialisable report."""
    environ = dict(os.environ if env is None else env)
    which_fn = which or shutil.which
    package_fn = package_checker or _default_package_checker
    explicit_config = config_path is not None
    if config_path is None:
        if root:
            candidate = Path(root) / "config" / "config.yaml"
        else:
            cwd_cfg = Path.cwd() / "config" / "config.yaml"
            candidate = cwd_cfg if cwd_cfg.is_file() else _REPO_ROOT / "config" / "config.yaml"
        config_path = candidate
    cfg_path = Path(config_path)
    cfg_abs = cfg_path if cfg_path.is_absolute() else (Path.cwd() / cfg_path)
    root_path = _resolve_doctor_root(cfg_abs, root)

    report: dict = {
        "ok": False,
        "command": "doctor",
        "strict": bool(strict),
        "read_only": True,
        "root": str(root_path),
        "config": str(cfg_abs),
        "config_source": "cli" if explicit_config else "default",
        "config_files": [str(cfg_abs)],
        "overrides": {
            "configfiles": [str(p) for p in (configfiles or [])],
            "organism": organism,
        },
        "environment": {},
        "checks": [],
        "errors": [],
        "warnings": [],
        "diagnostics": [],
        "summary": {},
    }

    _check_environment(
        report,
        env=environ,
        which=which_fn,
        package_checker=package_fn,
        r_probe=r_probe,
    )

    if not cfg_abs.is_file():
        message = (
            f"config not found: {cfg_path} [file={cfg_abs}]; "
            "hint: pass an existing config.yaml path or create it with bin/rtrans-params-to-yaml.py"
        )
        _add_check(
            report,
            "config.file",
            "config",
            "failed",
            message,
            file=str(cfg_abs),
            expected="existing config.yaml file",
            hint="pass an existing config.yaml path or create it with bin/rtrans-params-to-yaml.py",
        )
        report["summary_environment"] = {
            "python": platform.python_version(),
            "context": {
                "snakemake": _resolve_executable("snakemake", environ, which_fn),
                "rscript": _resolve_executable("Rscript", environ, which_fn),
            },
        }
        return _finalize_report(report, strict)

    cfg, cfg_error, override_paths = _load_config_for_doctor(cfg_abs, configfiles, organism)
    if override_paths:
        report["config_files"] = [str(cfg_abs)] + override_paths
    report["config_files"] = list(dict.fromkeys(report["config_files"]))
    if cfg_error is not None:
        _add_check(
            report,
            "config.load",
            "config",
            "failed",
            cfg_error.get("message", "cannot load config"),
            file=cfg_error.get("file"),
            hint=cfg_error.get("hint"),
            expected=cfg_error.get("expected"),
        )
        report["diagnostics"].append(cfg_error)
        report["summary_environment"] = {
            "python": platform.python_version(),
            "context": {
                "snakemake": _resolve_executable("snakemake", environ, which_fn),
                "rscript": _resolve_executable("Rscript", environ, which_fn),
            },
        }
        return _finalize_report(report, strict)

    _add_check(
        report,
        "config.load",
        "config",
        "passed",
        f"config loaded: {cfg_abs}",
    )

    schema_path = root_path / "workflow" / "schemas" / "config.schema.yaml"
    if not schema_path.is_file():
        repo_schema = _REPO_ROOT / "workflow" / "schemas" / "config.schema.yaml"
        if repo_schema.is_file():
            schema_path = repo_schema
    if cfg is not None:
        try:
            validation_report = validate_workflow_config(
                cfg,
                root_path,
                schema_path=schema_path if schema_path.is_file() else None,
                configfiles=[str(cfg_abs), *override_paths] if override_paths else None,
                base_config_path=str(cfg_abs),
            )
        except ValueError as exc:
            _add_check(
                report,
                "config.validation",
                "config",
                "failed",
                str(exc),
                hint=(
                    "fix the reported config/schema/input problem; run "
                    "`rtrans validate <config>` for the full validation report"
                ),
            )
            exc_report = getattr(exc, "report", None)
            if isinstance(exc_report, dict):
                for diag in exc_report.get("diagnostics") or []:
                    if isinstance(diag, dict):
                        report["diagnostics"].append(diag)
                for warning in exc_report.get("warnings") or []:
                    text = warning.get("message") if isinstance(warning, dict) else str(warning)
                    if text:
                        report["warnings"].append(f"config.validation: {text}")
        else:
            warnings = validation_report.get("warnings") or []
            _add_check(
                report,
                "config.validation",
                "config",
                "passed",
                (
                    "schema and semantic validation passed"
                    + (f" ({len(warnings)} warning(s))" if warnings else "")
                ),
            )
            if warnings:
                texts = []
                for warning in warnings:
                    if isinstance(warning, dict):
                        code = warning.get("code") or "warning"
                        message = warning.get("message") or ""
                        texts.append(f"{code}: {message}")
                    else:
                        texts.append(str(warning))
                report["warnings"].extend(f"config.warning: {t}" for t in texts)
                _add_check(
                    report,
                    "config.warnings",
                    "config",
                    "warning",
                    "; ".join(texts),
                    hint="review validation warnings; warnings become failures with --strict",
                )

        _check_samples_and_predictors(report, cfg, root_path)
        _check_counts(report, cfg, root_path)
        _check_annotations(report, cfg, root_path)
        _check_optin_inputs(report, cfg, root_path)
        _check_results_writable(report, cfg, root_path)

    report["environment"] = {
        "python": platform.python_version(),
        "python_executable": sys.executable,
        "snakemake": _resolve_executable("snakemake", environ, which_fn),
        "rscript": _resolve_executable("Rscript", environ, which_fn),
    }

    # Remove duplicate error/warning strings introduced by validation +
    # direct checks while preserving order.
    def _dedupe(items):
        seen = set()
        out = []
        for item in items:
            if item not in seen:
                seen.add(item)
                out.append(item)
        return out

    report["errors"] = _dedupe(report["errors"])
    report["warnings"] = _dedupe(report["warnings"])
    return _finalize_report(report, strict)


def _print_doctor_report(report: dict) -> None:
    status = "OK" if report.get("ok") else "FAILED"
    if report.get("strict_failed"):
        status = "FAILED (strict: warnings treated as errors)"
    print(f"RTrans doctor (read-only preflight): {status}")
    print(f"  config: {report.get('config')}")
    print(f"  root: {report.get('root')}")
    print(f"  strict: {report.get('strict')}")
    print("  recommended sequence: validate -> doctor -> plan -> run --dry-run")
    overrides = report.get("overrides") or {}
    if overrides.get("configfiles"):
        print("  configfile overrides: " + ", ".join(overrides["configfiles"]))
    if overrides.get("organism"):
        print(f"  organism override: {overrides['organism']}")
    environment = [c for c in report.get("checks", []) if c.get("category") == "environment"]
    project = [c for c in report.get("checks", []) if c.get("category") != "environment"]
    symbols = {"passed": "PASS", "warning": "WARN", "failed": "FAIL", "skipped": "SKIP"}
    if environment:
        print("Environment:")
        for check in environment:
            line = f"  [{symbols.get(check['status'], check['status'])}] {check['name']}: {check['detail']}"
            if check.get("hint") and check.get("status") in ("warning", "failed"):
                line += f" (hint: {check['hint']})"
            print(line)
    if project:
        print("Project / inputs:")
        for check in project:
            line = f"  [{symbols.get(check['status'], check['status'])}] {check['name']}: {check['detail']}"
            if check.get("hint") and check.get("status") in ("warning", "failed"):
                line += f" (hint: {check['hint']})"
            print(line)
    summary = report.get("summary") or {}
    print(
        "Summary: "
        f"{summary.get('passed', 0)} passed, {summary.get('warning', 0)} warning, "
        f"{summary.get('failed', 0)} failed, {summary.get('skipped', 0)} skipped "
        f"(errors={report.get('error_count', 0)}, warnings={report.get('warning_count', 0)})"
    )
    if report.get("ok"):
        print("Result: OK (no blocking issues; read-only preflight, nothing was modified).")
    else:
        print(
            "Result: FAILED (fix blocking errors; warnings-only projects fail only under "
            "--strict). Recommended sequence: validate -> doctor -> plan -> run --dry-run."
        )


def cmd_doctor(argv) -> int:
    ap = _ArgumentParser(
        prog="rtrans doctor",
        description=(
            "Read-only preflight checks before a long run: Python/R/Snakemake and "
            "package availability, counts inputs/sample alignment, samples/metadata "
            "files, model predictors (missing/constant), duplicate IDs, annotation and "
            "opt-in input files, and results directory writability. Never downloads, "
            "mutates files or launches Snakemake. Recommended sequence: "
            "validate -> doctor -> plan -> run --dry-run."
        ),
        epilog=(
            "Exit codes: 0 healthy or warnings-only (unless --strict), "
            "1 blocking errors (or warnings with --strict)."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument(
        "config",
        nargs="?",
        default=None,
        metavar="CONFIG",
        help="Config YAML for the project (default: ./config/config.yaml or repository config)",
    )
    ap.add_argument(
        "--config",
        dest="config_opt",
        default=None,
        metavar="FILE",
        help="Config YAML (synonym for positional CONFIG)",
    )
    ap.add_argument(
        "--configfile",
        action="append",
        default=[],
        metavar="FILE",
        help=_COMMON_CONFIGFILE_HELP,
    )
    ap.add_argument("--organism", default=None, metavar="PROFILE", help=_COMMON_ORGANISM_HELP)
    ap.add_argument(
        "--root",
        default=None,
        metavar="DIR",
        help="Project root for relative paths (default: inferred from config path)",
    )
    ap.add_argument(
        "--strict",
        action="store_true",
        help="Treat warnings as failures (exit code 1 when warnings-only)",
    )
    ap.add_argument(
        "--json",
        action="store_true",
        help="Print a single machine-readable JSON report (no mixed human output)",
    )
    args = ap.parse_args(argv)
    if args.config and args.config_opt:
        message = "specify CONFIG either positionally or with --config, not both"
        if args.json:
            print(
                json.dumps(
                    {
                        "ok": False,
                        "command": "doctor",
                        "error": message,
                        "strict": bool(args.strict),
                    },
                    ensure_ascii=False,
                    indent=2,
                )
            )
        else:
            sys.stderr.write(f"rtrans doctor: error: {message}\n")
        return EXIT_ERROR
    config = args.config_opt or args.config
    try:
        report = run_doctor(
            config,
            root=args.root,
            configfiles=args.configfile,
            organism=args.organism,
            strict=args.strict,
        )
    except Exception as exc:
        message = str(exc)
        if args.json:
            print(
                json.dumps(
                    {
                        "ok": False,
                        "command": "doctor",
                        "strict": bool(args.strict),
                        "error": message,
                        "checks": [],
                        "errors": [message],
                        "warnings": [],
                    },
                    ensure_ascii=False,
                    indent=2,
                    default=str,
                )
            )
        else:
            sys.stderr.write(f"rtrans doctor: error: {message}\n")
        return EXIT_ERROR
    if args.json:
        print(json.dumps(report, ensure_ascii=False, indent=2, default=str))
    else:
        _print_doctor_report(report)
    return EXIT_OK if report.get("ok") else EXIT_ERROR
