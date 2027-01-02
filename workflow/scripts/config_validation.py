"""Validation and consistency checks for the RTrans Snakemake configuration.

Used by the Snakefile at parse time (workflow/rules/common.smk) and by the
optional CLI bin/check_config.py.  Errors are raised as ValueError with
actionable messages.

When Snakemake merges additional --configfile overrides over the base
config/config.yaml, the effective configuration is classified:

* resource-only / execution overrides (results_dir, log_dir, resources,
  steps, reports, ...) keep the base experiment identity, so the base
  `consistency` hashes are still enforced against the effective experiment;
* replacement experiment overrides (species, organism, parameters_file,
  samples, models, annotations, analyses_groups, wgcna_groups, counts, ...)
  must not inherit the base converter hashes.  If the override itself defines
  a `consistency` block it is enforced; otherwise consistency checks are
  explicitly waived and recorded in the validation report, while the
  effective samples/models/referenced TSVs are validated directly.

The validation report records the effective design, the status of every
check (passed/failed/missing/waived) and, when `_vs_` auto-selection is
active, the selected and excluded predictors.
"""
from __future__ import annotations

import copy
import csv
import json
import math
import os
import re
from pathlib import Path

import yaml

from rtrans_core.hashing import (
    normalized_file_sha256,
    sha256_bytes,
    sha256_file,
)
from rtrans_core.paths import display_path, resolve_config_path
from survival_metadata import (
    SURVIVAL_ALLOWED_KEYS,
    SURVIVAL_DEFAULTS,
    SURVIVAL_PADJ_METHODS,
    SURVIVAL_REQUIRED_KEYS,
    SURVIVAL_TIES_METHODS,
    SURVIVAL_TIME_UNITS,
    normalize_code_list,
    parse_finite_number,
    parse_samples_tsv,
    validate_survival_rows,
)
from time_course_metadata import (
    resolve_time_course_config,
    validate_time_course_rows,
)
from batch_sensitivity_metadata import (
    resolve_batch_sensitivity_config as _resolve_batch_sensitivity_config,
    validate_batch_sensitivity_rows as _validate_batch_sensitivity_rows,
)
from unwanted_variation_metadata import (
    resolve_unwanted_variation_config as _resolve_unwanted_variation_config,
    validate_corrected_de_sample_columns as _validate_uv_corrected_de_columns,
    validate_unwanted_variation_rows as _validate_unwanted_variation_rows,
)
from advanced_clustering_metadata import (
    resolve_advanced_clustering_config as _resolve_advanced_clustering_config,
    subset_sample_filter as _advanced_clustering_subset_samples,
)
from enrichment_summary import normalize_options as _normalize_enrichment_summary_options
from bias_diagnostics_metadata import (
    resolve_bias_diagnostics_config as _resolve_bias_diagnostics_config,
    resolve_transcript_lengths_path as _resolve_bias_transcript_path,
    validate_transcript_lengths_table as _validate_bias_transcript_table,
)
from large_dataset import (
    normalize_large_dataset_config as _normalize_large_dataset_config,
)
from step_registry import (
    PRESET_NAMES,
    config_preset,
    migration_report,
)
from model_overrides import (
    WHITELIST_VERSION as MODEL_OVERRIDES_WHITELIST_VERSION,
    validate_model_overrides as _validate_model_overrides_mapping,
)
from input_mode import (
    input_mode_metadata as _input_mode_metadata,
    resolve_input_mode as _resolve_input_mode,
)
from minimal_contract import (
    MINIMAL_REQUIRED_KEYS,
    minimal_contract_dict,
    minimal_contract_hint,
    schema_contract_hint,
)

_UNSET = object()


class ValidationDiagnostic(str):
    """Validation error string carrying structured location/value/hint metadata.

    Behaves exactly like the historical plain-string errors (substring checks,
    ``"\\n".join(errors)`` and ``str(exc)`` keep working) while providing a
    stable machine-readable representation for ``--json`` reports.
    """

    def __new__(
        cls,
        message,
        *,
        code=None,
        file=None,
        line=None,
        column=None,
        sheet=None,
        row=None,
        cell=None,
        value=_UNSET,
        expected=None,
        hint=None,
        location=None,
    ):
        obj = super().__new__(cls, message)
        obj.code = code
        obj.file = file
        obj.line = line
        obj.column = column
        obj.sheet = sheet
        obj.row = row
        obj.cell = cell
        obj.value_set = value is not _UNSET
        obj.value = None if value is _UNSET else value
        obj.expected = expected
        obj.hint = hint
        obj.location = location
        return obj

    def to_dict(self):
        payload = {"code": self.code or "validation_error", "message": str(self)}
        for key in ("file", "line", "column", "sheet", "row", "cell", "expected", "hint"):
            value = getattr(self, key)
            if value is not None:
                payload[key] = value
        if self.value_set:
            payload["value"] = self.value
        if getattr(self, "location", None):
            payload["location"] = self.location
        else:
            loc_parts = []
            if self.file:
                loc_parts.append(f"file={self.file}")
            if self.sheet:
                loc_parts.append(f"sheet={self.sheet}")
            if self.row is not None:
                loc_parts.append(f"row={self.row}")
            if self.column:
                loc_parts.append(f"column={self.column}")
            if self.cell:
                loc_parts.append(f"cell={self.cell}")
            if self.line is not None:
                loc_parts.append(f"line={self.line}")
            if self.line is not None and self.column:
                loc_parts.append(f"position={self.line}:{self.column}")
            if loc_parts:
                payload["location"] = "; ".join(loc_parts)
        return payload


def _format_diagnostic_message(
    message,
    *,
    file=None,
    line=None,
    column=None,
    sheet=None,
    row=None,
    cell=None,
    value=_UNSET,
    expected=None,
    hint=None,
) -> str:
    text = str(message)
    loc_parts = []
    if file:
        loc_parts.append(f"file={file}")
    if sheet:
        loc_parts.append(f"sheet={sheet!r}")
    if row is not None:
        loc_parts.append(f"row={row}")
    if column is not None:
        loc_parts.append(f"column={column!r}")
    if cell:
        loc_parts.append(f"cell={cell}")
    if line is not None:
        loc_parts.append(f"line={line}")
    if cell is None and line is not None and column is not None:
        loc_parts.append(f"position={line}:{column}")
    if loc_parts:
        text += f" [{'; '.join(loc_parts)}]"
    if value is not _UNSET:
        text += f" (got {value!r})"
    if expected:
        text += f"; expected {expected}"
    if hint:
        text += f"; hint: {hint}"
    return text


def _diag(
    code,
    message,
    *,
    file=None,
    line=None,
    column=None,
    sheet=None,
    row=None,
    cell=None,
    value=_UNSET,
    expected=None,
    hint=None,
) -> ValidationDiagnostic:
    formatted = _format_diagnostic_message(
        message,
        file=file,
        line=line,
        column=column,
        sheet=sheet,
        row=row,
        cell=cell,
        value=value,
        expected=expected,
        hint=hint,
    )
    return ValidationDiagnostic(
        formatted,
        code=code,
        file=file,
        line=line,
        column=column,
        sheet=sheet,
        row=row,
        cell=cell,
        value=value,
        expected=expected,
        hint=hint,
    )


def yaml_error_details(path, exc) -> dict:
    """Actionable YAML parse error details (file/line/column/offending line/hint)."""
    path_s = str(path)
    mark = getattr(exc, "problem_mark", None)
    problem = getattr(exc, "problem", None)
    if not problem:
        problem = str(exc).splitlines()[0] if str(exc) else "YAML parse error"
    line = int(mark.line) + 1 if mark is not None else None
    column = int(mark.column) + 1 if mark is not None else None
    offending_line = None
    if line is not None:
        try:
            lines = Path(path).read_text(encoding="utf-8").splitlines()
            if 1 <= line <= len(lines):
                offending_line = lines[line - 1].strip()
        except Exception:
            offending_line = None
    loc = f"file={path_s}"
    if line is not None:
        loc += f"; line={line}"
    if column is not None:
        loc += f"; column={column}"
    message = f"invalid YAML in {path_s}: {problem} [{loc}]"
    if offending_line:
        message += f" (offending line: {offending_line!r})"
    hint = (
        "fix YAML syntax/indentation/quoting near "
        + (f"line {line}" if line is not None else "the reported position")
        + " (use spaces, quote values containing ':' or starting with special characters)"
    )
    message += (
        "; expected a valid YAML mapping; hint: " + hint
    )
    details = {
        "code": "invalid_yaml",
        "message": message,
        "file": path_s,
        "expected": "valid YAML mapping (indentation with spaces, quoted special scalars)",
        "hint": hint,
    }
    if line is not None:
        details["line"] = line
    if column is not None:
        details["column"] = column
    if offending_line:
        details["offending_line"] = offending_line
    return details


def format_yaml_error(path, exc) -> str:
    return yaml_error_details(path, exc)["message"]


REQUIRED_TOP_LEVEL = list(MINIMAL_REQUIRED_KEYS)

# Keys that define the experiment identity / inputs / model design.  Changing
# any of these via a merged override means the base converter hashes no longer
# describe the effective experiment.
EXPERIMENT_KEYS = frozenset({
    "species",
    "organism",
    "parameters_file",
    "samples",
    "models",
    "annotations",
    "analyses_groups",
    "wgcna_groups",
    "counts",
    "merge_samples_separator",
    "paired",
    "input_type",
    "mirna_mode",
    "mirna_detection",
    "mirna_annotation",
})

_MISSING_TOKENS = {"", "NA", "NAN", "NULL", "N/A"}

# Top-level config keys that record TSV hashes in consistency.files.
CONSISTENCY_CFG_KEYS = {
    "samples": "samples",
    "annotations": "annotations",
    "analyses_groups": "analyses_groups",
    "wgcna_groups": "wgcna_groups",
}


def file_sha256(path, normalize_newlines: bool = False) -> str:
    """SHA-256 of a file (optionally normalizing CRLF/CR to LF)."""
    if normalize_newlines:
        return normalized_file_sha256(path)
    return sha256_file(path)


def model_list_signature(models) -> str:
    """Stable hash of the configured model list (name + slug only).

    Optional per-model design fields (formula, coefficient, contrast,
    reference_levels) may be added manually without invalidating the
    Excel-derived model list.
    """
    sig = [
        {"name": str(m.get("name", "")), "slug": str(m.get("slug", ""))}
        for m in models
        if isinstance(m, dict)
    ]
    payload = json.dumps(sig, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return sha256_bytes(payload.encode("utf-8"))


def _resolve(root, path) -> Path:
    return resolve_config_path(root, path)


def _display_path(path, root) -> str:
    return display_path(path, root) or Path(str(path)).as_posix()


def _abs_configfile(path, root) -> Path:
    """Resolve a config file path the way Snakemake/check_config sees it."""
    p = Path(str(path))
    if p.is_absolute():
        return p.resolve()
    if p.exists():
        return p.resolve()
    return (Path(root) / p).resolve()


def _same_path(a: Path, b: Path) -> bool:
    return os.path.normcase(str(a)) == os.path.normcase(str(b))


def merge_config_dicts(base, override):
    """Recursively merge two configuration mappings (override wins).

    Mirrors Snakemake's recursive config merging so check_config.py can
    reproduce what Snakemake runs with merged --configfile overrides.
    """
    if not isinstance(base, dict) or not isinstance(override, dict):
        return copy.deepcopy(override)
    out = copy.deepcopy(base)
    for key, value in override.items():
        if key in out and isinstance(out[key], dict) and isinstance(value, dict):
            out[key] = merge_config_dicts(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def _load_configfile_dict(path: Path):
    with open(path, "r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh)
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise ValueError(f"config file {path} must contain a YAML mapping")
    return data


def _jsonschema_error_expected(err):
    """Return (expected, hint) for one jsonschema validation error."""
    loc = ".".join(str(x) for x in err.absolute_path) or "<root>"
    validator = getattr(err, "validator", None)
    value = getattr(err, "validator_value", None)
    if validator == "enum":
        allowed = list(value) if isinstance(value, (list, tuple, set)) else value
        expected = f"one of {allowed!r}"
        hint = f"set `{loc}` to one of: {', '.join(repr(x) for x in allowed)}"
    elif validator == "type":
        expected = f"type {value!r}"
        if isinstance(value, list):
            expected = "type " + " or ".join(str(x) for x in value)
        hint = f"change `{loc}` to {value!r} (check quoting/types in config.yaml)"
    elif validator == "required":
        expected = "required key present"
        hint = f"add the missing required key to `{loc}` (or regenerate config.yaml)"
    elif validator == "additionalProperties":
        expected = "only documented keys from workflow/schemas/config.schema.yaml"
        hint = (
            f"remove the unknown key from `{loc}` or check the spelling; see "
            "docs/configuration_reference.md"
        )
    elif validator in ("minimum", "exclusiveMinimum"):
        expected = f"value {validator} {value!r}"
        hint = f"increase `{loc}` to satisfy {validator} {value!r}"
    elif validator in ("maximum", "exclusiveMaximum"):
        expected = f"value {validator} {value!r}"
        hint = f"decrease `{loc}` to satisfy {validator} {value!r}"
    elif validator == "pattern":
        expected = f"string matching pattern {value!r}"
        hint = f"change `{loc}` to match the pattern {value!r}"
    elif validator == "minLength":
        expected = f"string with at least {value} character(s)"
        hint = f"provide a non-empty string for `{loc}`"
    elif validator == "minItems":
        expected = f"list with at least {value} item(s)"
        hint = f"add item(s) to `{loc}`"
    elif validator in ("oneOf", "anyOf"):
        expected = "value matching one of the allowed schema shapes"
        hint = (
            f"fix `{loc}` to match one documented shape; see "
            "docs/configuration_reference.md"
        )
    else:
        expected = f"valid value for `{loc}`"
        hint = "see docs/configuration_reference.md for allowed values"
    return expected, hint


def _jsonschema_error_to_diagnostic(err) -> ValidationDiagnostic:
    loc = ".".join(str(x) for x in err.absolute_path) or "<root>"
    expected, hint = _jsonschema_error_expected(err)
    validator = getattr(err, "validator", None)
    instance = getattr(err, "instance", _UNSET)
    value = _UNSET
    if validator not in ("required", "additionalProperties") and instance is not _UNSET:
        if not isinstance(instance, (dict, list)) or validator in ("enum", "type"):
            value = instance
    message = f"{loc}: {err.message}"
    formatted = _format_diagnostic_message(
        message,
        value=value,
        expected=expected,
        hint=hint,
    )
    return ValidationDiagnostic(
        formatted,
        code=f"schema_{validator or 'error'}",
        value=value,
        expected=expected,
        hint=hint,
        location=loc,
    )


def _format_jsonschema_errors(errors) -> str:
    msgs = [str(_jsonschema_error_to_diagnostic(err)) for err in errors[:15]]
    if len(errors) > 15:
        msgs.append(f"... and {len(errors) - 15} more error(s)")
    return "\n  - ".join(msgs)


def _fallback_schema_check(config, schema):
    """Minimal check used when jsonschema is not installed locally."""
    errors = []
    props = schema.get("properties", {})
    if schema.get("additionalProperties") is False:
        for key in config:
            if key not in props:
                errors.append(f"unknown top-level configuration key: {key!r}")
    for key in schema.get("required", []):
        if key not in config:
            errors.append(f"missing required key: {key!r}")
    for key, spec in props.items():
        if key not in config:
            continue
        val = config[key]
        expected = spec.get("type")
        if expected == "string" and not isinstance(val, str):
            errors.append(f"{key}: must be a string")
        if expected == "object" and not isinstance(val, dict):
            errors.append(f"{key}: must be a mapping")
        if expected == "array" and not isinstance(val, list):
            errors.append(f"{key}: must be a list")
        if expected == "boolean" and not isinstance(val, bool):
            errors.append(f"{key}: must be boolean")
    if isinstance(config.get("models"), list):
        allowed = set(props.get("models", {}).get("items", {}).get("properties", {}).keys())
        for i, m in enumerate(config["models"]):
            if not isinstance(m, dict):
                errors.append(f"models[{i}]: must be a mapping")
                continue
            for key in ("name", "slug"):
                if not isinstance(m.get(key), str) or not m.get(key).strip():
                    errors.append(f"models[{i}]: required non-empty string {key!r}")
            for key in m:
                if allowed and key not in allowed:
                    errors.append(f"models[{i}]: unknown key {key!r}")
    if isinstance(config.get("counts"), dict):
        counts_cfg = config["counts"]
        table_val = counts_cfg.get("table")
        if table_val is not None and not isinstance(table_val, str):
            errors.append("counts.table: must be a string or null")
        has_table = isinstance(table_val, str) and bool(table_val.strip())
        for key in ("dir", "suffix"):
            val = counts_cfg.get(key)
            if val is not None and not isinstance(val, str):
                errors.append(f"counts.{key}: must be a string")
        if not has_table:
            if not isinstance(counts_cfg.get("dir"), str) or not counts_cfg.get("dir", "").strip():
                errors.append(
                    "counts.dir: must be a non-empty string (or configure counts.table)"
                )
            if not isinstance(counts_cfg.get("suffix"), str) or not counts_cfg.get("suffix", "").strip():
                errors.append(
                    "counts.suffix: must be a non-empty string (or configure counts.table)"
                )
        fp = counts_cfg.get("fractional_policy")
        if fp is not None and fp not in ("reject", "round"):
            errors.append("counts.fractional_policy: must be 'reject' or 'round'")
        cache_mode = config["counts"].get("cache")
        if cache_mode is not None and cache_mode not in ("auto", "on", "off"):
            errors.append("counts.cache: must be 'auto', 'on' or 'off'")
        cache_threshold = config["counts"].get("cache_auto_max_bytes")
        if cache_threshold is not None and (
            isinstance(cache_threshold, bool)
            or not isinstance(cache_threshold, int)
            or cache_threshold < 0
        ):
            errors.append("counts.cache_auto_max_bytes: must be a non-negative integer")
    if "merge_samples_separator" in config:
        sep = config.get("merge_samples_separator")
        if sep is not None and not isinstance(sep, str):
            errors.append("merge_samples_separator: must be a string or null")
    if "preset" in config and config.get("preset") is not None:
        preset_val = config.get("preset")
        if not isinstance(preset_val, str):
            errors.append("preset: must be a string or null")
        elif preset_val not in PRESET_NAMES:
            allowed = ", ".join(PRESET_NAMES)
            errors.append(f"preset: must be one of {allowed} (got {preset_val!r})")
    return errors


def _validate_paired_config(config):
    """Validate optional top-level `paired:` design configuration (issue #22).

    Runs independently of jsonschema so the fallback check rejects the same
    invalid values.  Only fixed subject effects are supported; random/blocking
    schemes are rejected explicitly.
    """
    errors = []
    paired = config.get("paired")
    if paired is None:
        return errors
    if not isinstance(paired, dict):
        errors.append("`paired` must be a mapping (e.g. {subject_column: Subject}) or null")
        return errors
    allowed = {"subject_column", "condition_column", "design", "subject_effect"}
    for key in paired:
        if key not in allowed:
            errors.append(f"unknown `paired` configuration key: {key!r}")
    sc = paired.get("subject_column")
    if not isinstance(sc, str) or not sc.strip():
        errors.append("`paired.subject_column` is required and must be a non-empty string")
    elif sc.strip() in ("Sample names", "File names"):
        errors.append(
            f"`paired.subject_column` cannot be the reserved column {sc.strip()!r}; "
            "use a metadata column with subject IDs"
        )
    cc = paired.get("condition_column")
    if cc is not None and (not isinstance(cc, str) or not cc.strip()):
        errors.append("`paired.condition_column` must be a non-empty string or null")
    elif (
        isinstance(cc, str) and cc.strip() and isinstance(sc, str) and sc.strip()
        and cc.strip() == sc.strip()
    ):
        errors.append("`paired.condition_column` must differ from `paired.subject_column`")
    design = paired.get("design", "auto")
    if design is None:
        design = "auto"
    if design not in ("auto", "paired", "repeated_measures"):
        errors.append(
            "`paired.design` must be one of: auto, paired, repeated_measures "
            f"(got {design!r})"
        )
    se = paired.get("subject_effect", "fixed")
    if se is None:
        se = "fixed"
    if se not in ("fixed",):
        errors.append(
            f"`paired.subject_effect`={se!r} is not supported; only 'fixed' subject effects are "
            "implemented (random/correlated blocking effects such as limma duplicateCorrelation "
            "are not implemented)"
        )
    return errors


def upper_missing(value):
    return not value or value.strip().upper() in _MISSING_TOKENS


def _paired_subject_column(paired_cfg):
    if isinstance(paired_cfg, dict):
        sc = paired_cfg.get("subject_column")
        if isinstance(sc, str) and sc.strip():
            return sc.strip()
    return None


def _validate_qc_config(config):
    """Validate optional `qc:` thresholds/pairing and steps.qc flag.

    Runs independently of jsonschema so the fallback check (when jsonschema is
    not installed) rejects the same invalid values.
    """
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "qc" in steps and not isinstance(steps["qc"], bool):
        errors.append("`steps.qc` must be a boolean")
    qc_cfg = config.get("qc")
    if qc_cfg is None:
        return errors
    if not isinstance(qc_cfg, dict):
        errors.append("`qc` must be a mapping")
        return errors
    allowed = {
        "max_genes", "low_library_factor", "high_library_factor",
        "low_detected_factor", "correlation_threshold",
        "clustering_correlation_threshold", "confounding_threshold",
        "outlier_z", "min_samples", "pairing_columns",
        "sex_check", "sample_identity",
    }
    for key in qc_cfg:
        if key not in allowed:
            errors.append(f"unknown `qc` configuration key: {key!r}")
    ints = {"max_genes": (2, None), "min_samples": (1, None)}
    for key, (lower, upper) in ints.items():
        if key not in qc_cfg:
            continue
        val = qc_cfg[key]
        if isinstance(val, bool) or not isinstance(val, int):
            errors.append(f"`qc.{key}` must be an integer")
        elif val < lower or (upper is not None and val > upper):
            errors.append(f"`qc.{key}` must be >= {lower}")
    ranges = {
        "low_library_factor": (0, None, True),
        "high_library_factor": (0, None, True),
        "low_detected_factor": (0, None, True),
        "correlation_threshold": (-1, 1, False),
        "clustering_correlation_threshold": (-1, 1, False),
        "confounding_threshold": (0, 1, False),
        "outlier_z": (0, None, True),
    }
    for key, (lower, upper, exclusive_lower) in ranges.items():
        if key not in qc_cfg:
            continue
        val = qc_cfg[key]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append(f"`qc.{key}` must be a finite number")
            continue
        if (exclusive_lower and val <= lower) or (not exclusive_lower and val < lower):
            errors.append(f"`qc.{key}` must be {'>' if exclusive_lower else '>='} {lower}")
        if upper is not None and val > upper:
            errors.append(f"`qc.{key}` must be <= {upper}")
    if "pairing_columns" in qc_cfg:
        pc = qc_cfg["pairing_columns"]
        if not isinstance(pc, list) or any(
            not isinstance(x, str) or not x.strip() for x in pc
        ):
            errors.append("`qc.pairing_columns` must be a list of non-empty strings")
    if "sex_check" in qc_cfg:
        errors.extend(_validate_qc_sex_check(qc_cfg["sex_check"]))
    if "sample_identity" in qc_cfg:
        errors.extend(_validate_qc_sample_identity(qc_cfg["sample_identity"]))
    return errors


def _validate_qc_sex_check(sex_cfg):
    """Validate optional `qc.sex_check` opt-in sex-marker diagnostic (issue #46)."""
    errors = []
    if sex_cfg is None:
        return errors
    if not isinstance(sex_cfg, dict):
        errors.append("`qc.sex_check` must be a mapping")
        return errors
    allowed = {
        "enabled", "biological_sex_column", "min_marker_log2_cpm",
        "min_call_margin",
    }
    for key in sex_cfg:
        if key not in allowed:
            errors.append(f"unknown `qc.sex_check` configuration key: {key!r}")
    if "enabled" in sex_cfg:
        val = sex_cfg["enabled"]
        if not isinstance(val, bool):
            errors.append("`qc.sex_check.enabled` must be true or false")
    if "biological_sex_column" in sex_cfg:
        val = sex_cfg["biological_sex_column"]
        if val is not None and (not isinstance(val, str) or not val.strip()):
            errors.append(
                "`qc.sex_check.biological_sex_column` must be a non-empty string or null"
            )
    for key in ("min_marker_log2_cpm", "min_call_margin"):
        if key not in sex_cfg:
            continue
        val = sex_cfg[key]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append(f"`qc.sex_check.{key}` must be a finite number")
        elif val < 0:
            errors.append(f"`qc.sex_check.{key}` must be >= 0")
    return errors


def _validate_qc_sample_identity(identity_cfg):
    """Validate optional `qc.sample_identity` opt-in swap/duplicate diagnostic (issue #46)."""
    errors = []
    if identity_cfg is None:
        return errors
    if not isinstance(identity_cfg, dict):
        errors.append("`qc.sample_identity` must be a mapping")
        return errors
    allowed = {"enabled", "high_similarity_threshold", "duplicate_threshold"}
    for key in identity_cfg:
        if key not in allowed:
            errors.append(f"unknown `qc.sample_identity` configuration key: {key!r}")
    if "enabled" in identity_cfg:
        val = identity_cfg["enabled"]
        if not isinstance(val, bool):
            errors.append("`qc.sample_identity.enabled` must be true or false")
    vals = {}
    for key in ("high_similarity_threshold", "duplicate_threshold"):
        if key not in identity_cfg:
            vals[key] = 0.98 if key == "high_similarity_threshold" else 0.999
            continue
        val = identity_cfg[key]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append(f"`qc.sample_identity.{key}` must be a finite number")
            continue
        if val < 0 or val > 1:
            errors.append(f"`qc.sample_identity.{key}` must be in [0, 1]")
            continue
        vals[key] = float(val)
    if (
        "high_similarity_threshold" in vals
        and "duplicate_threshold" in vals
        and vals["duplicate_threshold"] < vals["high_similarity_threshold"]
    ):
        errors.append(
            "`qc.sample_identity.duplicate_threshold` must be >= "
            "`qc.sample_identity.high_similarity_threshold`"
        )
    return errors


def _validate_de_comparison_config(config):
    """Validate optional `de_comparison:` thresholds and steps.de_comparison.

    Runs independently of jsonschema so the fallback check rejects the same
    invalid values.
    """
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "de_comparison" in steps and not isinstance(
        steps["de_comparison"], bool
    ):
        errors.append("`steps.de_comparison` must be a boolean")
    dc_cfg = config.get("de_comparison")
    if dc_cfg is None:
        return errors
    if not isinstance(dc_cfg, dict):
        errors.append("`de_comparison` must be a mapping")
        return errors
    allowed = {"padj_cutoff", "lfc_cutoff", "max_upset_intersections", "consensus"}
    for key in dc_cfg:
        if key not in allowed:
            errors.append(f"unknown `de_comparison` configuration key: {key!r}")
    if "padj_cutoff" in dc_cfg:
        val = dc_cfg["padj_cutoff"]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append("`de_comparison.padj_cutoff` must be a finite number")
        elif val <= 0 or val > 1:
            errors.append("`de_comparison.padj_cutoff` must be > 0 and <= 1")
    if "lfc_cutoff" in dc_cfg:
        val = dc_cfg["lfc_cutoff"]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append("`de_comparison.lfc_cutoff` must be a finite number")
        elif val <= 0:
            errors.append("`de_comparison.lfc_cutoff` must be > 0")
    if "max_upset_intersections" in dc_cfg:
        val = dc_cfg["max_upset_intersections"]
        if isinstance(val, bool) or not isinstance(val, int) or val < 1:
            errors.append("`de_comparison.max_upset_intersections` must be an integer >= 1")
    if "consensus" in dc_cfg:
        consensus = dc_cfg["consensus"]
        if consensus is None:
            errors.append("`de_comparison.consensus` must be a mapping (not null)")
        elif not isinstance(consensus, dict):
            errors.append("`de_comparison.consensus` must be a mapping")
        else:
            consensus_allowed = {"enabled", "min_methods", "padj_cutoff", "lfc_cutoff"}
            for key in consensus:
                if key not in consensus_allowed:
                    errors.append(
                        f"unknown `de_comparison.consensus` configuration key: {key!r}"
                    )
            if "enabled" in consensus and not isinstance(consensus["enabled"], bool):
                errors.append("`de_comparison.consensus.enabled` must be a boolean")
            if "min_methods" in consensus:
                val = consensus["min_methods"]
                if isinstance(val, bool) or not isinstance(val, int) or val < 1:
                    errors.append(
                        "`de_comparison.consensus.min_methods` must be an integer >= 1"
                    )
            if "padj_cutoff" in consensus:
                val = consensus["padj_cutoff"]
                if (
                    isinstance(val, bool)
                    or not isinstance(val, (int, float))
                    or not math.isfinite(val)
                ):
                    errors.append(
                        "`de_comparison.consensus.padj_cutoff` must be a finite number"
                    )
                elif val <= 0 or val > 1:
                    errors.append(
                        "`de_comparison.consensus.padj_cutoff` must be > 0 and <= 1"
                    )
            if "lfc_cutoff" in consensus:
                val = consensus["lfc_cutoff"]
                if (
                    isinstance(val, bool)
                    or not isinstance(val, (int, float))
                    or not math.isfinite(val)
                ):
                    errors.append(
                        "`de_comparison.consensus.lfc_cutoff` must be a finite number"
                    )
                elif val <= 0:
                    errors.append("`de_comparison.consensus.lfc_cutoff` must be > 0")
    return errors


def _validate_preset_config(config):
    """Validate optional top-level `preset` selection (issue #48).

    Expansion itself is performed by step_registry; explicit ``steps.*`` flags
    always override the preset.  Returns ``(errors, preset_name)``.
    """
    errors = []
    raw = config.get("preset")
    if raw is None:
        return errors, None
    if not isinstance(raw, str):
        errors.append(
            "`preset` must be a string or null; known presets: "
            + ", ".join(PRESET_NAMES)
        )
        return errors, None
    try:
        return errors, config_preset(config)
    except ValueError as exc:
        errors.append(str(exc))
        return errors, None


def _validate_gene_lookup_config(config):
    """Validate optional steps.gene_lookup flag (issue #19)."""
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "gene_lookup" in steps and not isinstance(
        steps["gene_lookup"], bool
    ):
        errors.append("`steps.gene_lookup` must be a boolean")
    return errors


def _validate_gene_panels_config(config):
    """Validate optional steps.gene_panels flag and `gene_panels:` options."""
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "gene_panels" in steps and not isinstance(
        steps["gene_panels"], bool
    ):
        errors.append("`steps.gene_panels` must be a boolean")
    try:
        from gene_panels import normalize_gene_panels_config
    except Exception as exc:  # pragma: no cover - import failure path
        errors.append(f"cannot validate gene_panels configuration: {exc}")
        return errors
    try:
        normalize_gene_panels_config(config.get("gene_panels"))
    except ValueError as exc:
        errors.append(str(exc))
    return errors


def _validate_advanced_steps_config(config):
    """Validate opt-in advanced interpretation flags/sections."""
    errors = []
    steps = config.get("steps")
    advanced_ids = (
        "de_uncertainty", "enrichment_modules", "pathway_activity_de",
        "plant_annotation", "regulator_activity", "contrast_meta",
        "robustness", "isoform_dtu", "external_validation",
        "reporting_checklist",
    )
    if isinstance(steps, dict):
        for sid in advanced_ids:
            if sid in steps and not isinstance(steps[sid], bool):
                errors.append(f"`steps.{sid}` must be a boolean")
    section_keys = {
        "de_uncertainty": {"padj_threshold", "lfc_threshold", "padj_thresholds", "lfc_thresholds"},
        "enrichment_modules": {"padj_threshold", "jaccard_threshold", "max_terms", "min_leading_edge"},
        "pathway_activity_de": {"padj_threshold"},
        "plant_annotation": {"tf_mapping", "cazy_mapping", "mapman_mapping", "external_db_dir"},
        "regulator_activity": {
            "tf_targets", "plantregmap_file", "plantregmap_profile",
            "plantregmap_evidence", "max_targets_per_tf",
            "min_targets", "top_targets", "min_correlation",
        },
        "contrast_meta": {"contrast_groups", "padj_threshold", "lfc_threshold"},
        "robustness": {
            "models", "padj_threshold", "lfc_threshold", "surrogate_pcs",
            "max_models", "edger_ql_loo", "edger_ql_max_loo_samples",
            "voom_sample_weights", "correlated_subject_sensitivity",
            "paired_correlated_min_subjects",
        },
        "isoform_dtu": {"transcript_counts", "bam_dir", "annotation_gff3", "cores", "models", "padj_threshold", "lfc_threshold"},
        "external_validation": {"shared_db", "reference_species", "replication_tables"},
        "reporting_checklist": set(),
    }
    for sid, allowed in section_keys.items():
        sec = config.get(sid)
        if sec is None:
            continue
        if not isinstance(sec, dict):
            errors.append(f"`{sid}` must be a mapping")
            continue
        unknown = sorted(set(sec) - allowed)
        if unknown:
            errors.append(f"unknown `{sid}` configuration key(s): {', '.join(unknown)}")
        for key in ("padj_threshold", "lfc_threshold", "jaccard_threshold", "min_correlation"):
            if key in sec:
                val = sec[key]
                if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
                    errors.append(f"`{sid}.{key}` must be a finite number")
                elif key in ("padj_threshold", "jaccard_threshold", "min_correlation") and not (0 <= val <= 1):
                    errors.append(f"`{sid}.{key}` must be between 0 and 1")
                elif key == "lfc_threshold" and val < 0:
                    errors.append(f"`{sid}.{key}` must be >= 0")
        for key in ("max_terms", "min_leading_edge", "min_targets", "top_targets", "surrogate_pcs", "max_models", "cores",
                    "edger_ql_max_loo_samples", "paired_correlated_min_subjects"):
            if key in sec:
                val = sec[key]
                min_val = 0
                if key == "edger_ql_max_loo_samples":
                    min_val = 4
                elif key == "paired_correlated_min_subjects":
                    min_val = 2
                if isinstance(val, bool) or not isinstance(val, int) or val < min_val:
                    errors.append(f"`{sid}.{key}` must be an integer >= {min_val}")
        for key in ("edger_ql_loo", "voom_sample_weights", "correlated_subject_sensitivity"):
            if key in sec and not isinstance(sec[key], bool):
                errors.append(f"`{sid}.{key}` must be a boolean")
        for key in ("padj_thresholds", "lfc_thresholds"):
            if key in sec:
                val = sec[key]
                if not isinstance(val, list) or not val:
                    errors.append(f"`{sid}.{key}` must be a non-empty list of numbers")
                else:
                    for v in val:
                        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
                            errors.append(f"`{sid}.{key}` must contain finite numbers")
                            break
        if sid == "contrast_meta" and "contrast_groups" in sec:
            cg = sec["contrast_groups"]
            if not isinstance(cg, dict):
                errors.append("`contrast_meta.contrast_groups` must be a mapping")
            else:
                for g, vals in cg.items():
                    if not isinstance(vals, (list, tuple, str)):
                        errors.append(f"`contrast_meta.contrast_groups.{g}` must be a list of model slugs")
        if sid == "isoform_dtu" and "transcript_counts" in sec:
            tc = sec["transcript_counts"]
            if tc is not None and (not isinstance(tc, str) or not tc.strip()):
                errors.append("`isoform_dtu.transcript_counts` must be a non-empty string or null")
    return errors


def _validate_merged_models_config(config):
    """Validate opt-in merged_models config and steps.merged_models flag (#82)."""
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "merged_models" in steps and not isinstance(
        steps["merged_models"], bool
    ):
        errors.append("`steps.merged_models` must be a boolean")
    try:
        from merged_models import validate_merged_models_config
    except Exception as exc:  # pragma: no cover - import failure path
        errors.append(f"cannot validate merged_models configuration: {exc}")
        return errors
    errors.extend(validate_merged_models_config(config))
    return errors


def _validate_modern_de_correlation_config(config, root):
    """Validate opt-in modern_de correlation mode (issue #88).

    Runs independently of jsonschema so the fallback path rejects non-numeric
    or constant predictors, insufficient complete samples, invalid log-Pearson
    options and precomputed-table schema/checksum mismatches.
    """
    errors = []
    try:
        from correlation_config import validate_correlation_config
    except Exception as exc:  # pragma: no cover - import failure path
        return [f"cannot validate correlation configuration: {exc}"]
    corr_errors, _ = validate_correlation_config(config, root)
    errors.extend(corr_errors)
    return errors


def _validate_peaks_de_config(config):
    """Validate opt-in peaks_de config and steps.peaks_de flag (#89)."""
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "peaks_de" in steps and not isinstance(
        steps["peaks_de"], bool
    ):
        errors.append("`steps.peaks_de` must be a boolean")
    try:
        from peaks_de import validate_peaks_de_config
    except Exception as exc:  # pragma: no cover - import failure path
        errors.append(f"cannot validate peaks_de configuration: {exc}")
        return errors
    errors.extend(validate_peaks_de_config(config))
    return errors


def _validate_de_excel_config(config):
    """Validate optional `de_excel:` options and steps.de_excel (issue #27).

    Runs independently of jsonschema so the fallback check rejects the same
    invalid values.
    """
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "de_excel" in steps and not isinstance(
        steps["de_excel"], bool
    ):
        errors.append("`steps.de_excel` must be a boolean")
    section = config.get("de_excel")
    if section is None:
        return errors
    if not isinstance(section, dict):
        errors.append("`de_excel` must be a mapping")
        return errors
    allowed = {
        "top_n", "padj_threshold", "lfc_threshold", "max_genes",
        "max_models", "max_formatted_cells",
        "include_genes", "exclude_genes", "gene_order_file", "group_column",
        "compact_visuals", "compact_visuals_max_rows", "compact_visuals_max_columns",
    }
    for key in section:
        if key not in allowed:
            errors.append(f"unknown `de_excel` configuration key: {key!r}")
    if "top_n" in section:
        top_n = section["top_n"]
        if not isinstance(top_n, list) or not top_n:
            errors.append("`de_excel.top_n` must be a non-empty list of positive integers")
        else:
            seen = set()
            for value in top_n:
                if isinstance(value, bool) or not isinstance(value, int) or value < 1:
                    errors.append("`de_excel.top_n` must contain positive integers")
                    break
                if value in seen:
                    errors.append("`de_excel.top_n` must not contain duplicate values")
                    break
                seen.add(value)
    if "padj_threshold" in section:
        val = section["padj_threshold"]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append("`de_excel.padj_threshold` must be a finite number")
        elif val < 0 or val > 1:
            errors.append("`de_excel.padj_threshold` must be between 0 and 1")
    if "lfc_threshold" in section:
        val = section["lfc_threshold"]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append("`de_excel.lfc_threshold` must be a finite number")
        elif val < 0:
            errors.append("`de_excel.lfc_threshold` must be >= 0")
    for key in ("max_genes", "max_models"):
        if key not in section:
            continue
        val = section[key]
        if val is None:
            continue
        if isinstance(val, bool) or not isinstance(val, int) or val < 1:
            errors.append(f"`de_excel.{key}` must be a positive integer or null")
    if "max_formatted_cells" in section:
        val = section["max_formatted_cells"]
        if isinstance(val, bool) or not isinstance(val, int) or val < 0:
            errors.append("`de_excel.max_formatted_cells` must be an integer >= 0")
    normalized_lists = {}
    for key in ("include_genes", "exclude_genes"):
        if key not in section:
            continue
        val = section[key]
        if not isinstance(val, list):
            errors.append(f"`de_excel.{key}` must be a list of non-empty gene ID strings")
            continue
        seen = set()
        cleaned = []
        for item in val:
            if not isinstance(item, str) or not item.strip():
                errors.append(f"`de_excel.{key}` must contain non-empty gene ID strings")
                break
            gid = item.strip()
            if gid in seen:
                errors.append(f"`de_excel.{key}` contains duplicate gene ID {gid!r}")
                break
            seen.add(gid)
            cleaned.append(gid)
        normalized_lists[key] = set(cleaned)
    overlap = sorted(
        normalized_lists.get("include_genes", set())
        & normalized_lists.get("exclude_genes", set())
    )
    if overlap:
        errors.append(
            "`de_excel.include_genes` and `de_excel.exclude_genes` conflict for "
            f"gene ID(s): {', '.join(overlap)}"
        )
    for key in ("gene_order_file", "group_column"):
        if key in section and section[key] is not None:
            val = section[key]
            if not isinstance(val, str) or not val.strip():
                errors.append(f"`de_excel.{key}` must be a non-empty string or null")
    if "compact_visuals" in section and not isinstance(section["compact_visuals"], bool):
        errors.append("`de_excel.compact_visuals` must be a boolean")
    for key in ("compact_visuals_max_rows", "compact_visuals_max_columns"):
        if key in section:
            val = section[key]
            if isinstance(val, bool) or not isinstance(val, int) or val < 0:
                errors.append(f"`de_excel.{key}` must be an integer >= 0")
    return errors


_CANONICAL_BUILTIN_COLLECTION_IDS = frozenset({
    "go", "go_bp", "go_cc", "go_mf", "kegg", "reactome", "plant_reactome",
    "mapman", "wikipathways", "interpro", "hallmark", "dgn", "ncg", "do",
    "disease_ontology", "disgenet",
})


def _known_collection_ids(config, root):
    """Built-in collection ids (all shipped profiles) + effective custom ids."""
    ids = set(_CANONICAL_BUILTIN_COLLECTION_IDS)
    root_path = Path(root)
    for candidate in (
        root_path / "config" / "organisms.yaml",
        root_path / "workflow" / "organisms.yaml",
    ):
        if candidate.is_file():
            try:
                data = yaml.safe_load(candidate.read_text(encoding="utf-8")) or {}
                profiles = data.get("profiles", data) if isinstance(data, dict) else {}
                if isinstance(profiles, dict):
                    for prof in profiles.values():
                        if isinstance(prof, dict):
                            for key in ("gene_sets", "special_sets"):
                                for item in prof.get(key) or []:
                                    if isinstance(item, str) and item.strip():
                                        ids.add(item.strip())
            except Exception:
                pass
    profile = {}
    try:
        from analysis_plan import resolve_organism_profile
        resolved = resolve_organism_profile(config, root)
        if isinstance(resolved, dict):
            profile = resolved
    except Exception:
        profile = _custom_effective_organism(config, root)
    custom_ids = set()
    if isinstance(profile, dict):
        for key in ("gene_sets", "special_sets"):
            for item in profile.get(key) or []:
                if isinstance(item, str) and item.strip():
                    ids.add(item.strip())
        raw_custom = profile.get("custom_gene_sets")
        entries = []
        if isinstance(raw_custom, list):
            entries = raw_custom
        elif isinstance(raw_custom, dict):
            entries = [raw_custom] if "id" in raw_custom else list(raw_custom.values())
        for ent in entries:
            if isinstance(ent, dict):
                sid = ent.get("id")
                if isinstance(sid, str) and sid.strip():
                    ids.add(sid.strip())
                    custom_ids.add(sid.strip())
    return ids, custom_ids


def _validate_enrichment_summary_config(config, root):
    """Validate optional `enrichment_summary:` named sets and step flag (#85).

    Runs independently of jsonschema so the fallback check rejects the same
    invalid values.  Duplicates, unknown collection/model ids, empty lists and
    invalid per-set profile options are explicit errors; declaration order is
    preserved.
    """
    errors = []
    steps = config.get("steps")
    step_flag_present = isinstance(steps, dict) and "enrichment_summary" in steps
    step_flag_val = None
    if step_flag_present:
        step_flag_val = steps.get("enrichment_summary")
        if not isinstance(step_flag_val, bool):
            errors.append("`steps.enrichment_summary` must be a boolean")
    raw = config.get("enrichment_summary")
    if raw is None:
        if step_flag_val is True:
            errors.append(
                "`steps.enrichment_summary` is true but no `enrichment_summary:` "
                "configuration block is defined; provide a non-empty `sets` list"
            )
        return errors
    known_ids, custom_ids = _known_collection_ids(config, root)
    _normalized, norm_errors = _normalize_enrichment_summary_options(
        raw,
        models=config.get("models"),
        known_collection_ids=known_ids,
        custom_collection_ids=custom_ids,
    )
    errors.extend(norm_errors)
    return errors

def _validate_large_dataset_config(config):
    """Validate optional `large_dataset:` reporting policy block (issue #90).

    Runs independently of jsonschema so the fallback check rejects the same
    invalid values with actionable messages (mode, seed, thresholds, caps,
    consistency of auto mode with thresholds).
    """
    if "large_dataset" not in config:
        return [], "not configured (disabled: mode resolves to never; legacy reporting unchanged)"
    raw = config.get("large_dataset")
    cfg, errors = _normalize_large_dataset_config(raw)
    detail = (
        f"mode={cfg.get('mode')}; seed={cfg.get('seed')}; "
        f"thresholds={cfg.get('thresholds')}; caps={cfg.get('caps')}"
    )
    if raw is None:
        detail = "large_dataset is null (disabled: resolves to mode never)"
    if errors:
        detail = "invalid large_dataset configuration"
    return errors, detail


def _validate_run_manifest_config(config):
    """Validate optional `run_manifest:` options and steps.run_manifest flag.

    Runs independently of jsonschema so the fallback schema check rejects the
    same invalid values.
    """
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "run_manifest" in steps and not isinstance(steps["run_manifest"], bool):
        errors.append("`steps.run_manifest` must be a boolean")
    section = config.get("run_manifest")
    if section is None:
        return errors
    if not isinstance(section, dict):
        errors.append("`run_manifest` must be a mapping")
        return errors
    allowed = {"collect_r_packages", "rscript_timeout_seconds", "env_file"}
    for key in section:
        if key not in allowed:
            errors.append(f"unknown `run_manifest` configuration key: {key!r}")
    if "collect_r_packages" in section and not isinstance(section["collect_r_packages"], bool):
        errors.append("`run_manifest.collect_r_packages` must be a boolean")
    if "rscript_timeout_seconds" in section:
        val = section["rscript_timeout_seconds"]
        if (isinstance(val, bool) or not isinstance(val, (int, float))
                or not math.isfinite(val) or val <= 0):
            errors.append("`run_manifest.rscript_timeout_seconds` must be a finite number > 0")
    if "env_file" in section:
        val = section["env_file"]
        if not isinstance(val, str) or not val.strip():
            errors.append("`run_manifest.env_file` must be a non-empty string")
    return errors


def _validate_publication_config(config):
    """Validate `steps.publication` (global publication materials flag)."""
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "publication" in steps and not isinstance(
        steps["publication"], bool
    ):
        errors.append("`steps.publication` must be a boolean")
    return errors


def _validate_cross_model_config(config):
    """Validate optional `cross_model:` thresholds and steps.cross_model flag.

    Runs independently of jsonschema so the fallback check (when jsonschema is
    not installed) rejects the same invalid values.
    """
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "cross_model" in steps and not isinstance(steps["cross_model"], bool):
        errors.append("`steps.cross_model` must be a boolean")
    cm = config.get("cross_model")
    if cm is None:
        return errors
    if not isinstance(cm, dict):
        errors.append("`cross_model` must be a mapping")
        return errors
    allowed = {
        "padj_threshold", "lfc_threshold", "top_genes", "max_intersections",
        "min_common_genes", "similarity_method", "cluster_correlation_threshold",
        "gene_cluster_k",
    }
    for key in cm:
        if key not in allowed:
            errors.append(f"unknown `cross_model` configuration key: {key!r}")
    numbers = {
        "padj_threshold": (0, 1, False),
        "lfc_threshold": (0, None, False),
        "cluster_correlation_threshold": (-1, 1, False),
    }
    for key, (lower, upper, exclusive_lower) in numbers.items():
        if key not in cm:
            continue
        val = cm[key]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append(f"`cross_model.{key}` must be a finite number")
            continue
        if (exclusive_lower and val <= lower) or (not exclusive_lower and val < lower):
            errors.append(f"`cross_model.{key}` must be {'>' if exclusive_lower else '>='} {lower}")
        if upper is not None and val > upper:
            errors.append(f"`cross_model.{key}` must be <= {upper}")
    ints = {
        "top_genes": 1,
        "max_intersections": 1,
        "min_common_genes": 1,
        "gene_cluster_k": 2,
    }
    for key, lower in ints.items():
        if key not in cm:
            continue
        val = cm[key]
        if isinstance(val, bool) or not isinstance(val, int):
            errors.append(f"`cross_model.{key}` must be an integer")
        elif val < lower:
            errors.append(f"`cross_model.{key}` must be >= {lower}")
    if "similarity_method" in cm:
        val = cm["similarity_method"]
        if val not in ("spearman", "pearson"):
            errors.append("`cross_model.similarity_method` must be 'spearman' or 'pearson'")
    return errors


_SUPPORTED_LOCALES = {"en", "ru"}


def _validate_locale_config(config):
    """Validate locale selection (top-level, ui.locale, reports.locale)."""
    errors = []
    if "locale" in config:
        val = config.get("locale")
        if not isinstance(val, str) or val not in _SUPPORTED_LOCALES:
            errors.append("`locale` must be one of: en, ru")
    for section_key in ("ui", "reports"):
        if section_key not in config:
            continue
        section = config.get(section_key)
        if not isinstance(section, dict):
            errors.append(f"`{section_key}` must be a mapping")
            continue
        for key in section:
            if key != "locale":
                errors.append(f"unknown `{section_key}` configuration key: {key!r}")
        if "locale" in section:
            val = section.get("locale")
            if not isinstance(val, str) or val not in _SUPPORTED_LOCALES:
                errors.append(f"`{section_key}.locale` must be one of: en, ru")
    return errors


def _validate_reporting_config(config):
    """Validate optional `reporting.redaction` config (issue #52)."""
    errors = []
    if "reporting" not in config:
        return errors
    rep = config.get("reporting")
    if rep is None:
        return errors
    if not isinstance(rep, dict):
        errors.append("`reporting` must be a mapping")
        return errors
    allowed_rep = {
        "redaction", "share_mode", "enabled", "mode",
        "sensitive_columns", "identifier_columns", "mask_columns", "auto_identifiers",
    }
    for key in rep:
        if key not in allowed_rep:
            errors.append(f"unknown `reporting` configuration key: {key!r}")
    allowed_red = {
        "enabled", "mode", "share_mode", "sensitive_columns", "identifier_columns",
        "mask_columns", "auto_identifiers", "mask_value",
    }
    red = rep.get("redaction")
    if red is not None:
        if not isinstance(red, dict):
            errors.append("`reporting.redaction` must be a mapping")
            red = {}
        else:
            for key in red:
                if key not in allowed_red:
                    errors.append(f"unknown `reporting.redaction` configuration key: {key!r}")

    def check_policy(policy, prefix):
        for key in ("enabled", "share_mode", "auto_identifiers"):
            if key in policy and policy[key] is not None and not isinstance(policy[key], bool):
                errors.append(f"`{prefix}.{key}` must be true or false")
        if "mode" in policy and policy["mode"] is not None:
            mode = policy["mode"]
            if not isinstance(mode, str) or mode.strip().lower() not in ("local", "share"):
                errors.append(f"`{prefix}.mode` must be 'local' or 'share'")
        for key in ("sensitive_columns", "identifier_columns", "mask_columns"):
            if key not in policy or policy[key] is None:
                continue
            val = policy[key]
            if not isinstance(val, list) or any(
                not isinstance(x, str) or not x.strip() for x in val
            ):
                errors.append(f"`{prefix}.{key}` must be a list of non-empty strings")
        if "mask_value" in policy and policy["mask_value"] is not None:
            mv = policy["mask_value"]
            if not isinstance(mv, str) or not mv.strip():
                errors.append(f"`{prefix}.mask_value` must be a non-empty string")
        enabled_val = policy.get("enabled")
        mode_val = policy.get("mode")
        share_val = policy.get("share_mode")
        share_effective = (
            (isinstance(mode_val, str) and mode_val.strip().lower() == "share")
            or share_val is True
        )
        if enabled_val is False and share_effective:
            errors.append(f"`{prefix}.enabled=false` conflicts with share mode")

    check_policy(rep, "reporting")
    if isinstance(red, dict):
        check_policy(red, "reporting.redaction")
    try:
        from report_redaction import normalize_redaction_config
        normalize_redaction_config(config)
    except ValueError as exc:
        if str(exc) not in "\n".join(errors):
            errors.append(str(exc))
    return errors


def _validate_dashboard_config(config):
    """Validate optional `dashboard:` options and steps.dashboard flag.

    Runs independently of jsonschema so the fallback check rejects the same
    invalid values.
    """
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "dashboard" in steps and not isinstance(steps["dashboard"], bool):
        errors.append("`steps.dashboard` must be a boolean")
    dash = config.get("dashboard")
    if dash is None:
        return errors
    if not isinstance(dash, dict):
        errors.append("`dashboard` must be a mapping")
        return errors
    allowed = {
        "padj_threshold", "lfc_threshold", "max_volcano_points",
        "max_heatmap_genes", "max_geneset_heatmap_rows", "max_table_rows",
        "locale",
    }
    for key in dash:
        if key not in allowed:
            errors.append(f"unknown `dashboard` configuration key: {key!r}")
    if "locale" in dash:
        val = dash.get("locale")
        if not isinstance(val, str) or val not in _SUPPORTED_LOCALES:
            errors.append("`dashboard.locale` must be one of: en, ru")
    numbers = {
        "padj_threshold": (0, 1, True),
        "lfc_threshold": (0, None, False),
    }
    for key, (lower, upper, exclusive_lower) in numbers.items():
        if key not in dash:
            continue
        val = dash[key]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append(f"`dashboard.{key}` must be a finite number")
            continue
        if (exclusive_lower and val <= lower) or (not exclusive_lower and val < lower):
            errors.append(f"`dashboard.{key}` must be {'>' if exclusive_lower else '>='} {lower}")
        if upper is not None and val > upper:
            errors.append(f"`dashboard.{key}` must be <= {upper}")
    ints = {
        "max_volcano_points": 10,
        "max_heatmap_genes": 2,
        "max_geneset_heatmap_rows": 1,
        "max_table_rows": 10,
    }
    for key, lower in ints.items():
        if key not in dash:
            continue
        val = dash[key]
        if isinstance(val, bool) or not isinstance(val, int):
            errors.append(f"`dashboard.{key}` must be an integer")
        elif val < lower:
            errors.append(f"`dashboard.{key}` must be >= {lower}")
    return errors


def _validate_gene_families_config(config):
    """Validate optional `gene_families:` options and steps.gene_families flag."""
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "gene_families" in steps and not isinstance(
        steps["gene_families"], bool
    ):
        errors.append("`steps.gene_families` must be a boolean")
    section = config.get("gene_families")
    if section is None:
        return errors
    if not isinstance(section, dict):
        errors.append("`gene_families` must be a mapping")
        return errors
    allowed = {
        "sources", "custom_table", "import_orthogroups", "shared_db", "query_fasta",
        "ensembl_release", "refresh", "timeout", "min_family_size",
    }
    allowed_sources = {
        "hgnc_gene_groups", "ensembl_paralogues", "eggnog_og", "pfam",
        "mapman_bin", "custom_table", "import_orthogroups",
        "shared_orthofinder_db", "shared_orthofinder_db_diamond", "diamond_self_clusters",
    }
    for key in section:
        if key not in allowed:
            errors.append(f"unknown `gene_families` configuration key: {key!r}")
    if "sources" in section:
        val = section["sources"]
        if isinstance(val, str):
            if val.strip().casefold() != "auto":
                errors.append("`gene_families.sources` must be 'auto' or a list of source ids")
        elif isinstance(val, list):
            if not val:
                errors.append("`gene_families.sources` must not be empty")
            for item in val:
                if not isinstance(item, str) or item not in allowed_sources:
                    errors.append(
                        "`gene_families.sources` contains an unknown source id: "
                        f"{item!r} (allowed: {sorted(allowed_sources)})"
                    )
                    break
        else:
            errors.append("`gene_families.sources` must be 'auto' or a list of source ids")
    for key in ("custom_table", "import_orthogroups", "query_fasta"):
        if key in section and section[key] is not None:
            if not isinstance(section[key], str) or not section[key].strip():
                errors.append(f"`gene_families.{key}` must be a non-empty string or null")
    if "shared_db" in section and section["shared_db"] is not None:
        shared = section["shared_db"]
        if isinstance(shared, str):
            if not shared.strip():
                errors.append("`gene_families.shared_db` path must not be empty")
        elif isinstance(shared, dict):
            allowed_shared = {"path", "registry_id", "diamond", "fallback_de_novo"}
            for key in shared:
                if key not in allowed_shared:
                    errors.append(f"unknown `gene_families.shared_db` key: {key!r}")
            if not isinstance(shared.get("path"), str) or not shared.get("path", "").strip():
                errors.append("`gene_families.shared_db.path` must be a non-empty string")
            if "registry_id" in shared and shared["registry_id"] is not None:
                if not isinstance(shared["registry_id"], str) or not shared["registry_id"].strip():
                    errors.append("`gene_families.shared_db.registry_id` must be a non-empty string or null")
            diamond_allowed = {
                "executable", "threads", "evalue", "max_targets", "pident",
                "query_cover", "subject_cover", "bitscore_ratio", "mode",
                "extra_args", "query_id_regex", "query_strip_version",
            }
            fallback_allowed = diamond_allowed | {"enabled", "mcl_executable", "mcl_inflation", "min_cluster_size"}
            for block_key, allowed_keys in (
                ("diamond", diamond_allowed),
                ("fallback_de_novo", fallback_allowed),
            ):
                if block_key not in shared or shared[block_key] is None:
                    continue
                block = shared[block_key]
                if not isinstance(block, dict):
                    errors.append(f"`gene_families.shared_db.{block_key}` must be a mapping")
                    continue
                for key in block:
                    if key not in allowed_keys:
                        errors.append(
                            f"unknown `gene_families.shared_db.{block_key}` key: {key!r}"
                        )
                for key in ("executable", "mcl_executable", "query_id_regex"):
                    if key in block and block[key] is not None:
                        if not isinstance(block[key], str) or not block[key].strip():
                            errors.append(
                                f"`gene_families.shared_db.{block_key}.{key}` must be a non-empty string"
                            )
                for key in ("threads", "max_targets", "min_cluster_size"):
                    if key in block and block[key] is not None:
                        val = block[key]
                        if isinstance(val, bool) or not isinstance(val, int) or val < 1:
                            errors.append(
                                f"`gene_families.shared_db.{block_key}.{key}` must be an integer >= 1"
                            )
                for key in ("evalue", "mcl_inflation"):
                    if key in block and block[key] is not None:
                        val = block[key]
                        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val) or val <= 0:
                            errors.append(
                                f"`gene_families.shared_db.{block_key}.{key}` must be a finite number > 0"
                            )
                for key in ("query_cover", "subject_cover", "bitscore_ratio"):
                    if key in block and block[key] is not None:
                        val = block[key]
                        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val) or val < 0 or val > 1:
                            errors.append(
                                f"`gene_families.shared_db.{block_key}.{key}` must be between 0 and 1"
                            )
                if "pident" in block and block["pident"] is not None:
                    val = block["pident"]
                    if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val) or val < 0 or val > 100:
                        errors.append(
                            f"`gene_families.shared_db.{block_key}.pident` must be between 0 and 100"
                        )
                if "mode" in block and block["mode"] is not None:
                    if block["mode"] not in (
                        "fast", "mid-sensitive", "sensitive", "more-sensitive", "very-sensitive"
                    ):
                        errors.append(
                            f"`gene_families.shared_db.{block_key}.mode` has unsupported value"
                        )
                if "enabled" in block and not isinstance(block["enabled"], bool):
                    errors.append(f"`gene_families.shared_db.{block_key}.enabled` must be a boolean")
                if "query_strip_version" in block and not isinstance(block["query_strip_version"], bool):
                    errors.append(
                        f"`gene_families.shared_db.{block_key}.query_strip_version` must be a boolean"
                    )
                if "extra_args" in block and block["extra_args"] is not None:
                    if not isinstance(block["extra_args"], (list, str)):
                        errors.append(
                            f"`gene_families.shared_db.{block_key}.extra_args` must be a list or string"
                        )
        else:
            errors.append("`gene_families.shared_db` must be a path string, mapping or null")
    if "ensembl_release" in section and section["ensembl_release"] is not None:
        val = section["ensembl_release"]
        if isinstance(val, bool):
            errors.append("`gene_families.ensembl_release` must be a positive integer or null")
        elif isinstance(val, int):
            if val < 1:
                errors.append("`gene_families.ensembl_release` must be >= 1")
        elif isinstance(val, str):
            if not val.strip():
                errors.append("`gene_families.ensembl_release` must be a non-empty string or null")
        else:
            errors.append("`gene_families.ensembl_release` must be a positive integer, string or null")
    if "refresh" in section and not isinstance(section["refresh"], bool):
        errors.append("`gene_families.refresh` must be a boolean")
    if "timeout" in section:
        val = section["timeout"]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val) or val <= 0:
            errors.append("`gene_families.timeout` must be a finite number > 0")
    if "min_family_size" in section:
        val = section["min_family_size"]
        if isinstance(val, bool) or not isinstance(val, int) or val < 1:
            errors.append("`gene_families.min_family_size` must be an integer >= 1")
    return errors


def _validate_overview_config(config):
    """Validate optional `overview:` thresholds/caps and steps.overview flag."""
    errors = []
    steps = config.get("steps")
    if isinstance(steps, dict) and "overview" in steps and not isinstance(steps["overview"], bool):
        errors.append("`steps.overview` must be a boolean")
    section = config.get("overview")
    if section is None:
        return errors
    if not isinstance(section, dict):
        errors.append("`overview` must be a mapping")
        return errors
    allowed = {
        "padj_threshold", "lfc_threshold", "min_models", "max_gene_findings",
        "max_family_findings", "max_qc_findings", "max_families_embedded",
        "max_family_members_embedded", "locale",
    }
    for key in section:
        if key not in allowed:
            errors.append(f"unknown `overview` configuration key: {key!r}")
    if "locale" in section:
        val = section.get("locale")
        if not isinstance(val, str) or val not in _SUPPORTED_LOCALES:
            errors.append("`overview.locale` must be one of: en, ru")
    if "padj_threshold" in section:
        val = section["padj_threshold"]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append("`overview.padj_threshold` must be a finite number")
        elif val <= 0 or val > 1:
            errors.append("`overview.padj_threshold` must be > 0 and <= 1")
    if "lfc_threshold" in section:
        val = section["lfc_threshold"]
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append("`overview.lfc_threshold` must be a finite number")
        elif val < 0:
            errors.append("`overview.lfc_threshold` must be >= 0")
    for key in (
        "min_models", "max_gene_findings", "max_family_findings",
        "max_qc_findings", "max_families_embedded", "max_family_members_embedded",
    ):
        if key not in section:
            continue
        val = section[key]
        if isinstance(val, bool) or not isinstance(val, int) or val < 1:
            errors.append(f"`overview.{key}` must be an integer >= 1")
    return errors


_CUSTOM_SET_RESERVED_IDS = {
    "go_bp", "go_cc", "go_mf", "go", "kegg", "interpro", "mapman",
    "wikipathways", "plant_reactome",
}
_CUSTOM_ID_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_.-]*$")
_CUSTOM_SET_KEYS = {
    "id", "label", "format", "path", "url", "filename", "namespace",
    "id_map", "id_mapping", "timeout", "sep", "header", "gene_id_column",
    "term_id_column", "term_name_column", "namespace_column", "filter_column",
    "filter_values", "filter_mode", "use_description_as_name",
    "sha256", "release",
    # George-compatible gene-to-GO annotation collections (issue #83).
    "annotation", "descriptions", "description",
    "annotation_sha256", "descriptions_sha256", "description_sha256",
    "term_sep", "descriptions_sep", "descriptions_header",
    "descriptions_filename",
}
_CUSTOM_SET_GO_ONLY_KEYS = {
    "annotation", "descriptions", "description",
    "annotation_sha256", "descriptions_sha256", "description_sha256",
    "term_sep", "descriptions_sep", "descriptions_header",
    "descriptions_filename",
}
_ID_MAP_COMMON_KEYS = {"id", "method", "label", "timeout", "sha256", "release"}
_ID_MAP_TABLE_KEYS = {
    "path", "url", "filename", "sep", "from_column", "to_column",
    "score_column", "evalue_column", "score_direction", "max_targets",
    "max_evalue",
}
_ID_MAP_DIAMOND_KEYS = {
    "query_fasta", "subject_fasta", "query_filename", "subject_filename",
    "query_id_strip", "subject_id_strip", "executable", "evalue",
    "max_targets", "threads", "mode", "extra_args",
    "query_sha256", "subject_sha256",
}
_SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")
_PIN_RELEASE_NUM_RE = re.compile(r"^(release-)?(\d+)$", re.IGNORECASE)
_PINS_ALLOWED_KEYS = {
    "ensembl_release", "ensembl_url", "ensembl_sha256",
    "annotation_tsv_sha256", "urls", "sha256", "release",
}
_DIAMOND_MODES = {"fast", "mid-sensitive", "sensitive", "more-sensitive", "very-sensitive"}


def _custom_is_url(value):
    return isinstance(value, str) and re.match(r"^https?://", value.strip(), re.I) is not None


def _custom_effective_organism(config, root):
    org = config.get("organism")
    if isinstance(org, dict):
        if any(k in org for k in ("custom_gene_sets", "id_mappings", "id_mapping")):
            return org
        try:
            from analysis_plan import resolve_organism_profile
            resolved = resolve_organism_profile(config, root)
            return resolved if isinstance(resolved, dict) else {}
        except Exception:
            return {}
    if isinstance(org, str):
        try:
            from analysis_plan import resolve_organism_profile
            resolved = resolve_organism_profile(config, root)
            return resolved if isinstance(resolved, dict) else {}
        except Exception:
            return {}
    return {}


def _validate_custom_annotation_config(config, root):
    """Validate declarative custom gene sets and ID/orthology mappings (#28)."""
    errors = []
    org = _custom_effective_organism(config, root)
    if not isinstance(org, dict):
        return errors

    def _is_pos_number(v):
        return (isinstance(v, (int, float)) and not isinstance(v, bool)
                and math.isfinite(float(v)) and float(v) > 0)

    def _is_pos_int(v):
        return (isinstance(v, int) and not isinstance(v, bool) and v >= 1)

    def _check_local(value, field, label):
        if not isinstance(value, str) or not value.strip():
            errors.append(f"{label}.{field}: must be a non-empty path or URL string")
            return
        if _custom_is_url(value):
            return
        p = Path(value.strip())
        if not p.is_absolute():
            p = Path(root) / p
        if not p.exists() or not p.is_file():
            errors.append(f"{label}.{field}: custom input file not found: {p}")

    def _check_sha256(value, field, label):
        if value is None:
            return
        if not isinstance(value, str) or not _SHA256_RE.match(value.strip()):
            errors.append(
                f"{label}.{field}: must be a 64-character hex SHA-256 string"
            )

    def _check_release(value, field, label, numeric=False):
        if value is None:
            return
        if isinstance(value, bool) or not isinstance(value, (str, int)):
            errors.append(f"{label}.{field}: must be a release string or number")
            return
        text = str(value).strip()
        if not text:
            errors.append(f"{label}.{field}: must not be empty")
            return
        if numeric and not _PIN_RELEASE_NUM_RE.match(text):
            errors.append(
                f"{label}.{field}: must be a numeric Ensembl release "
                "(e.g. '115' or 'release-115')"
            )

    def _check_go_ref(value, field, label):
        if value is None or value == "":
            return
        if isinstance(value, str):
            if re.match(r"^[A-Za-z][A-Za-z0-9+.-]*://", value.strip()) and not _custom_is_url(value):
                errors.append(
                    f"{label}.{field}: must be an http(s) URL or use a local file path"
                )
                return
            _check_local(value, field, label)
            return
        if isinstance(value, dict):
            allowed = {"path", "url", "filename", "sha256"}
            for key in value:
                if key not in allowed:
                    errors.append(f"{label}.{field}: unknown key {key!r}")
            has_p = value.get("path") not in (None, "")
            has_u = value.get("url") not in (None, "")
            if has_p == has_u:
                errors.append(f"{label}.{field}: exactly one of path or url is required")
            if has_p:
                _check_local(value.get("path"), f"{field}.path", label)
            if has_u and not _custom_is_url(value.get("url")):
                errors.append(
                    f"{label}.{field}.url: must be an http(s) URL or use path for local files"
                )
            if "filename" in value and (
                not isinstance(value["filename"], str) or not value["filename"].strip()
            ):
                errors.append(f"{label}.{field}.filename: must be a non-empty string")
            _check_sha256(value.get("sha256"), f"{field}.sha256", label)
            return
        errors.append(f"{label}.{field}: must be a path/URL string or mapping")

    raw_maps = org["id_mappings"] if "id_mappings" in org else org.get("id_mapping")
    map_ids = set()
    if raw_maps is not None:
        if isinstance(raw_maps, dict) and "id" in raw_maps:
            raw_maps = [raw_maps]
        if not isinstance(raw_maps, list):
            errors.append("`organism.id_mappings` must be a list of mappings")
            raw_maps = []
        for idx, ent in enumerate(raw_maps):
            label = f"organism.id_mappings[{idx}]"
            if not isinstance(ent, dict):
                errors.append(f"{label}: must be a mapping")
                continue
            mid = ent.get("id")
            if not isinstance(mid, str) or not _CUSTOM_ID_RE.match(mid.strip()):
                errors.append(f"{label}.id: required safe identifier (letters, digits, _.-); got {mid!r}")
            else:
                mid = mid.strip()
                if mid in map_ids:
                    errors.append(f"{label}.id: duplicate id mapping id {mid!r}")
                map_ids.add(mid)
            method = str(ent.get("method") or "table").strip().lower()
            if method not in ("table", "diamond"):
                errors.append(f"{label}.method: must be 'table' or 'diamond', got {method!r}")
                method = "table"
            allowed = _ID_MAP_COMMON_KEYS | (
                _ID_MAP_TABLE_KEYS if method == "table" else _ID_MAP_DIAMOND_KEYS
            )
            for key in ent:
                if key not in allowed:
                    errors.append(f"{label}: unknown key {key!r} for method {method!r}")
            if "timeout" in ent and (not _is_pos_number(ent["timeout"])):
                errors.append(f"{label}.timeout: must be a positive number")
            if "label" in ent and not isinstance(ent["label"], str):
                errors.append(f"{label}.label: must be a string")
            _check_sha256(ent.get("sha256"), "sha256", label)
            _check_release(ent.get("release"), "release", label)
            if method == "diamond":
                _check_sha256(ent.get("query_sha256"), "query_sha256", label)
                _check_sha256(ent.get("subject_sha256"), "subject_sha256", label)
            if method == "table":
                has_path = ent.get("path") not in (None, "")
                has_url = ent.get("url") not in (None, "")
                if has_path == has_url:
                    errors.append(f"{label}: exactly one of path or url is required")
                if has_path:
                    _check_local(ent.get("path"), "path", label)
                if has_url and not _custom_is_url(ent.get("url")):
                    errors.append(f"{label}.url: must be an http(s) URL or use path for local files")
                for key in ("from_column", "to_column", "score_column", "evalue_column"):
                    if key in ent and (not isinstance(ent[key], str) or not ent[key].strip()):
                        errors.append(f"{label}.{key}: must be a non-empty string")
                if "sep" in ent and (not isinstance(ent["sep"], str) or not ent["sep"]):
                    errors.append(f"{label}.sep: must be a non-empty string")
                if "score_direction" in ent and str(ent["score_direction"]).lower() not in ("min", "max"):
                    errors.append(f"{label}.score_direction: must be 'min' or 'max'")
                if "max_targets" in ent and not _is_pos_int(ent["max_targets"]):
                    errors.append(f"{label}.max_targets: must be a positive integer")
                if "max_evalue" in ent and not _is_pos_number(ent["max_evalue"]):
                    errors.append(f"{label}.max_evalue: must be a positive number")
            else:
                for key in ("query_fasta", "subject_fasta"):
                    if ent.get(key) in (None, ""):
                        errors.append(f"{label}.{key}: required for method 'diamond'")
                    else:
                        _check_local(ent.get(key), key, label)
                for key in ("query_filename", "subject_filename", "executable"):
                    if key in ent and (not isinstance(ent[key], str) or not ent[key].strip()):
                        errors.append(f"{label}.{key}: must be a non-empty string")
                for key in ("query_id_strip", "subject_id_strip"):
                    if key in ent and ent[key] not in (None, ""):
                        if not isinstance(ent[key], str):
                            errors.append(f"{label}.{key}: must be a regex string")
                        else:
                            try:
                                re.compile(ent[key])
                            except re.error as exc:
                                errors.append(f"{label}.{key}: invalid regex ({exc})")
                if "evalue" in ent and not _is_pos_number(ent["evalue"]):
                    errors.append(f"{label}.evalue: must be a positive number")
                if "max_targets" in ent and not _is_pos_int(ent["max_targets"]):
                    errors.append(f"{label}.max_targets: must be a positive integer")
                if "threads" in ent and not _is_pos_int(ent["threads"]):
                    errors.append(f"{label}.threads: must be a positive integer")
                if "mode" in ent and str(ent["mode"]).lower() not in _DIAMOND_MODES:
                    errors.append(f"{label}.mode: must be one of {sorted(_DIAMOND_MODES)}")
                if "extra_args" in ent:
                    ea = ent["extra_args"]
                    if not isinstance(ea, list) or any(not isinstance(x, str) or not x for x in ea):
                        errors.append(f"{label}.extra_args: must be a list of non-empty strings")

    raw_sets = org.get("custom_gene_sets")
    set_ids = set()
    if raw_sets is not None:
        if isinstance(raw_sets, dict) and "id" in raw_sets:
            raw_sets = [raw_sets]
        if not isinstance(raw_sets, list):
            errors.append("`organism.custom_gene_sets` must be a list of mappings")
            raw_sets = []
        for idx, ent in enumerate(raw_sets):
            label = f"organism.custom_gene_sets[{idx}]"
            if not isinstance(ent, dict):
                errors.append(f"{label}: must be a mapping")
                continue
            for key in ent:
                if key not in _CUSTOM_SET_KEYS:
                    errors.append(f"{label}: unknown key {key!r}")
            sid = ent.get("id")
            if not isinstance(sid, str) or not _CUSTOM_ID_RE.match(sid.strip()):
                errors.append(f"{label}.id: required safe identifier (letters, digits, _.-); got {sid!r}")
            else:
                sid = sid.strip()
                if sid.lower() in _CUSTOM_SET_RESERVED_IDS:
                    errors.append(f"{label}.id: {sid!r} collides with a built-in collection id")
                if sid in set_ids:
                    errors.append(f"{label}.id: duplicate custom gene set id {sid!r}")
                set_ids.add(sid)
            fmt = str(ent.get("format") or "term2gene").strip().lower()
            if fmt not in ("gmt", "term2gene", "tsv", "go_annotation", "gene_go"):
                errors.append(
                    f"{label}.format: must be 'gmt' or 'term2gene' "
                    f"(or 'go_annotation'/'gene_go'), got {fmt!r}"
                )
            is_go = fmt in ("go_annotation", "gene_go")
            if is_go:
                has_annotation = ent.get("annotation") not in (None, "")
                has_path = ent.get("path") not in (None, "")
                has_url = ent.get("url") not in (None, "")
                if has_annotation and (has_path or has_url):
                    errors.append(
                        f"{label}: use either annotation or path/url, not both"
                    )
                if has_annotation:
                    _check_go_ref(ent.get("annotation"), "annotation", label)
                else:
                    if has_path == has_url:
                        errors.append(
                            f"{label}: go_annotation format requires annotation "
                            "(or exactly one of path or url)"
                        )
                    if has_path:
                        _check_local(ent.get("path"), "path", label)
                    if has_url and not _custom_is_url(ent.get("url")):
                        errors.append(
                            f"{label}.url: must be an http(s) URL or use path for local files"
                        )
                has_desc = ent.get("descriptions") not in (None, "")
                has_desc_alias = ent.get("description") not in (None, "")
                if has_desc and has_desc_alias:
                    errors.append(f"{label}: use only one of descriptions or description")
                if has_desc:
                    _check_go_ref(ent.get("descriptions"), "descriptions", label)
                if has_desc_alias:
                    _check_go_ref(ent.get("description"), "description", label)
                _check_sha256(ent.get("annotation_sha256"), "annotation_sha256", label)
                _check_sha256(ent.get("descriptions_sha256"), "descriptions_sha256", label)
                _check_sha256(ent.get("description_sha256"), "description_sha256", label)
                if ent.get("descriptions_sha256") not in (None, "") and ent.get("description_sha256") not in (None, ""):
                    errors.append(
                        f"{label}: use only one of descriptions_sha256 or description_sha256"
                    )
                for key in ("term_sep", "descriptions_sep", "descriptions_filename"):
                    if key in ent and ent[key] is not None and (
                        not isinstance(ent[key], str) or not ent[key].strip()
                    ):
                        errors.append(f"{label}.{key}: must be a non-empty string")
                if "descriptions_header" in ent and not isinstance(ent["descriptions_header"], bool):
                    errors.append(f"{label}.descriptions_header: must be a boolean")
            else:
                for key in sorted(_CUSTOM_SET_GO_ONLY_KEYS):
                    if key in ent:
                        errors.append(
                            f"{label}.{key}: only valid for format 'go_annotation'"
                        )
                has_path = ent.get("path") not in (None, "")
                has_url = ent.get("url") not in (None, "")
                if has_path == has_url:
                    errors.append(f"{label}: exactly one of path or url is required")
                if has_path:
                    _check_local(ent.get("path"), "path", label)
                if has_url and not _custom_is_url(ent.get("url")):
                    errors.append(f"{label}.url: must be an http(s) URL or use path for local files")
            for key in ("filename", "namespace", "sep", "gene_id_column", "term_id_column",
                        "term_name_column", "namespace_column", "filter_column"):
                if key in ent and ent[key] is not None and (not isinstance(ent[key], str) or not ent[key].strip()):
                    errors.append(f"{label}.{key}: must be a non-empty string")
            if "header" in ent and not isinstance(ent["header"], bool):
                errors.append(f"{label}.header: must be a boolean")
            if "use_description_as_name" in ent and not isinstance(ent["use_description_as_name"], bool):
                errors.append(f"{label}.use_description_as_name: must be a boolean")
            if "timeout" in ent and not _is_pos_number(ent["timeout"]):
                errors.append(f"{label}.timeout: must be a positive number")
            _check_sha256(ent.get("sha256"), "sha256", label)
            _check_release(ent.get("release"), "release", label)
            if ent.get("filter_column") not in (None, "") and ent.get("filter_values") in (None, "", []):
                errors.append(f"{label}.filter_values: required when filter_column is set")
            if "filter_values" in ent and ent["filter_values"] is not None:
                fv = ent["filter_values"]
                if isinstance(fv, str):
                    if not fv.strip():
                        errors.append(f"{label}.filter_values: must not be empty")
                elif isinstance(fv, list):
                    if not fv or any(not isinstance(x, (str, int, float)) or isinstance(x, bool) or not str(x).strip() for x in fv):
                        errors.append(f"{label}.filter_values: must be a non-empty list of scalar values")
                else:
                    errors.append(f"{label}.filter_values: must be a string or list")
            if "filter_mode" in ent and str(ent["filter_mode"]).lower() not in ("include", "exclude"):
                errors.append(f"{label}.filter_mode: must be 'include' or 'exclude'")
            map_ref = ent.get("id_map") if ent.get("id_map") not in (None, "") else ent.get("id_mapping")
            if ent.get("id_map") not in (None, "") and ent.get("id_mapping") not in (None, ""):
                errors.append(f"{label}: use only one of id_map/id_mapping")
            if map_ref not in (None, ""):
                if not isinstance(map_ref, str) or not map_ref.strip():
                    errors.append(f"{label}.id_map: must be a mapping id string")
                elif map_ref.strip() not in map_ids:
                    errors.append(f"{label}.id_map: unknown id mapping {map_ref!r} (define it in organism.id_mappings)")
    return errors


def _validate_annotation_pins_config(config, root):
    """Validate explicit annotation release/URL/checksum pins (issue #37)."""
    errors = []
    org = _custom_effective_organism(config, root)
    if not isinstance(org, dict) or not org:
        return errors

    def _sha(value, label):
        if value is None:
            return None
        if not isinstance(value, str) or not _SHA256_RE.match(value.strip()):
            errors.append(f"`{label}`: must be a 64-character hex SHA-256 string")
            return None
        return value.strip().lower()

    def _scalar(value, label):
        if value is None:
            return None
        if isinstance(value, bool) or not isinstance(value, (str, int)):
            errors.append(f"`{label}`: must be a release string or number")
            return None
        text = str(value).strip()
        if not text:
            errors.append(f"`{label}`: must not be empty")
            return None
        return text

    pins = org.get("pins")
    if pins is not None and not isinstance(pins, dict):
        errors.append("`organism.pins` must be a mapping")
        pins = {}
    pins = pins or {}
    for key in pins:
        if key not in _PINS_ALLOWED_KEYS:
            errors.append(
                f"`organism.pins`: unknown key {key!r} "
                f"(allowed: {sorted(_PINS_ALLOWED_KEYS)})"
            )

    ens = org.get("ensembl") if isinstance(org.get("ensembl"), dict) else {}
    urls = pins.get("urls")
    if urls is not None and not isinstance(urls, dict):
        errors.append("`organism.pins.urls` must be a mapping of source key -> URL")
        urls = {}
    urls = urls or {}
    for key, value in urls.items():
        if value is not None and (not isinstance(value, str) or not value.strip()):
            errors.append(f"`organism.pins.urls.{key}`: must be a non-empty URL/path string")

    shas = pins.get("sha256")
    if shas is not None and not isinstance(shas, dict):
        errors.append("`organism.pins.sha256` must be a mapping of source key/URL -> SHA-256")
        shas = {}
    shas = shas or {}
    for key, value in shas.items():
        if value is not None:
            _sha(value, f"organism.pins.sha256.{key}")

    release_map = pins.get("release")
    if release_map is not None and not isinstance(release_map, dict):
        errors.append("`organism.pins.release` must be a mapping of source key -> release")
        release_map = {}
    release_map = release_map or {}
    for key, value in release_map.items():
        _scalar(value, f"organism.pins.release.{key}")

    # ---- Ensembl release pin -------------------------------------------------
    rel_values = []
    for value, label in (
        (ens.get("release"), "organism.ensembl.release"),
        (pins.get("ensembl_release"), "organism.pins.ensembl_release"),
        (release_map.get("ensembl"), "organism.pins.release.ensembl"),
    ):
        if value is None:
            continue
        if isinstance(value, bool) or not isinstance(value, (str, int)):
            errors.append(f"`{label}`: must be a numeric Ensembl release")
            continue
        match = _PIN_RELEASE_NUM_RE.match(str(value).strip())
        if not match:
            errors.append(
                f"`{label}`: must be a numeric Ensembl release "
                "(e.g. '115' or 'release-115')"
            )
        else:
            rel_values.append(match.group(2))
    if len(set(rel_values)) > 1:
        errors.append(
            "Ensembl release pin conflict: "
            f"{sorted(set(rel_values))!r}; keep a single release"
        )

    # ---- URL pins ------------------------------------------------------------
    ens_urls = []
    for value, label in (
        (ens.get("url"), "organism.ensembl.url"),
        (pins.get("ensembl_url"), "organism.pins.ensembl_url"),
        (urls.get("ensembl"), "organism.pins.urls.ensembl"),
    ):
        if value is None:
            continue
        if not isinstance(value, str) or not value.strip():
            errors.append(f"`{label}`: must be a non-empty URL string")
        else:
            ens_urls.append(value.strip())
    if len(set(ens_urls)) > 1:
        errors.append(
            "URL pin conflict for ensembl: "
            f"{sorted(set(ens_urls))!r}; keep a single URL"
        )

    # ---- Ensembl checksum pin ------------------------------------------------
    ens_shas = []
    for value, label in (
        (ens.get("sha256"), "organism.ensembl.sha256"),
        (pins.get("ensembl_sha256"), "organism.pins.ensembl_sha256"),
        (shas.get("ensembl"), "organism.pins.sha256.ensembl"),
        (shas.get("gtf"), "organism.pins.sha256.gtf"),
    ):
        if value is None:
            continue
        normalized = _sha(value, label)
        if normalized:
            ens_shas.append(normalized)
    if len(set(ens_shas)) > 1:
        errors.append(
            "SHA-256 pin conflict for ensembl: "
            f"{sorted(set(ens_shas))!r}; keep a single checksum"
        )

    # ---- annotation_tsv pins -------------------------------------------------
    ann_raw = org.get("annotation_tsv")
    ann_entry_sha = None
    ann_entry_release = None
    ann_url = None
    if isinstance(ann_raw, dict):
        ann_entry_sha = ann_raw.get("sha256")
        ann_entry_release = ann_raw.get("release")
        ann_url = ann_raw.get("url") or ann_raw.get("path")
        if ann_entry_sha is not None:
            _sha(ann_entry_sha, "organism.annotation_tsv.sha256")
        _scalar(ann_entry_release, "organism.annotation_tsv.release")
        if not ann_raw.get("url") and not ann_raw.get("path"):
            errors.append("`organism.annotation_tsv`: mapping must define url or path")
    elif ann_raw is not None and not isinstance(ann_raw, str):
        errors.append("`organism.annotation_tsv`: must be a path/URL string or mapping")
    elif isinstance(ann_raw, str):
        ann_url = ann_raw

    ann_shas = []
    for value, label in (
        (ann_entry_sha, "organism.annotation_tsv.sha256"),
        (org.get("annotation_tsv_sha256"), "organism.annotation_tsv_sha256"),
        (pins.get("annotation_tsv_sha256"), "organism.pins.annotation_tsv_sha256"),
        (shas.get("annotation_tsv"), "organism.pins.sha256.annotation_tsv"),
    ):
        if value is None:
            continue
        normalized = _sha(value, label)
        if normalized:
            ann_shas.append(normalized)
    if len(set(ann_shas)) > 1:
        errors.append(
            "SHA-256 pin conflict for annotation_tsv: "
            f"{sorted(set(ann_shas))!r}; keep a single checksum"
        )
    if isinstance(ann_url, str) and ann_url.strip() and urls.get("annotation_tsv"):
        if ann_url.strip() != str(urls["annotation_tsv"]).strip():
            errors.append(
                "URL pin mismatch for annotation_tsv: "
                f"pinned {urls['annotation_tsv']!r} but profile configures {ann_url!r}"
            )

    # ---- per-source entry pins ----------------------------------------------
    def _check_entry(ent, label, sha_fields=("sha256",)):
        if not isinstance(ent, dict):
            return
        for field in sha_fields:
            if ent.get(field) is not None:
                _sha(ent.get(field), f"{label}.{field}")
        if ent.get("release") is not None:
            _scalar(ent.get("release"), f"{label}.release")

    for key in ("go_gaf", "go_tsv", "ko_tsv"):
        raw = org.get(key)
        if raw is None:
            continue
        entries = raw if isinstance(raw, list) else [raw]
        for idx, ent in enumerate(entries):
            _check_entry(ent, f"organism.{key}[{idx}]")

    pr = org.get("plant_reactome")
    if isinstance(pr, dict):
        _check_entry(pr, "organism.plant_reactome")
        if pr.get("url") and urls.get("plant_reactome"):
            if str(pr["url"]).strip() != str(urls["plant_reactome"]).strip():
                errors.append(
                    "URL pin mismatch for plant_reactome: "
                    f"pinned {urls['plant_reactome']!r} but profile configures {pr['url']!r}"
                )
    pz = org.get("plaza")
    if isinstance(pz, dict):
        _check_entry(pz, "organism.plaza", sha_fields=("go_sha256", "mapman_sha256"))
    kegg = org.get("kegg")
    if isinstance(kegg, dict):
        _check_entry(kegg, "organism.kegg", sha_fields=())

    # URL pins keyed by custom collection/mapping id must not contradict
    # configured URLs/paths.
    def _ref_configured(value):
        if isinstance(value, str):
            return value.strip() or None
        if isinstance(value, dict):
            for key in ("url", "path"):
                cand = value.get(key)
                if isinstance(cand, str) and cand.strip():
                    return cand.strip()
        return None

    def _check_url_pin(sid, pin_keys, configured, label):
        for pin_key in pin_keys:
            if pin_key in urls and urls[pin_key] is not None:
                if configured and str(configured).strip() != str(urls[pin_key]).strip():
                    errors.append(
                        f"URL pin mismatch for {label} ({pin_key}): "
                        f"pinned {urls[pin_key]!r} but profile configures {configured!r}"
                    )
                return

    for key in ("custom_gene_sets",):
        raw = org.get(key)
        entries = raw if isinstance(raw, list) else ([raw] if isinstance(raw, dict) else [])
        for idx, ent in enumerate(entries):
            if not isinstance(ent, dict):
                continue
            sid = ent.get("id")
            if not isinstance(sid, str):
                continue
            fmt = str(ent.get("format") or "term2gene").strip().lower()
            if fmt in ("go_annotation", "gene_go"):
                ann_val = ent.get("annotation")
                ann_configured = _ref_configured(ann_val)
                if ann_configured is None:
                    ann_configured = ent.get("url") or ent.get("path")
                _check_url_pin(
                    sid, (sid, f"{sid}:annotation"), ann_configured,
                    f"custom_gene_sets[{idx}]",
                )
                desc_val = ent.get("descriptions")
                if desc_val in (None, ""):
                    desc_val = ent.get("description")
                desc_configured = _ref_configured(desc_val)
                _check_url_pin(
                    sid, (f"{sid}:descriptions", f"{sid}:description"),
                    desc_configured, f"custom_gene_sets[{idx}]",
                )
            else:
                _check_url_pin(
                    sid, (sid,), ent.get("url") or ent.get("path"),
                    f"custom_gene_sets[{idx}]",
                )
    raw_maps = org.get("id_mappings") if "id_mappings" in org else org.get("id_mapping")
    if isinstance(raw_maps, dict):
        raw_maps = [raw_maps]
    if isinstance(raw_maps, list):
        for idx, ent in enumerate(raw_maps):
            if not isinstance(ent, dict):
                continue
            mid = ent.get("id")
            if isinstance(mid, str) and mid in urls:
                configured = ent.get("url") or ent.get("path")
                if configured and str(configured).strip() != str(urls[mid]).strip():
                    errors.append(
                        f"URL pin mismatch for id_mappings[{idx}] ({mid}): "
                        f"pinned {urls[mid]!r} but profile configures {configured!r}"
                    )
    return errors


def _validate_survival_config(config, root):
    """Validate the opt-in `survival:` block and steps.survival (issue #24).

    Required metadata: time_column, time_unit, event_column, explicit
    event_codes and explicit censor_codes.  Event status is never inferred
    from follow-up duration or column names.  Structural configuration
    problems are errors; record-level metadata problems are collected by the
    shared record validator, reported as explicit warnings, and excluded (with
    an issue table) by the R survival step; no valid records/events or a
    sample/event count below configured thresholds is an error.

    Returns (errors, checks, warnings, summary).
    """
    errors = []
    checks = []
    warnings = []
    summary = None
    steps = config.get("steps")
    step_flag_present = isinstance(steps, dict) and "survival" in steps
    step_flag_val = None
    if step_flag_present:
        step_flag_val = steps.get("survival")
        if not isinstance(step_flag_val, bool):
            errors.append("`steps.survival` must be a boolean")
    surv = config.get("survival")
    if surv is None:
        if isinstance(step_flag_val, bool) and step_flag_val:
            errors.append(
                "`steps.survival` is true but no `survival:` configuration block is "
                "defined; time-to-event analysis requires explicit time_column, "
                "time_unit, event_column, event_codes and censor_codes"
            )
        checks.append({
            "name": "survival_config",
            "status": "passed" if not errors else "failed",
            "detail": "not configured (survival step is opt-in; no event inference)",
        })
        return errors, checks, warnings, summary
    if not isinstance(surv, dict):
        errors.append("`survival` must be a mapping")
        checks.append({"name": "survival_config", "status": "failed",
                       "detail": "survival is not a mapping"})
        return errors, checks, warnings, summary

    before = len(errors)
    for key in surv:
        if key not in SURVIVAL_ALLOWED_KEYS:
            errors.append(f"unknown `survival` configuration key: {key!r}")
    for key in SURVIVAL_REQUIRED_KEYS:
        if key not in surv or surv.get(key) is None:
            errors.append(f"`survival.{key}` is required (explicit time-to-event metadata)")

    def _req_str(key):
        val = surv.get(key)
        if key in surv and (not isinstance(val, str) or not val.strip()):
            errors.append(f"`survival.{key}` must be a non-empty string")
            return None
        return val.strip() if isinstance(val, str) else None

    time_col = _req_str("time_column")
    event_col = _req_str("event_column")
    time_unit_val = surv.get("time_unit")
    if "time_unit" in surv:
        if not isinstance(time_unit_val, str) or time_unit_val not in SURVIVAL_TIME_UNITS:
            errors.append(
                "`survival.time_unit` must be one of "
                f"{list(SURVIVAL_TIME_UNITS)}, got {time_unit_val!r} "
                "(units are never assumed or converted implicitly)"
            )

    def _opt_str(key):
        val = surv.get(key)
        if val is None:
            return None
        if not isinstance(val, str) or not val.strip():
            errors.append(f"`survival.{key}` must be a non-empty string or null")
            return None
        return val.strip()

    event_time_col = _opt_str("event_time_column")
    time_unit_col = _opt_str("time_unit_column")
    subject_col = _opt_str("subject_column")
    group_col = _opt_str("group_column")

    # explicit event/censoring codes
    event_codes = censor_codes = None
    if "event_codes" in surv:
        event_codes, err = normalize_code_list(surv.get("event_codes"))
        if err:
            errors.append(f"`survival.event_codes` {err}")
    if "censor_codes" in surv:
        censor_codes, err = normalize_code_list(surv.get("censor_codes"))
        if err:
            errors.append(f"`survival.censor_codes` {err}")
    if event_codes is not None:
        if len(set(event_codes)) != len(event_codes):
            errors.append("`survival.event_codes` contains duplicate codes")
    if censor_codes is not None:
        if len(set(censor_codes)) != len(censor_codes):
            errors.append("`survival.censor_codes` contains duplicate codes")
    if event_codes and censor_codes:
        overlap = sorted(set(event_codes) & set(censor_codes))
        if overlap:
            errors.append(
                "`survival.event_codes` and `survival.censor_codes` overlap after "
                f"normalization: {overlap}; event and censoring coding must be disjoint"
            )

    # covariates / reference levels
    covariates = surv.get("covariates", [])
    if covariates is None:
        covariates = []
    if not isinstance(covariates, list) or any(
        not isinstance(c, str) or not c.strip() for c in covariates
    ):
        errors.append("`survival.covariates` must be a list of non-empty column names")
        covariates = []
    else:
        covariates = [c.strip() for c in covariates]
        if len(set(covariates)) != len(covariates):
            errors.append("`survival.covariates` contains duplicate column names")
    reference_levels = surv.get("reference_levels", {})
    if reference_levels is None:
        reference_levels = {}
    if not isinstance(reference_levels, dict):
        errors.append("`survival.reference_levels` must be a mapping column -> reference level")
        reference_levels = {}
    else:
        for k, v in reference_levels.items():
            if not isinstance(k, str) or not k.strip() or not isinstance(v, str) or not v.strip():
                errors.append(
                    "`survival.reference_levels` entries must map non-empty covariate "
                    "column names to non-empty level names"
                )
        unknown_ref = sorted(k for k in reference_levels if k not in covariates)
        if unknown_ref:
            errors.append(
                "`survival.reference_levels` refers to column(s) not listed in "
                f"`survival.covariates`: {unknown_ref}"
            )

    # column role collisions
    role_cols = {
        "time_column": time_col,
        "event_column": event_col,
        "event_time_column": event_time_col,
        "time_unit_column": time_unit_col,
    }
    seen_roles = {}
    for role, col in role_cols.items():
        if not col:
            continue
        if col in seen_roles:
            errors.append(
                f"`survival.{role}` column {col!r} duplicates "
                f"`survival.{seen_roles[col]}`; each role must use a distinct column"
            )
        else:
            seen_roles[col] = role
    for cov in covariates:
        if cov in seen_roles:
            errors.append(
                f"`survival.covariates` must not include time/event column {cov!r} "
                f"(already used as `survival.{seen_roles[cov]}`); time-to-event "
                "columns are modelled only through the survival step"
            )

    # thresholds / analysis options
    def _finite(key, *, lower=None, upper=None, exclusive_lower=False, integer=False):
        if key not in surv or surv.get(key) is None:
            return
        val = surv.get(key)
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
            errors.append(f"`survival.{key}` must be a finite number")
            return
        if integer and not isinstance(val, int):
            errors.append(f"`survival.{key}` must be an integer")
            return
        if lower is not None:
            if exclusive_lower and val <= lower:
                errors.append(f"`survival.{key}` must be > {lower}")
            elif not exclusive_lower and val < lower:
                errors.append(f"`survival.{key}` must be >= {lower}")
        if upper is not None and val > upper:
            errors.append(f"`survival.{key}` must be <= {upper}")

    _finite("padj_cutoff", lower=0, upper=1, exclusive_lower=True)
    _finite("ci_level", lower=0, upper=1, exclusive_lower=True)
    _finite("min_samples", lower=2, integer=True)
    _finite("min_events", lower=1, integer=True)
    _finite("top_genes", lower=1, integer=True)
    if "ties" in surv and surv.get("ties") not in SURVIVAL_TIES_METHODS:
        errors.append(
            f"`survival.ties` must be one of {list(SURVIVAL_TIES_METHODS)}"
        )
    if "padj_method" in surv and surv.get("padj_method") not in SURVIVAL_PADJ_METHODS:
        errors.append(
            f"`survival.padj_method` must be one of {list(SURVIVAL_PADJ_METHODS)}"
        )

    # samples-table structural checks and record-level validation
    samples_cfg = config.get("samples")
    header = None
    rows = []
    if isinstance(samples_cfg, str) and samples_cfg.strip():
        samples_path = _resolve(root, samples_cfg)
        if samples_path.exists():
            try:
                header, rows = parse_samples_tsv(samples_path)
            except Exception as exc:
                errors.append(f"cannot read survival samples file {samples_path}: {exc}")
    if not errors and header is not None:
        header_set = set(header)
        required_cols = [c for c in [time_col, event_col, event_time_col,
                                     time_unit_col, subject_col, group_col] if c]
        missing_cols = [c for c in required_cols if c not in header_set]
        missing_cols += [c for c in covariates if c not in header_set]
        if missing_cols:
            errors.append(
                "`survival` references column(s) not found in the samples table: "
                f"{sorted(set(missing_cols))}"
            )
        else:
            # categorical covariates require an explicit reference level; numeric
            # covariates must parse as finite numbers (no silent factor coding)
            col_values = {}
            for cov in covariates:
                idx = header.index(cov)
                vals = [
                    str(r[idx]).strip() for r in rows
                    if idx < len(r) and str(r[idx]).strip() != ""
                ]
                col_values[cov] = vals
                if cov in reference_levels:
                    ref_level = str(reference_levels[cov]).strip()
                    if ref_level not in vals:
                        errors.append(
                            f"`survival.reference_levels.{cov}` reference level "
                            f"{ref_level!r} is not present among values of samples column "
                            f"{cov!r}"
                        )
                else:
                    bad = [v for v in vals if parse_finite_number(v) is None]
                    if bad:
                        errors.append(
                            f"`survival.covariates` column {cov!r} has non-numeric values "
                            f"(e.g. {bad[0]!r}); add `survival.reference_levels.{cov}` to "
                            "treat it as a categorical covariate with an explicit baseline"
                        )
            if not errors:
                meta = validate_survival_rows(header, rows, surv)
                summary = meta["summary"]
                by_code = {}
                for issue in meta["issues"]:
                    by_code.setdefault(issue["code"], []).append(issue)
                for code in sorted(by_code):
                    items = by_code[code]
                    examples = ", ".join(
                        f"{it['sample'] or '?'} ({it['field']})" for it in items[:3]
                    )
                    warnings.append({
                        "code": f"survival_{code}",
                        "component": "survival_metadata",
                        "message": (
                            f"survival metadata: {code} affects {len(items)} record(s) "
                            f"(excluded at runtime, never inferred): {examples}"
                        ),
                        "count": len(items),
                    })
                opts = dict(SURVIVAL_DEFAULTS)
                opts.update({k: surv[k] for k in surv if k not in ("time_column", "event_column")})
                min_samples = int(opts.get("min_samples", SURVIVAL_DEFAULTS["min_samples"]))
                min_events = int(opts.get("min_events", SURVIVAL_DEFAULTS["min_events"]))
                if summary["n_gene_included"] < min_samples:
                    errors.append(
                        "survival metadata has too few valid samples after validation: "
                        f"{summary['n_gene_included']} < survival.min_samples={min_samples} "
                        f"(rows={summary['n_rows']}, issues={summary['n_issues']})"
                    )
                if summary["n_events_gene"] < min_events:
                    errors.append(
                        "survival metadata has too few events after validation: "
                        f"{summary['n_events_gene']} < survival.min_events={min_events} "
                        "(events are only counted from explicit event_codes; "
                        "follow-up duration is never treated as an event)"
                    )
                if group_col:
                    group_recs = [
                        r for r in meta["records"] if r["included_group"]
                    ]
                    groups = sorted({r["group"] for r in group_recs if r["group"]})
                    if len(groups) < 2:
                        warnings.append({
                            "code": "survival_group_not_testable",
                            "component": "survival_metadata",
                            "message": (
                                "survival.group_column is configured but fewer than two "
                                f"groups remain after validation: {groups}"
                            ),
                        })
                # keep time/event columns out of ordinary expression models
                survival_cols = {
                    c for c in (time_col, event_col, event_time_col) if c
                }
                for m in config.get("models") or []:
                    if not isinstance(m, dict):
                        continue
                    try:
                        preds = _model_predictors(m) or []
                    except ValueError:
                        preds = []
                    overlap = [p for p in preds if p in survival_cols]
                    if overlap:
                        warnings.append({
                            "code": "survival_column_used_as_model_predictor",
                            "component": "survival_config",
                            "message": (
                                f"model {m.get('slug') or m.get('name')!r} uses survival "
                                f"column(s) {overlap} as ordinary expression-model "
                                "predictor(s); time-to-event columns must be analysed "
                                "through the explicit survival module"
                            ),
                            "model": m.get("slug") or m.get("name"),
                            "columns": overlap,
                        })

    opts = dict(SURVIVAL_DEFAULTS)
    opts.update({k: surv[k] for k in surv})
    checks.append({
        "name": "survival_config",
        "status": "failed" if len(errors) > before else "passed",
        "detail": (
            "configured: time_column={!r}, time_unit={!r}, event_column={!r}, "
            "event_codes={!r}, censor_codes={!r}".format(
                time_col, time_unit_val, event_col, event_codes, censor_codes
            )
            + (
                "; valid_gene={}/{} events={}".format(
                    summary["n_gene_included"], summary["n_rows"],
                    summary["n_events_gene"],
                ) if summary else ""
            )
        ),
    })
    if summary is not None:
        checks.append({
            "name": "survival_metadata",
            "status": "passed" if not summary["n_issues"] else "warning",
            "detail": (
                f"rows={summary['n_rows']}, gene_included={summary['n_gene_included']}, "
                f"group_included={summary['n_group_included']}, "
                f"events_gene={summary['n_events_gene']}, issues={summary['n_issues']}"
            ),
        })
    return errors, checks, warnings, summary


def _validate_time_course_config(config, root):
    """Validate the opt-in `time_course:` block and steps.time_course (issue #23).

    Required metadata: time_column and explicit time_unit.  Record-level
    problems (missing/invalid time, duplicate sample, duplicate subject x
    timepoint, missing group/subject/covariate, timepoint outside explicit
    order) are reported as explicit warnings and excluded; sparse/missing
    timepoints are explicit warnings too.  Too few valid samples/timepoints or
    an impossible spline configuration is an error with diagnostics.

    Returns (errors, checks, warnings, summary).
    """
    errors = []
    checks = []
    warnings = []
    summary = None
    steps = config.get("steps")
    step_flag_present = isinstance(steps, dict) and "time_course" in steps
    step_flag_val = None
    if step_flag_present:
        step_flag_val = steps.get("time_course")
        if not isinstance(step_flag_val, bool):
            errors.append("`steps.time_course` must be a boolean")
    tc = config.get("time_course")
    if tc is None:
        if isinstance(step_flag_val, bool) and step_flag_val:
            errors.append(
                "`steps.time_course` is true but no `time_course:` configuration block "
                "is defined; time-course analysis requires explicit time_column and "
                "time_unit metadata"
            )
        checks.append({
            "name": "time_course_config",
            "status": "passed" if not errors else "failed",
            "detail": "not configured (time-course step is opt-in; no implicit time inference)",
        })
        return errors, checks, warnings, summary
    if not isinstance(tc, dict):
        errors.append("`time_course` must be a mapping")
        checks.append({"name": "time_course_config", "status": "failed",
                       "detail": "time_course is not a mapping"})
        return errors, checks, warnings, summary

    before = len(errors)
    resolved, struct_errors = resolve_time_course_config(tc, config.get("paired"))
    errors.extend(struct_errors)

    # samples-table structural checks and record-level validation
    samples_cfg = config.get("samples")
    header = None
    rows = []
    if isinstance(samples_cfg, str) and samples_cfg.strip():
        samples_path = _resolve(root, samples_cfg)
        if samples_path.exists():
            try:
                header, rows = parse_samples_tsv(samples_path)
            except Exception as exc:
                errors.append(f"cannot read time_course samples file {samples_path}: {exc}")
    if not errors and header is not None:
        header_set = set(header)
        required_cols = [
            c for c in [
                resolved.get("time_column"),
                resolved.get("subject_column"),
                resolved.get("group_column"),
            ] if c
        ]
        required_cols += list(resolved.get("covariates") or [])
        missing_cols = [c for c in required_cols if c not in header_set]
        if missing_cols:
            errors.append(
                "`time_course` references column(s) not found in the samples table: "
                f"{sorted(set(missing_cols))}"
            )
        else:
            reference_levels = resolved.get("reference_levels") or {}
            col_values = {}
            for col_name in [
                c for c in [resolved.get("group_column")] + list(resolved.get("covariates") or [])
                if c
            ]:
                idx = header.index(col_name)
                vals = [
                    str(r[idx]).strip() for r in rows
                    if idx < len(r) and str(r[idx]).strip() != ""
                ]
                col_values[col_name] = vals
            for col_name, ref_level in reference_levels.items():
                if col_name not in col_values:
                    continue
                if str(ref_level).strip() not in col_values[col_name]:
                    errors.append(
                        f"`time_course.reference_levels.{col_name}` reference level "
                        f"{ref_level!r} is not present among values of samples column "
                        f"{col_name!r}"
                    )
            covariates = list(resolved.get("covariates") or [])
            for cov in covariates:
                if cov in reference_levels:
                    continue
                bad = [v for v in col_values.get(cov, []) if parse_finite_number(v) is None]
                if bad:
                    errors.append(
                        f"`time_course.covariates` column {cov!r} has non-numeric values "
                        f"(e.g. {bad[0]!r}); add `time_course.reference_levels.{cov}` to "
                        "treat it as a categorical covariate with an explicit baseline"
                    )
            if not errors:
                meta = validate_time_course_rows(header, rows, resolved)
                summary = meta["summary"]
                by_code = {}
                for issue in meta["issues"]:
                    by_code.setdefault(issue["code"], []).append(issue)
                for code in sorted(by_code):
                    items = by_code[code]
                    examples = ", ".join(
                        " ".join(x for x in [
                            str(it.get("sample") or ""),
                            (f"[{it.get('timepoint')}]" if it.get("timepoint") else ""),
                            (f"group={it.get('group')}" if it.get("group") else ""),
                            (f"[{it.get('field')}]" if it.get("field") else ""),
                        ] if x).strip() or "?"
                        for it in items[:3]
                    )
                    severity = items[0].get("severity") or "error"
                    warnings.append({
                        "code": f"time_course_{code}",
                        "component": "time_course_metadata",
                        "severity": "warning" if severity == "warning" else "warning",
                        "message": (
                            f"time course metadata: {code} affects {len(items)} item(s) "
                            + ("(records excluded, never imputed/ordered silently): "
                               if severity == "error" else "(flagged, not excluded): ")
                            + examples
                        ),
                        "count": len(items),
                    })
                min_samples = int(resolved.get("min_samples", 4))
                min_timepoints = int(resolved.get("min_timepoints", 2))
                if summary["n_model_valid"] < min_samples:
                    errors.append(
                        "time course metadata has too few valid samples after validation: "
                        f"{summary['n_model_valid']} < time_course.min_samples={min_samples} "
                        f"(rows={summary['n_rows']}, issues={summary['n_issues']})"
                    )
                if summary["n_model_timepoints"] < min_timepoints:
                    errors.append(
                        "time course metadata has too few valid timepoints after validation: "
                        f"{summary['n_model_timepoints']} < time_course.min_timepoints="
                        f"{min_timepoints} (observed={summary['observed_timepoints']})"
                    )
                if resolved.get("trend_model") == "spline":
                    d = int(resolved.get("spline_df", 3))
                    if summary["n_model_timepoints"] <= d:
                        errors.append(
                            "time course metadata has too few distinct valid timepoints "
                            f"for trend_model=spline: {summary['n_model_timepoints']} <= "
                            f"time_course.spline_df={d}"
                        )
                if resolved.get("group_column"):
                    groups = summary.get("groups") or []
                    if len(groups) < 2:
                        warnings.append({
                            "code": "time_course_group_not_testable",
                            "component": "time_course_metadata",
                            "message": (
                                "time_course.group_column is configured but fewer than two "
                                f"groups remain after validation: {groups}"
                            ),
                        })
                    else:
                        model_recs = [
                            r for r in meta["records"] if r.get("included_model")
                        ]
                        for g in groups:
                            g_times = {
                                r["time_value"] for r in model_recs
                                if r.get("group") == g and r.get("time_value") is not None
                            }
                            if len(g_times) < 2:
                                warnings.append({
                                    "code": "time_course_group_insufficient_timepoints",
                                    "component": "time_course_metadata",
                                    "message": (
                                        f"group {g!r} has fewer than two valid timepoints "
                                        f"({sorted(g_times)}); group-specific trend is not "
                                        "estimable without silent fallback"
                                    ),
                                    "group": g,
                                })
                if resolved.get("subject_column") and not summary.get("repeated_measures"):
                    warnings.append({
                        "code": "time_course_no_repeated_subjects",
                        "component": "time_course_metadata",
                        "message": (
                            f"subject column '{resolved['subject_column']}' is configured "
                            "but no subject has observations at >=2 distinct timepoints; "
                            "within_subject_time_effect is not applicable"
                        ),
                    })
                # keep design role columns out of ordinary expression models
                role_cols = {
                    c for c in [
                        resolved.get("time_column"),
                        resolved.get("subject_column"),
                        resolved.get("group_column"),
                    ] if c
                }
                for m in config.get("models") or []:
                    if not isinstance(m, dict):
                        continue
                    try:
                        preds = _model_predictors(m) or []
                    except ValueError:
                        preds = []
                    overlap = [p for p in preds if p in role_cols]
                    if overlap:
                        warnings.append({
                            "code": "time_course_column_used_as_model_predictor",
                            "component": "time_course_config",
                            "message": (
                                f"model {m.get('slug') or m.get('name')!r} uses time-course "
                                f"design column(s) {overlap} as ordinary expression-model "
                                "predictor(s); longitudinal effects should be analysed "
                                "through the explicit time_course module"
                            ),
                            "model": m.get("slug") or m.get("name"),
                            "columns": overlap,
                        })

    checks.append({
        "name": "time_course_config",
        "status": "failed" if len(errors) > before else "passed",
        "detail": (
            "configured: time_column={!r}, time_unit={!r}, trend_model={!r}, "
            "hypotheses={!r}".format(
                resolved.get("time_column"), resolved.get("time_unit"),
                resolved.get("trend_model"), resolved.get("hypotheses"),
            )
            + (
                "; valid_model={}/{} timepoints={} repeated_subjects={}".format(
                    summary["n_model_valid"], summary["n_rows"],
                    summary["n_model_timepoints"],
                    summary["n_repeated_subjects"],
                ) if summary else ""
            )
        ),
    })
    if summary is not None:
        checks.append({
            "name": "time_course_metadata",
            "status": "passed" if not summary["n_issues"] else "warning",
            "detail": (
                f"rows={summary['n_rows']}, base_valid={summary['n_base_valid']}, "
                f"model_valid={summary['n_model_valid']}, "
                f"observed_timepoints={summary['n_observed_timepoints']}, "
                f"model_timepoints={summary['n_model_timepoints']}, "
                f"issues={summary['n_issues']} "
                f"(errors={summary['n_error_issues']}, warnings={summary['n_warning_issues']})"
            ),
        })
    return errors, checks, warnings, summary


def _validate_batch_sensitivity_config(config, root):
    """Validate the opt-in `batch_sensitivity:` block and steps.batch_sensitivity (issue #45).

    Structural errors (missing effect, unknown keys, invalid guards, no
    adjustment source) are fatal.  Data-level problems (missing effect/batch
    metadata, constant batch columns, insufficient complete samples,
    missingness guard, effect/batch confounding) are reported as explicit
    warnings/errors; samples with missing metadata are excluded explicitly
    (never imputed) and the confounding diagnostics are advisory - the step
    itself records side-by-side unadjusted vs adjusted sensitivity summaries
    and never modifies counts.

    Returns (errors, checks, warnings, summary).
    """
    errors = []
    checks = []
    warnings = []
    summary = None
    before = 0
    steps = config.get("steps")
    step_flag_val = None
    if isinstance(steps, dict) and "batch_sensitivity" in steps:
        step_flag_val = steps.get("batch_sensitivity")
        if not isinstance(step_flag_val, bool):
            errors.append("`steps.batch_sensitivity` must be a boolean")
    bs = config.get("batch_sensitivity")
    if bs is None:
        if isinstance(step_flag_val, bool) and step_flag_val:
            errors.append(
                "`steps.batch_sensitivity` is true but no `batch_sensitivity:` configuration "
                "block is defined; batch-effect sensitivity requires an explicit tested effect "
                "and adjustment source (known batch columns or guarded surrogates)"
            )
        checks.append({
            "name": "batch_sensitivity_config",
            "status": "passed" if not errors else "failed",
            "detail": "not configured (batch-effect sensitivity is opt-in; no automatic adjustment)",
        })
        return errors, checks, warnings, summary
    if not isinstance(bs, dict):
        errors.append("`batch_sensitivity` must be a mapping")
        checks.append({"name": "batch_sensitivity_config", "status": "failed",
                       "detail": "batch_sensitivity is not a mapping"})
        return errors, checks, warnings, summary

    resolved, struct_errors = _resolve_batch_sensitivity_config(bs)
    errors.extend(struct_errors)

    samples_cfg = config.get("samples")
    header = None
    rows = []
    if isinstance(samples_cfg, str) and samples_cfg.strip():
        samples_path = _resolve(root, samples_cfg)
        if samples_path.exists():
            try:
                header, rows = parse_samples_tsv(samples_path)
            except Exception as exc:
                errors.append(f"cannot read batch_sensitivity samples file {samples_path}: {exc}")
    if not struct_errors and header is not None:
        meta = _validate_batch_sensitivity_rows(header, rows, resolved)
        summary = meta["summary"]
        errors.extend(meta["errors"])
        by_code = {}
        for issue in meta["issues"]:
            for code in issue.get("codes") or [issue.get("code")]:
                by_code.setdefault(code, []).append(issue)
        for code in sorted(by_code):
            items = by_code[code]
            examples = ", ".join(
                f"{it.get('sample') or '?'}" for it in items[:3]
            )
            warnings.append({
                "code": f"batch_sensitivity_{code}",
                "component": "batch_sensitivity_metadata",
                "message": (
                    f"batch_sensitivity metadata: {code} affects {len(items)} sample(s) "
                    f"(excluded explicitly, never imputed): {examples}"
                ),
                "count": len(items),
            })
        for col_info in summary.get("batch_columns") or []:
            if col_info.get("constant"):
                warnings.append({
                    "code": "batch_sensitivity_batch_column_constant",
                    "component": "batch_sensitivity_metadata",
                    "message": (
                        f"batch column {col_info.get('name')!r} is constant/empty and is "
                        "excluded from the adjustment design (recorded explicitly)"
                    ),
                    "column": col_info.get("name"),
                })
        if (
            not any(not c.get("constant") and c.get("type") != "empty"
                    for c in (summary.get("batch_columns") or []))
            and not (resolved.get("surrogates") or {}).get("enabled")
        ):
            warnings.append({
                "code": "batch_sensitivity_no_effective_adjustment",
                "component": "batch_sensitivity_metadata",
                "message": (
                    "all configured batch columns are constant/empty and surrogate "
                    "estimation is disabled; only the unadjusted baseline can be evaluated"
                ),
            })
        for row in meta["confounding"]:
            if row.get("complete_confounding"):
                warnings.append({
                    "code": "batch_sensitivity_confounding_complete",
                    "component": "batch_sensitivity_metadata",
                    "message": (
                        f"complete confounding/association between batch column "
                        f"{row.get('batch_column')!r} and tested effect "
                        f"{row.get('effect_factor')!r} ({row.get('method')}="
                        f"{row.get('estimate')}); the combined effect+batch design is "
                        "rank-deficient and the effect is not separable from batch"
                    ),
                    "batch_column": row.get("batch_column"),
                    "estimate": row.get("estimate"),
                })
            elif row.get("flagged"):
                warnings.append({
                    "code": "batch_sensitivity_confounding_strong",
                    "component": "batch_sensitivity_metadata",
                    "message": (
                        f"strong association between batch column "
                        f"{row.get('batch_column')!r} and tested effect "
                        f"{row.get('effect_factor')!r} ({row.get('method')}="
                        f"{row.get('estimate')} >= {row.get('threshold')}); "
                        "adjusted effect may remove part of the tested effect"
                    ),
                    "batch_column": row.get("batch_column"),
                    "estimate": row.get("estimate"),
                })
        # guard: effective design requires at least one usable adjustment source
        eff = resolved.get("effect") or {}
        surr = resolved.get("surrogates") or {}
        detail_extra = ""
        if summary is not None:
            detail_extra = (
                f"; complete={summary.get('n_complete')}/{summary.get('n_rows')}, "
                f"excluded_fraction={summary.get('excluded_fraction')}, "
                f"flagged_confounding={summary.get('n_flagged_confounding')}, "
                f"complete_confounding={summary.get('n_complete_confounding')}"
            )
        checks_detail = (
            "configured: effect={}:{}_vs_{}, batch_columns={!r}, surrogates_enabled={}"
            .format(
                eff.get("factor"), eff.get("numerator"), eff.get("denominator"),
                list(resolved.get("batch_columns") or []),
                bool(surr.get("enabled")),
            )
            + detail_extra
        )
    else:
        eff = resolved.get("effect") or {}
        surr = resolved.get("surrogates") or {}
        checks_detail = (
            "configured: effect={}:{}_vs_{}, batch_columns={!r}, surrogates_enabled={}"
            .format(
                eff.get("factor"), eff.get("numerator"), eff.get("denominator"),
                list(resolved.get("batch_columns") or []),
                bool(surr.get("enabled")),
            )
        )

    checks.append({
        "name": "batch_sensitivity_config",
        "status": "failed" if len(errors) > before else "passed",
        "detail": checks_detail,
    })
    if summary is not None:
        metadata_warning = bool(
            summary.get("n_issues")
            or summary.get("n_flagged_confounding")
            or any(c.get("constant") for c in (summary.get("batch_columns") or []))
        )
        checks.append({
            "name": "batch_sensitivity_metadata",
            "status": "warning" if metadata_warning else "passed",
            "detail": (
                f"rows={summary.get('n_rows')}, complete={summary.get('n_complete')}, "
                f"excluded={summary.get('n_excluded')}, "
                f"missing_effect={summary.get('n_excluded_missing_effect')}, "
                f"missing_batch={summary.get('n_excluded_missing_batch')}, "
                f"flagged_confounding={summary.get('n_flagged_confounding')}, "
                f"complete_confounding={summary.get('n_complete_confounding')}"
            ),
        })
    return errors, checks, warnings, summary


def _validate_advanced_clustering_config(config, root):
    """Validate the opt-in `advanced_clustering:` block and steps flag (#84).

    Structural errors (unknown keys, invalid metric/method/k_range/values,
    malformed subsets, unknown model slugs/sample IDs/columns) are fatal.
    Data edge cases (too few samples, empty subsets upon resolution) are
    explicit warnings; the R step records them as skipped/warning states in
    results/advanced_clustering/ and never fabricates outputs.

    Returns ``(errors, checks, warnings, summary)``.
    """
    errors = []
    checks = []
    warnings = []
    summary = None
    steps = config.get("steps")
    step_flag_val = None
    if isinstance(steps, dict) and "advanced_clustering" in steps:
        step_flag_val = steps.get("advanced_clustering")
        if not isinstance(step_flag_val, bool):
            errors.append("`steps.advanced_clustering` must be a boolean")
    ac = config.get("advanced_clustering")
    if ac is None:
        if isinstance(step_flag_val, bool) and step_flag_val:
            errors.append(
                "`steps.advanced_clustering` is true but no `advanced_clustering:` "
                "configuration block is defined; advanced clustering is opt-in and "
                "requires an explicit configuration block"
            )
        checks.append({
            "name": "advanced_clustering_config",
            "status": "failed" if errors else "passed",
            "detail": (
                "not configured (advanced clustering is opt-in; default QC/DE "
                "inference is unchanged)"
            ),
        })
        return errors, checks, warnings, summary
    if not isinstance(ac, dict):
        errors.append("`advanced_clustering` must be a mapping")
        checks.append({
            "name": "advanced_clustering_config",
            "status": "failed",
            "detail": "advanced_clustering is not a mapping",
        })
        return errors, checks, warnings, summary

    before = len(errors)
    resolved, struct_errors = _resolve_advanced_clustering_config(ac)
    errors.extend(struct_errors)
    summary = {
        "not_configured": False,
        "distance_metric": resolved.get("distance_metric"),
        "gene_counts": list(resolved.get("gene_counts") or []),
        "methods": list(resolved.get("methods") or []),
        "bootstrap_replicates": resolved.get("bootstrap_replicates"),
        "seed": resolved.get("seed"),
        "threads": resolved.get("threads"),
        "min_cluster_size": resolved.get("min_cluster_size"),
        "k_range": list(resolved.get("k_range") or []),
        "k": resolved.get("k"),
        "gene_count": resolved.get("gene_count"),
        "override_reason": resolved.get("override_reason"),
        "min_samples": resolved.get("min_samples"),
        "subsets": [],
        "n_subsets": len(resolved.get("subsets") or []),
        "n_empty_subsets": 0,
    }

    samples_cfg = config.get("samples")
    header = None
    rows = []
    if isinstance(samples_cfg, str) and samples_cfg.strip():
        samples_path = _resolve(root, samples_cfg)
        if samples_path.exists():
            try:
                header, rows = parse_samples_tsv(samples_path)
            except Exception as exc:
                errors.append(
                    f"cannot read advanced_clustering samples file {samples_path}: {exc}"
                )

    model_slugs = {
        str(m.get("slug"))
        for m in (config.get("models") or [])
        if isinstance(m, dict) and m.get("slug")
    }
    subset_errors_before = len(errors)
    subset_warnings = []
    if not struct_errors:
        for idx, sub in enumerate(resolved.get("subsets") or []):
            name = sub.get("name")
            model = sub.get("model")
            if model and model_slugs and model not in model_slugs:
                errors.append(
                    f"`advanced_clustering.subsets[{idx}]` (name={name!r}) references "
                    f"unknown model slug {model!r}; configured slugs: "
                    f"{sorted(model_slugs)}"
                )
            entry = {
                "name": name,
                "model": model,
                "n_samples": None,
                "status": "not_validated",
            }
            if header is not None:
                ids, issues = _advanced_clustering_subset_samples(header, rows, sub)
                for issue in issues:
                    if issue.get("code") == "unknown_samples":
                        errors.append(
                            f"`advanced_clustering.subsets[{idx}]` (name={name!r}) "
                            f"references unknown sample(s): {issue.get('samples')}"
                        )
                    elif issue.get("code") == "missing_column":
                        errors.append(
                            f"`advanced_clustering.subsets[{idx}]` (name={name!r}) "
                            f"references column {issue.get('column')!r} not found in "
                            "the samples table"
                        )
                    elif issue.get("code") == "missing_sample_names_column":
                        errors.append(
                            "advanced_clustering subsets require a 'Sample names' "
                            "column in the samples table"
                        )
                    elif issue.get("code") == "empty_subset":
                        subset_warnings.append({
                            "code": "advanced_clustering_empty_subset",
                            "component": "advanced_clustering_subsets",
                            "message": (
                                f"advanced_clustering subset {name!r} resolves to zero "
                                "samples; it will be recorded as an explicit skipped "
                                "state (no fabricated output)"
                            ),
                            "subset": name,
                        })
                if not ids:
                    entry["status"] = "skipped_empty"
                    entry["n_samples"] = 0
                    summary["n_empty_subsets"] += 1
                else:
                    entry["status"] = "ok"
                    entry["n_samples"] = len(ids)
            summary["subsets"].append(entry)

        if (
            resolved.get("k") is not None or resolved.get("gene_count") is not None
        ) and not resolved.get("override_reason"):
            subset_warnings.append({
                "code": "advanced_clustering_override_without_reason",
                "component": "advanced_clustering_config",
                "message": (
                    "manual advanced_clustering override (`k`/`gene_count`) is set "
                    "without `override_reason`; the override is still recorded but "
                    "no rationale is available for the manifest"
                ),
            })
        if header is not None:
            n_samples = 0
            if "Sample names" in header:
                s_idx = header.index("Sample names")
                for row in rows:
                    val = str(row[s_idx]).strip() if s_idx < len(row) else ""
                    if val:
                        n_samples += 1
            summary["n_global_samples"] = n_samples
            min_samples = int(resolved.get("min_samples", 4))
            if n_samples < min_samples:
                subset_warnings.append({
                    "code": "advanced_clustering_too_few_samples",
                    "component": "advanced_clustering_subsets",
                    "message": (
                        f"advanced_clustering has {n_samples} sample(s) < "
                        f"min_samples={min_samples}; the global scope will be recorded "
                        "as an explicit skipped state (no fabricated output)"
                    ),
                    "n_samples": n_samples,
                    "min_samples": min_samples,
                })
        warnings.extend(subset_warnings)

    detail = (
        "configured: distance_metric={}, gene_counts={!r}, methods={!r}, "
        "bootstrap_replicates={}, seed={}, threads={}, min_cluster_size={}, "
        "k_range={!r}, k={}, gene_count={}, min_samples={}, subsets={}"
    ).format(
        resolved.get("distance_metric"),
        list(resolved.get("gene_counts") or []),
        list(resolved.get("methods") or []),
        resolved.get("bootstrap_replicates"),
        resolved.get("seed"),
        resolved.get("threads"),
        resolved.get("min_cluster_size"),
        list(resolved.get("k_range") or []),
        "manual" if resolved.get("k") is not None else "auto",
        "manual" if resolved.get("gene_count") is not None else "auto",
        resolved.get("min_samples"),
        len(resolved.get("subsets") or []),
    )
    checks.append({
        "name": "advanced_clustering_config",
        "status": "failed" if len(errors) > before else "passed",
        "detail": detail,
    })
    if header is not None:
        checks.append({
            "name": "advanced_clustering_subsets",
            "status": (
                "failed" if len(errors) > subset_errors_before
                else ("warning" if subset_warnings else "passed")
            ),
            "detail": (
                f"subsets={summary.get('n_subsets', 0)}, "
                f"empty={summary.get('n_empty_subsets', 0)}"
                + (
                    f", global_samples={summary.get('n_global_samples')}"
                    if "n_global_samples" in summary else ""
                )
            ),
        })
    return errors, checks, warnings, summary


def _validate_unwanted_variation_config(config, root):
    """Validate the opt-in `unwanted_variation:` block and step flag (issue #81).

    Structural/conflicting options, missing files, malformed factor values,
    negative/invalid weights, duplicate/missing sample identifiers and sample
    alignment mismatches are fatal errors with actionable messages. Constant
    factor columns are excluded explicitly with a warning. The step never
    modifies canonical counts or default DE outputs.

    Returns (errors, checks, warnings, summary).
    """
    errors = []
    checks = []
    warnings = []
    summary = None
    before = 0
    steps = config.get("steps")
    step_flag_val = None
    if isinstance(steps, dict) and "unwanted_variation" in steps:
        step_flag_val = steps.get("unwanted_variation")
        if not isinstance(step_flag_val, bool):
            errors.append("`steps.unwanted_variation` must be a boolean")
    uv = config.get("unwanted_variation")
    if uv is None:
        if isinstance(step_flag_val, bool) and step_flag_val:
            errors.append(
                "`steps.unwanted_variation` is true but no `unwanted_variation:` "
                "configuration block is defined; UVF correction is opt-in and "
                "requires an explicit factors_file and correction options"
            )
        checks.append({
            "name": "unwanted_variation_config",
            "status": "passed" if not errors else "failed",
            "detail": "not configured (unwanted-variation correction is opt-in; "
                      "canonical counts/DE are never modified)",
        })
        return errors, checks, warnings, summary
    if not isinstance(uv, dict):
        errors.append("`unwanted_variation` must be a mapping")
        checks.append({
            "name": "unwanted_variation_config",
            "status": "failed",
            "detail": "unwanted_variation is not a mapping",
        })
        return errors, checks, warnings, summary

    resolved, struct_errors = _resolve_unwanted_variation_config(uv)
    errors.extend(struct_errors)
    if struct_errors:
        checks.append({
            "name": "unwanted_variation_config",
            "status": "failed",
            "detail": f"invalid configuration: {'; '.join(struct_errors[:5])}",
        })
        return errors, checks, warnings, summary

    factors_rel = resolved.get("factors_file")
    factors_path = _resolve(root, factors_rel) if factors_rel else None
    header = None
    rows = []
    if factors_path is not None:
        if not factors_path.exists():
            errors.append(
                f"`unwanted_variation.factors_file` not found: {factors_path}"
            )
        elif not factors_path.is_file():
            errors.append(
                f"`unwanted_variation.factors_file` is not a file: {factors_path}"
            )
        else:
            try:
                header, rows = parse_samples_tsv(factors_path)
            except Exception as exc:
                errors.append(
                    f"cannot read unwanted_variation factors file {factors_path}: {exc}"
                )

    samples_cfg = config.get("samples")
    samples_header = None
    samples_rows = []
    sample_names = None
    if isinstance(samples_cfg, str) and samples_cfg.strip():
        samples_path = _resolve(root, samples_cfg)
        if samples_path.exists():
            try:
                samples_header, samples_rows = parse_samples_tsv(samples_path)
            except Exception as exc:
                errors.append(
                    f"cannot read samples file for unwanted_variation alignment "
                    f"{samples_path}: {exc}"
                )
            if samples_header and "Sample names" in samples_header:
                idx = samples_header.index("Sample names")
                sample_names = [
                    str(r[idx]).strip() if idx < len(r) else ""
                    for r in samples_rows
                ]

    if not struct_errors and header is not None:
        meta = _validate_unwanted_variation_rows(
            header, rows, resolved, sample_names=sample_names
        )
        summary = meta["summary"]
        errors.extend(meta["errors"])
        for item in meta.get("warnings") or []:
            if isinstance(item, dict):
                extra = {
                    k: v for k, v in item.items()
                    if k not in ("code", "message")
                }
                raw_code = str(item.get("code") or "data_warning")
                msg = str(item.get("message") or raw_code)
            else:
                extra = {}
                raw_code = "data_warning"
                msg = str(item)
            warnings.append({
                "code": f"unwanted_variation_{raw_code}",
                "component": "unwanted_variation_metadata",
                "message": msg,
                **extra,
            })
        if resolved.get("corrected_de", {}).get("enabled"):
            if samples_header is None:
                errors.append(
                    "`unwanted_variation.corrected_de.enabled: true` requires a "
                    "readable samples table with group_column/numerator/denominator "
                    "columns"
                )
            else:
                de_errors, de_warnings, de_summary = _validate_uv_corrected_de_columns(
                    samples_header, samples_rows, resolved
                )
                errors.extend(de_errors)
                warnings.extend(de_warnings)
                summary["corrected_de"] = de_summary

    if summary is not None:
        checks_detail = (
            f"configured: factors_file={factors_rel!r}, "
            f"sample_column={summary.get('sample_column')!r} "
            f"({summary.get('sample_column_source')}), "
            f"factors={summary.get('usable_factors')!r}, "
            f"weight_column={summary.get('weight_column')!r} "
            f"({summary.get('weight_column_source')}), "
            f"log2_pre_transform={resolved.get('log2_pre_transform')}, "
            f"pseudo_count={resolved.get('pseudo_count')!r}, "
            f"metric={resolved.get('association_metric')}, "
            f"rounds={resolved.get('rounds')}, "
            f"max_correction_ratio={resolved.get('max_correction_ratio')}, "
            f"revert_if_worse={resolved.get('revert_if_worse')}, "
            f"min_abs_association={resolved.get('min_abs_association')}, "
            f"association_saturation={resolved.get('association_saturation')}, "
            f"aligned={summary.get('n_matched')}/{summary.get('n_samples_table')}"
        )
    else:
        checks_detail = (
            f"configured: factors_file={factors_rel!r}, "
            f"factors={resolved.get('factor_columns')!r}"
        )
    checks.append({
        "name": "unwanted_variation_config",
        "status": "failed" if len(errors) > before else "passed",
        "detail": checks_detail,
    })
    if summary is not None:
        data_warning = bool(
            any(
                isinstance(w, dict) and str(w.get("code", "")).startswith(
                    "unwanted_variation_"
                )
                for w in warnings
            )
        )
        checks.append({
            "name": "unwanted_variation_metadata",
            "status": "warning" if data_warning else "passed",
            "detail": (
                f"rows={summary.get('n_rows')}, "
                f"aligned={summary.get('n_matched')}/{summary.get('n_samples_table')}, "
                f"usable_factors={summary.get('usable_factors')}, "
                f"excluded_factors={summary.get('excluded_factors')}, "
                f"weight_column={summary.get('weight_column')}"
            ),
        })
    return errors, checks, warnings, summary


def _validate_bias_diagnostics_config(config, root):
    """Validate the opt-in `bias_diagnostics:` block and steps.bias_diagnostics (#87).

    Structural errors (unknown keys, invalid strengths/binning, conflicting
    forced-fit options) and transcript-length table errors (missing file or
    columns, missing/duplicate genes, non-positive/non-finite lengths, too few
    genes/bins/genes-per-bin) are fatal and actionable.  Returns
    (errors, checks, warnings, summary); the step is diagnostic-only by
    default and any LogFC adjustment is opt-in and isolated.
    """
    errors = []
    checks = []
    warnings = []
    summary = None
    before = len(errors)
    steps = config.get("steps")
    step_flag_val = None
    if isinstance(steps, dict) and "bias_diagnostics" in steps:
        step_flag_val = steps.get("bias_diagnostics")
        if not isinstance(step_flag_val, bool):
            errors.append("`steps.bias_diagnostics` must be a boolean")
    bd = config.get("bias_diagnostics")
    if bd is None:
        if isinstance(step_flag_val, bool) and step_flag_val:
            errors.append(
                "`steps.bias_diagnostics` is true but no `bias_diagnostics:` "
                "configuration block is defined; bias diagnostics requires an "
                "explicit transcript-length table (`transcript_lengths`)"
            )
        checks.append({
            "name": "bias_diagnostics_config",
            "status": "failed" if errors else "passed",
            "detail": (
                "not configured (transcript-length/expression-level bias "
                "diagnostics are opt-in; no automatic adjustment)"
            ),
        })
        return errors, checks, warnings, summary
    if not isinstance(bd, dict):
        errors.append("`bias_diagnostics` must be a mapping")
        checks.append({
            "name": "bias_diagnostics_config",
            "status": "failed",
            "detail": "bias_diagnostics is not a mapping",
        })
        return errors, checks, warnings, summary

    resolved, struct_errors = _resolve_bias_diagnostics_config(bd)
    errors.extend(struct_errors)
    path_info = {}
    table_result = None
    if not struct_errors and resolved is not None:
        path, path_error, path_info = _resolve_bias_transcript_path(config, root)
        if path_error:
            errors.append(path_error)
        elif path is not None:
            tl = resolved["transcript_lengths"]
            binning = resolved["binning"]
            diag = resolved["diagnostics"]
            table_result = _validate_bias_transcript_table(
                path,
                tl["gene_column"],
                tl["length_column"],
                n_bins=binning["n_bins"],
                method=binning["method"],
                min_genes=diag["min_genes"],
                min_bins=diag["min_bins"],
                min_genes_per_bin=diag["min_genes_per_bin"],
            )
            errors.extend(table_result["errors"])
            summary = dict(table_result.get("summary") or {})
            summary.update({
                "source": tl["source"],
                "configured_path": path_info.get("configured_path"),
                "resolved_path": path.as_posix(),
                "gene_column": tl["gene_column"],
                "length_column": tl["length_column"],
                "adjustment_enabled": resolved["logfc_adjustment"]["enabled"],
            })
    checks_detail = "configured"
    if resolved is not None:
        tl = resolved["transcript_lengths"]
        binning = resolved["binning"]
        adj = resolved["logfc_adjustment"]
        checks_detail = (
            "configured: source={}, path={}, gene_column={}, length_column={}, "
            "n_bins={}, method={}, min_genes={}, adjustment_enabled={}, "
            "adjustment_strength={}, adjustment_mode={}"
        ).format(
            tl["source"],
            path_info.get("resolved_path") or tl.get("path") or tl.get("annotation_table"),
            tl["gene_column"],
            tl["length_column"],
            binning["n_bins"],
            binning["method"],
            resolved["diagnostics"]["min_genes"],
            adj["enabled"],
            adj["strength"],
            adj["mode"],
        )
    if summary:
        checks_detail += (
            "; genes={}, bins={}, bin_counts={}".format(
                summary.get("n_valid_genes"),
                summary.get("n_bins_observed"),
                summary.get("bin_counts"),
            )
        )
    checks.append({
        "name": "bias_diagnostics_config",
        "status": "failed" if len(errors) > before else "passed",
        "detail": checks_detail,
    })
    if table_result is not None:
        details = []
        s = table_result.get("summary") or {}
        if table_result.get("errors"):
            details = list(table_result["errors"])
        checks.append({
            "name": "bias_diagnostics_inputs",
            "status": "failed" if table_result.get("errors") else "passed",
            "detail": (
                "; ".join(details) if details else (
                    f"validated {s.get('n_valid_genes')} genes with positive "
                    f"transcript lengths in {s.get('n_bins_observed')} bins "
                    f"(input={s.get('path')})"
                )
            ),
        })
    return errors, checks, warnings, summary

def _validate_input_mode_config(config, root):
    """Validate explicit mRNA/miRNA mode, detection rules and annotation (issue #91).

    Returns ``(errors, warnings, summary)`` where summary is the compact
    resolved input-mode metadata recorded in validation reports/plans.
    Unlike other config blocks this function may inspect count feature IDs
    (first configured count file) to run deterministic auto detection; it
    never switches to miRNA mode merely because organism annotation/biomaRt
    resources are unavailable.
    """
    errors: list[str] = []
    warnings: list[dict] = []
    try:
        from analysis_plan import resolve_organism_profile
        profile = resolve_organism_profile(
            config, root, allow_unresolved=not (config.get("organism") or config.get("species"))
        )
    except Exception:
        profile = None
    try:
        from i18n import resolve_locale
        locale = resolve_locale(config)
    except Exception:
        locale = "en"
    result = _resolve_input_mode(config, root, profile=profile, locale=locale)
    errors.extend(result.get("errors") or [])
    for item in (result.get("detection") or {}).get("warnings") or []:
        if isinstance(item, dict):
            warnings.append({
                "code": item.get("code") or "input_mode_warning",
                "component": "input_mode",
                "message": item.get("message") or "",
            })
    for item in result.get("warnings") or []:
        if isinstance(item, str):
            if not any(w.get("message") == item for w in warnings):
                warnings.append({
                    "code": "input_mode_warning",
                    "component": "input_mode",
                    "message": item,
                })
    ann = result.get("annotation") or {}
    if result.get("mode") == "mrna" and ann.get("configured"):
        warnings.append({
            "code": "mirna_annotation_ignored_in_mrna_mode",
            "component": "input_mode",
            "message": (
                "`mirna_annotation` is configured but resolved input mode is mRNA; "
                "miRNA annotation/target tables are ignored (set input_type: mirna "
                "or mirna_mode: true to use them)"
            ),
        })
    summary = _input_mode_metadata(result, compact=True)
    summary["validation_reason"] = (result.get("detection") or {}).get("reason")
    return errors, warnings, summary


def validate_schema(config, root, schema_path=None) -> None:
    schema_path = Path(schema_path) if schema_path else Path(root) / "workflow" / "schemas" / "config.schema.yaml"
    if not schema_path.exists():
        raise ValueError(f"Configuration schema not found: {schema_path}")
    schema = yaml.safe_load(schema_path.read_text(encoding="utf-8")) or {}
    props = schema.get("properties") if isinstance(schema, dict) else {}
    props = props if isinstance(props, dict) else {}
    required = schema.get("required") if isinstance(schema, dict) else []
    required = [str(k) for k in required] if isinstance(required, list) else []
    config_dict = config if isinstance(config, dict) else {}
    missing_required = [k for k in required if k not in config_dict]
    unknown_top = [str(k) for k in config_dict if k not in props]

    def _failure_message(error_lines):
        msg = "Configuration schema validation failed:\n  - " + "\n  - ".join(error_lines)
        error_text = "\n".join(error_lines)
        lower_text = error_text.lower()
        if (
            missing_required
            or unknown_top
            or "counts" in error_text
            or "models" in error_text
            or "additional properties" in lower_text
            or "required" in lower_text
        ):
            msg += "\n" + schema_contract_hint(config, schema)
        return msg

    try:
        import jsonschema
    except ImportError:
        errors = _fallback_schema_check(config, schema)
        if errors:
            exc = ValueError(_failure_message(errors))
            exc.diagnostics = [
                {
                    "code": "schema_error",
                    "message": str(item),
                    "hint": "fix the reported configuration value (see docs/configuration_reference.md)",
                }
                for item in errors
            ]
            raise exc
        return
    validator = jsonschema.Draft202012Validator(schema)
    errors = sorted(validator.iter_errors(config), key=lambda e: list(e.absolute_path))
    if errors:
        diagnostics = [_jsonschema_error_to_diagnostic(err) for err in errors]
        lines = [str(d) for d in diagnostics[:15]]
        if len(errors) > 15:
            lines.append(f"... and {len(errors) - 15} more error(s)")
        exc = ValueError(_failure_message(lines))
        exc.diagnostics = [d.to_dict() for d in diagnostics]
        raise exc


def _model_predictors(model):
    """Return predictor column names if they can be derived statically.

    Returns None for complex formulas (functions/operators) validated in R.
    """
    formula = model.get("formula")
    if formula is not None:
        f = str(formula).strip()
        if f.startswith("~"):
            f = f[1:].strip()
        if not f:
            raise ValueError("empty `formula`")
        if "~" in f:
            raise ValueError("`formula` must not contain a response variable (use e.g. '~ treatment + age')")
        if "$" in f or "@" in f or "|" in f:
            return None
        tokens = [t.strip() for t in re.split(r"[+*:]+", f) if t.strip()]
        preds = []
        for t in tokens:
            if "(" in t or any(ch in t for ch in "%^"):
                return None
            if re.fullmatch(r"[-+]?\d+(?:\.\d+)?", t):
                continue
            if t.startswith("`") and t.endswith("`") and len(t) >= 2:
                t = t[1:-1]
            if not t:
                continue
            preds.append(t)
        return preds
    name = str(model.get("name", "")).strip()
    if "+" in name:
        return [p.strip() for p in name.split("+") if p.strip()]
    return [name] if name else []


def _effective_model_predictors(model, paired_cfg):
    """Static predictor list including the derived paired subject fixed effect.

    Derived formulas get `paired.subject_column` prepended unless the model
    sets `paired: false`; explicit formulas must be consistent with the model
    `paired` flag.  Returns None for formulas that cannot be parsed statically.
    """
    preds = _model_predictors(model)
    paired_subject = _paired_subject_column(paired_cfg)
    if not paired_subject or preds is None:
        return preds
    explicit = model.get("formula") is not None
    mp = model.get("paired")
    if mp is True:
        if explicit and paired_subject not in preds:
            raise ValueError(
                f"`paired: true` requires subject_column {paired_subject!r} in `formula`"
            )
        if not explicit and paired_subject not in preds:
            return [paired_subject] + list(preds)
    elif mp is False:
        if explicit and paired_subject in preds:
            raise ValueError(
                f"`paired: false` conflicts with subject_column {paired_subject!r} in `formula`"
            )
    else:
        if not explicit and paired_subject not in preds:
            return [paired_subject] + list(preds)
    return preds


def _validate_model_overrides_config(config):
    """Validate ``model_overrides:`` whitelist/model/type/range/conflict rules.

    Returns ``(errors, warnings, detail)``.  Validation never mutates
    ``config``.  Missing/null/empty ``model_overrides`` is an explicit no-op.
    """
    if not isinstance(config, dict):
        return [], [], "not configured"
    normalized, errors, warnings, configured = _validate_model_overrides_mapping(config)
    if "model_overrides" in config:
        raw = config.get("model_overrides")
        if raw is None or raw == {}:
            detail = "explicit empty/null mapping (no-op; default behaviour unchanged)"
        elif errors:
            detail = "invalid model_overrides configuration"
        else:
            slugs = ", ".join(sorted(normalized))
            detail = (
                f"whitelist_version={MODEL_OVERRIDES_WHITELIST_VERSION}; "
                f"configured models: {slugs or 'none'}"
            )
    else:
        detail = "not configured (default behaviour unchanged)"
    if not configured and not errors:
        detail = (
            "not configured (default behaviour unchanged)"
            if "model_overrides" not in config
            else detail
        )
    return errors, warnings, detail


def _validate_models_and_samples(config, root) -> list:
    errors = []
    models = config.get("models")
    if not isinstance(models, list) or not models:
        return ["`models` must be a non-empty list"]
    seen_slugs, seen_names = {}, {}
    slug_re = re.compile(r"^[a-z0-9_]+$")
    paired_cfg = config.get("paired")
    paired_subject = _paired_subject_column(paired_cfg)
    for i, m in enumerate(models):
        if not isinstance(m, dict):
            errors.append(f"models[{i}]: must be a mapping")
            continue
        name = str(m.get("name", "")).strip()
        slug = str(m.get("slug", "")).strip()
        where = f"models[{i}] ({slug or name or '?'})"
        if not name:
            errors.append(
                _diag(
                    "model_name_missing",
                    f"{where}: `name` must be non-empty",
                    column=f"models[{i}].name",
                    value=m.get("name"),
                    expected="non-empty string (used as the model/predictor name)",
                    hint="set models[].name to the predictor column name or an explicit model label",
                )
            )
        if not slug:
            errors.append(
                _diag(
                    "model_slug_missing",
                    f"{where}: `slug` must be non-empty",
                    column=f"models[{i}].slug",
                    value=m.get("slug"),
                    expected="non-empty lowercase identifier matching ^[a-z0-9_]+$",
                    hint="set models[].slug (e.g. 'condition_treatment_vs_control')",
                )
            )
        elif not slug_re.match(slug):
            errors.append(
                _diag(
                    "model_slug_invalid",
                    f"{where}: slug {slug!r} must match ^[a-z0-9_]+$",
                    column=f"models[{i}].slug",
                    value=slug,
                    expected="lowercase letters, digits and underscores (^[a-z0-9_]+$)",
                    hint="rename the slug using only a-z, 0-9 and '_' characters",
                )
            )
        if slug:
            if slug in seen_slugs:
                errors.append(
                    _diag(
                        "duplicate_model_slug",
                        f"{where}: duplicate slug {slug!r} (also models[{seen_slugs[slug]}])",
                        column=f"models[{i}].slug",
                        value=slug,
                        expected="unique model slug across all models",
                        hint=f"rename models[{i}].slug so it differs from models[{seen_slugs[slug]}].slug",
                    )
                )
            seen_slugs[slug] = i
        if name:
            if name in seen_names:
                errors.append(
                    _diag(
                        "duplicate_model_name",
                        f"{where}: duplicate model name {name!r} (also models[{seen_names[name]}])",
                        column=f"models[{i}].name",
                        value=name,
                        expected="unique model name across all models",
                        hint=f"rename models[{i}].name so it differs from models[{seen_names[name]}].name",
                    )
                )
            seen_names[name] = i
        formula = m.get("formula")
        coefficient = m.get("coefficient")
        contrast = m.get("contrast")
        model_paired = m.get("paired")
        if model_paired is not None and not isinstance(model_paired, bool):
            errors.append(f"{where}: `paired` must be true, false or null")
        if model_paired is True and not paired_subject:
            errors.append(
                f"{where}: `paired: true` requires top-level `paired.subject_column` configuration"
            )
        if formula is not None and (not isinstance(formula, str) or not formula.strip()):
            errors.append(f"{where}: `formula` must be a non-empty string")
        if coefficient is not None and (not isinstance(coefficient, str) or not coefficient.strip()):
            errors.append(f"{where}: `coefficient` must be a non-empty string")
        if coefficient is not None and contrast is not None:
            errors.append(f"{where}: specify either `coefficient` or `contrast`, not both")
        if contrast is not None:
            if isinstance(contrast, dict):
                keys = set(contrast.keys())
                if keys != {"factor", "numerator", "denominator"}:
                    errors.append(
                        f"{where}: `contrast` mapping must have exactly keys "
                        "factor, numerator, denominator"
                    )
                elif not all(isinstance(contrast[k], str) and contrast[k].strip() for k in keys):
                    errors.append(f"{where}: `contrast` factor/numerator/denominator must be non-empty strings")
            elif isinstance(contrast, list):
                if len(contrast) != 3 or not all(isinstance(x, str) and x.strip() for x in contrast):
                    errors.append(f"{where}: `contrast` list must contain 3 non-empty strings [factor, numerator, denominator]")
            else:
                errors.append(f"{where}: `contrast` must be a mapping {{factor, numerator, denominator}} or a 3-item list")
        ref = m.get("reference_levels")
        if ref is not None:
            if not isinstance(ref, dict):
                errors.append(f"{where}: `reference_levels` must be a mapping predictor -> level")
            else:
                for k, v in ref.items():
                    if not isinstance(k, str) or not k.strip() or not isinstance(v, str) or not v.strip():
                        errors.append(f"{where}: `reference_levels` entries must map non-empty predictor names to non-empty level names")
                        break
        contrast_factor_val = None
        if isinstance(contrast, dict) and isinstance(contrast.get("factor"), str):
            contrast_factor_val = contrast.get("factor").strip()
        elif isinstance(contrast, list) and len(contrast) == 3 and isinstance(contrast[0], str):
            contrast_factor_val = contrast[0].strip()
        if paired_subject and contrast_factor_val == paired_subject:
            errors.append(
                f"{where}: contrast factor cannot be the paired subject_column "
                f"{paired_subject!r}; paired contrasts must target within-subject "
                "condition/time predictors"
            )
        try:
            preds = _effective_model_predictors(m, paired_cfg)
        except ValueError as exc:
            errors.append(f"{where}: {exc}")
            preds = None
        if preds is not None:
            if isinstance(ref, dict):
                unknown = [k for k in ref if k not in preds]
                if unknown:
                    errors.append(f"{where}: reference_levels refers to predictor(s) not in the model: {unknown}")
            if isinstance(contrast, dict) and contrast.get("factor") not in preds:
                errors.append(f"{where}: contrast factor {contrast.get('factor')!r} is not a model predictor {preds}")

    samples_cfg = config.get("samples")
    if not samples_cfg:
        errors.append(
            _diag(
                "samples_missing",
                "`samples` must be set",
                column="samples",
                value=samples_cfg,
                expected="path to a TSV sample table with a 'Sample names' column",
                hint="set `samples: config/samples.tsv` (or your sample table path) in config.yaml",
            )
        )
    else:
        samples_path = _resolve(root, samples_cfg)
        if not samples_path.exists():
            errors.append(
                _diag(
                    "samples_not_found",
                    f"samples file not found: {samples_path}",
                    file=str(samples_path),
                    value=samples_cfg,
                    expected="existing TSV file with a 'Sample names' header column",
                    hint=(
                        "fix `samples:` in config.yaml or generate the file with "
                        "bin/rtrans-params-to-yaml.py / point to an existing path"
                    ),
                )
            )
        else:
            try:
                with open(samples_path, "r", encoding="utf-8-sig", newline="") as fh:
                    reader = csv.reader(fh, delimiter="\t")
                    rows = list(reader)
            except Exception as exc:
                errors.append(
                    _diag(
                        "samples_unreadable",
                        f"cannot read samples file {samples_path}: {exc}",
                        file=str(samples_path),
                        row=1,
                        expected="readable UTF-8 tab-separated table with a 'Sample names' column",
                        hint="check file permissions/encoding and that the path is a TSV table",
                    )
                )
                rows = []
            if not rows:
                errors.append(
                    _diag(
                        "samples_empty",
                        f"samples file is empty: {samples_path}",
                        file=str(samples_path),
                        row=1,
                        expected="header row containing 'Sample names' plus at least one sample row",
                        hint="add the sample table header/rows or regenerate samples.tsv from the workbook",
                    )
                )
            else:
                header = [h.strip() for h in rows[0]]
                if "Sample names" not in header:
                    errors.append(
                        _diag(
                            "samples_missing_sample_names_column",
                            f"samples file has no 'Sample names' column: {samples_path}",
                            file=str(samples_path),
                            row=1,
                            column="Sample names",
                            value=header,
                            expected="a column literally named 'Sample names' (first column recommended)",
                            hint=(
                                "rename the sample ID column to 'Sample names' or regenerate "
                                "samples.tsv with bin/rtrans-params-to-yaml.py"
                            ),
                        )
                    )
                else:
                    si = header.index("Sample names")
                    names = []
                    rows_by_name = {}
                    for ri, row in enumerate(rows[1:], start=2):
                        if si >= len(row):
                            continue
                        val = row[si].strip()
                        if not val:
                            continue
                        names.append(val)
                        rows_by_name.setdefault(val, []).append(ri)
                    dup = sorted({n for n in names if names.count(n) > 1})
                    if dup:
                        dup_rows = sorted(
                            ri for n in dup[:10] for ri in rows_by_name.get(n, [])
                        )
                        errors.append(
                            _diag(
                                "duplicate_sample_names",
                                f"samples file contains duplicate sample names: {dup[:5]} "
                                f"(rows {dup_rows[:10]})",
                                file=str(samples_path),
                                row=dup_rows[0] if dup_rows else None,
                                column="Sample names",
                                value=dup[:5],
                                expected="unique non-empty sample IDs in the 'Sample names' column",
                                hint=(
                                    "remove/rename duplicate sample rows in the samples table "
                                    "so each sample ID appears once"
                                ),
                            )
                        )
                    # Paired design metadata: subject column must exist with
                    # explicit non-missing subject IDs; condition column (when
                    # configured) must exist.
                    if isinstance(paired_cfg, dict):
                        sc = paired_subject
                        if sc:
                            if sc not in header:
                                errors.append(
                                    _diag(
                                        "paired_subject_column_missing",
                                        f"paired.subject_column {sc!r} not found in samples table: "
                                        f"{samples_path}",
                                        file=str(samples_path),
                                        row=1,
                                        column=sc,
                                        value=sc,
                                        expected=f"column present in samples header {header}",
                                        hint=(
                                            "add the subject ID column to samples.tsv or fix "
                                            "`paired.subject_column` in config.yaml"
                                        ),
                                    )
                                )
                            else:
                                sc_idx = header.index(sc)
                                missing_subjects = []
                                for ri, row in enumerate(rows[1:], start=2):
                                    if si >= len(row):
                                        continue
                                    sample_val = row[si].strip()
                                    if not sample_val:
                                        continue
                                    subj_val = row[sc_idx].strip() if sc_idx < len(row) else ""
                                    if upper_missing(subj_val):
                                        missing_subjects.append((sample_val, ri))
                                if missing_subjects:
                                    errors.append(
                                        _diag(
                                            "paired_subject_ids_missing",
                                            f"paired.subject_column {sc!r} has missing/invalid "
                                            f"subject ID(s) for sample(s): "
                                            f"{[s for s, _ in missing_subjects[:10]]}",
                                            file=str(samples_path),
                                            row=missing_subjects[0][1],
                                            column=sc,
                                            value=[s for s, _ in missing_subjects[:10]],
                                            expected=(
                                                "non-empty, non-NA subject IDs for every sample row "
                                                f"in column {sc!r}"
                                            ),
                                            hint=(
                                                "fill the subject column for every sample or remove "
                                                "`paired:` if this is not a paired design"
                                            ),
                                        )
                                    )
                        cc = paired_cfg.get("condition_column")
                        if isinstance(cc, str) and cc.strip():
                            cc = cc.strip()
                            if cc not in header:
                                errors.append(
                                    _diag(
                                        "paired_condition_column_missing",
                                        f"paired.condition_column {cc!r} not found in samples table: "
                                        f"{samples_path}",
                                        file=str(samples_path),
                                        row=1,
                                        column=cc,
                                        value=cc,
                                        expected=f"column present in samples header {header}",
                                        hint=(
                                            "add the condition column to samples.tsv or fix "
                                            "`paired.condition_column` in config.yaml"
                                        ),
                                    )
                                )
                    # Check statically known predictors against sample columns.
                    for m in models:
                        if not isinstance(m, dict):
                            continue
                        try:
                            preds = _effective_model_predictors(m, paired_cfg)
                        except ValueError:
                            preds = None
                        if not preds:
                            continue
                        missing = [p for p in preds if p not in header]
                        if missing:
                            model_ref = m.get("slug") or m.get("name")
                            errors.append(
                                _diag(
                                    "predictor_column_missing",
                                    f"model {model_ref!r}: predictor column(s) "
                                    f"not found in samples table: {missing}",
                                    file=str(samples_path),
                                    row=1,
                                    column=missing[0],
                                    value=missing,
                                    expected=(
                                        "every model predictor present as a samples TSV header "
                                        f"column; available columns: {header}"
                                    ),
                                    hint=(
                                        f"add column(s) {missing} to {samples_path.name} or fix "
                                        f"the model name/formula for {model_ref!r}; note exact "
                                        "case/spacing must match the TSV header"
                                    ),
                                )
                            )
    return errors


def _sample_predictor_columns(config, root):
    """Predictor columns from the effective samples table.

    Returns None when the samples file cannot be read (already reported by
    _validate_models_and_samples).
    """
    samples_cfg = config.get("samples")
    if not samples_cfg:
        return None
    samples_path = _resolve(root, samples_cfg)
    if not samples_path.exists():
        return None
    try:
        with open(samples_path, "r", encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
    except Exception:
        return None
    if not rows:
        return None
    return [
        h.strip() for h in rows[0]
        if h and h.strip() and h.strip() not in ("Sample names", "File names")
    ]


def _expected_consistency_check_names(config) -> list:
    names = []
    if config.get("parameters_file"):
        names.append("consistency.parameters_file_sha256")
    for cfg_key in CONSISTENCY_CFG_KEYS:
        if config.get(cfg_key):
            names.append(f"consistency.files.{cfg_key}")
    names.append("consistency.models_sha256")
    return names


def _sample_ids_for_counts_alignment(config, root):
    """Read unique non-empty sample IDs from the samples TSV when available."""
    samples_cfg = config.get("samples")
    if not isinstance(samples_cfg, str) or not samples_cfg.strip():
        return None, None
    samples_path = _resolve(root, samples_cfg)
    if not samples_path.is_file():
        return None, samples_path
    try:
        with open(samples_path, "r", encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
    except Exception:
        return None, samples_path
    if not rows:
        return None, samples_path
    header = [h.strip() for h in rows[0]]
    if "Sample names" not in header:
        return None, samples_path
    idx = header.index("Sample names")
    names = []
    seen = set()
    for row in rows[1:]:
        if idx >= len(row):
            continue
        val = row[idx].strip()
        if val and val not in seen:
            seen.add(val)
            names.append(val)
    return names, samples_path


def _merge_separator_for_validation(config):
    if "merge_samples_separator" not in config:
        return ","
    val = config.get("merge_samples_separator")
    if val is None:
        return ""
    if isinstance(val, str):
        return val
    return None


def _validate_counts_inputs(config, root):
    """Validate counts inputs and sample-column/file alignment before the DAG.

    Returns (errors, checks).  Mirrors the runtime count_io.R contract without
    reading full matrices (existence, table header/sample columns, per-sample
    files including merged-sample parts).  Missing or mismatched inputs are
    explicit blocking errors with the offending path/value and a concrete hint.
    """
    errors = []
    checks = []
    counts = config.get("counts")
    if not isinstance(counts, dict):
        checks.append({
            "name": "input.counts",
            "status": "failed",
            "detail": "counts is not a mapping",
        })
        return errors, checks

    table = counts.get("table")
    suffix = counts.get("suffix")
    sample_names, samples_path = _sample_ids_for_counts_alignment(config, root)

    if table not in (None, ""):
        if not isinstance(table, str) or not table.strip():
            checks.append({
                "name": "input.counts",
                "status": "failed",
                "detail": "counts.table must be a non-empty path string or null",
            })
            return errors, checks
        table_path = _resolve(root, table)
        if not table_path.exists() or not table_path.is_file():
            errors.append(
                _diag(
                    "counts_table_not_found",
                    f"counts.table file not found: {table_path}",
                    file=str(table_path),
                    value=table,
                    expected=(
                        "existing TSV counts matrix (first column gene_id, then one "
                        "column per sample)"
                    ),
                    hint=(
                        f"fix `counts.table` in config.yaml or create {table_path}; "
                        "alternatively set counts.table: null and use counts.dir/counts.suffix"
                    ),
                )
            )
            checks.append({
                "name": "input.counts",
                "status": "failed",
                "detail": f"counts.table not found: {table_path}",
            })
            return errors, checks
        try:
            with open(table_path, "r", encoding="utf-8-sig", newline="") as fh:
                reader = csv.reader(fh, delimiter="\t")
                header = next(reader, [])
        except Exception as exc:
            errors.append(
                _diag(
                    "counts_table_unreadable",
                    f"cannot read counts.table {table_path}: {exc}",
                    file=str(table_path),
                    row=1,
                    expected="readable TSV counts matrix with header row",
                    hint="check file permissions/encoding and that counts.table is a TSV matrix",
                )
            )
            checks.append({
                "name": "input.counts",
                "status": "failed",
                "detail": f"cannot read counts.table: {table_path}",
            })
            return errors, checks
        header = [h.strip() for h in header]
        if len(header) < 2:
            errors.append(
                _diag(
                    "counts_table_columns",
                    "Counts table must contain a gene_id column and sample columns: "
                    f"{table_path}",
                    file=str(table_path),
                    row=1,
                    value=header,
                    expected="header with gene_id column plus one column per sample",
                    hint=(
                        "add sample columns to counts.table (tab-separated header: "
                        "gene_id<TAB>sample1<TAB>sample2...)"
                    ),
                )
            )
            checks.append({
                "name": "input.counts",
                "status": "failed",
                "detail": f"counts.table has fewer than 2 columns: {table_path}",
            })
            return errors, checks
        sample_cols = header[1:]
        dup_cols = sorted({c for c in sample_cols if sample_cols.count(c) > 1 and c})
        if dup_cols:
            errors.append(
                _diag(
                    "counts_table_duplicate_sample_columns",
                    f"duplicate sample column(s) in counts table {table_path}: {dup_cols}",
                    file=str(table_path),
                    row=1,
                    column=dup_cols[0],
                    value=dup_cols,
                    expected="each sample column present once in the counts table header",
                    hint="remove/rename duplicate sample columns so each sample ID is unique",
                )
            )
        if sample_names is not None:
            missing = [s for s in sample_names if s not in sample_cols]
            if missing:
                errors.append(
                    _diag(
                        "counts_sample_mismatch",
                        "counts sample mismatch: sample(s) "
                        f"{missing[:10]} from {samples_path} not found in counts table "
                        f"columns {sample_cols}",
                        file=str(table_path),
                        row=1,
                        column=missing[0],
                        value=missing[:10],
                        expected=(
                            "counts table sample columns matching the 'Sample names' column in "
                            f"{samples_path}: {sample_names[:10]}"
                        ),
                        hint=(
                            "align samples.tsv 'Sample names' with the counts table header "
                            "columns or regenerate both with bin/rtrans-import-counts.py"
                        ),
                    )
                )
        checks.append({
            "name": "input.counts",
            "status": "failed" if len(errors) else "passed",
            "detail": (
                f"table={table_path}; samples={len(sample_cols)}; "
                f"aligned={'yes' if not errors else 'no'}"
            ),
        })
        return errors, checks

    dir_value = counts.get("dir")
    if not isinstance(dir_value, str) or not dir_value.strip():
        checks.append({
            "name": "input.counts",
            "status": "failed",
            "detail": "counts.dir must be a non-empty path string",
        })
        return errors, checks
    cdir = _resolve(root, dir_value)
    if not cdir.exists() or not cdir.is_dir():
        errors.append(
            _diag(
                "counts_dir_not_found",
                f"counts directory not found: {cdir}",
                file=str(cdir),
                value=dir_value,
                expected=(
                    "existing directory containing per-sample count files "
                    f"'<sample>{suffix}'"
                ),
                hint=(
                    f"create {cdir} and add count files, or fix `counts.dir` in config.yaml; "
                    "if counts are in a single matrix set `counts.table: <file>`"
                ),
            )
        )
        checks.append({
            "name": "input.counts",
            "status": "failed",
            "detail": f"counts directory not found: {cdir}",
        })
        return errors, checks
    sfx = suffix if isinstance(suffix, str) and suffix else ".txt"
    sep = _merge_separator_for_validation(config)
    missing_samples = []
    missing_details = []
    if sample_names is not None:
        for sample in sample_names:
            direct = cdir / f"{sample}{sfx}"
            if direct.is_file():
                continue
            if sep and sep in sample:
                parts = [p.strip() for p in sample.split(sep)]
                if not parts or any(not p for p in parts):
                    errors.append(
                        _diag(
                            "counts_merged_sample_invalid",
                            f"sample {sample!r} contains an empty component after splitting "
                            f"by merge_samples_separator {sep!r}",
                            file=str(samples_path) if samples_path else None,
                            value=sample,
                            expected="non-empty component names when split by merge_samples_separator",
                            hint=(
                                "fix the composite sample name in samples.tsv or change/disable "
                                "`merge_samples_separator` in config.yaml"
                            ),
                        )
                    )
                    continue
                if len(set(parts)) != len(parts):
                    errors.append(
                        _diag(
                            "counts_merged_sample_duplicate_parts",
                            f"sample {sample!r} repeats component(s) after splitting by "
                            f"merge_samples_separator {sep!r}: {parts}",
                            file=str(samples_path) if samples_path else None,
                            value=sample,
                            expected="distinct component names in a merged sample",
                            hint="fix the composite sample name or provide a direct count file",
                        )
                    )
                    continue
                part_files = [cdir / f"{p}{sfx}" for p in parts]
                missing_parts = [p for p in part_files if not p.is_file()]
                if missing_parts:
                    missing_samples.append(sample)
                    missing_details.append((sample, missing_parts, direct))
                continue
            missing_samples.append(sample)
            missing_details.append((sample, [direct], direct))
        if missing_details:
            first_files = missing_details[0][1]
            detail = "; ".join(
                f"{sample}: " + ", ".join(str(p) for p in files)
                for sample, files, _ in missing_details[:10]
            )
            errors.append(
                _diag(
                    "counts_file_not_found",
                    "counts sample mismatch: counts file not found for sample(s): "
                    f"{missing_samples[:10]} [{detail}]",
                    file=str(first_files[0]),
                    value=missing_samples[:10],
                    expected=(
                        f"per-sample count file '<sample>{sfx}' in {cdir} "
                        f"(or all parts when merge_samples_separator {sep!r} is used)"
                    ),
                    hint=(
                        "create/rename the missing counts file(s) or fix sample IDs, "
                        "counts.dir, counts.suffix or merge_samples_separator in config.yaml"
                    ),
                )
            )
    else:
        matches = sorted(p.name for p in cdir.glob(f"*{sfx}") if p.is_file())
        if not matches:
            errors.append(
                _diag(
                    "counts_files_missing",
                    f"no counts files found in {cdir} matching '*{sfx}'",
                    file=str(cdir),
                    value=sfx,
                    expected=f"per-sample count files ending with {sfx!r}",
                    hint="add count files to counts.dir or fix counts.suffix in config.yaml",
                )
            )
    checks.append({
        "name": "input.counts",
        "status": "failed" if errors else "passed",
        "detail": (
            f"dir={cdir}; suffix={sfx}; samples={len(sample_names or [])}; "
            f"missing_files={len(missing_samples)}"
        ),
    })
    return errors, checks


def _validate_referenced_inputs(config, root, check_parameters_file=True):
    """Direct validation of effective input tables/workbooks.

    Runs regardless of consistency mode, so a waived/replacement override
    still validates the effective experiment files directly.
    """
    errors = []
    checks = []

    # Samples file (detailed structural checks are in _validate_models_and_samples).
    samples_cfg = config.get("samples")
    if samples_cfg:
        p = _resolve(root, samples_cfg)
        if p.exists() and p.is_file():
            checks.append({"name": "input.samples", "status": "passed", "detail": str(samples_cfg)})
        else:
            checks.append({"name": "input.samples", "status": "failed", "detail": f"not found: {p}"})

    for key in ("annotations", "analyses_groups", "wgcna_groups"):
        cfg_path = config.get(key)
        if not cfg_path:
            continue
        p = _resolve(root, cfg_path)
        if not p.exists():
            errors.append(
                _diag(
                    f"{key}_not_found",
                    f"`{key}` file not found: {p}",
                    file=str(p),
                    value=cfg_path,
                    expected="existing non-empty TSV file",
                    hint=(
                        f"fix `{key}:` in config.yaml, generate it from the workbook, or set "
                        f"`{key}: null` if this table is not used"
                    ),
                )
            )
            checks.append({"name": f"input.{key}", "status": "failed", "detail": f"not found: {p}"})
            continue
        if not p.is_file():
            errors.append(
                _diag(
                    f"{key}_not_file",
                    f"`{key}` path is not a file: {p}",
                    file=str(p),
                    value=cfg_path,
                    expected="path to a TSV file (not a directory)",
                    hint=f"point `{key}:` to a file path in config.yaml",
                )
            )
            checks.append({"name": f"input.{key}", "status": "failed", "detail": f"not a file: {p}"})
            continue
        try:
            with open(p, "r", encoding="utf-8-sig", newline="") as fh:
                first_line = fh.readline().strip()
        except Exception as exc:
            errors.append(
                _diag(
                    f"{key}_unreadable",
                    f"cannot read `{key}` file {p}: {exc}",
                    file=str(p),
                    value=cfg_path,
                    expected="readable UTF-8 TSV file",
                    hint="check file permissions/encoding and that the path is a TSV file",
                )
            )
            checks.append({"name": f"input.{key}", "status": "failed", "detail": str(exc)})
            continue
        if not first_line:
            errors.append(
                _diag(
                    f"{key}_empty",
                    f"`{key}` file is empty: {p}",
                    file=str(p),
                    row=1,
                    value=cfg_path,
                    expected="TSV header row followed by data rows",
                    hint=f"populate `{key}` table or remove `{key}:` from config.yaml",
                )
            )
            checks.append({"name": f"input.{key}", "status": "failed", "detail": f"empty: {p}"})
        else:
            checks.append({"name": f"input.{key}", "status": "passed", "detail": str(cfg_path)})

    params_file = config.get("parameters_file")
    if params_file:
        p = _resolve(root, params_file)
        if not p.exists():
            if check_parameters_file:
                errors.append(
                    _diag(
                        "parameters_file_not_found",
                        f"`parameters_file` workbook not found: {p}",
                        file=str(p),
                        value=params_file,
                        expected="existing Excel parameters workbook (.xlsx)",
                        hint=(
                            "fix `parameters_file:` in config.yaml or remove the key if the "
                            "configuration is maintained manually"
                        ),
                    )
                )
            checks.append({"name": "input.parameters_file", "status": "failed", "detail": f"not found: {p}"})
        elif not p.is_file():
            if check_parameters_file:
                errors.append(
                    _diag(
                        "parameters_file_not_file",
                        f"`parameters_file` path is not a file: {p}",
                        file=str(p),
                        value=params_file,
                        expected="path to an .xlsx workbook file",
                        hint="fix `parameters_file:` in config.yaml",
                    )
                )
            checks.append({"name": "input.parameters_file", "status": "failed", "detail": f"not a file: {p}"})
        else:
            checks.append({"name": "input.parameters_file", "status": "passed", "detail": str(params_file)})

    counts_errors, counts_checks = _validate_counts_inputs(config, root)
    errors.extend(counts_errors)
    checks.extend(counts_checks)
    return errors, checks


def _evaluate_predictor_selection(config, root, consistency):
    """Resolve selected/excluded predictors and validate auto-selection metadata."""
    errors = []
    checks = []
    models = [m for m in (config.get("models") or []) if isinstance(m, dict)]
    model_names = [str(m.get("name", "")).strip() for m in models]
    predictors = _sample_predictor_columns(config, root)

    meta = None
    if isinstance(consistency, dict):
        meta = consistency.get("model_selection")

    if isinstance(meta, dict) and meta:
        mode = str(meta.get("mode") or "").strip()
        selected = [str(x).strip() for x in (meta.get("selected") or [])]
        excluded = [str(x).strip() for x in (meta.get("excluded") or [])]
        source = "consistency.model_selection"
        before = len(errors)
        if mode not in ("auto_vs", "auto_all", "explicit"):
            errors.append(
                f"consistency.model_selection.mode {mode!r} is not one of "
                "auto_vs, auto_all, explicit"
            )
        if predictors is not None:
            pset, sset, eset = set(predictors), set(selected), set(excluded)
            unknown_sel = sorted(sset - pset)
            unknown_exc = sorted(eset - pset)
            if unknown_sel:
                errors.append(
                    f"consistency.model_selection.selected contains predictor(s) not found "
                    f"in samples table: {unknown_sel}"
                )
            if unknown_exc:
                errors.append(
                    f"consistency.model_selection.excluded contains column(s) not found "
                    f"in samples table: {unknown_exc}"
                )
            overlap = sorted(sset & eset)
            if overlap:
                errors.append(
                    f"consistency.model_selection lists predictor(s) as both selected and "
                    f"excluded: {overlap}"
                )
            missing_cols = sorted(pset - (sset | eset))
            if missing_cols:
                errors.append(
                    "consistency.model_selection does not classify all predictor columns "
                    f"from the samples table (missing): {missing_cols}"
                )
            if mode == "auto_vs":
                vs_cols = {c for c in predictors if "_vs_" in c}
                missing_vs = sorted(vs_cols - sset)
                excluded_vs = sorted(vs_cols & eset)
                if missing_vs:
                    errors.append(
                        "consistency.model_selection is marked auto_vs but does not select "
                        f"all `_vs_` predictor columns: {missing_vs}"
                    )
                if excluded_vs:
                    errors.append(
                        "consistency.model_selection is marked auto_vs but excludes `_vs_` "
                        f"predictor columns: {excluded_vs}"
                    )
        if set(model_names) != set(selected):
            errors.append(
                "consistency.model_selection.selected predictors differ from configured model "
                f"names; metadata={selected}, models={model_names}"
            )
        status = "failed" if len(errors) > before else "passed"
        detail = f"mode={mode}; selected={selected}; excluded={excluded}"
        checks.append({"name": "predictor_selection", "status": status, "detail": detail})
        selection = {
            "mode": mode,
            "selected_predictors": selected,
            "excluded_predictors": excluded,
            "source": source,
        }
    elif predictors is not None:
        vs_cols = [c for c in predictors if "_vs_" in c]
        if vs_cols and set(model_names) == set(vs_cols):
            mode = "auto_vs"
            selected = list(vs_cols)
            excluded = [c for c in predictors if c not in vs_cols]
        elif set(model_names) == set(predictors):
            mode = "auto_all"
            selected = list(predictors)
            excluded = []
        else:
            mode = "explicit_or_unrecorded"
            selected = list(model_names)
            excluded = [c for c in predictors if c not in model_names]
        selection = {
            "mode": mode,
            "selected_predictors": selected,
            "excluded_predictors": excluded,
            "source": "inferred_from_samples_and_models",
            "inferred": True,
        }
        checks.append({
            "name": "predictor_selection",
            "status": "inferred",
            "detail": "no consistency.model_selection metadata; derived selected/excluded "
                      f"predictors from samples/models (mode={mode})",
        })
    else:
        selection = None
        if model_names:
            checks.append({
                "name": "predictor_selection",
                "status": "missing",
                "detail": "cannot read samples table to resolve predictor columns",
            })

    return selection, errors, checks


def _evaluate_consistency(config, root, cons):
    """Verify Excel/YAML/TSV drift using hashes recorded by the converter.

    Returns (errors, checks) where checks records per-check status
    (passed/failed/missing).
    """
    errors = []
    checks = []
    if not isinstance(cons, dict):
        return errors, checks
    params_file = config.get("parameters_file")
    expected_xlsx = cons.get("parameters_file_sha256")
    if expected_xlsx:
        if not params_file:
            errors.append(
                "consistency records `parameters_file_sha256` but config has no "
                "`parameters_file`; re-run the converter or remove the consistency block"
            )
            checks.append({
                "name": "consistency.parameters_file_sha256",
                "status": "failed",
                "detail": "config has no parameters_file",
            })
        else:
            xlsx_path = _resolve(root, params_file)
            if not xlsx_path.exists():
                errors.append(
                    f"source workbook not found: {xlsx_path} (referenced by config `parameters_file`); "
                    "upload the workbook or remove the `consistency` block if the configuration is maintained manually"
                )
                checks.append({
                    "name": "consistency.parameters_file_sha256",
                    "status": "failed",
                    "detail": f"workbook not found: {xlsx_path}",
                })
            elif file_sha256(xlsx_path) != expected_xlsx:
                errors.append(
                    f"source workbook has changed since config generation: {xlsx_path}; "
                    "re-run bin/rtrans-params-to-yaml.py to regenerate config/samples/params TSVs"
                )
                checks.append({
                    "name": "consistency.parameters_file_sha256",
                    "status": "failed",
                    "detail": f"sha256 mismatch: {xlsx_path}",
                })
            else:
                checks.append({
                    "name": "consistency.parameters_file_sha256",
                    "status": "passed",
                    "detail": str(params_file),
                })
    elif params_file:
        checks.append({
            "name": "consistency.parameters_file_sha256",
            "status": "missing",
            "detail": "no parameters_file_sha256 recorded in consistency",
        })

    files = cons.get("files")
    if isinstance(files, dict):
        for key, info in files.items():
            check_name = f"consistency.files.{key}"
            if not isinstance(info, dict):
                checks.append({
                    "name": check_name,
                    "status": "missing",
                    "detail": "malformed consistency.files entry",
                })
                continue
            recorded_path = info.get("path")
            expected_hash = info.get("sha256")
            if not recorded_path or not expected_hash:
                checks.append({
                    "name": check_name,
                    "status": "missing",
                    "detail": "entry has no path/sha256 recorded",
                })
                continue
            before = len(errors)
            if key in CONSISTENCY_CFG_KEYS:
                cfg_key = CONSISTENCY_CFG_KEYS[key]
                cfg_path = config.get(cfg_key)
                if cfg_path != recorded_path:
                    errors.append(
                        f"config `{cfg_key}` path {cfg_path!r} differs from the path recorded "
                        f"at conversion time {recorded_path!r}; re-run the converter or remove the "
                        "`consistency` block for manual configuration"
                    )
            p = _resolve(root, recorded_path)
            if not p.exists():
                errors.append(f"file recorded in `consistency.files.{key}` not found: {p}")
            elif file_sha256(p, normalize_newlines=True) != expected_hash:
                errors.append(
                    f"file recorded in `consistency.files.{key}` has changed since config generation: {p}; "
                    "re-run bin/rtrans-params-to-yaml.py (manual edits to generated TSVs break the "
                    "single-source consistency between Excel, YAML and TSV)"
                )
            if len(errors) > before:
                checks.append({
                    "name": check_name,
                    "status": "failed",
                    "detail": str(recorded_path),
                })
            else:
                checks.append({
                    "name": check_name,
                    "status": "passed",
                    "detail": str(recorded_path),
                })

    # Record configured TSV inputs that have no recorded hash entry.
    files_dict = files if isinstance(files, dict) else {}
    for cfg_key in CONSISTENCY_CFG_KEYS:
        if config.get(cfg_key) and cfg_key not in files_dict:
            checks.append({
                "name": f"consistency.files.{cfg_key}",
                "status": "missing",
                "detail": "config references a table but no hash is recorded in consistency.files",
            })

    expected_models = cons.get("models_sha256")
    if expected_models:
        actual_models = model_list_signature(config.get("models", []))
        if actual_models != expected_models:
            errors.append(
                "configured model list (name/slug) differs from the Excel-derived model list recorded "
                "at conversion time; re-run bin/rtrans-params-to-yaml.py or remove the `consistency` "
                "block if the experiment is intentionally configured only via YAML/TSV"
            )
            checks.append({
                "name": "consistency.models_sha256",
                "status": "failed",
                "detail": "model list signature mismatch",
            })
        else:
            checks.append({
                "name": "consistency.models_sha256",
                "status": "passed",
            })
    else:
        checks.append({
            "name": "consistency.models_sha256",
            "status": "missing",
            "detail": "no models_sha256 recorded in consistency",
        })
    return errors, checks


def check_consistency(config, root) -> list:
    """Verify Excel/YAML/TSV drift using hashes recorded by the converter."""
    cons = config.get("consistency")
    if not cons or not isinstance(cons, dict):
        return []
    errors, _ = _evaluate_consistency(config, root, cons)
    return errors


def _resolve_override_context(config, root, configfiles, base_config_path, enforce_consistency):
    """Classify config overrides and select the applicable consistency block."""
    errors = []
    base_path = _abs_configfile(base_config_path or os.path.join(root, "config", "config.yaml"), root)
    normalized = []
    seen = set()
    for raw in (configfiles or []):
        p = _abs_configfile(raw, root)
        key = os.path.normcase(str(p))
        if key not in seen:
            seen.add(key)
            normalized.append(p)
    override_files = [p for p in normalized if not _same_path(p, base_path)]

    base_data = None
    if base_path.exists():
        try:
            base_data = _load_configfile_dict(base_path)
        except Exception:
            base_data = None

    override_infos = []
    experiment_override_files = []
    changed_experiment_keys = []
    override_data = []
    for p in override_files:
        data = {}
        try:
            data = _load_configfile_dict(p)
        except Exception as exc:
            errors.append(f"cannot read override config file {p}: {exc}")
        override_data.append((p, data))
        present_exp_keys = sorted(set(data) & EXPERIMENT_KEYS) if isinstance(data, dict) else []
        if base_data is not None:
            # Count only experiment-defining keys whose value actually differs
            # from the base config; a full config copy that only changes
            # results_dir/resources still describes the same experiment.
            exp_keys = [
                k for k in present_exp_keys
                if k not in base_data or data.get(k) != base_data.get(k)
            ]
        else:
            exp_keys = present_exp_keys
        if exp_keys:
            experiment_override_files.append(p)
            changed_experiment_keys.extend(exp_keys)
        override_infos.append({
            "path": _display_path(p, root),
            "experiment_keys": exp_keys,
            "keys": sorted(data.keys()) if isinstance(data, dict) else [],
        })

    if not override_files:
        mode = "single_config"
    elif experiment_override_files:
        mode = "replacement_experiment"
    else:
        mode = "resource_only_overrides"

    applicable_consistency = None
    consistency_source = None
    waiver_reason = None

    if not enforce_consistency:
        waiver_reason = (
            "consistency enforcement disabled by caller (enforce_consistency=False)"
        )
    elif mode in ("single_config", "resource_only_overrides"):
        applicable_consistency = config.get("consistency")
        consistency_source = "effective_config"
    else:
        # Replacement experiment: never inherit base hashes.  Only use a
        # consistency block that an override config file itself defines.
        for p, data in override_data:
            if isinstance(data, dict) and "consistency" in data:
                val = data.get("consistency")
                if isinstance(val, dict):
                    applicable_consistency = val
                    consistency_source = _display_path(p, root)
                else:
                    applicable_consistency = None
                    consistency_source = None
        if applicable_consistency is None:
            exp_display = ", ".join(_display_path(p, root) for p in experiment_override_files)
            keys_display = ", ".join(sorted(set(changed_experiment_keys)))
            waiver_reason = (
                f"replacement experiment override(s) [{exp_display}] change experiment-defining "
                f"key(s) [{keys_display}] and do not define their own `consistency` block; "
                "base consistency hashes were not applied because they may belong to a different "
                "experiment; effective samples, models and referenced TSVs were validated directly"
            )

    changed = sorted(set(changed_experiment_keys))
    ctx = {
        "mode": mode,
        "base_configfile": _display_path(base_path, root) if normalized else None,
        "config_files": [_display_path(p, root) for p in normalized],
        "override_files": [_display_path(p, root) for p in override_files],
        "experiment_override_files": [
            _display_path(p, root) for p in experiment_override_files
        ],
        "overrides": override_infos,
        "changed_experiment_keys": changed,
        "consistency_source": consistency_source,
        "applicable_consistency": applicable_consistency,
        "waiver_reason": waiver_reason,
    }
    return errors, ctx


def _effective_design(config, predictor_selection):
    models = []
    for m in (config.get("models") or []):
        if not isinstance(m, dict):
            continue
        entry = {"name": m.get("name"), "slug": m.get("slug")}
        for key in ("formula", "coefficient", "contrast", "reference_levels", "paired"):
            if key in m and m[key] is not None:
                entry[key] = copy.deepcopy(m[key])
        models.append(entry)
    counts = config.get("counts")
    design = {
        "species": config.get("species"),
        "organism": copy.deepcopy(config.get("organism")),
        "results_dir": config.get("results_dir"),
        "log_dir": config.get("log_dir"),
        "resources": copy.deepcopy(config.get("resources")),
        "parameters_file": config.get("parameters_file"),
        "samples": config.get("samples"),
        "annotations": config.get("annotations"),
        "analyses_groups": config.get("analyses_groups"),
        "wgcna_groups": config.get("wgcna_groups"),
        "counts": copy.deepcopy(counts) if isinstance(counts, dict) else counts,
        "de_excel": copy.deepcopy(config.get("de_excel")),
        "models": models,
        "model_count": len(models),
        "paired": copy.deepcopy(config.get("paired")) if isinstance(config.get("paired"), dict) else None,
    }
    if config.get("survival") is not None:
        design["survival"] = copy.deepcopy(config.get("survival"))
    if config.get("time_course") is not None:
        design["time_course"] = copy.deepcopy(config.get("time_course"))
    if config.get("batch_sensitivity") is not None:
        design["batch_sensitivity"] = copy.deepcopy(config.get("batch_sensitivity"))
    if config.get("merged_models") is not None:
        design["merged_models"] = copy.deepcopy(config.get("merged_models"))
    if config.get("advanced_clustering") is not None:
        design["advanced_clustering"] = copy.deepcopy(config.get("advanced_clustering"))
    if config.get("unwanted_variation") is not None:
        design["unwanted_variation"] = copy.deepcopy(config.get("unwanted_variation"))
    if config.get("peaks_de") is not None:
        design["peaks_de"] = copy.deepcopy(config.get("peaks_de"))
    if config.get("bias_diagnostics") is not None:
        design["bias_diagnostics"] = copy.deepcopy(config.get("bias_diagnostics"))
    if config.get("large_dataset") is not None:
        design["large_dataset"] = copy.deepcopy(config.get("large_dataset"))
    if predictor_selection is not None:
        design["predictors"] = {
            "mode": predictor_selection.get("mode"),
            "selected": list(predictor_selection.get("selected_predictors") or []),
            "excluded": list(predictor_selection.get("excluded_predictors") or []),
        }
    return design


def format_validation_report(report, include_checks=True) -> str:
    """Human-readable summary of the validation report."""
    override = report.get("override", {}) or {}
    lines = ["Config validation report:"]
    lines.append(f"  override mode: {override.get('mode')}")
    if override.get("config_files"):
        lines.append("  config files: " + ", ".join(override["config_files"]))
    if override.get("changed_experiment_keys"):
        lines.append(
            "  experiment-defining override keys: "
            + ", ".join(override["changed_experiment_keys"])
        )
    lines.append(
        "  consistency source: "
        + str(override.get("consistency_source") or "none (waived/missing)")
    )
    if report.get("preset"):
        lines.append(f"  preset: {report.get('preset')}")
    for chk in report.get("checks", []) or []:
        if chk.get("name") == "model_overrides_config":
            lines.append(f"  model_overrides: {chk.get('detail')}")
            break
    im = report.get("input_mode") or {}
    if im:
        det = im.get("detection") or {}
        lines.append(
            "  input mode: mode={!r}, source={!r}, detection={!r}".format(
                im.get("mode"), im.get("source"), det.get("reason")
            )
        )
    contract = report.get("minimal_contract") or {}
    if contract.get("required_keys"):
        lines.append(
            "  minimal contract: "
            + ", ".join(contract.get("required_keys") or [])
            + " (all other sections optional with safe defaults; "
            "example: examples/minimal_project/config.yaml)"
        )
    design = report.get("effective_design", {}) or {}
    lines.append(
        "  effective design: species={!r}, organism={!r}, samples={!r}, counts={}, "
        "parameters_file={!r}, models={}".format(
            design.get("species"),
            design.get("organism"),
            design.get("samples"),
            design.get("counts"),
            design.get("parameters_file"),
            design.get("model_count"),
        )
    )
    model_names = [
        "{} [{}]".format(m.get("name"), m.get("slug"))
        for m in (design.get("models") or [])
    ]
    if model_names:
        lines.append("  models: " + ", ".join(model_names))
    selection = report.get("predictor_selection")
    if selection:
        lines.append(
            "  predictors ({}, {}): selected={}; excluded={}".format(
                selection.get("mode"),
                selection.get("source"),
                selection.get("selected_predictors"),
                selection.get("excluded_predictors"),
            )
        )
    if include_checks:
        checks = report.get("checks", []) or []
        # Metadata onboarding checks always show their resolved configuration
        # (columns, units, codes) even when they pass, so check_config.py is
        # useful as a pre-flight report before running the workflow.
        metadata_checks = {
            "paired_config", "survival_config", "survival_metadata",
            "time_course_config", "time_course_metadata",
            "batch_sensitivity_config", "batch_sensitivity_metadata",
            "merged_models_config", "advanced_clustering_config", "peaks_de_config",
            "advanced_clustering_subsets", "unwanted_variation_config",
            "unwanted_variation_metadata", "bias_diagnostics_config",
            "bias_diagnostics_inputs", "large_dataset_config", "preset_config",
            "model_overrides_config",
        }
        if checks:
            lines.append("  checks:")
            for chk in checks:
                status = chk.get("status")
                line = "    - {}: {}".format(chk.get("name"), status)
                detail = chk.get("detail")
                if detail and (
                    status in ("waived", "missing", "failed", "inferred", "warning")
                    or chk.get("name") in metadata_checks
                ):
                    line += " ({})".format(detail)
                lines.append(line)
        report_warnings = report.get("warnings", []) or []
        if report_warnings:
            lines.append("  warnings:")
            for warning in report_warnings:
                if isinstance(warning, dict):
                    code = warning.get("code") or "warning"
                    message = warning.get("message") or ""
                    lines.append("    - {}: {}".format(code, message))
                else:
                    lines.append("    - {}".format(warning))
    migration = report.get("migration") or {}
    if migration.get("migration_needed"):
        lines.append("  migration:")
        lines.append(
            "    - default_enabled_steps: "
            + str(migration.get("message") or "")
        )
    waivers = report.get("waivers", []) or []
    if waivers:
        lines.append("  waivers:")
        for waiver in waivers:
            lines.append(
                "    - {}: {}".format(waiver.get("scope"), waiver.get("reason"))
            )
    return "\n".join(lines)


def validate_workflow_config(
    config,
    root,
    schema_path=None,
    enforce_consistency: bool = True,
    configfiles=None,
    base_config_path=None,
) -> dict:
    """Run schema, structural and consistency checks; raise ValueError on problems.

    Returns a validation report dict recording override classification, the
    effective design, predictor selection (selected/excluded when `_vs_`
    auto-selection metadata is present) and per-check statuses including
    missing and waived checks.

    configfiles/base_config_path are supplied by common.smk (workflow.configfiles
    plus ROOT/config/config.yaml) and by bin/check_config.py so merged
    --configfile overrides can be classified correctly.  Omitting them validates
    a single effective configuration and enforces its own consistency block.
    """
    # Validate model_overrides before the generic JSON schema so whitelist,
    # model-existence, type/range and conflict failures carry explicit
    # actionable messages (the schema still enforces the same whitelist/type
    # constraints for direct validate_schema() callers such as check_static).
    mo_errors, mo_warnings, mo_detail = _validate_model_overrides_config(config)
    if mo_errors:
        msg = "Configuration validation failed:\n  - " + "\n  - ".join(mo_errors)
        exc = ValueError(msg)
        exc.report = {
            "config_files": [],
            "override": {"mode": "unknown"},
            "minimal_contract": minimal_contract_dict(),
            "valid": False,
            "ok": False,
            "checks": [{"name": "model_overrides_config", "status": "failed"}],
            "warnings": [],
            "waivers": [],
            "errors": [str(err) for err in mo_errors],
            "diagnostics": [
                {"code": "model_overrides_error", "message": str(err)} for err in mo_errors
            ],
            "error_count": len(mo_errors),
            "warning_count": 0,
        }
        raise exc
    try:
        validate_schema(config, root, schema_path=schema_path)
    except ValueError as exc:
        diags = list(getattr(exc, "diagnostics", []) or [])
        msg = str(exc)
        if not diags:
            diags = [{"code": "schema_error", "message": msg}]
        report = {
            "config_files": [],
            "override": {
                "mode": "single_config",
                "base_configfile": None,
                "override_files": [],
                "experiment_override_files": [],
                "overrides": [],
                "changed_experiment_keys": [],
                "consistency_source": None,
            },
            "minimal_contract": minimal_contract_dict(),
            "valid": False,
            "ok": False,
            "checks": [
                {
                    "name": "schema",
                    "status": "failed",
                    "detail": "configuration schema validation failed",
                }
            ],
            "warnings": [],
            "waivers": [],
            "errors": [msg],
            "diagnostics": diags,
            "error_count": 1,
            "warning_count": 0,
        }
        try:
            exc.report = report
        except Exception:
            pass
        if not getattr(exc, "diagnostics", None):
            try:
                exc.diagnostics = diags
            except Exception:
                pass
        raise
    checks = [{"name": "schema", "status": "passed"}]
    errors = []
    warnings = []
    waivers = []

    ctx_errors, ctx = _resolve_override_context(
        config, root, configfiles, base_config_path, enforce_consistency
    )
    errors.extend(ctx_errors)
    checks.append({
        "name": "override_resolution",
        "status": "failed" if ctx_errors else "passed",
        "detail": f"mode={ctx.get('mode')}",
    })

    missing_required = [key for key in REQUIRED_TOP_LEVEL if key not in config]
    for key in missing_required:
        errors.append(
            _diag(
                "missing_required_key",
                f"missing required configuration key: {key!r}",
                column=key,
                expected="required top-level key in config.yaml",
                hint=f"add `{key}:` to config.yaml (see docs/configuration_reference.md)",
            )
        )
    if missing_required:
        errors.append(minimal_contract_hint(missing=missing_required, include_example=False))
    if not isinstance(config.get("species"), str) or not str(config.get("species", "")).strip():
        errors.append(
            _diag(
                "invalid_species",
                "`species` must be a non-empty string",
                column="species",
                value=config.get("species"),
                expected="non-empty string (e.g. human, mouse, arabidopsis)",
                hint="set `species:` in config.yaml to an organism name or KEGG code",
            )
        )
    if not isinstance(config.get("results_dir"), str) or not str(config.get("results_dir", "")).strip():
        errors.append(
            _diag(
                "invalid_results_dir",
                "`results_dir` must be a non-empty string",
                column="results_dir",
                value=config.get("results_dir"),
                expected="non-empty relative or absolute directory path",
                hint="set `results_dir: results` (or another output directory) in config.yaml",
            )
        )
    counts = config.get("counts")
    if not isinstance(counts, dict):
        errors.append(
            _diag(
                "invalid_counts",
                "`counts` must be a mapping with either `table` (single count matrix) "
                "or `dir` + `suffix` (per-sample count directory)",
                column="counts",
                value=counts,
                expected="mapping with at least counts.dir and counts.suffix (or counts.table)",
                hint="add a `counts:` block to config.yaml; see docs/configuration_reference.md",
            )
        )
    else:
        table = counts.get("table")
        table_is_path = isinstance(table, str) and bool(table.strip())
        if table is not None and not isinstance(table, str):
            errors.append(
                _diag(
                    "invalid_counts_table",
                    "`counts.table` must be a string or null",
                    column="counts.table",
                    value=table,
                    expected="non-empty file path string or null",
                    hint="set `counts.table:` to a count matrix path or null to use counts.dir + counts.suffix",
                )
            )
        if not table_is_path:
            for k in ("dir", "suffix"):
                if not isinstance(counts.get(k), str) or not counts.get(k):
                    errors.append(
                        _diag(
                            f"invalid_counts_{k}",
                            f"`counts.{k}` must be a non-empty string when `counts.table` is not set",
                            column=f"counts.{k}",
                            value=counts.get(k),
                            expected="non-empty string" + (
                                " directory path" if k == "dir" else " file suffix (e.g. .txt)"
                            ),
                            hint=f"set `counts.{k}:` in config.yaml",
                        )
                    )
        fp = counts.get("fractional_policy")
        if fp is not None and fp not in ("reject", "round"):
            errors.append(
                _diag(
                    "unsupported_fractional_policy",
                    f"`counts.fractional_policy` must be 'reject' (default) or 'round', got {fp!r}",
                    column="counts.fractional_policy",
                    value=fp,
                    expected="one of: 'reject', 'round'",
                    hint="set `counts.fractional_policy: reject` (default) or `round` explicitly",
                )
            )
        cache_mode = counts.get("cache")
        if cache_mode is not None and cache_mode not in ("auto", "on", "off"):
            errors.append(
                _diag(
                    "unsupported_counts_cache",
                    f"`counts.cache` must be 'auto' (default), 'on' or 'off', got {cache_mode!r}",
                    column="counts.cache",
                    value=cache_mode,
                    expected="one of: 'auto', 'on', 'off' (quote on/off in YAML)",
                    hint="set `counts.cache` to 'auto', 'on' (quoted) or 'off' (quoted)",
                )
            )
        cache_threshold = counts.get("cache_auto_max_bytes")
        if cache_threshold is not None and (
            isinstance(cache_threshold, bool)
            or not isinstance(cache_threshold, int)
            or cache_threshold < 0
        ):
            errors.append(
                _diag(
                    "invalid_cache_auto_max_bytes",
                    "`counts.cache_auto_max_bytes` must be a non-negative integer, "
                    f"got {cache_threshold!r}",
                    column="counts.cache_auto_max_bytes",
                    value=cache_threshold,
                    expected="integer >= 0 (bytes; 0 disables auto bypass)",
                    hint="set `counts.cache_auto_max_bytes` to a non-negative integer (e.g. 1048576)",
                )
            )
    sep = config.get("merge_samples_separator", ",")
    if sep is not None and not isinstance(sep, str):
        errors.append(
            _diag(
                "invalid_merge_samples_separator",
                "`merge_samples_separator` must be a string or null",
                column="merge_samples_separator",
                value=sep,
                expected="string separator (default ',') or null/'' to disable splitting",
                hint="quote the separator in YAML, or set `merge_samples_separator: null`",
            )
        )
    paired_before = len(errors)
    errors.extend(_validate_paired_config(config))
    paired_cfg = config.get("paired")
    if isinstance(paired_cfg, dict):
        paired_detail = (
            "configured: subject_column={!r}, condition_column={!r}, "
            "design={!r}, subject_effect={!r}".format(
                paired_cfg.get("subject_column"),
                paired_cfg.get("condition_column"),
                paired_cfg.get("design", "auto"),
                paired_cfg.get("subject_effect", "fixed"),
            )
        )
    elif paired_cfg is None:
        paired_detail = "not configured (paired design is opt-in)"
    else:
        paired_detail = "paired is not a mapping"
    checks.append({
        "name": "paired_config",
        "status": "failed" if len(errors) > paired_before else "passed",
        "detail": paired_detail,
    })
    qc_before = len(errors)
    errors.extend(_validate_qc_config(config))
    checks.append({
        "name": "qc_config",
        "status": "failed" if len(errors) > qc_before else "passed",
    })
    dc_before = len(errors)
    errors.extend(_validate_de_comparison_config(config))
    checks.append({
        "name": "de_comparison_config",
        "status": "failed" if len(errors) > dc_before else "passed",
    })
    gl_before = len(errors)
    errors.extend(_validate_gene_lookup_config(config))
    checks.append({
        "name": "gene_lookup_config",
        "status": "failed" if len(errors) > gl_before else "passed",
    })
    corr_before = len(errors)
    errors.extend(_validate_modern_de_correlation_config(config, root))
    checks.append({
        "name": "modern_de_correlation_config",
        "status": "failed" if len(errors) > corr_before else "passed",
    })

    de_before = len(errors)
    errors.extend(_validate_de_excel_config(config))
    checks.append({
        "name": "de_excel_config",
        "status": "failed" if len(errors) > de_before else "passed",
    })
    es_before = len(errors)
    errors.extend(_validate_enrichment_summary_config(config, root))
    checks.append({
        "name": "enrichment_summary_config",
        "status": "failed" if len(errors) > es_before else "passed",
    })
    rm_before = len(errors)
    errors.extend(_validate_run_manifest_config(config))
    checks.append({
        "name": "run_manifest_config",
        "status": "failed" if len(errors) > rm_before else "passed",
    })
    ld_before = len(errors)
    ld_errors, ld_detail = _validate_large_dataset_config(config)
    errors.extend(ld_errors)
    checks.append({
        "name": "large_dataset_config",
        "status": "failed" if len(errors) > ld_before else "passed",
        "detail": ld_detail,
    })
    cm_before = len(errors)
    errors.extend(_validate_cross_model_config(config))
    checks.append({
        "name": "cross_model_config",
        "status": "failed" if len(errors) > cm_before else "passed",
    })
    pub_before = len(errors)
    errors.extend(_validate_publication_config(config))
    checks.append({
        "name": "publication_config",
        "status": "failed" if len(errors) > pub_before else "passed",
    })
    preset_before = len(errors)
    preset_errors, preset_name = _validate_preset_config(config)
    errors.extend(preset_errors)
    if preset_name is not None:
        preset_detail = (
            f"preset={preset_name!r} expanded from step_registry; "
            "explicit steps.* flags remain authoritative"
        )
    elif preset_errors:
        preset_detail = "invalid preset selection"
    else:
        preset_detail = (
            "no preset selected (registry defaults apply; explicit steps.* flags authoritative)"
        )
    checks.append({
        "name": "preset_config",
        "status": "failed" if len(errors) > preset_before else "passed",
        "detail": preset_detail,
    })
    checks.append({
        "name": "model_overrides_config",
        "status": "passed",
        "detail": mo_detail,
    })
    locale_before = len(errors)
    errors.extend(_validate_locale_config(config))
    checks.append({
        "name": "locale_config",
        "status": "failed" if len(errors) > locale_before else "passed",
    })
    reporting_before = len(errors)
    errors.extend(_validate_reporting_config(config))
    checks.append({
        "name": "reporting_config",
        "status": "failed" if len(errors) > reporting_before else "passed",
    })
    dash_before = len(errors)
    errors.extend(_validate_dashboard_config(config))
    checks.append({
        "name": "dashboard_config",
        "status": "failed" if len(errors) > dash_before else "passed",
    })
    gf_before = len(errors)
    errors.extend(_validate_gene_families_config(config))
    checks.append({
        "name": "gene_families_config",
        "status": "failed" if len(errors) > gf_before else "passed",
    })
    gp_before = len(errors)
    errors.extend(_validate_gene_panels_config(config))
    checks.append({
        "name": "gene_panels_config",
        "status": "failed" if len(errors) > gp_before else "passed",
    })
    adv_before = len(errors)
    errors.extend(_validate_advanced_steps_config(config))
    checks.append({
        "name": "advanced_steps_config",
        "status": "failed" if len(errors) > adv_before else "passed",
    })
    mm_before = len(errors)
    errors.extend(_validate_merged_models_config(config))
    checks.append({
        "name": "merged_models_config",
        "status": "failed" if len(errors) > mm_before else "passed",
    })
    pd_before = len(errors)
    errors.extend(_validate_peaks_de_config(config))
    checks.append({
        "name": "peaks_de_config",
        "status": "failed" if len(errors) > pd_before else "passed",
    })
    ov_before = len(errors)
    errors.extend(_validate_overview_config(config))
    checks.append({
        "name": "overview_config",
        "status": "failed" if len(errors) > ov_before else "passed",
    })
    ca_before = len(errors)
    errors.extend(_validate_custom_annotation_config(config, root))
    checks.append({
        "name": "custom_annotation_config",
        "status": "failed" if len(errors) > ca_before else "passed",
    })
    im_before = len(errors)
    im_errors, im_warnings, input_mode_summary = _validate_input_mode_config(config, root)
    errors.extend(im_errors)
    warnings.extend(im_warnings)
    im_detail = (
        f"mode={input_mode_summary.get('mode')} "
        f"source={input_mode_summary.get('source')} "
        f"reason={input_mode_summary.get('validation_reason')}"
    )
    checks.append({
        "name": "input_mode_config",
        "status": "failed" if len(errors) > im_before else "passed",
        "detail": im_detail,
    })
    pin_before = len(errors)
    errors.extend(_validate_annotation_pins_config(config, root))
    checks.append({
        "name": "annotation_pins_config",
        "status": "failed" if len(errors) > pin_before else "passed",
        "detail": "explicit Ensembl release/URL/SHA-256 pins validated",
    })
    warnings.extend(mo_warnings)
    survival_errors, survival_checks, survival_warnings, _survival_summary = (
        _validate_survival_config(config, root)
    )
    errors.extend(survival_errors)
    checks.extend(survival_checks)
    warnings.extend(survival_warnings)
    time_course_errors, time_course_checks, time_course_warnings, _time_course_summary = (
        _validate_time_course_config(config, root)
    )
    errors.extend(time_course_errors)
    checks.extend(time_course_checks)
    warnings.extend(time_course_warnings)
    batch_errors, batch_checks, batch_warnings, _batch_summary = (
        _validate_batch_sensitivity_config(config, root)
    )
    errors.extend(batch_errors)
    checks.extend(batch_checks)
    warnings.extend(batch_warnings)
    ac_errors, ac_checks, ac_warnings, _ac_summary = (
        _validate_advanced_clustering_config(config, root)
    )
    errors.extend(ac_errors)
    checks.extend(ac_checks)
    warnings.extend(ac_warnings)
    uv_errors, uv_checks, uv_warnings, _uv_summary = (
        _validate_unwanted_variation_config(config, root)
    )
    errors.extend(uv_errors)
    checks.extend(uv_checks)
    warnings.extend(uv_warnings)
    bias_errors, bias_checks, bias_warnings, _bias_summary = (
        _validate_bias_diagnostics_config(config, root)
    )
    errors.extend(bias_errors)
    checks.extend(bias_checks)
    warnings.extend(bias_warnings)
    resources_cfg = config.get("resources")
    if isinstance(resources_cfg, dict) and "mem_mb" in resources_cfg:
        warnings.append({
            "code": "resources_mem_mb_deprecated",
            "component": "resources",
            "message": (
                "`resources.mem_mb` is deprecated and ignored by all rules "
                "(issue #34); use per-rule `resources.<step>_mem_mb` keys "
                "instead (see benchmarks/resource_defaults.yaml and "
                "docs/configuration_reference.md)."
            ),
        })
    migration = migration_report(config)

    structure_before = len(errors)
    errors.extend(_validate_models_and_samples(config, root))
    checks.append({
        "name": "models_and_samples",
        "status": "failed" if len(errors) > structure_before else "passed",
    })

    cons = ctx.get("applicable_consistency")
    # Direct validation of effective inputs always runs; avoid duplicate
    # workbook-not-found error when active consistency already checks it.
    workbook_checked_by_consistency = bool(
        isinstance(cons, dict)
        and enforce_consistency
        and not cons.get("waived", False)
        and cons.get("parameters_file_sha256")
    )
    direct_errors, direct_checks = _validate_referenced_inputs(
        config, root, check_parameters_file=not workbook_checked_by_consistency
    )
    errors.extend(direct_errors)
    checks.extend(direct_checks)

    if not enforce_consistency:
        reason = ctx.get("waiver_reason") or (
            "consistency enforcement disabled by caller (enforce_consistency=False)"
        )
        checks.append({"name": "consistency", "status": "waived", "detail": reason})
        for name in _expected_consistency_check_names(config):
            checks.append({"name": name, "status": "waived", "detail": reason})
        waivers.append({"scope": "consistency", "reason": reason})
    elif ctx.get("mode") == "replacement_experiment" and cons is None:
        reason = ctx.get("waiver_reason") or (
            "replacement experiment override does not define its own consistency"
        )
        checks.append({"name": "consistency", "status": "waived", "detail": reason})
        for name in _expected_consistency_check_names(config):
            checks.append({"name": name, "status": "waived", "detail": reason})
        waivers.append({"scope": "consistency", "reason": reason})
    else:
        if cons is None:
            checks.append({
                "name": "consistency",
                "status": "missing",
                "detail": "no consistency block configured (manual configuration)",
            })
            c_errors, c_checks = _evaluate_consistency(config, root, {})
            errors.extend(c_errors)
            checks.extend(c_checks)
        elif not isinstance(cons, dict):
            errors.append("`consistency` must be a mapping")
            checks.append({
                "name": "consistency",
                "status": "failed",
                "detail": "consistency is not a mapping",
            })
        elif cons.get("waived") is True:
            reason = cons.get("reason") or cons.get("waiver_reason")
            if not isinstance(reason, str) or not reason.strip():
                errors.append(
                    "`consistency.waived` is true but no reason is given; set "
                    "`consistency.reason` (explicit waiver must be documented)"
                )
                checks.append({
                    "name": "consistency.waiver",
                    "status": "failed",
                    "detail": "waived without reason",
                })
            else:
                reason = reason.strip()
                checks.append({
                    "name": "consistency",
                    "status": "waived",
                    "detail": reason,
                })
                for name in _expected_consistency_check_names(config):
                    checks.append({"name": name, "status": "waived", "detail": reason})
                waivers.append({"scope": "consistency", "reason": reason})
        else:
            if cons.get("waived") not in (None, False):
                errors.append("`consistency.waived` must be a boolean")
            c_errors, c_checks = _evaluate_consistency(config, root, cons)
            errors.extend(c_errors)
            checks.extend(c_checks)

    selection_consistency = cons if isinstance(cons, dict) else None
    selection, selection_errors, selection_checks = _evaluate_predictor_selection(
        config, root, selection_consistency
    )
    errors.extend(selection_errors)
    checks.extend(selection_checks)

    diagnostics = [
        err.to_dict() if isinstance(err, ValidationDiagnostic)
        else {"code": "validation_error", "message": str(err)}
        for err in errors
    ]
    report = {
        "config_files": ctx.get("config_files", []),
        "override": {
            "mode": ctx.get("mode"),
            "base_configfile": ctx.get("base_configfile"),
            "override_files": ctx.get("override_files", []),
            "experiment_override_files": ctx.get("experiment_override_files", []),
            "overrides": ctx.get("overrides", []),
            "changed_experiment_keys": ctx.get("changed_experiment_keys", []),
            "consistency_source": ctx.get("consistency_source"),
        },
        "minimal_contract": minimal_contract_dict(),
        "effective_design": _effective_design(config, selection),
        "input_mode": input_mode_summary,
        "predictor_selection": selection,
        "preset": migration["preset"],
        "migration": migration,
        "checks": checks,
        "warnings": warnings,
        "waivers": waivers,
        "errors": [str(err) for err in errors],
        "diagnostics": diagnostics,
        "error_count": len(errors),
        "warning_count": len(warnings),
        "valid": not errors,
        "ok": not errors,
    }
    if errors:
        exc = ValueError("Configuration validation failed:\n  - " + "\n  - ".join(str(e) for e in errors))
        exc.report = report
        exc.diagnostics = diagnostics
        raise exc
    return report
