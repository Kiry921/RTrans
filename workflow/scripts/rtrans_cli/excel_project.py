"""Optional Excel project template and importer (issue #95).

Excel is an optional front-end for laboratory users entering samples, groups
and models.  Imported workbooks are compiled into the same canonical
``config.yaml``/``samples.tsv`` contract as the rest of RTrans; the canonical
files stay the reproducible source of truth and are the only files used by
``validate``/``plan``/``run``.  Excel is never a runtime input.

The module has no top-level ``openpyxl`` import: it is imported lazily only for
``rtrans init --excel-template`` and ``rtrans init --from-excel`` so default
non-Excel commands keep working when the optional dependency is absent.

Supported workbook contract (see ``docs/cli.md``):

* required sheets: ``Experiment``, ``Samples``, ``Models``;
* optional sheets: ``Options`` (allowed labels for sample columns) and
  documentation-only ``README``/``Instructions`` sheets;
* no merged cells, macros or external links are evaluated; formula cells are
  never computed by the importer and require a cached value saved by a
  spreadsheet application.

Diagnostics are emitted with sheet/cell addresses such as
``Samples!C14: missing sample name`` and can be consumed as structured JSON
(``severity``/``code``/``sheet``/``cell``/``message``).
"""

from __future__ import annotations

import json
import math
import re
import zipfile
from pathlib import Path
from typing import Any

TEMPLATE_FILENAME = "rtrans_project_template.xlsx"
TEMPLATE_REL_PATH = f"examples/templates/{TEMPLATE_FILENAME}"

REQUIRED_SHEETS = ("Experiment", "Samples", "Models")
OPTIONAL_SHEETS = ("Options",)
DOC_SHEETS = ("README", "Instructions")

EXPERIMENT_FIELDS = (
    "organism",
    "species",
    "results_dir",
    "counts_dir",
    "counts_table",
    "counts_suffix",
    "formula",
    "contrast",
    "options",
    "paired_subject_column",
    "paired_condition_column",
    "paired_design",
    "paired_subject_effect",
)
EXPERIMENT_REQUIRED_FIELDS = ("organism",)
EXPERIMENT_HEADER = ("Field", "Value", "Description")

MODEL_COLUMNS = (
    "name",
    "slug",
    "formula",
    "coefficient",
    "contrast",
    "reference_levels",
    "paired",
    "correlation",
    "model_overrides",
)
MODEL_REQUIRED_COLUMNS = ("name", "slug")

OPTIONS_HEADER = ("Column", "Allowed labels", "Notes")
OPTIONS_REQUIRED_COLUMNS = ("Column", "Allowed labels")

SLUG_RE = re.compile(r"^[a-z0-9_]+$")
_INT_RE = re.compile(r"^[-+]?\d+$")
_FLOAT_RE = re.compile(r"^[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?$")

PAIRED_DESIGNS = ("auto", "paired", "repeated_measures")

# Whitelisted safe top-level options accepted in Experiment!options.
EXPERIMENT_OPTION_KEYS = (
    "locale",
    "merge_samples_separator",
    "counts_fractional_policy",
    "counts_cache",
    "input_type",
)

TEMPLATE_SAMPLES = (
    ("control_1", "control"),
    ("control_2", "control"),
    ("treatment_1", "treatment"),
    ("treatment_2", "treatment"),
)
TEMPLATE_ALLOWED_LABELS = {"Condition": ["control", "treatment"]}


class ExcelDependencyError(RuntimeError):
    """Raised when the optional ``openpyxl`` dependency is unavailable."""


def require_openpyxl() -> Any:
    """Import and return ``openpyxl`` lazily with an actionable error."""
    try:
        import openpyxl
    except Exception as exc:  # pragma: no cover - exercised with mocked module
        raise ExcelDependencyError(
            "openpyxl is required for Excel template/import commands "
            "(`rtrans init --excel-template` / `rtrans init --from-excel`). "
            "It is an optional dependency; install it separately (for example "
            "`pip install openpyxl`) or use the non-Excel `rtrans init` flags. "
            "Other RTrans commands, validate/plan/run and non-Excel init do not "
            "require openpyxl."
        ) from exc
    return openpyxl


# ---------------------------------------------------------------------------
# Diagnostics and cell helpers


def _add_diag(
    diagnostics: list[dict[str, Any]],
    severity: str,
    code: str,
    message: str,
    *,
    sheet: str | None = None,
    cell: str | None = None,
    row: int | None = None,
    column: str | None = None,
    column_header: str | None = None,
) -> dict[str, Any]:
    text = str(message)
    if sheet and cell:
        full = f"{sheet}!{cell}: {text}"
    elif sheet:
        full = f"{sheet}: {text}"
    else:
        full = text
    diag: dict[str, Any] = {"severity": severity, "code": code, "message": full}
    if sheet is not None:
        diag["sheet"] = sheet
    if cell is not None:
        diag["cell"] = cell
    if row is not None:
        diag["row"] = row
    if column is not None:
        diag["column"] = column
    if column_header is not None:
        diag["column_header"] = column_header
    diagnostics.append(diag)
    return diag


def _column_letter(index: int) -> str:
    letters: list[str] = []
    n = int(index)
    while n > 0:
        n, rem = divmod(n - 1, 26)
        letters.append(chr(65 + rem))
    return "".join(reversed(letters))


def _coord(row: int, col: int) -> str:
    return f"{_column_letter(col)}{row}"


def _stringify(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if math.isfinite(value) and value.is_integer():
            return str(int(value))
        return str(value)
    if hasattr(value, "text") and not isinstance(value, str):
        # openpyxl ArrayFormula/DataTableFormula objects.
        return _stringify(getattr(value, "text", ""))
    return str(value).strip()


def _is_formula(value: Any) -> bool:
    if isinstance(value, str):
        return value.startswith("=")
    if hasattr(value, "text") and not isinstance(value, str):
        return True
    return False


def _raw_nonempty(value: Any) -> bool:
    if value is None:
        return False
    if _is_formula(value):
        return True
    return _stringify(value) != ""


def _sheet_cells(ws: Any) -> dict[tuple[int, int], Any]:
    cells = getattr(ws, "_cells", None)
    if not isinstance(cells, dict):
        return {}
    return cells


def _used_bounds(ws: Any) -> tuple[int, int]:
    rows: list[int] = []
    cols: list[int] = []
    for key, cell in _sheet_cells(ws).items():
        try:
            row, col = key
        except Exception:
            continue
        raw = getattr(cell, "value", None)
        if _raw_nonempty(raw):
            rows.append(int(row))
            cols.append(int(col))
    if not rows:
        return 0, 0
    return max(rows), max(cols)


class _Reader:
    """Resolve cell values with cached formula handling and diagnostics."""

    def __init__(self, wb_formula: Any, wb_values: Any, diagnostics: list[dict[str, Any]]):
        self.wb_f = wb_formula
        self.wb_v = wb_values
        self.diagnostics = diagnostics
        self._cache: dict[tuple[str, int, int], Any] = {}
        self._formula_cache: dict[tuple[str, int, int], str] = {}

    def value(self, sheet: str, row: int, col: int) -> Any:
        key = (sheet, row, col)
        if key in self._cache:
            return self._cache[key]
        ws_f = self.wb_f[sheet]
        ws_v = self.wb_v[sheet]
        raw = ws_f.cell(row=row, column=col).value
        result: Any = raw
        if _is_formula(raw):
            cached = ws_v.cell(row=row, column=col).value
            text = getattr(raw, "text", raw)
            if cached is None:
                _add_diag(
                    self.diagnostics,
                    "error",
                    "formula_without_cached_value",
                    "formula cells are not evaluated by the importer and this cell has no "
                    "cached value; open the workbook in Excel/LibreOffice and save it (or "
                    f"replace the formula with a literal value). Formula: {text!r}",
                    sheet=sheet,
                    cell=_coord(row, col),
                    row=row,
                    column=_column_letter(col),
                )
                result = None
            else:
                _add_diag(
                    self.diagnostics,
                    "warning",
                    "formula_cached_value_used",
                    f"formula is not evaluated; using cached value {cached!r} (formula: {text!r})",
                    sheet=sheet,
                    cell=_coord(row, col),
                    row=row,
                    column=_column_letter(col),
                )
                result = cached
        self._cache[key] = result
        return result

    def text(self, sheet: str, row: int, col: int) -> str:
        return _stringify(self.value(sheet, row, col))

    def preload_formulas(self, sheets: list[str]) -> None:
        for sheet in sheets:
            ws = self.wb_f[sheet]
            max_row, max_col = _used_bounds(ws)
            for row in range(1, max_row + 1):
                for col in range(1, max_col + 1):
                    raw = ws.cell(row=row, column=col).value
                    if _is_formula(raw):
                        self.value(sheet, row, col)


def _row_is_blank(reader: _Reader, sheet: str, row: int, cols: list[int]) -> bool:
    for col in cols:
        if reader.text(sheet, row, col):
            return False
    return True


def _parse_header(
    reader: _Reader,
    sheet: str,
    diagnostics: list[dict[str, Any]],
    *,
    allowed_columns: tuple[str, ...] | None = None,
    required_columns: tuple[str, ...] = (),
) -> dict[str, Any] | None:
    ws = reader.wb_f[sheet]
    cells = _sheet_cells(ws)
    max_row, max_col = _used_bounds(ws)
    if max_row == 0 or max_col == 0:
        _add_diag(
            diagnostics,
            "error",
            "empty_sheet",
            "sheet is empty; expected a header row in row 1",
            sheet=sheet,
            cell="A1",
            row=1,
            column="A",
        )
        return None
    data_cols = {
        int(c) for (r, c), cell in cells.items() if int(r) > 1 and _raw_nonempty(cell.value)
    }
    last_col = 0
    for col in range(1, max_col + 1):
        header_text = _stringify(reader.value(sheet, 1, col))
        if header_text or col in data_cols:
            last_col = col
    if last_col == 0:
        # Only whitespace/blank content in row 1 and no data below.
        last_col = min(max_col, 1)
    entries: list[tuple[int, str]] = []
    mapping: dict[str, int] = {}
    seen: dict[str, str] = {}
    for col in range(1, last_col + 1):
        coord = _coord(1, col)
        text = reader.text(sheet, 1, col)
        if not text:
            _add_diag(
                diagnostics,
                "error",
                "blank_header",
                "blank column header; add a column name or remove the column",
                sheet=sheet,
                cell=coord,
                row=1,
                column=_column_letter(col),
            )
            continue
        if text in seen:
            _add_diag(
                diagnostics,
                "error",
                "duplicate_header",
                f"duplicate column header {text!r} (first at {seen[text]})",
                sheet=sheet,
                cell=coord,
                row=1,
                column=_column_letter(col),
            )
            continue
        if allowed_columns is not None and text not in allowed_columns:
            _add_diag(
                diagnostics,
                "error",
                "unknown_column",
                f"unknown column {text!r}; allowed columns: {', '.join(allowed_columns)}",
                sheet=sheet,
                cell=coord,
                row=1,
                column=_column_letter(col),
                column_header=text,
            )
            continue
        entries.append((col, text))
        mapping[text] = col
        seen[text] = coord
    for required in required_columns:
        if required not in mapping:
            _add_diag(
                diagnostics,
                "error",
                "missing_column",
                f"missing required column {required!r} in header row",
                sheet=sheet,
                cell="A1",
                row=1,
                column="A",
                column_header=required,
            )
    return {
        "entries": entries,
        "mapping": mapping,
        "max_row": max_row,
        "max_col": max_col,
        "last_col": last_col,
    }


def _parse_bool_text(raw: str) -> bool | None:
    text = str(raw).strip().lower()
    if text in ("true", "yes", "1", "y"):
        return True
    if text in ("false", "no", "0", "n"):
        return False
    return None


def _parse_contrast_text(raw: str) -> tuple[dict[str, str] | None, str | None]:
    text = str(raw).strip()
    if ":" in text:
        parts = [part.strip() for part in text.split(":")]
    elif "=" in text and "/" in text:
        factor, rest = text.split("=", 1)
        parts = [factor.strip()] + [part.strip() for part in rest.split("/", 1)]
    else:
        return (
            None,
            f"invalid contrast {raw!r}; use FACTOR:NUMERATOR:DENOMINATOR "
            "(for example Condition:treatment:control)",
        )
    if len(parts) != 3 or any(not part for part in parts):
        return (
            None,
            f"invalid contrast {raw!r}; use FACTOR:NUMERATOR:DENOMINATOR "
            "with three non-empty values",
        )
    if parts[1] == parts[2]:
        return None, f"contrast numerator and denominator must differ (both {parts[1]!r})"
    return {"factor": parts[0], "numerator": parts[1], "denominator": parts[2]}, None


def _parse_reference_levels(raw: str) -> tuple[dict[str, str] | None, str | None]:
    text = str(raw).strip()
    if text.startswith("{"):
        try:
            obj = json.loads(text)
        except Exception as exc:
            return None, f"invalid reference_levels JSON: {exc}"
        if not isinstance(obj, dict) or not obj:
            return None, "reference_levels JSON must be a non-empty object of Column=level pairs"
        out: dict[str, str] = {}
        for key, value in obj.items():
            if (
                not isinstance(key, str)
                or not key.strip()
                or not isinstance(value, str)
                or not value.strip()
            ):
                return None, "reference_levels must map non-empty column names to level names"
            out[key.strip()] = value.strip()
        return out, None
    out = {}
    for part in text.split(";"):
        chunk = part.strip()
        if not chunk:
            continue
        if "=" not in chunk:
            return (
                None,
                f"invalid reference_levels entry {chunk!r}; use Column=level pairs separated "
                "by ';' (or a JSON object)",
            )
        key, value = chunk.split("=", 1)
        key = key.strip()
        value = value.strip()
        if not key or not value:
            return None, f"empty reference_levels column or level in entry {chunk!r}"
        if key in out:
            return None, f"duplicate reference_levels column {key!r}"
        out[key] = value
    if not out:
        return None, "reference_levels is empty; leave the cell blank or provide Column=level pairs"
    return out, None


def _split_semicolon_list(raw: str) -> list[str]:
    return [chunk.strip() for chunk in str(raw).split(";") if chunk.strip()]


def _parse_correlation_cell(raw: str) -> tuple[dict[str, Any] | None, list[str]]:
    from correlation_config import LOG_PEARSON_ALLOWED_KEYS, PRECOMPUTED_ALLOWED_KEYS

    text = str(raw).strip()
    errors: list[str] = []
    out: dict[str, Any] = {}
    if text.startswith("{"):
        try:
            obj = json.loads(text)
        except Exception as exc:
            return None, [f"invalid correlation JSON: {exc}"]
        if not isinstance(obj, dict):
            return None, ["correlation JSON must be an object"]
        out = dict(obj)
    else:
        for chunk in _split_semicolon_list(text):
            if "=" not in chunk:
                errors.append(
                    f"invalid correlation entry {chunk!r}; use key=value pairs separated by ';' "
                    "or a JSON object"
                )
                continue
            key, value = chunk.split("=", 1)
            key = key.strip()
            value = value.strip()
            if not key:
                errors.append(f"empty correlation key in entry {chunk!r}")
                continue
            if key == "enabled":
                parsed = _parse_bool_text(value)
                if parsed is None:
                    errors.append(
                        f"invalid boolean {value!r} for correlation.enabled; use true or false"
                    )
                else:
                    out["enabled"] = parsed
            elif key in ("method", "predictor", "missing_policy", "padj_method"):
                if not value:
                    errors.append(f"correlation.{key} must be non-empty")
                else:
                    out[key] = value
            elif key == "min_n":
                if not _INT_RE.match(value):
                    errors.append(f"correlation.min_n must be an integer >= 3 (got {value!r})")
                else:
                    out["min_n"] = int(value)
            elif key.startswith("log_pearson."):
                field = key.split(".", 1)[1]
                if field not in LOG_PEARSON_ALLOWED_KEYS:
                    errors.append(
                        f"unknown correlation.log_pearson option {field!r}; allowed: "
                        f"{', '.join(LOG_PEARSON_ALLOWED_KEYS)}"
                    )
                elif not _FLOAT_RE.match(value):
                    errors.append(
                        f"correlation.log_pearson.{field} must be a finite number (got {value!r})"
                    )
                else:
                    section = out.setdefault("log_pearson", {})
                    section[field] = float(value)
            elif key.startswith("precomputed."):
                field = key.split(".", 1)[1]
                if field not in PRECOMPUTED_ALLOWED_KEYS:
                    errors.append(
                        f"unknown correlation.precomputed option {field!r}; allowed: "
                        f"{', '.join(PRECOMPUTED_ALLOWED_KEYS)}"
                    )
                elif not value:
                    errors.append(f"correlation.precomputed.{field} must be non-empty")
                else:
                    section = out.setdefault("precomputed", {})
                    section[field] = value
            else:
                errors.append(
                    f"unknown correlation option {key!r}; allowed keys: enabled, method, "
                    "predictor, missing_policy, min_n, padj_method, log_pearson.*, "
                    "precomputed.path, precomputed.sha256"
                )
    if "enabled" not in out:
        errors.append("correlation cell must set enabled=true or enabled=false explicitly")
    if errors:
        return None, errors
    try:
        from correlation_config import normalize_correlation_config

        normalize_correlation_config(out)
    except Exception as exc:
        return None, [f"invalid correlation configuration: {exc}"]
    return out, []


def _parse_scalar_override_value(spec_type: str, raw: str) -> tuple[Any, str | None]:
    text = str(raw).strip()
    if spec_type == "boolean":
        parsed = _parse_bool_text(text)
        if parsed is None:
            return None, f"must be a boolean (true/false), got {raw!r}"
        return parsed, None
    if spec_type == "number":
        if not _FLOAT_RE.match(text):
            return None, f"must be a finite number, got {raw!r}"
        value = float(text)
        if not math.isfinite(value):
            return None, f"must be a finite number, got {raw!r}"
        return value, None
    if spec_type == "integer":
        if not _INT_RE.match(text):
            return None, f"must be an integer, got {raw!r}"
        return int(text), None
    if spec_type == "nullable_integer":
        if text.lower() in ("null", "none", ""):
            return None, None
        if not _INT_RE.match(text):
            return None, f"must be an integer or null, got {raw!r}"
        return int(text), None
    if spec_type in ("integer_list", "features", "gene_sets"):
        if text.startswith("["):
            try:
                parsed_json = json.loads(text)
            except Exception as exc:
                return None, f"invalid JSON list: {exc}"
            if not isinstance(parsed_json, list):
                return None, "must be a comma-separated list or JSON list"
            items = parsed_json
            if spec_type == "integer_list":
                ints: list[int] = []
                for item in items:
                    if isinstance(item, bool) or not isinstance(item, int):
                        return None, f"list entries must be integers, got {item!r}"
                    ints.append(item)
                return ints, None
            strs: list[str] = []
            for item in items:
                if not isinstance(item, str) or not item.strip():
                    return None, f"list entries must be non-empty strings, got {item!r}"
                strs.append(item.strip())
            return strs, None
        parts = [part.strip() for part in text.split(",")]
        if not parts or any(not part for part in parts):
            return None, f"must be a non-empty comma-separated list, got {raw!r}"
        if spec_type == "integer_list":
            if any(not _INT_RE.match(part) for part in parts):
                return None, f"list entries must be integers, got {raw!r}"
            return [int(part) for part in parts], None
        return parts, None
    return text, None


def _set_dotted(mapping: dict[str, Any], dotted: str, value: Any) -> None:
    parts = dotted.split(".")
    node = mapping
    for part in parts[:-1]:
        child = node.get(part)
        if not isinstance(child, dict):
            child = {}
            node[part] = child
        node = child
    node[parts[-1]] = value


def _parse_model_overrides_cell(raw: str) -> tuple[dict[str, Any] | None, list[str]]:
    from model_overrides import NON_OVERRIDABLE_REASONS, WHITELIST

    text = str(raw).strip()
    errors: list[str] = []
    if text.startswith("{"):
        try:
            obj = json.loads(text)
        except Exception as exc:
            return None, [f"invalid model_overrides JSON: {exc}"]
        if not isinstance(obj, dict):
            return None, ["model_overrides JSON must be an object"]
        return obj, []
    out: dict[str, Any] = {}
    seen: set[str] = set()
    for chunk in _split_semicolon_list(text):
        if "=" not in chunk:
            errors.append(
                f"invalid model_overrides entry {chunk!r}; use dotted_key=value pairs "
                "separated by ';' or a JSON object"
            )
            continue
        key, value = chunk.split("=", 1)
        key = key.strip()
        value = value.strip()
        if not key:
            errors.append(f"empty model_overrides key in entry {chunk!r}")
            continue
        if key in seen:
            errors.append(f"duplicate model_overrides key {key!r}")
            continue
        seen.add(key)
        if key not in WHITELIST:
            reason = NON_OVERRIDABLE_REASONS.get(key) or NON_OVERRIDABLE_REASONS.get(
                key.split(".", 1)[0]
            )
            if reason:
                errors.append(f"model_overrides key {key!r} is not overridable ({reason})")
            else:
                errors.append(
                    f"model_overrides key {key!r} is not in the safe whitelist; allowed keys: "
                    + ", ".join(sorted(WHITELIST))
                )
            continue
        spec = WHITELIST.get(key)
        spec_type = str(spec.get("type")) if isinstance(spec, dict) else ""
        parsed, err = _parse_scalar_override_value(spec_type, value)
        if err:
            errors.append(f"model_overrides.{key} {err}")
            continue
        _set_dotted(out, key, parsed)
    if errors:
        return None, errors
    return out, []


def _parse_experiment_options(
    raw: str,
    *,
    sheet: str,
    cell: str,
    row: int,
    col: int,
    diagnostics: list[dict[str, Any]],
) -> dict[str, Any]:
    text = str(raw).strip()
    out: dict[str, Any] = {}
    if not text:
        return out
    pairs: list[tuple[str, str]] = []
    if text.startswith("{"):
        try:
            obj = json.loads(text)
        except Exception as exc:
            _add_diag(
                diagnostics,
                "error",
                "invalid_options",
                f"invalid options JSON: {exc}",
                sheet=sheet,
                cell=cell,
                row=row,
                column=_column_letter(col),
                column_header="options",
            )
            return out
        if not isinstance(obj, dict):
            _add_diag(
                diagnostics,
                "error",
                "invalid_options",
                "options JSON must be an object",
                sheet=sheet,
                cell=cell,
                row=row,
                column=_column_letter(col),
                column_header="options",
            )
            return out
        for key, value in obj.items():
            pairs.append((str(key).strip(), _stringify(value)))
    else:
        for chunk in _split_semicolon_list(text):
            if "=" not in chunk:
                _add_diag(
                    diagnostics,
                    "error",
                    "invalid_options",
                    f"invalid option entry {chunk!r}; use key=value pairs separated by ';'",
                    sheet=sheet,
                    cell=cell,
                    row=row,
                    column=_column_letter(col),
                    column_header="options",
                )
                continue
            key, value = chunk.split("=", 1)
            pairs.append((key.strip(), value.strip()))
    seen: set[str] = set()
    header = "options"
    for key, value in pairs:
        if not key:
            _add_diag(
                diagnostics,
                "error",
                "invalid_options",
                "empty option key",
                sheet=sheet,
                cell=cell,
                row=row,
                column=_column_letter(col),
                column_header=header,
            )
            continue
        if key in seen:
            _add_diag(
                diagnostics,
                "error",
                "duplicate_option",
                f"duplicate option {key!r}",
                sheet=sheet,
                cell=cell,
                row=row,
                column=_column_letter(col),
                column_header=header,
            )
            continue
        seen.add(key)
        if key not in EXPERIMENT_OPTION_KEYS:
            _add_diag(
                diagnostics,
                "error",
                "unknown_option",
                f"unknown option {key!r}; allowed options: {', '.join(EXPERIMENT_OPTION_KEYS)}",
                sheet=sheet,
                cell=cell,
                row=row,
                column=_column_letter(col),
                column_header=header,
            )
            continue
        if key == "locale":
            if value not in ("en", "ru"):
                _add_diag(
                    diagnostics,
                    "error",
                    "invalid_option_value",
                    f"invalid option locale={value!r}; allowed values: en, ru",
                    sheet=sheet,
                    cell=cell,
                    row=row,
                    column=_column_letter(col),
                    column_header=header,
                )
                continue
            out[key] = value
        elif key == "merge_samples_separator":
            lowered = value.lower()
            if lowered in ("null", "none"):
                out[key] = None
            elif lowered == "empty":
                out[key] = ""
            else:
                out[key] = value
        elif key == "counts_fractional_policy":
            if value not in ("reject", "round"):
                _add_diag(
                    diagnostics,
                    "error",
                    "invalid_option_value",
                    f"invalid option counts_fractional_policy={value!r}; allowed values: "
                    "reject, round",
                    sheet=sheet,
                    cell=cell,
                    row=row,
                    column=_column_letter(col),
                    column_header=header,
                )
                continue
            out[key] = value
        elif key == "counts_cache":
            if value not in ("auto", "on", "off"):
                _add_diag(
                    diagnostics,
                    "error",
                    "invalid_option_value",
                    f"invalid option counts_cache={value!r}; allowed values: auto, on, off",
                    sheet=sheet,
                    cell=cell,
                    row=row,
                    column=_column_letter(col),
                    column_header=header,
                )
                continue
            out[key] = value
        elif key == "input_type":
            if value.lower() in ("null", "none"):
                out[key] = None
            elif value in ("mrna", "mirna"):
                out[key] = value
            else:
                _add_diag(
                    diagnostics,
                    "error",
                    "invalid_option_value",
                    f"invalid option input_type={value!r}; allowed values: mrna, mirna, null",
                    sheet=sheet,
                    cell=cell,
                    row=row,
                    column=_column_letter(col),
                    column_header=header,
                )
    return out


# ---------------------------------------------------------------------------
# Workbook parsing


def _parse_experiment(
    reader: _Reader, parsed: dict[str, Any], diagnostics: list[dict[str, Any]]
) -> None:
    header = _parse_header(
        reader,
        "Experiment",
        diagnostics,
        allowed_columns=EXPERIMENT_HEADER,
        required_columns=("Field", "Value"),
    )
    if header is None:
        return
    mapping = header["mapping"]
    if "Field" not in mapping or "Value" not in mapping:
        return
    field_col = mapping["Field"]
    value_col = mapping["Value"]
    cols = [col for col, _name in header["entries"]]
    seen: dict[str, str] = {}
    for row in range(2, header["max_row"] + 1):
        if _row_is_blank(reader, "Experiment", row, cols):
            continue
        field_cell = _coord(row, field_col)
        value_cell = _coord(row, value_col)
        field = reader.text("Experiment", row, field_col)
        value = reader.text("Experiment", row, value_col)
        if not field:
            _add_diag(
                diagnostics,
                "error",
                "missing_field_name",
                "missing Experiment field name",
                sheet="Experiment",
                cell=field_cell,
                row=row,
                column=_column_letter(field_col),
            )
            continue
        if field not in EXPERIMENT_FIELDS:
            _add_diag(
                diagnostics,
                "error",
                "unknown_field",
                f"unknown Experiment field {field!r}; allowed fields: "
                f"{', '.join(EXPERIMENT_FIELDS)}",
                sheet="Experiment",
                cell=field_cell,
                row=row,
                column=_column_letter(field_col),
            )
            continue
        if field in seen:
            _add_diag(
                diagnostics,
                "error",
                "duplicate_field",
                f"duplicate Experiment field {field!r} (first at {seen[field]})",
                sheet="Experiment",
                cell=field_cell,
                row=row,
                column=_column_letter(field_col),
            )
            continue
        seen[field] = field_cell
        parsed["field_cells"][field] = value_cell
        if field in EXPERIMENT_REQUIRED_FIELDS and not value:
            _add_diag(
                diagnostics,
                "error",
                "missing_required_value",
                f"missing required value for Experiment field {field!r}",
                sheet="Experiment",
                cell=value_cell,
                row=row,
                column=_column_letter(value_col),
                column_header=field,
            )
            continue
        if not value:
            continue
        if field == "options":
            parsed["experiment_options"] = _parse_experiment_options(
                value,
                sheet="Experiment",
                cell=value_cell,
                row=row,
                col=value_col,
                diagnostics=diagnostics,
            )
        else:
            parsed["experiment"][field] = value


def _parse_options(
    reader: _Reader, parsed: dict[str, Any], diagnostics: list[dict[str, Any]]
) -> None:
    header = _parse_header(
        reader,
        "Options",
        diagnostics,
        allowed_columns=OPTIONS_HEADER,
        required_columns=OPTIONS_REQUIRED_COLUMNS,
    )
    if header is None:
        return
    mapping = header["mapping"]
    if "Column" not in mapping or "Allowed labels" not in mapping:
        return
    col_col = mapping["Column"]
    labels_col = mapping["Allowed labels"]
    cols = [col for col, _name in header["entries"]]
    seen: dict[str, str] = {}
    for row in range(2, header["max_row"] + 1):
        if _row_is_blank(reader, "Options", row, cols):
            continue
        name_cell = _coord(row, col_col)
        labels_cell = _coord(row, labels_col)
        column_name = reader.text("Options", row, col_col)
        labels_raw = reader.text("Options", row, labels_col)
        if not column_name:
            _add_diag(
                diagnostics,
                "error",
                "missing_option_column",
                "missing Samples column name",
                sheet="Options",
                cell=name_cell,
                row=row,
                column=_column_letter(col_col),
            )
            continue
        if column_name in seen:
            _add_diag(
                diagnostics,
                "error",
                "duplicate_options_entry",
                f"duplicate Options entry for column {column_name!r} (first at {seen[column_name]})",
                sheet="Options",
                cell=name_cell,
                row=row,
                column=_column_letter(col_col),
            )
            continue
        seen[column_name] = name_cell
        parsed["options_cells"][column_name] = name_cell
        if not labels_raw:
            _add_diag(
                diagnostics,
                "error",
                "missing_allowed_labels",
                f"missing allowed labels for column {column_name!r}",
                sheet="Options",
                cell=labels_cell,
                row=row,
                column=_column_letter(labels_col),
            )
            continue
        parts = [part.strip() for part in labels_raw.split(";")]
        labels = [part for part in parts if part]
        if not labels:
            _add_diag(
                diagnostics,
                "error",
                "missing_allowed_labels",
                f"missing allowed labels for column {column_name!r}",
                sheet="Options",
                cell=labels_cell,
                row=row,
                column=_column_letter(labels_col),
            )
            continue
        duplicates = sorted({label for label in labels if labels.count(label) > 1})
        if duplicates:
            _add_diag(
                diagnostics,
                "error",
                "duplicate_allowed_label",
                f"duplicate allowed label(s) {duplicates} for column {column_name!r}",
                sheet="Options",
                cell=labels_cell,
                row=row,
                column=_column_letter(labels_col),
            )
        parsed["allowed_labels"][column_name] = labels


def _parse_samples(
    reader: _Reader, parsed: dict[str, Any], diagnostics: list[dict[str, Any]]
) -> None:
    header = _parse_header(
        reader,
        "Samples",
        diagnostics,
        allowed_columns=None,
        required_columns=("Sample names",),
    )
    if header is None:
        return
    mapping = header["mapping"]
    if "Sample names" not in mapping:
        return
    entries = header["entries"]
    cols = [col for col, _name in entries]
    sample_col = mapping["Sample names"]
    names: list[str] = []
    records: list[dict[str, str]] = []
    seen_names: dict[str, str] = {}
    values_by_col: dict[str, list[str]] = {name: [] for _col, name in entries}
    allowed_labels = parsed["allowed_labels"]
    for row in range(2, header["max_row"] + 1):
        if _row_is_blank(reader, "Samples", row, cols):
            continue
        name_cell = _coord(row, sample_col)
        sample_name = reader.text("Samples", row, sample_col)
        if not sample_name:
            _add_diag(
                diagnostics,
                "error",
                "missing_sample_name",
                "missing sample name",
                sheet="Samples",
                cell=name_cell,
                row=row,
                column=_column_letter(sample_col),
                column_header="Sample names",
            )
            continue
        if sample_name in seen_names:
            _add_diag(
                diagnostics,
                "error",
                "duplicate_sample_name",
                f"duplicate sample name {sample_name!r} (first at {seen_names[sample_name]})",
                sheet="Samples",
                cell=name_cell,
                row=row,
                column=_column_letter(sample_col),
                column_header="Sample names",
            )
            continue
        seen_names[sample_name] = name_cell
        record: dict[str, str] = {}
        for col, column_name in entries:
            cell = _coord(row, col)
            value = sample_name if col == sample_col else reader.text("Samples", row, col)
            if col != sample_col and not value:
                _add_diag(
                    diagnostics,
                    "error",
                    "missing_cell_value",
                    f"missing value for column {column_name!r}",
                    sheet="Samples",
                    cell=cell,
                    row=row,
                    column=_column_letter(col),
                    column_header=column_name,
                )
            if (
                col != sample_col
                and value
                and column_name in allowed_labels
                and value not in allowed_labels[column_name]
            ):
                _add_diag(
                    diagnostics,
                    "error",
                    "invalid_allowed_label",
                    f"value {value!r} is not an allowed label for column {column_name!r}; "
                    f"allowed labels: {', '.join(allowed_labels[column_name])}",
                    sheet="Samples",
                    cell=cell,
                    row=row,
                    column=_column_letter(col),
                    column_header=column_name,
                )
            record[column_name] = value
            if value and value not in values_by_col[column_name]:
                values_by_col[column_name].append(value)
        names.append(sample_name)
        records.append(record)
    if not names:
        _add_diag(
            diagnostics,
            "error",
            "no_sample_rows",
            "no sample rows found under 'Sample names'",
            sheet="Samples",
        )
    parsed["samples"] = {
        "header": [name for _col, name in entries],
        "names": names,
        "records": records,
        "values": values_by_col,
        "source": "excel",
    }
    for option_column, option_cell in parsed["options_cells"].items():
        if option_column not in mapping:
            _add_diag(
                diagnostics,
                "error",
                "unknown_options_column",
                f"Options column {option_column!r} is not present in Samples columns "
                f"{[name for _col, name in entries]}",
                sheet="Options",
                cell=option_cell,
                column_header=option_column,
            )


def _validate_experiment_after_samples(
    parsed: dict[str, Any], diagnostics: list[dict[str, Any]]
) -> None:
    samples = parsed.get("samples")
    experiment = parsed["experiment"]
    cells = parsed["field_cells"]
    if not isinstance(samples, dict):
        return
    columns = list(samples["header"])
    values = samples["values"]

    formula = str(experiment.get("formula") or "").strip()
    if formula and not formula.startswith("~"):
        cell = cells.get("formula")
        if cell:
            _add_diag(
                diagnostics,
                "error",
                "invalid_formula",
                f"invalid design formula {formula!r}; formulas must start with '~' "
                "(for example '~ Condition')",
                sheet="Experiment",
                cell=cell,
                column_header="formula",
            )
        experiment.pop("formula", None)

    contrast_raw = str(experiment.get("contrast") or "").strip()
    parsed["experiment_contrast"] = None
    if contrast_raw:
        contrast_cell = cells.get("contrast")
        contrast, err = _parse_contrast_text(contrast_raw)
        if err:
            if contrast_cell:
                _add_diag(
                    diagnostics,
                    "error",
                    "invalid_contrast",
                    err,
                    sheet="Experiment",
                    cell=contrast_cell,
                    column_header="contrast",
                )
        elif contrast is not None:
            factor = contrast["factor"]
            if factor not in columns:
                if contrast_cell:
                    _add_diag(
                        diagnostics,
                        "error",
                        "unknown_contrast_column",
                        f"unknown contrast predictor/group column {factor!r}; Samples "
                        f"columns: {columns}",
                        sheet="Experiment",
                        cell=contrast_cell,
                        column_header="contrast",
                    )
            else:
                observed = values.get(factor, [])
                missing = [
                    level
                    for level in (contrast["numerator"], contrast["denominator"])
                    if level not in observed
                ]
                if missing:
                    if contrast_cell:
                        _add_diag(
                            diagnostics,
                            "error",
                            "missing_contrast_level",
                            f"contrast level(s) {missing} not found in Samples column "
                            f"{factor!r} (observed levels: {observed})",
                            sheet="Experiment",
                            cell=contrast_cell,
                            column_header="contrast",
                        )
                else:
                    parsed["experiment_contrast"] = contrast

    subject = str(experiment.get("paired_subject_column") or "").strip()
    condition = str(experiment.get("paired_condition_column") or "").strip()
    design = str(experiment.get("paired_design") or "").strip()
    subject_effect = str(experiment.get("paired_subject_effect") or "").strip()

    if subject and subject not in columns:
        cell = cells.get("paired_subject_column")
        if cell:
            _add_diag(
                diagnostics,
                "error",
                "unknown_paired_column",
                f"paired subject column {subject!r} not found in Samples columns {columns}",
                sheet="Experiment",
                cell=cell,
                column_header="paired_subject_column",
            )
    if condition and condition not in columns:
        cell = cells.get("paired_condition_column")
        if cell:
            _add_diag(
                diagnostics,
                "error",
                "unknown_paired_column",
                f"paired condition column {condition!r} not found in Samples columns {columns}",
                sheet="Experiment",
                cell=cell,
                column_header="paired_condition_column",
            )
    if design and design not in PAIRED_DESIGNS:
        cell = cells.get("paired_design")
        if cell:
            _add_diag(
                diagnostics,
                "error",
                "invalid_paired_design",
                f"invalid paired_design {design!r}; allowed values: {', '.join(PAIRED_DESIGNS)}",
                sheet="Experiment",
                cell=cell,
                column_header="paired_design",
            )
    if subject_effect and subject_effect != "fixed":
        cell = cells.get("paired_subject_effect")
        if cell:
            _add_diag(
                diagnostics,
                "error",
                "unsupported_paired_effect",
                f"paired_subject_effect={subject_effect!r} is not supported; only 'fixed' "
                "subject effects are implemented",
                sheet="Experiment",
                cell=cell,
                column_header="paired_subject_effect",
            )
    if (condition or design or subject_effect) and not subject:
        anchor = (
            cells.get("paired_condition_column")
            or cells.get("paired_design")
            or cells.get("paired_subject_effect")
        )
        if anchor:
            _add_diag(
                diagnostics,
                "error",
                "missing_paired_subject",
                "paired_condition_column/paired_design/paired_subject_effect require "
                "paired_subject_column",
                sheet="Experiment",
                cell=anchor,
            )


def _paired_config_from_experiment(parsed: dict[str, Any]) -> dict[str, Any] | None:
    experiment = parsed["experiment"]
    subject = str(experiment.get("paired_subject_column") or "").strip()
    if not subject:
        return None
    cfg: dict[str, Any] = {"subject_column": subject}
    condition = str(experiment.get("paired_condition_column") or "").strip()
    if condition:
        cfg["condition_column"] = condition
    design = str(experiment.get("paired_design") or "").strip()
    if design:
        cfg["design"] = design
    effect = str(experiment.get("paired_subject_effect") or "").strip()
    if effect:
        cfg["subject_effect"] = effect
    return cfg


def _parse_models(
    reader: _Reader,
    parsed: dict[str, Any],
    diagnostics: list[dict[str, Any]],
    *,
    project_dir: Path,
) -> None:
    header = _parse_header(
        reader,
        "Models",
        diagnostics,
        allowed_columns=MODEL_COLUMNS,
        required_columns=MODEL_REQUIRED_COLUMNS,
    )
    if header is None:
        return
    mapping = header["mapping"]
    if "name" not in mapping or "slug" not in mapping:
        return
    entries = header["entries"]
    cols = [col for col, _name in entries]
    samples = parsed.get("samples")
    samples_columns = list(samples["header"]) if isinstance(samples, dict) else []
    sample_values = dict(samples["values"]) if isinstance(samples, dict) else {}
    paired_cfg = _paired_config_from_experiment(parsed)
    experiment = parsed["experiment"]
    experiment_cells = parsed["field_cells"]
    experiment_contrast = parsed.get("experiment_contrast")

    seen_names: dict[str, str] = {}
    seen_slugs: dict[str, str] = {}

    for row in range(2, header["max_row"] + 1):
        if _row_is_blank(reader, "Models", row, cols):
            continue

        def read_column(column: str) -> tuple[str, str]:
            col = mapping.get(column)
            if col is None:
                return "", ""
            return reader.text("Models", row, col), _coord(row, col)

        name, name_cell = read_column("name")
        slug, slug_cell = read_column("slug")
        if not name:
            fallback = name_cell or _coord(row, mapping["name"])
            _add_diag(
                diagnostics,
                "error",
                "missing_model_name",
                "missing model name",
                sheet="Models",
                cell=fallback,
                row=row,
                column=_column_letter(mapping["name"]),
                column_header="name",
            )
        if not slug:
            fallback = slug_cell or _coord(row, mapping["slug"])
            _add_diag(
                diagnostics,
                "error",
                "missing_model_slug",
                "missing model slug",
                sheet="Models",
                cell=fallback,
                row=row,
                column=_column_letter(mapping["slug"]),
                column_header="slug",
            )
        if name:
            if name in seen_names:
                _add_diag(
                    diagnostics,
                    "error",
                    "duplicate_model_name",
                    f"duplicate model name {name!r} (first at {seen_names[name]})",
                    sheet="Models",
                    cell=name_cell,
                    row=row,
                    column=_column_letter(mapping["name"]),
                    column_header="name",
                )
            else:
                seen_names[name] = name_cell
        if slug:
            if slug in seen_slugs:
                _add_diag(
                    diagnostics,
                    "error",
                    "duplicate_model_slug",
                    f"duplicate model slug {slug!r} (first at {seen_slugs[slug]})",
                    sheet="Models",
                    cell=slug_cell,
                    row=row,
                    column=_column_letter(mapping["slug"]),
                    column_header="slug",
                )
            else:
                seen_slugs[slug] = slug_cell
            if not SLUG_RE.match(slug):
                _add_diag(
                    diagnostics,
                    "error",
                    "invalid_model_slug",
                    f"invalid model slug {slug!r}; slugs must match ^[a-z0-9_]+$ "
                    "(lowercase letters, digits, underscores)",
                    sheet="Models",
                    cell=slug_cell,
                    row=row,
                    column=_column_letter(mapping["slug"]),
                    column_header="slug",
                )

        formula, formula_cell = read_column("formula")
        formula_anchor = formula_cell or name_cell or slug_cell
        formula_col = mapping.get("formula")
        if not formula:
            default_formula = str(experiment.get("formula") or "").strip()
            if default_formula:
                formula = default_formula
            else:
                _add_diag(
                    diagnostics,
                    "error",
                    "missing_formula",
                    "missing design formula (set the Models formula cell or Experiment formula)",
                    sheet="Models",
                    cell=formula_anchor or f"A{row}",
                    row=row,
                    column=_column_letter(formula_col or mapping["name"]),
                    column_header="formula",
                )
        if formula and not formula.startswith("~"):
            _add_diag(
                diagnostics,
                "error",
                "invalid_formula",
                f"invalid design formula {formula!r}; formulas must start with '~' "
                "(for example '~ Condition')",
                sheet="Models",
                cell=formula_anchor or f"A{row}",
                row=row,
                column=_column_letter(formula_col or mapping["name"]),
                column_header="formula",
            )

        coefficient, coefficient_cell = read_column("coefficient")
        contrast_raw, contrast_cell = read_column("contrast")
        contrast_anchor = contrast_cell or formula_anchor or f"A{row}"
        contrast_from_experiment = False
        contrast_dict: dict[str, str] | None = None
        if not contrast_raw and not coefficient and isinstance(experiment_contrast, dict):
            contrast_dict = dict(experiment_contrast)
            contrast_raw = ":".join(
                [
                    contrast_dict["factor"],
                    contrast_dict["numerator"],
                    contrast_dict["denominator"],
                ]
            )
            contrast_anchor = experiment_cells.get("contrast") or contrast_anchor
            contrast_from_experiment = True
        if coefficient and contrast_raw:
            _add_diag(
                diagnostics,
                "error",
                "coefficient_and_contrast",
                "specify either coefficient or contrast, not both",
                sheet="Models",
                cell=contrast_anchor,
                row=row,
                column=_column_letter(
                    mapping.get("contrast") or mapping.get("coefficient") or mapping["name"]
                ),
                column_header="contrast",
            )
        if contrast_raw and not coefficient and not contrast_from_experiment:
            contrast_parsed, err = _parse_contrast_text(contrast_raw)
            if err:
                _add_diag(
                    diagnostics,
                    "error",
                    "invalid_contrast",
                    err,
                    sheet="Models",
                    cell=contrast_anchor,
                    row=row,
                    column=_column_letter(mapping.get("contrast") or mapping["name"]),
                    column_header="contrast",
                )
            elif contrast_parsed is not None:
                factor = contrast_parsed["factor"]
                if factor not in samples_columns:
                    _add_diag(
                        diagnostics,
                        "error",
                        "unknown_contrast_column",
                        f"unknown contrast predictor/group column {factor!r}; Samples "
                        f"columns: {samples_columns}",
                        sheet="Models",
                        cell=contrast_anchor,
                        row=row,
                        column=_column_letter(mapping.get("contrast") or mapping["name"]),
                        column_header="contrast",
                    )
                else:
                    observed = sample_values.get(factor, [])
                    missing = [
                        level
                        for level in (contrast_parsed["numerator"], contrast_parsed["denominator"])
                        if level not in observed
                    ]
                    if missing:
                        _add_diag(
                            diagnostics,
                            "error",
                            "missing_contrast_level",
                            f"contrast level(s) {missing} not found in Samples column {factor!r} "
                            f"(observed levels: {observed})",
                            sheet="Models",
                            cell=contrast_anchor,
                            row=row,
                            column=_column_letter(mapping.get("contrast") or mapping["name"]),
                            column_header="contrast",
                        )
                    else:
                        contrast_dict = contrast_parsed
        elif contrast_from_experiment and isinstance(experiment_contrast, dict):
            contrast_dict = dict(experiment_contrast)

        reference_raw, reference_cell = read_column("reference_levels")
        reference_anchor = reference_cell or f"A{row}"
        reference_dict: dict[str, str] | None = None
        if reference_raw:
            reference_parsed, err = _parse_reference_levels(reference_raw)
            if err:
                _add_diag(
                    diagnostics,
                    "error",
                    "invalid_reference_levels",
                    err,
                    sheet="Models",
                    cell=reference_anchor,
                    row=row,
                    column=_column_letter(mapping.get("reference_levels") or mapping["name"]),
                    column_header="reference_levels",
                )
            elif reference_parsed is not None:
                reference_dict = reference_parsed
                for ref_column, ref_level in reference_dict.items():
                    if ref_column not in samples_columns:
                        _add_diag(
                            diagnostics,
                            "error",
                            "unknown_reference_column",
                            f"reference_levels column {ref_column!r} not found in Samples "
                            f"columns {samples_columns}",
                            sheet="Models",
                            cell=reference_anchor,
                            row=row,
                            column=_column_letter(
                                mapping.get("reference_levels") or mapping["name"]
                            ),
                            column_header="reference_levels",
                        )
                    elif ref_level not in sample_values.get(ref_column, []):
                        _add_diag(
                            diagnostics,
                            "error",
                            "missing_reference_level",
                            f"reference level {ref_level!r} for column {ref_column!r} not "
                            f"observed in Samples (observed levels: "
                            f"{sample_values.get(ref_column, [])})",
                            sheet="Models",
                            cell=reference_anchor,
                            row=row,
                            column=_column_letter(
                                mapping.get("reference_levels") or mapping["name"]
                            ),
                            column_header="reference_levels",
                        )
        elif contrast_dict is not None:
            reference_dict = {
                contrast_dict["factor"]: contrast_dict["denominator"],
            }

        paired_raw, paired_cell = read_column("paired")
        paired_anchor = paired_cell or f"A{row}"
        paired_value: bool | None = None
        if paired_raw:
            parsed_bool = _parse_bool_text(paired_raw)
            if parsed_bool is None:
                _add_diag(
                    diagnostics,
                    "error",
                    "invalid_boolean",
                    f"invalid boolean {paired_raw!r}; use true or false (or leave blank)",
                    sheet="Models",
                    cell=paired_anchor,
                    row=row,
                    column=_column_letter(mapping.get("paired") or mapping["name"]),
                    column_header="paired",
                )
            else:
                paired_value = parsed_bool
                if paired_value and not paired_cfg:
                    _add_diag(
                        diagnostics,
                        "error",
                        "paired_without_design",
                        "paired=true requires Experiment paired_subject_column",
                        sheet="Models",
                        cell=paired_anchor,
                        row=row,
                        column=_column_letter(mapping.get("paired") or mapping["name"]),
                        column_header="paired",
                    )

        correlation_raw, correlation_cell = read_column("correlation")
        correlation_anchor = correlation_cell or f"A{row}"
        correlation_dict: dict[str, Any] | None = None
        if correlation_raw:
            parsed_corr, corr_errors = _parse_correlation_cell(correlation_raw)
            if corr_errors:
                for message in corr_errors:
                    _add_diag(
                        diagnostics,
                        "error",
                        "invalid_correlation",
                        message,
                        sheet="Models",
                        cell=correlation_anchor,
                        row=row,
                        column=_column_letter(mapping.get("correlation") or mapping["name"]),
                        column_header="correlation",
                    )
            elif parsed_corr is not None:
                predictor = parsed_corr.get("predictor")
                if isinstance(predictor, str) and predictor.strip():
                    predictor = predictor.strip()
                    if predictor not in samples_columns:
                        _add_diag(
                            diagnostics,
                            "error",
                            "unknown_correlation_predictor",
                            f"correlation predictor column {predictor!r} not found in Samples "
                            f"columns {samples_columns}",
                            sheet="Models",
                            cell=correlation_anchor,
                            row=row,
                            column=_column_letter(mapping.get("correlation") or mapping["name"]),
                            column_header="correlation",
                        )
                    else:
                        parsed_corr["predictor"] = predictor
                precomputed = parsed_corr.get("precomputed")
                if isinstance(precomputed, dict) and isinstance(precomputed.get("path"), str):
                    raw_path = precomputed["path"].strip()
                    if raw_path:
                        path_obj = Path(raw_path).expanduser()
                        if not path_obj.is_absolute():
                            path_obj = project_dir / path_obj
                        precomputed["path"] = path_obj.resolve().as_posix()
                correlation_dict = parsed_corr

        overrides_raw, overrides_cell = read_column("model_overrides")
        overrides_anchor = overrides_cell or f"A{row}"
        overrides_dict: dict[str, Any] | None = None
        if overrides_raw:
            parsed_overrides, override_errors = _parse_model_overrides_cell(overrides_raw)
            if override_errors:
                for message in override_errors:
                    _add_diag(
                        diagnostics,
                        "error",
                        "invalid_model_overrides",
                        message,
                        sheet="Models",
                        cell=overrides_anchor,
                        row=row,
                        column=_column_letter(mapping.get("model_overrides") or mapping["name"]),
                        column_header="model_overrides",
                    )
            elif parsed_overrides is not None:
                overrides_dict = parsed_overrides

        if not name or not slug:
            continue

        model: dict[str, Any] = {"name": name, "slug": slug}
        if formula:
            model["formula"] = formula
        if coefficient:
            model["coefficient"] = coefficient
        elif contrast_dict is not None:
            model["contrast"] = contrast_dict
        if reference_dict:
            model["reference_levels"] = reference_dict
        if paired_value is not None:
            model["paired"] = paired_value
        if correlation_dict is not None:
            model["correlation"] = correlation_dict

        # Static predictor consistency (shared validation helper, no second schema).
        try:
            from config_validation import _effective_model_predictors

            predictors = _effective_model_predictors(model, paired_cfg)
        except Exception as exc:
            anchor = paired_anchor if paired_value is not None else formula_anchor
            _add_diag(
                diagnostics,
                "error",
                "invalid_model_design",
                str(exc),
                sheet="Models",
                cell=anchor or f"A{row}",
                row=row,
                column=_column_letter(mapping.get("formula") or mapping["name"]),
                column_header="formula",
            )
            predictors = None
        if predictors is not None:
            missing_predictors = [pred for pred in predictors if pred not in samples_columns]
            if missing_predictors:
                _add_diag(
                    diagnostics,
                    "error",
                    "unknown_predictor",
                    f"unknown predictor column(s) in formula: {missing_predictors}; "
                    f"Samples columns: {samples_columns}",
                    sheet="Models",
                    cell=formula_anchor or f"A{row}",
                    row=row,
                    column=_column_letter(mapping.get("formula") or mapping["name"]),
                    column_header="formula",
                )
            if contrast_dict is not None and contrast_dict["factor"] not in predictors:
                _add_diag(
                    diagnostics,
                    "error",
                    "contrast_factor_not_predictor",
                    f"contrast factor {contrast_dict['factor']!r} is not a predictor in "
                    f"formula {formula!r} (predictors: {predictors})",
                    sheet="Models",
                    cell=contrast_anchor,
                    row=row,
                    column=_column_letter(
                        mapping.get("contrast") or mapping["formula"] or mapping["name"]
                    ),
                    column_header="contrast",
                )
            if reference_dict:
                unknown_ref = [key for key in reference_dict if key not in predictors]
                if unknown_ref:
                    _add_diag(
                        diagnostics,
                        "error",
                        "reference_levels_not_predictor",
                        f"reference_levels refers to predictor(s) not in formula: {unknown_ref} "
                        f"(predictors: {predictors})",
                        sheet="Models",
                        cell=reference_anchor,
                        row=row,
                        column=_column_letter(mapping.get("reference_levels") or mapping["name"]),
                        column_header="reference_levels",
                    )

        parsed["models"].append(model)
        parsed["model_cells"].append(
            {name: _coord(row, col) for col, name in entries} | {"_row": str(row)}
        )
        if overrides_dict is not None:
            parsed["model_overrides"][slug] = overrides_dict
            parsed["override_cells"][slug] = overrides_anchor

    if not parsed["models"]:
        _add_diag(
            diagnostics,
            "error",
            "no_model_rows",
            "no model rows found in Models sheet",
            sheet="Models",
        )


def parse_workbook(
    workbook_path: Path,
    *,
    project_dir: Path,
    root: Path | None = None,
) -> dict[str, Any]:
    """Parse and validate an Excel project workbook.

    Returns a dictionary with ``diagnostics`` (list of structured dicts),
    parsed ``experiment``/``samples``/``models`` and cell maps used to anchor
    later canonical-file diagnostics.  Blocking problems have
    ``severity == "error"``.
    """
    del root  # reserved for future profile-aware checks; organism resolution happens in build
    diagnostics: list[dict[str, Any]] = []
    parsed: dict[str, Any] = {
        "diagnostics": diagnostics,
        "experiment": {},
        "field_cells": {},
        "experiment_options": {},
        "experiment_contrast": None,
        "samples": None,
        "models": [],
        "model_cells": [],
        "model_overrides": {},
        "override_cells": {},
        "allowed_labels": {},
        "options_cells": {},
    }
    path = Path(workbook_path)
    if not path.exists():
        _add_diag(
            diagnostics,
            "error",
            "workbook_not_found",
            f"Excel workbook not found: {path}",
            sheet=None,
        )
        return parsed
    if not path.is_file():
        _add_diag(
            diagnostics, "error", "workbook_not_file", f"Excel workbook path is not a file: {path}"
        )
        return parsed
    if path.suffix.lower() in (".xlsm", ".xlsb", ".xltm"):
        _add_diag(
            diagnostics,
            "error",
            "unsupported_workbook_type",
            f"unsupported macro/binary Excel format {path.suffix!r}: macros are never executed; "
            "save the workbook as a macro-free .xlsx file",
        )
        return parsed
    if path.suffix.lower() != ".xlsx":
        _add_diag(
            diagnostics,
            "error",
            "unsupported_workbook_type",
            f"unsupported workbook extension {path.suffix!r}; expected .xlsx (legacy .xls is "
            "not supported)",
        )
        return parsed
    try:
        with zipfile.ZipFile(path) as zf:
            names = set(zf.namelist())
    except Exception as exc:
        _add_diag(
            diagnostics,
            "error",
            "invalid_workbook_zip",
            f"cannot read workbook {path}: {exc}",
        )
        return parsed
    macro_parts = sorted(name for name in names if "vbaproject" in name.lower())
    if macro_parts:
        _add_diag(
            diagnostics,
            "error",
            "workbook_has_macros",
            "workbook contains VBA macros; macros are never executed and are not supported; "
            "remove macros and save as a plain .xlsx file",
        )
        return parsed
    external_parts = sorted(name for name in names if name.startswith("xl/externalLinks/"))
    if external_parts:
        _add_diag(
            diagnostics,
            "warning",
            "external_links_ignored",
            "workbook contains external links; they are ignored and never evaluated or fetched "
            "(no network access is performed)",
        )

    openpyxl = require_openpyxl()
    try:
        wb_f = openpyxl.load_workbook(path, data_only=False, read_only=False, keep_links=False)
        wb_v = openpyxl.load_workbook(path, data_only=True, read_only=False, keep_links=False)
    except Exception as exc:
        _add_diag(
            diagnostics,
            "error",
            "invalid_workbook",
            f"cannot read workbook {path}: {exc}",
        )
        return parsed

    sheetnames = list(wb_f.sheetnames)
    normalized: dict[str, list[str]] = {}
    for sheet in sheetnames:
        key = str(sheet).strip().casefold()
        normalized.setdefault(key, []).append(str(sheet))
    for key, found in normalized.items():
        if len(found) > 1:
            _add_diag(
                diagnostics,
                "error",
                "duplicate_sheet",
                f"duplicate sheet name {found[0]!r} (also {', '.join(repr(s) for s in found[1:])})",
                sheet=found[0],
            )
    for required in REQUIRED_SHEETS:
        if required not in sheetnames:
            _add_diag(
                diagnostics,
                "error",
                "missing_sheet",
                f"missing required sheet {required!r}; found sheets: {sheetnames}",
                sheet=None,
            )
    for required in OPTIONAL_SHEETS:
        if required not in sheetnames and any(
            key == required.casefold() and found != [required] for key, found in normalized.items()
        ):
            _add_diag(
                diagnostics,
                "error",
                "sheet_name_case",
                f"sheet name must be exactly {required!r}",
                sheet=OPTIONAL_SHEETS[0],
            )
    known = set(REQUIRED_SHEETS) | set(OPTIONAL_SHEETS) | set(DOC_SHEETS)
    for sheet in sheetnames:
        if sheet not in known:
            close = [name for name in REQUIRED_SHEETS if name.casefold() == str(sheet).casefold()]
            if close:
                _add_diag(
                    diagnostics,
                    "error",
                    "sheet_name_case",
                    f"sheet name {sheet!r} must be spelled exactly {close[0]!r}",
                    sheet=None,
                )
            else:
                _add_diag(
                    diagnostics,
                    "warning",
                    "extra_sheet_ignored",
                    f"sheet {sheet!r} is not used by the importer and is ignored",
                    sheet=None,
                )

    relevant = [
        sheet for sheet in sheetnames if sheet in REQUIRED_SHEETS or sheet in OPTIONAL_SHEETS
    ]
    for sheet in relevant:
        ws = wb_f[sheet]
        merged_cells_obj = getattr(ws, "merged_cells", None)
        merged_ranges = getattr(merged_cells_obj, "ranges", []) if merged_cells_obj else []
        merged = list(merged_ranges)
        for rng in merged:
            ref = str(rng)
            _add_diag(
                diagnostics,
                "error",
                "merged_cells",
                f"merged cells {ref} are not supported; unmerge the range and put values in "
                "individual cells",
                sheet=sheet,
                cell=ref,
            )

    reader = _Reader(wb_f, wb_v, diagnostics)
    reader.preload_formulas(relevant)

    if "Experiment" in sheetnames:
        _parse_experiment(reader, parsed, diagnostics)
    if "Options" in sheetnames:
        _parse_options(reader, parsed, diagnostics)
    if "Samples" in sheetnames:
        _parse_samples(reader, parsed, diagnostics)
    _validate_experiment_after_samples(parsed, diagnostics)
    if "Models" in sheetnames:
        _parse_models(reader, parsed, diagnostics, project_dir=project_dir)
    return parsed


# ---------------------------------------------------------------------------
# Project building


def _diagnostic_error(
    message: str, *, sheet: str | None = None, cell: str | None = None
) -> dict[str, Any]:
    text = message
    if sheet and cell:
        full = f"{sheet}!{cell}: {text}"
    elif sheet:
        full = f"{sheet}: {text}"
    else:
        full = text
    diag: dict[str, Any] = {"severity": "error", "code": "init_error", "message": full}
    if sheet:
        diag["sheet"] = sheet
    if cell:
        diag["cell"] = cell
    return diag


def _resolve_user_path(project_dir: Path, raw: str) -> Path:
    path = Path(raw).expanduser()
    if not path.is_absolute():
        path = project_dir / path
    return path.resolve()


def _model_override_anchor(error: str, parsed: dict[str, Any]) -> tuple[str | None, str | None]:
    match = re.search(r"model_overrides\.([A-Za-z0-9_]+)", error)
    if match:
        slug = match.group(1)
        cell = parsed["override_cells"].get(slug)
        if cell:
            return "Models", cell
    return "Models", None


def build_excel_project(
    workbook_path: Path,
    project_dir: Path,
    root: Path,
) -> dict[str, Any]:
    """Compile a workbook into a canonical project plan (no files written yet)."""
    from . import init as init_mod

    parsed = parse_workbook(workbook_path, project_dir=project_dir, root=root)
    diagnostics: list[dict[str, Any]] = list(parsed["diagnostics"])
    if any(d.get("severity") == "error" for d in diagnostics):
        return {
            "ok": False,
            "source": "excel",
            "diagnostics": diagnostics,
            "warnings": [d["message"] for d in diagnostics if d.get("severity") == "warning"],
        }

    experiment = parsed["experiment"]
    cells = parsed["field_cells"]

    def fail(
        message: str,
        *,
        sheet: str,
        cell: str | None,
    ) -> dict[str, Any]:
        diagnostics.append(_diagnostic_error(message, sheet=sheet, cell=cell))
        return {
            "ok": False,
            "source": "excel",
            "diagnostics": diagnostics,
            "warnings": [d["message"] for d in diagnostics if d.get("severity") == "warning"],
        }

    profiles = init_mod._profile_profiles()
    try:
        organism_key, species = init_mod._resolve_organism(
            profiles, experiment.get("organism"), experiment.get("species")
        )
    except init_mod.InitError as exc:
        message = str(exc)
        lowered = message.lower()
        field = "organism"
        if "unknown species" in lowered or "species" in lowered.split(" ", 1)[0]:
            field = "species"
        elif "conflicts with --organism" in lowered:
            field = "species"
        return fail(message, sheet="Experiment", cell=cells.get(field))

    samples = parsed.get("samples")
    if not isinstance(samples, dict) or not samples.get("names"):
        return fail(
            "Samples sheet did not yield any samples",
            sheet="Samples",
            cell="A2",
        )
    samples_path = project_dir / "samples.tsv"
    samples["template"] = None
    samples["path"] = samples_path
    samples["source"] = "excel"

    counts_dir_raw = str(experiment.get("counts_dir") or "").strip()
    counts_table_raw = str(experiment.get("counts_table") or "").strip()
    counts_dir_arg = (
        str(_resolve_user_path(project_dir, counts_dir_raw)) if counts_dir_raw else None
    )
    counts_table_arg = (
        str(_resolve_user_path(project_dir, counts_table_raw)) if counts_table_raw else None
    )
    counts_suffix = experiment.get("counts_suffix")
    try:
        counts = init_mod._resolve_counts(
            counts_dir_arg,
            counts_table_arg,
            counts_suffix,
            project_dir=project_dir,
        )
    except init_mod.InitError as exc:
        message = str(exc)
        lowered = message.lower()
        field = "counts_dir"
        if "counts table" in lowered or "table" in lowered:
            field = "counts_table"
        if "suffix" in lowered:
            field = "counts_suffix"
        if "not both" in lowered:
            field = "counts_table" if counts_table_raw else "counts_dir"
        return fail(message, sheet="Experiment", cell=cells.get(field))
    try:
        init_mod._verify_counts_against_samples(counts, samples)
    except init_mod.InitError as exc:
        anchor_field = "counts_table" if counts.get("table") is not None else "counts_dir"
        return fail(str(exc), sheet="Experiment", cell=cells.get(anchor_field))
    if counts.get("placeholder"):
        try:
            init_mod._safe_sample_names_for_placeholder(samples["names"])
        except init_mod.InitError as exc:
            return fail(str(exc), sheet="Samples", cell="A2")

    models = list(parsed["models"])
    if not models:
        return fail("Models sheet did not yield any models", sheet="Models", cell="A2")

    results_raw = str(experiment.get("results_dir") or "").strip()
    if results_raw:
        results_path = _resolve_user_path(project_dir, results_raw)
    else:
        results_path = (project_dir / "results").resolve()
    if results_path.exists() and not results_path.is_dir():
        return fail(
            f"results_dir path exists and is not a directory: {results_path}",
            sheet="Experiment",
            cell=cells.get("results_dir"),
        )

    options = parsed.get("experiment_options") or {}
    fractional_policy = str(options.get("counts_fractional_policy") or "reject")
    cache_mode = str(options.get("counts_cache") or "auto")

    config: dict[str, Any] = {
        "species": species,
        "organism": organism_key,
        "results_dir": init_mod._posix_path(results_path),
        "samples": init_mod._posix_path(samples_path),
        "counts": {
            "dir": init_mod._posix_path(counts["dir"]),
            "suffix": counts["suffix"],
            "table": init_mod._posix_path(counts["table"])
            if counts.get("table") is not None
            else None,
            "fractional_policy": fractional_policy,
            "cache": cache_mode,
        },
        "models": models,
    }
    paired_cfg = _paired_config_from_experiment(parsed)
    if paired_cfg:
        config["paired"] = paired_cfg
    if parsed["model_overrides"]:
        config["model_overrides"] = parsed["model_overrides"]
    if "merge_samples_separator" in options:
        config["merge_samples_separator"] = options["merge_samples_separator"]
    if "locale" in options:
        config["locale"] = options["locale"]
    if "input_type" in options:
        config["input_type"] = options["input_type"]

    from step_registry import TOP_LEVEL_FLAG_SPECS

    config["preset"] = "minimal"
    config["steps"] = {spec.flag: bool(spec.id == "modern_de") for spec in TOP_LEVEL_FLAG_SPECS}
    config["modern_de"] = {"features": ["deseq2", "limma_voom"], "gene_sets": []}

    if parsed["model_overrides"]:
        from model_overrides import validate_model_overrides

        _normalized, mo_errors, mo_warnings, _configured = validate_model_overrides(
            config, models=models
        )
        for error in mo_errors:
            anchor_sheet, anchor_cell = _model_override_anchor(error, parsed)
            diagnostics.append(_diagnostic_error(error, sheet=anchor_sheet, cell=anchor_cell))
        for warning in mo_warnings:
            warn_message = warning.get("message") if isinstance(warning, dict) else str(warning)
            slug = warning.get("model") if isinstance(warning, dict) else None
            warn_cell = parsed["override_cells"].get(str(slug)) if slug else None
            _add_diag(
                diagnostics,
                "warning",
                "model_override_warning",
                str(warn_message),
                sheet="Models" if warn_cell else None,
                cell=warn_cell,
            )
        if any(d.get("severity") == "error" for d in diagnostics):
            return {
                "ok": False,
                "source": "excel",
                "diagnostics": diagnostics,
                "warnings": [d["message"] for d in diagnostics if d.get("severity") == "warning"],
            }

    planned: list[tuple[Path, str]] = []
    config_path = project_dir / "config.yaml"
    planned.append((config_path, init_mod._config_text(config)))
    planned.append((samples_path, init_mod._samples_template_text(samples)))

    if counts.get("placeholder"):
        counts_dir = counts["dir"]
        for idx, name in enumerate(samples["names"]):
            planned.append(
                (counts_dir / f"{name}{counts['suffix']}", init_mod._placeholder_counts_text(idx))
            )
        planned.append((counts_dir / "README.md", init_mod._placeholder_counts_readme()))

    next_commands = init_mod._next_commands(config_path)
    readme = init_mod._readme_text(
        project_dir=project_dir,
        config_path=config_path,
        samples=samples,
        samples_path=samples_path,
        counts=counts,
        models=models,
        organism=organism_key,
        next_commands=next_commands,
        source_excel=Path(workbook_path).resolve(),
    )
    planned.append((project_dir / "README.md", readme))

    warnings = [d["message"] for d in diagnostics if d.get("severity") == "warning"]
    return {
        "ok": True,
        "source": "excel",
        "diagnostics": diagnostics,
        "warnings": warnings,
        "config": config,
        "config_path": config_path,
        "samples": samples,
        "samples_path": samples_path,
        "counts": counts,
        "models": models,
        "model": models[0],
        "organism": organism_key,
        "species": species,
        "planned": planned,
        "next_commands": next_commands,
        "placeholder": bool(counts.get("placeholder")),
        "excel_path": Path(workbook_path).resolve(),
    }


# ---------------------------------------------------------------------------
# Template generation


def write_project_template(out_path: Path, *, force: bool = False) -> dict[str, Any]:
    """Write the clean modern RTrans Excel project template workbook."""
    openpyxl = require_openpyxl()
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.worksheet.datavalidation import DataValidation

    out = Path(out_path)
    if out.exists() and out.is_dir():
        raise ExcelDependencyError(f"template path is a directory: {out}")
    if out.exists() and out.stat().st_size > 0 and not force:
        raise ExcelDependencyError(
            f"refusing to overwrite existing non-empty template {out}; rerun with --force"
        )
    out.parent.mkdir(parents=True, exist_ok=True)

    wb = openpyxl.Workbook()
    default_sheet = wb.active
    default_sheet.title = "README"
    ws_readme = wb["README"]
    ws_experiment = wb.create_sheet("Experiment")
    ws_samples = wb.create_sheet("Samples")
    ws_models = wb.create_sheet("Models")
    ws_options = wb.create_sheet("Options")

    header_font = Font(bold=True)
    header_fill = PatternFill("solid", fgColor="DDEBF7")
    wrap = Alignment(wrap_text=True, vertical="top")

    def write_header(ws: Any, headers: tuple[str, ...]) -> None:
        ws.append(list(headers))
        for col_idx in range(1, len(headers) + 1):
            cell = ws.cell(row=1, column=col_idx)
            cell.font = header_font
            cell.fill = header_fill
        ws.freeze_panes = "A2"

    readme_lines = [
        "RTrans project template (optional Excel front-end, issue #95)",
        "",
        "Excel is optional: use it for manual entry when convenient. The canonical",
        "source of truth is config.yaml + samples.tsv generated by import; after",
        "import, edit those files or re-import the workbook. RTrans validate/plan/run",
        "never read this workbook.",
        "",
        "Commands:",
        "  rtrans init --excel-template <path>        # write a fresh template",
        "  rtrans init <project-dir> --from-excel <workbook.xlsx>",
        "  rtrans validate <project-dir>/config.yaml",
        "",
        "Sheets:",
        "  Experiment - key/value settings (Field, Value, Description); required field: organism",
        "  Samples    - sample table; header row 1; required column: Sample names",
        "  Models     - one row per model; columns: name, slug, formula, coefficient,",
        "               contrast, reference_levels, paired, correlation, model_overrides",
        "  Options    - optional allowed labels per Samples column (Column, Allowed labels)",
        "  README     - this instructions sheet (ignored by the importer)",
        "",
        "Rules:",
        "  - Do not use merged cells; each value must be in its own cell.",
        "  - No macros (.xlsm) or external links; the importer never evaluates formulas",
        "    or accesses the network. Formula cells need a cached value saved by",
        "    Excel/LibreOffice; otherwise import stops with a cell-level error.",
        "  - Paths in Experiment (counts_dir, counts_table, results_dir) may be absolute",
        "    or relative to the target project directory.",
        "  - contrast syntax: FACTOR:NUMERATOR:DENOMINATOR (e.g. Condition:treatment:control).",
        "  - reference_levels syntax: Column=level; OtherColumn=level (or a JSON object).",
        "  - correlation syntax: enabled=true; method=spearman; predictor=Score",
        "    (or a JSON object; predicate keys log_pearson.* and precomputed.* supported).",
        "  - model_overrides syntax: dotted_key=value; dotted_key=value using the safe",
        "    model_overrides whitelist (see docs/model_overrides.md), or a JSON object.",
        "  - paired column accepts true/false (blank = not specified).",
        "  - Experiment options syntax: key=value; allowed keys: locale,",
        "    merge_samples_separator, counts_fractional_policy, counts_cache, input_type.",
        "  - Experiment formula/contrast are defaults for Models rows that leave them blank.",
        "  - Experiment paired_subject_column/paired_condition_column/paired_design/",
        "    paired_subject_effect configure top-level paired design when needed.",
    ]
    for line in readme_lines:
        ws_readme.append([line])
    ws_readme.column_dimensions["A"].width = 110

    experiment_rows = [
        ("organism", "human", "Required. Organism profile key/alias from workflow/organisms.yaml"),
        ("species", "human", "Optional. Defaults to the resolved organism profile key"),
        ("results_dir", "", "Optional. Results directory (absolute or relative to project dir)"),
        ("counts_dir", "", "Optional. Existing per-sample counts directory"),
        ("counts_table", "", "Optional. Existing single counts matrix TSV (gene_id + samples)"),
        ("counts_suffix", ".txt", "Optional. Per-sample counts file suffix"),
        ("formula", "~ Condition", "Optional default design formula for Models rows"),
        (
            "contrast",
            "Condition:treatment:control",
            "Optional default FACTOR:NUMERATOR:DENOMINATOR",
        ),
        ("options", "", "Optional key=value; pairs e.g. locale=en; counts_cache=auto"),
        ("paired_subject_column", "", "Optional top-level paired subject column"),
        ("paired_condition_column", "", "Optional top-level paired condition column"),
        ("paired_design", "", "Optional paired design: auto, paired, repeated_measures"),
        ("paired_subject_effect", "", "Optional paired subject effect; only fixed is supported"),
    ]
    write_header(ws_experiment, EXPERIMENT_HEADER)
    for row_values in experiment_rows:
        ws_experiment.append(list(row_values))
    ws_experiment.column_dimensions["A"].width = 26
    ws_experiment.column_dimensions["B"].width = 34
    ws_experiment.column_dimensions["C"].width = 72

    write_header(ws_samples, ("Sample names", "Condition"))
    for sample_name, condition in TEMPLATE_SAMPLES:
        ws_samples.append([sample_name, condition])
    ws_samples.column_dimensions["A"].width = 22
    ws_samples.column_dimensions["B"].width = 24

    write_header(ws_models, MODEL_COLUMNS)
    ws_models.append(
        [
            "Condition",
            "condition",
            "~ Condition",
            "",
            "Condition:treatment:control",
            "Condition=control",
            "",
            "",
            "",
        ]
    )
    for idx, width in enumerate((18, 14, 24, 16, 32, 22, 10, 42, 42), start=1):
        ws_models.column_dimensions[_column_letter(idx)].width = width

    write_header(ws_options, OPTIONS_HEADER)
    ws_options.append(
        [
            "Condition",
            "control; treatment",
            "Allowed labels used for validation/dropdown guidance (semicolon-separated)",
        ]
    )
    ws_options.column_dimensions["A"].width = 22
    ws_options.column_dimensions["B"].width = 34
    ws_options.column_dimensions["C"].width = 70
    for row in ws_options.iter_rows(min_row=2, max_row=ws_options.max_row):
        for cell in row:
            cell.alignment = wrap

    # Data validations (openpyxl DataValidation): organism dropdown, sample
    # allowed-label dropdown, model paired boolean dropdown.
    organism_validation = DataValidation(
        type="list",
        formula1='"human,mouse,rat,fly,chimp,zebrafish,worm,arabidopsis,medicago,linum,'
        'amaranthus,aspergillus,neurospora,candida,yeast,custom"',
        allow_blank=False,
    )
    organism_validation.error = "Choose an organism profile from the list"
    organism_validation.errorTitle = "Invalid organism"
    organism_validation.prompt = "Organism profile key/alias"
    organism_validation.promptTitle = "organism"
    ws_experiment.add_data_validation(organism_validation)
    organism_row = 2
    organism_validation.add(f"B{organism_row}")

    condition_labels = TEMPLATE_ALLOWED_LABELS["Condition"]
    labels_validation = DataValidation(
        type="list",
        formula1='"' + ",".join(condition_labels) + '"',
        allow_blank=False,
    )
    labels_validation.error = "Use one of the allowed Condition labels in Options"
    labels_validation.errorTitle = "Invalid label"
    ws_samples.add_data_validation(labels_validation)
    labels_validation.add("B2:B1000")

    paired_validation = DataValidation(
        type="list",
        formula1='"true,false"',
        allow_blank=True,
    )
    paired_validation.error = "Use true or false (or leave blank)"
    paired_validation.errorTitle = "Invalid boolean"
    ws_models.add_data_validation(paired_validation)
    paired_col = MODEL_COLUMNS.index("paired") + 1
    paired_validation.add(f"{_column_letter(paired_col)}2:{_column_letter(paired_col)}1000")

    wb.active = wb.sheetnames.index("Experiment")
    wb.properties.creator = "RTrans"
    wb.properties.title = "RTrans project template"
    wb.save(out)
    return {
        "path": out,
        "sheets": list(wb.sheetnames),
        "data_validations": ["Experiment!organism", "Samples!Condition", "Models!paired"],
    }
