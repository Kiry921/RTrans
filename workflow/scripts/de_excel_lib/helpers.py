"""Small parsing/IO helpers for de_excel submodules."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

from rtrans_core.io import atomic_write_json as _atomic_write_json_core
from rtrans_core.io import clean_directory
from rtrans_core.numbers import is_missing_token as _core_is_missing_token
from rtrans_core.numbers import parse_finite_number
from rtrans_core.text import first_scalar_string


def _s(value):
    if value is None:
        return None
    if isinstance(value, str):
        s = value.strip().strip('"')
        return s if s != "" else None
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return str(value).strip()


def _is_missing_token(value):
    if isinstance(value, str):
        return _core_is_missing_token(value.strip().strip('"'))
    return _core_is_missing_token(value)


def parse_number(value, context="value"):
    """Parse a numeric cell; missing/NA/non-finite -> None (explicit NA)."""
    if _is_missing_token(value):
        return None
    s = str(value).strip().strip('"')
    v = parse_finite_number(s)
    if v is None:
        raise ValueError(f"{context}: non-numeric value {value!r}")
    return v


def read_tsv(path):
    """Read a TSV file preserving header order and explicit missing tokens."""
    path = Path(path)
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        rows = [list(r) for r in reader]
    if not rows:
        return [], []
    header = [str(h).strip().strip('"') for h in rows[0]]
    data = []
    for raw in rows[1:]:
        if not raw or all(str(c).strip() == "" for c in raw):
            continue
        row = list(raw)
        if len(row) < len(header):
            row += [""] * (len(header) - len(row))
        data.append(row[: len(header)])
    return header, data


def read_json_file(path):
    path = Path(path)
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def write_json_atomic(path, payload):
    return _atomic_write_json_core(path, payload, indent=2, default=str)


def clean_output_dir(out_dir):
    return clean_directory(out_dir)


def _file_size(path):
    return Path(path).stat().st_size


def _scalar(value):
    return first_scalar_string(value, first_item_only=True)


def _string_list(value):
    if value is None:
        return []
    if isinstance(value, str):
        return [value.strip()] if value.strip() else []
    if isinstance(value, dict):
        value = list(value.values())
    if isinstance(value, (list, tuple)):
        out = []
        for item in value:
            s = _scalar(item)
            if s:
                out.append(s)
        return out
    s = _scalar(value)
    return [s] if s else []
