"""Small normalization/IO helpers shared by publication submodules."""

from __future__ import annotations

import json
import re
from pathlib import Path

import yaml

from rtrans_core.hashing import sha256_file as _core_sha256_file
from rtrans_core.io import (
    atomic_write_json as _atomic_write_json_core,
    atomic_write_text as _atomic_write_text_core,
    write_tsv as _core_write_tsv,
)
from rtrans_core.lock_parse import parse_conda_lock_dependencies


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def _read_yaml(path):
    try:
        p = Path(path)
        if not p.exists() or not p.is_file():
            return None
        data = yaml.safe_load(p.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except Exception:
        return None


def _resolve(root, value):
    if value is None:
        return None
    s = str(value).strip()
    if not s or s.lower() == "null":
        return None
    p = Path(s)
    if not p.is_absolute():
        p = Path(root) / p
    return p


def _rel(path, root):
    try:
        p = Path(path)
        root = Path(root)
        if not p.is_absolute():
            p = root / p
        return p.resolve().relative_to(root.resolve()).as_posix()
    except Exception:
        try:
            return Path(path).as_posix().replace("\\", "/")
        except Exception:
            return str(path).replace("\\", "/")


def _sha256_file(path):
    try:
        p = Path(path)
        if not p.exists() or not p.is_file():
            return None
        return _core_sha256_file(p)
    except Exception:
        return None


def _as_list(value):
    if value is None:
        return []
    if isinstance(value, str):
        return [value]
    if isinstance(value, dict):
        out = []
        for v in value.values():
            if isinstance(v, list):
                out.extend(str(x) for x in v)
            elif isinstance(v, dict):
                continue
            elif v is not None:
                out.append(str(v))
        return out
    if isinstance(value, (list, tuple, set)):
        out = []
        for v in value:
            if isinstance(v, (list, tuple)):
                out.extend(str(x) for x in v)
            elif v is not None:
                out.append(str(v))
        return out
    return [str(value)]


def _first_str(value, default=""):
    if value is None:
        return default
    if isinstance(value, (list, tuple)):
        for v in value:
            if v is not None and str(v).strip() != "":
                return str(v).strip()
        return default
    if isinstance(value, dict):
        return default
    s = str(value).strip()
    if s.lower() in ("null", "none"):
        return default
    return s


def _bool_str(value):
    return "true" if bool(value) else "false"


def _safe_cell(value):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (list, tuple)):
        return "; ".join(_safe_cell(v) for v in value if v is not None) or "NA"
    if isinstance(value, dict):
        return json.dumps(value, ensure_ascii=False, sort_keys=True)
    s = str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")
    s = s.strip()
    return s if s else "NA"


def _write_text(path, text):
    return _atomic_write_text_core(path, text)


def _write_json(path, payload):
    return _atomic_write_json_core(
        path,
        payload,
        indent=2,
        sort_keys=False,
        ensure_ascii=False,
        default=None,
    )


def _write_tsv(path, headers, rows):
    return _core_write_tsv(
        path,
        headers,
        rows,
        cell=_safe_cell,
        header_cell=_safe_cell,
    )


def _status_is_skipped(status):
    s = _first_str(status).lower()
    if not s:
        return False
    return (
        s.startswith("skipped")
        or s.startswith("not ")
        or s.startswith("empty")
        or s.startswith("unavailable")
        or "not performed" in s
        or s == "disabled"
    )


def _status_is_failed(status):
    s = _first_str(status).lower()
    return s.startswith("failed") or "failed" in s


def _is_missing_value(value):
    s = str(value).strip().lower() if value is not None else ""
    return s in ("", "na", "nan", "null", "none")


def _parse_lock_dependencies(text):
    return parse_conda_lock_dependencies(text, dict_format="colon")


def _lock_lookup(deps):
    mapping = {}
    for spec in deps or []:
        s = str(spec).strip()
        if not s or s.startswith("#"):
            continue
        base = s.split()[0]
        name = re.split(r"[=<>!~ ]", base, 1)[0].lower()
        version = None
        m = re.search(r"(?:==|=|>=|<=|>|<)([^=<>!~\s]+.*)$", base)
        if m:
            version = m.group(1).strip()
        mapping[name] = {"spec": s, "version": version}
    return mapping


def _fmt(value, default="not recorded"):
    if value is None:
        return default
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (list, tuple)):
        vals = [_fmt(v, "") for v in value]
        vals = [v for v in vals if v]
        return "; ".join(vals) if vals else default
    if isinstance(value, dict):
        if not value:
            return default
        return "; ".join(f"{k}={_fmt(v, '')}" for k, v in value.items())
    s = str(value).strip()
    return s if s else default


def _threshold_text(thresholds):
    if not isinstance(thresholds, dict) or not thresholds:
        return "not recorded"
    return "; ".join(f"{k}={_fmt(v)}" for k, v in sorted(thresholds.items()))
