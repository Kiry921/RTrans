"""Atomic JSON/TSV/text IO and scalar helpers for run comparison."""

from __future__ import annotations

import csv
import json
import math
import os
from pathlib import Path

from rtrans_core.io import (
    atomic_write_json as _atomic_write_json_core,
    atomic_write_text as _atomic_write_text_core,
    default_tsv_value as _tsv_value,
    write_tsv as _core_write_tsv,
)
from rtrans_core.paths import safe_relative_path
from rtrans_core.text import first_scalar_string
from rtrans_core.time import utc_now_iso

from .errors import CompareError


def _now_iso() -> str:
    return utc_now_iso()


def _write_text_atomic(path, text: str) -> Path:
    return _atomic_write_text_core(path, text)


def _write_json_atomic(path, payload) -> Path:
    return _atomic_write_json_core(path, payload, indent=2, default=str)


def _write_json_stream_atomic(path, payload, *, indent: int | None = 2) -> Path:
    """Stream JSON to a temp file and atomically replace (no giant string copy)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.tmp.{os.getpid()}")
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(payload, fh, ensure_ascii=False, indent=indent, default=str)
            fh.write("\n")
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
    return path


def _write_tsv_stream_atomic(path, header: list, rows) -> Path:
    """Stream TSV rows (mapping or sequence) to an atomic output file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.tmp.{os.getpid()}")
    try:
        with open(tmp, "w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerow([str(h) for h in header])
            for row in rows:
                if isinstance(row, dict):
                    values = [row.get(h) for h in header]
                else:
                    seq = list(row)
                    values = seq[: len(header)] + [None] * max(0, len(header) - len(seq))
                writer.writerow([_tsv_value(v) for v in values])
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
    return path


def _read_json_file(path: Path, what: str):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except FileNotFoundError:
        raise CompareError(f"{what} not found: {path}")
    except json.JSONDecodeError as exc:
        raise CompareError(f"{what} is not valid JSON ({path}): {exc}")
    except OSError as exc:
        raise CompareError(f"cannot read {what} ({path}): {exc}")


def _scalar(value):
    """Return the first non-empty scalar string, treating NA/NULL/NONE as absent."""
    return first_scalar_string(value, treat_na_as_none=True)


def _as_number(value):
    if isinstance(value, bool) or value is None:
        return None
    if isinstance(value, (int, float)):
        v = float(value)
        return v if math.isfinite(v) else None
    text = _scalar(value)
    if text is None:
        return None
    try:
        v = float(text)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def _json_equal(a, b) -> bool:
    if a is None or b is None:
        return a is None and b is None
    if isinstance(a, bool) or isinstance(b, bool):
        return isinstance(a, bool) and isinstance(b, bool) and a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        af, bf = float(a), float(b)
        if math.isnan(af) and math.isnan(bf):
            return True
        return af == bf
    if type(a) is not type(b):
        return False
    return a == b


def _safe_rel(rel: str) -> str:
    try:
        return safe_relative_path(rel, strip_leading_dot=True, reject_dot_parts=False) or ""
    except ValueError:
        raise CompareError(f"unsafe relative path: {rel!r}")


def _write_tsv(path: Path, header: list, rows: list) -> None:
    _core_write_tsv(path, header, rows, cell=_tsv_value, atomic=True)
