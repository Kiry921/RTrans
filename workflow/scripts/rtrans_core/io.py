"""Atomic text/JSON IO and generic TSV writers."""

from __future__ import annotations

import csv
import io
import json
import os
import secrets
import shutil
from collections.abc import Callable, Iterable, Mapping
from pathlib import Path
from typing import Any


def atomic_write_text(path: Path | str, text: str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.tmp.{os.getpid()}.{secrets.token_hex(3)}")
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
    return path


def atomic_write_json(
    path: Path | str,
    payload: Any,
    *,
    indent: int | None = 2,
    sort_keys: bool = False,
    ensure_ascii: bool = False,
    default: Callable[[Any], Any] | None = str,
    allow_nan: bool = True,
    separators: tuple[str, str] | None = None,
) -> Path:
    text = json.dumps(
        payload,
        ensure_ascii=ensure_ascii,
        indent=indent,
        sort_keys=sort_keys,
        default=default,
        allow_nan=allow_nan,
        separators=separators,
    )
    return atomic_write_text(path, text + "\n")


def clean_directory(path: Path | str) -> Path:
    """Remove all children of ``path`` (if present) and ensure it exists."""
    p = Path(path)
    if p.exists():
        for child in sorted(p.iterdir(), key=lambda item: item.name):
            if child.is_dir():
                shutil.rmtree(child)
            else:
                child.unlink()
    p.mkdir(parents=True, exist_ok=True)
    return p


def read_json_strict(path: Path | str) -> Any:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def read_json_or_none(path: Path | str) -> Any:
    try:
        p = Path(path)
        if not p.exists() or not p.is_file():
            return None
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None


def read_json_result(path: Path | str) -> tuple[Any, str | None]:
    """Return ``(payload, None)`` or ``(None, error_message)``."""
    try:
        with open(path, "r", encoding="utf-8-sig") as fh:
            return json.load(fh), None
    except Exception as exc:
        return None, str(exc)


def default_tsv_value(value: Any) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, (dict, list, tuple)):
        return json.dumps(value, ensure_ascii=False, sort_keys=True, default=str)
    return str(value)


def write_tsv(
    path: Path | str,
    header: list,
    rows: Iterable[Any],
    *,
    cell: Callable[[Any], str] | None = None,
    header_cell: Callable[[Any], str] | None = None,
    quoting: Any = csv.QUOTE_MINIMAL,
    atomic: bool = False,
) -> Path:
    """Write a TSV with consistent newline/quoting and optional atomic replace.

    Mapping rows are looked up by header name; sequence rows are padded/truncated
    to the header width.  Callers keep their own cell formatting by passing
    ``cell``/``header_cell``.
    """
    path = Path(path)
    cell = cell or default_tsv_value
    header_cell = header_cell or (lambda value: value)
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n", quoting=quoting)
    writer.writerow([header_cell(h) for h in header])
    for row in rows:
        if isinstance(row, Mapping):
            values = [row.get(h) for h in header]
        else:
            seq = list(row)
            values = seq[: len(header)] + [None] * max(0, len(header) - len(seq))
        writer.writerow([cell(v) for v in values])
    if atomic:
        return atomic_write_text(path, buf.getvalue())
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write(buf.getvalue())
    return path
