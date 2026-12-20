"""Strict TSV reading and required-column diagnostics."""

from __future__ import annotations

import csv
from pathlib import Path


def read_strict_tsv(path: Path):
    """Read a small TSV strictly: unique header, rectangular rows, trimmed cells."""
    if not path.is_file():
        raise FileNotFoundError(str(path))
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        rows = [row for row in csv.reader(fh, delimiter="\t") if any(cell.strip() for cell in row)]
    if not rows:
        raise ValueError(f"{path.name} is empty")
    header = [cell.strip() for cell in rows[0]]
    if any(not h for h in header):
        raise ValueError(f"{path.name} has an empty column name")
    if len(set(header)) != len(header):
        raise ValueError(f"{path.name} has duplicate column names")
    data = []
    for line_no, row in enumerate(rows[1:], start=2):
        if len(row) != len(header):
            raise ValueError(
                f"{path.name}:{line_no} has {len(row)} columns, expected {len(header)}"
            )
        data.append({h: c.strip() for h, c in zip(header, row)})
    return header, data


def require_table_columns(header, required, table, diags, code, diagnostic_fn) -> bool:
    missing = [c for c in required if c not in header]
    if missing:
        diagnostic_fn(
            diags,
            code,
            f"{table} is missing required column(s): {', '.join(missing)}",
            table=table,
            missing_columns=missing,
        )
        return False
    return True
