"""Shared samples/metadata parsing for survival and time-course validators."""

from __future__ import annotations

import csv

from .numbers import parse_finite_number

_ALIASES = {
    "hour": "hours",
    "hours": "hours",
    "h": "hours",
    "hr": "hours",
    "hrs": "hours",
    "day": "days",
    "days": "days",
    "d": "days",
    "week": "weeks",
    "weeks": "weeks",
    "wk": "weeks",
    "wks": "weeks",
    "month": "months",
    "months": "months",
    "mo": "months",
    "mos": "months",
    "year": "years",
    "years": "years",
    "yr": "years",
    "yrs": "years",
}


def normalize_time_unit(value, *, allow_hours: bool = True):
    """Normalize a time unit label; unknown/unsupported units return None."""
    if value is None:
        return None
    s = str(value).strip().lower()
    unit = _ALIASES.get(s)
    if unit == "hours" and not allow_hours:
        return None
    return unit


def parse_samples_tsv(path):
    """Read a samples TSV as (header, rows) with raw string cells."""
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not rows:
        return [], []
    header = [h.strip() for h in rows[0]]
    return header, rows[1:]


__all__ = ["normalize_time_unit", "parse_samples_tsv", "parse_finite_number"]
