"""Shared numeric/missing-token parsing helpers."""

from __future__ import annotations

import math
import re

NUMERIC_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")
MISSING_TOKENS = {"", "NA", "NAN", "NULL", "NONE", "N/A"}


def is_missing_token(value) -> bool:
    if value is None:
        return True
    text = str(value).strip()
    return not text or text.upper() in MISSING_TOKENS


def parse_finite_number(raw):
    if raw is None:
        return None
    s = str(raw).strip()
    if not s or not NUMERIC_RE.match(s):
        return None
    try:
        val = float(s)
    except ValueError:
        return None
    return val if math.isfinite(val) else None
