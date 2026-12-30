"""Small numerical helpers for DE effect comparison."""

from __future__ import annotations

import math

from .constants import ESTIMATE_TOLERANCE, MIN_CORRELATION_GENES
from .serialization import _json_equal


def _finite(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _pearson(xs, ys):
    n = len(xs)
    if n < MIN_CORRELATION_GENES:
        return (
            None,
            "insufficient_shared_finite_genes",
            (f"need at least {MIN_CORRELATION_GENES} shared finite log2FC values, got {n}"),
        )
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    if sxx <= 0 or syy <= 0:
        return None, "zero_variance", "one or both log2FC vectors have zero variance"
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    value = sxy / math.sqrt(sxx * syy)
    value = max(-1.0, min(1.0, value))
    if abs(value - 1.0) <= 1e-12:
        value = 1.0
    elif abs(value + 1.0) <= 1e-12:
        value = -1.0
    return float(round(value, 12)), "ok", None


def _average_ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def _spearman(xs, ys):
    n = len(xs)
    if n < MIN_CORRELATION_GENES:
        return (
            None,
            "insufficient_shared_finite_genes",
            (f"need at least {MIN_CORRELATION_GENES} shared finite log2FC values, got {n}"),
        )
    rx = _average_ranks(xs)
    ry = _average_ranks(ys)
    value, status, reason = _pearson(rx, ry)
    if status == "zero_variance":
        return None, "zero_rank_variance", "one or both rank vectors have zero variance"
    return value, status, reason


def _values_equal_tol(a, b, tol=ESTIMATE_TOLERANCE):
    if a is None or b is None:
        return a is None and b is None
    if not _finite(a) or not _finite(b):
        return _json_equal(a, b)
    return abs(float(a) - float(b)) <= tol


def _sign(v):
    if v is None or not _finite(v):
        return None
    if v > 0:
        return 1
    if v < 0:
        return -1
    return 0
