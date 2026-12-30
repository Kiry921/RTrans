"""Generic JSON deep-diff over run metadata snapshots."""

from __future__ import annotations

import copy
import json
from collections import Counter

from run_manifest import canonical_json

from .serialization import _json_equal


_LIST_ID_KEYS = ("slug", "name", "id", "key", "path", "rule", "code", "label")


def _identity_key(items):
    if not items or not all(isinstance(x, dict) for x in items):
        return None
    for key in _LIST_ID_KEYS:
        if all(key in x for x in items):
            vals = [canonical_json(x.get(key)) for x in items]
            if len(set(vals)) == len(vals):
                return key
    return None


def deep_diff(a, b, path: str = "") -> list:
    """Return explicit added/removed/changed records for nested JSON values."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for key in sorted(set(a) | set(b), key=str):
            sub = f"{path}.{key}" if path else str(key)
            if key not in a:
                out.append({"path": sub, "change": "added", "a": None, "b": copy.deepcopy(b[key])})
            elif key not in b:
                out.append(
                    {"path": sub, "change": "removed", "a": copy.deepcopy(a[key]), "b": None}
                )
            else:
                out.extend(deep_diff(a[key], b[key], sub))
        return out
    if isinstance(a, list) and isinstance(b, list):
        if len(a) == len(b) and all(_json_equal(x, y) for x, y in zip(a, b)):
            return []
        if not a and not b:
            return []
        id_key = _identity_key(a) if _identity_key(a) == _identity_key(b) else None
        if id_key:
            map_a = {canonical_json(x.get(id_key)): x for x in a}
            map_b = {canonical_json(x.get(id_key)): x for x in b}
            out = []
            for key in sorted(set(map_a) | set(map_b)):
                ident = json.loads(key) if key.startswith('"') else key
                sub = f"{path}[{id_key}={ident}]"
                if key not in map_a:
                    out.append(
                        {"path": sub, "change": "added", "a": None, "b": copy.deepcopy(map_b[key])}
                    )
                elif key not in map_b:
                    out.append(
                        {
                            "path": sub,
                            "change": "removed",
                            "a": copy.deepcopy(map_a[key]),
                            "b": None,
                        }
                    )
                else:
                    out.extend(deep_diff(map_a[key], map_b[key], sub))
            return out
        if all(not isinstance(x, (dict, list)) for x in a) and all(
            not isinstance(x, (dict, list)) for x in b
        ):
            # Scalar lists are compared as multisets: ordering of e.g. features does not matter.
            counts_a = Counter(canonical_json(x) for x in a)
            counts_b = Counter(canonical_json(x) for x in b)
            out = []
            for key in sorted(set(counts_a) | set(counts_b)):
                ca, cb = counts_a.get(key, 0), counts_b.get(key, 0)
                if ca == cb:
                    continue
                ident = json.loads(key) if key[:1] in ('"', "[", "{") else key
                if cb > ca:
                    out.append(
                        {
                            "path": f"{path}[+{ident}]",
                            "change": "added",
                            "a": None,
                            "b": ident,
                            "count": cb - ca,
                        }
                    )
                if ca > cb:
                    out.append(
                        {
                            "path": f"{path}[+{ident}]",
                            "change": "removed",
                            "a": ident,
                            "b": None,
                            "count": ca - cb,
                        }
                    )
            return out
        out = []
        common = min(len(a), len(b))
        for i in range(common):
            out.extend(deep_diff(a[i], b[i], f"{path}[{i}]"))
        for i in range(common, len(a)):
            out.append(
                {"path": f"{path}[{i}]", "change": "removed", "a": copy.deepcopy(a[i]), "b": None}
            )
        for i in range(common, len(b)):
            out.append(
                {"path": f"{path}[{i}]", "change": "added", "a": None, "b": copy.deepcopy(b[i])}
            )
        return out
    if _json_equal(a, b):
        return []
    return [
        {
            "path": path or "<root>",
            "change": "changed",
            "a": copy.deepcopy(a),
            "b": copy.deepcopy(b),
        }
    ]
