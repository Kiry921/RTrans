"""HTML/text escaping helpers shared by report generators."""

from __future__ import annotations

import html


def html_escape(value, *, na: str = "", quote: bool = True) -> str:
    if value is None:
        return na
    return html.escape(str(value), quote=quote)


def first_scalar_string(value, *, first_item_only: bool = False, treat_na_as_none: bool = False):
    """Coerce JSON-ish values to one trimmed string (or None)."""
    if value is None:
        return None
    if isinstance(value, (list, tuple)):
        items = [value[0]] if first_item_only else value
        if not items:
            return None
        for item in items:
            got = first_scalar_string(
                item,
                first_item_only=first_item_only,
                treat_na_as_none=treat_na_as_none,
            )
            if got is not None:
                return got
        return None
    if isinstance(value, set):
        if not value:
            return None
        return first_scalar_string(
            sorted(value, key=str)[0],
            first_item_only=first_item_only,
            treat_na_as_none=treat_na_as_none,
        )
    if isinstance(value, dict):
        return None
    text = str(value).strip()
    if not text:
        return None
    if treat_na_as_none and text.upper() in ("NA", "NULL", "NONE"):
        return None
    return text
