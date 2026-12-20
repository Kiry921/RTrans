"""Path helpers: default project roots, display paths and safe relative paths."""

from __future__ import annotations

import re
from pathlib import Path

_DRIVE_RE = re.compile(r"^[A-Za-z]:")


def default_project_root(root=None, anchor=None) -> Path:
    """Return explicit root or derive repository root from an anchor script."""
    if root is not None:
        return Path(root)
    if anchor is None:
        return Path.cwd()
    return Path(anchor).resolve().parents[2]


def display_path(path, root) -> str | None:
    """Display a path relative to root when possible (POSIX slashes)."""
    if path is None:
        return None
    p = Path(str(path))
    root = Path(root)
    try:
        if not p.is_absolute():
            p = root / p
        rel = p.resolve().relative_to(root.resolve())
        return rel.as_posix()
    except Exception:
        try:
            return p.resolve().as_posix()
        except Exception:
            return p.as_posix().replace("\\", "/")


def resolve_config_path(root, path) -> Path:
    p = Path(str(path))
    return p if p.is_absolute() else Path(root) / p


def safe_relative_path(
    rel,
    *,
    allow_none: bool = False,
    strip_leading_dot: bool = False,
    reject_dot_parts: bool = True,
) -> str | None:
    """Validate/normalize a manifest-declared relative path.

    Rejects absolute paths, Windows drive prefixes and ``..`` traversal.  With
    ``reject_dot_parts=True`` empty and ``.`` components are rejected too
    (strict manifest paths); ``strip_leading_dot`` accepts a leading ``./``.
    """
    if rel is None:
        if allow_none:
            return None
        raise ValueError("relative path is None")
    s = str(rel).strip().replace("\\", "/")
    if strip_leading_dot:
        while s.startswith("./"):
            s = s[2:]
    if not s:
        if allow_none:
            return None
        raise ValueError("relative path is empty")
    if s.startswith("/") or _DRIVE_RE.match(s):
        raise ValueError(f"unsafe relative path (absolute): {rel!r}")
    parts = s.split("/")
    if any(part == ".." for part in parts):
        raise ValueError(f"unsafe relative path (traversal): {rel!r}")
    if reject_dot_parts and any(part in ("", ".") for part in parts):
        raise ValueError(f"unsafe relative path: {rel!r}")
    return "/".join(parts)
