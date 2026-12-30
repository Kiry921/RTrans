"""Comparison error types (CLI/IO/validation contracts)."""

from __future__ import annotations


class CompareError(Exception):
    """User-facing comparison/IO/validation error (CLI exit code 1)."""


class TableError(Exception):
    """A DE table or artifact could not be read/parsed for comparison."""

    def __init__(self, message: str, *, kind: str = "format", code: str | None = None):
        super().__init__(message)
        self.kind = kind
        self.code = code or ("table_format_error" if kind == "format" else "table_unavailable")
