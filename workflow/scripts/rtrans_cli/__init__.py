"""Modular implementation of the ``rtrans`` CLI (issues #51/#57).

``bin/rtrans.py`` remains the executable entry point and backward-compatible
shim; command implementations live in cohesive submodules of this package.
"""

from __future__ import annotations

__all__ = [
    "cache",
    "common",
    "dispatch",
    "doctor",
    "init",
    "plan",
    "plan_summary",
    "report",
    "run",
    "status",
    "validate",
]
