"""Compatibility wrapper for the core environment lockfile parser (issue #36).

The implementation lives in :mod:`rtrans_core.env_lock`; this thin module keeps
the historical ``workflow/scripts/env_lock.py`` import path for scripts/tests
and CLI clients unchanged.
"""

from rtrans_core.env_lock import (  # noqa: F401
    ALLOWED_ARCHIVE_SUFFIXES,
    ALLOWED_SUBDIRS,
    DEFAULT_ENV_REL,
    DEFAULT_LOCK_REL,
    DEFAULT_PLATFORM,
    parse_env_yaml,
    parse_explicit_lock,
    sha256_bytes,
    sha256_file,
    validate_env_lock,
    validate_env_lock_files,
)

__all__ = [
    "ALLOWED_ARCHIVE_SUFFIXES",
    "ALLOWED_SUBDIRS",
    "DEFAULT_ENV_REL",
    "DEFAULT_LOCK_REL",
    "DEFAULT_PLATFORM",
    "parse_env_yaml",
    "parse_explicit_lock",
    "sha256_bytes",
    "sha256_file",
    "validate_env_lock",
    "validate_env_lock_files",
]
