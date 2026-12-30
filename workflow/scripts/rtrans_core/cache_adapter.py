"""Backward-compatible views over the canonical counts-cache core (#35/#57).

The canonical lifecycle implementation lives in :mod:`rtrans_core.cache`
(``scan_cache``, ``inspect_cache_entry``, ``prune_cache``).  ``bin/rtrans.py
cache`` and ``bin/rtrans-cache.py`` share that implementation; this adapter
only maps canonical scan results to the legacy ``rtrans cache`` JSON/text
contract (statuses ``ok``/``invalid``/``incomplete``/``hidden``/
``unexpected_file``, stray-file entries and per-entry manifest/matrix detail).

Deliberate compatibility notes (documented in ``docs/architecture_refactor.md``):

* hidden directories of any dot-prefixed name are listed as ``hidden`` (the
  canonical scanner treats only ``.tmp-``/``.invalid-``/``.prune-`` prefixes
  as staging directories);
* legacy manifests with an omitted ``kind`` are accepted by the read-only
  legacy view (the canonical cache reader requires explicit
  ``rtrans_counts_cache``);
* a directory with a manifest but no ``matrix.rds`` is reported as ``invalid``
  (missing matrix), matching the pre-#57 CLI, while the canonical scanner calls
  it ``incomplete``.
"""

from __future__ import annotations

import os
from pathlib import Path

from .cache import DEFAULT_LOCK_STALE_SECONDS, scan_cache, verify_matrix_checksum
from .io import read_json_result
from .paths import display_path

HIDDEN_STATUS = "hidden"


def resolve_counts_cache_dir(root, override=None, *, env=None) -> Path:
    """Resolve the counts cache directory (CLI override > env > project default)."""
    if override:
        return Path(override)
    env_map = os.environ if env is None else env
    env_dir = env_map.get("RTRANS_COUNTS_CACHE_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(root) / "resources" / "cache" / "counts"


def max_bytes_from_mb(value) -> int:
    """Convert an explicit MiB policy value to bytes (fractional values allowed)."""
    return int(float(value) * 1024 * 1024)


def manifest_summary(manifest: dict) -> dict:
    """Project one cache manifest onto the stable list/info summary fields."""
    fingerprint = manifest.get("fingerprint")
    if not isinstance(fingerprint, dict):
        fingerprint = {}
    counts_config = fingerprint.get("counts_config")
    if not isinstance(counts_config, dict):
        counts_config = None
    samples = manifest.get("samples")
    sample_list = [str(s) for s in samples] if isinstance(samples, list) else None
    return {
        "schema_version": manifest.get("schema_version"),
        "kind": manifest.get("kind"),
        "created": manifest.get("created"),
        "hash_algorithm": manifest.get("hash_algorithm"),
        "reader_version": manifest.get("reader_version"),
        "n_samples": manifest.get("n_samples"),
        "n_genes": manifest.get("n_genes"),
        "samples": sample_list,
        "matrix_file": manifest.get("matrix_file"),
        "matrix_sha256": manifest.get("matrix_sha256"),
        "fractional_policy": manifest.get("fractional_policy"),
        "input_files": manifest.get("input_files"),
        "input_bytes": manifest.get("input_bytes"),
        "counts_config": counts_config,
    }


def _path_bytes(path: Path) -> int:
    try:
        if path.is_file():
            return path.stat().st_size
        if not path.is_dir():
            return 0
        total = 0
        for child in path.rglob("*"):
            if child.is_file():
                try:
                    total += child.stat().st_size
                except OSError:
                    pass
        return total
    except OSError:
        return 0


def _canonical_entry(canonical_entries: dict, name: str) -> dict | None:
    return canonical_entries.get(name) if isinstance(canonical_entries, dict) else None


def _canonical_hidden(canonical_hidden: dict, name: str) -> dict | None:
    return canonical_hidden.get(name) if isinstance(canonical_hidden, dict) else None


def entry_info(
    entry_path,
    root,
    *,
    verify_checksum: bool = False,
    canonical_entry: dict | None = None,
    canonical_hidden: dict | None = None,
) -> dict:
    """Return the legacy per-entry view for one cache directory/file."""
    entry_path = Path(entry_path)
    root = Path(root)
    name = entry_path.name
    hidden = name.startswith(".")
    if canonical_entry is not None:
        size = int(canonical_entry.get("bytes", 0))
    elif canonical_hidden is not None:
        size = int(canonical_hidden.get("bytes", 0))
    else:
        size = _path_bytes(entry_path)
    info = {
        "cache_key": name,
        "name": name,
        "path": display_path(entry_path, root) or str(entry_path),
        "hidden": hidden,
        "is_dir": entry_path.is_dir(),
        "bytes": size,
        "status": "unexpected_file",
        "error": None,
        "manifest": None,
        "matrix": None,
        "checksum_checked": False,
    }
    if not entry_path.is_dir():
        info["error"] = "cache entry is not a directory"
        return info
    if hidden:
        info["status"] = HIDDEN_STATUS
        info["error"] = "hidden entry (temporary/quarantined directory); not treated as a cache hit"
    manifest_path = entry_path / "manifest.json"
    if not manifest_path.is_file():
        if not hidden:
            info["status"] = "incomplete"
            info["error"] = "manifest.json is missing"
        return info
    manifest, parse_error = read_json_result(manifest_path)
    if parse_error is not None:
        if not hidden:
            info["status"] = "invalid"
            info["error"] = f"cannot parse manifest.json: {parse_error}"
        return info
    if not isinstance(manifest, dict):
        if not hidden:
            info["status"] = "invalid"
            info["error"] = "manifest.json must be a JSON object"
        return info

    info["manifest"] = manifest_summary(manifest)
    problems = []
    if manifest.get("cache_key") != name:
        problems.append("cache_key does not match directory name")
    # Compatibility shim: legacy read-only view accepted omitted kind; the
    # canonical cache reader/scan requires explicit rtrans_counts_cache.
    if manifest.get("kind") not in (None, "rtrans_counts_cache"):
        problems.append("unexpected manifest kind")
    if manifest.get("schema_version") != 1:
        problems.append("unsupported schema_version")
    if manifest.get("matrix_file") != "matrix.rds":
        problems.append("matrix_file is not matrix.rds")
    matrix_path = entry_path / "matrix.rds"
    matrix_exists = matrix_path.is_file()
    matrix_info = {
        "file": "matrix.rds",
        "exists": matrix_exists,
        "bytes": matrix_path.stat().st_size if matrix_exists else None,
        "algorithm": manifest.get("hash_algorithm"),
        "recorded_checksum": manifest.get("matrix_sha256"),
        "actual_checksum": None,
        "checksum_matches_manifest": None,
    }
    info["matrix"] = matrix_info
    if not matrix_exists:
        problems.append("matrix.rds is missing")
    if verify_checksum and matrix_exists:
        algo = manifest.get("hash_algorithm")
        info["checksum_checked"] = True
        if algo not in ("sha256", "md5"):
            problems.append(f"unsupported hash_algorithm: {algo!r}")
        else:
            check = verify_matrix_checksum(entry_path, manifest, algorithm=algo)
            if check["error"] is not None:
                problems.append(f"cannot verify matrix checksum: {check['error']}")
            else:
                matrix_info["actual_checksum"] = check["actual"]
                matrix_info["checksum_matches_manifest"] = bool(check["matches"])
                if not check["matches"]:
                    problems.append("matrix checksum does not match manifest")
    if problems:
        if hidden:
            info["error"] = f"{info['error']}; {'; '.join(problems)}"
        else:
            info["status"] = "invalid"
            info["error"] = "; ".join(problems)
    elif not hidden:
        info["status"] = "ok"
    return info


def scan_counts_cache(
    cache_dir,
    root,
    *,
    verify_checksum: bool = False,
    lock_stale_seconds: int = DEFAULT_LOCK_STALE_SECONDS,
) -> dict:
    """Legacy read-only cache listing view backed by ``rtrans_core.cache.scan_cache``."""
    cache_dir = Path(cache_dir)
    root = Path(root)
    exists = cache_dir.is_dir()
    entries: list[dict] = []
    error = None
    if exists:
        canonical = scan_cache(cache_dir, lock_stale_seconds=lock_stale_seconds)
        canonical_entries = {e["key"]: e for e in canonical.get("entries", [])}
        canonical_hidden = {h["name"]: h for h in canonical.get("hidden", [])}
        if canonical.get("error"):
            error = f"cannot list cache directory: {canonical['error']}"
        else:
            try:
                children = sorted(cache_dir.iterdir(), key=lambda p: p.name)
            except OSError as exc:
                children = []
                error = f"cannot list cache directory: {exc}"
            entries = [
                entry_info(
                    child,
                    root,
                    verify_checksum=verify_checksum,
                    canonical_entry=_canonical_entry(canonical_entries, child.name),
                    canonical_hidden=_canonical_hidden(canonical_hidden, child.name),
                )
                for child in children
            ]
    totals = {
        "entries": len(entries),
        "valid_entries": sum(1 for e in entries if e["status"] == "ok"),
        "invalid_entries": sum(
            1 for e in entries if e["status"] in ("invalid", "incomplete", "unexpected_file")
        ),
        "hidden_entries": sum(1 for e in entries if e["hidden"]),
        "bytes": sum(int(e.get("bytes") or 0) for e in entries),
    }
    return {
        "cache_dir": str(cache_dir),
        "cache_dir_display": display_path(cache_dir, root) or str(cache_dir),
        "exists": exists,
        "read_only": True,
        "error": error,
        "entries": entries,
        "totals": totals,
    }


def entry_info_from_cache(
    cache_dir, key: str, root, *, verify_checksum: bool = False
) -> dict | None:
    """Return legacy entry view for ``key`` or None when it does not exist."""
    cache_dir = Path(cache_dir)
    entry_path = cache_dir / key
    if not key or key in (".", "..") or "/" in key or "\\" in key or Path(key).name != key:
        return None
    if not entry_path.exists():
        return None
    canonical_entry = None
    canonical_hidden = None
    if entry_path.is_dir():
        canonical = scan_cache(cache_dir)
        canonical_entry = next((e for e in canonical.get("entries", []) if e["key"] == key), None)
        canonical_hidden = next((h for h in canonical.get("hidden", []) if h["name"] == key), None)
    return entry_info(
        entry_path,
        root,
        verify_checksum=verify_checksum,
        canonical_entry=canonical_entry,
        canonical_hidden=canonical_hidden,
    )
