"""Lifecycle management for the shared validated raw-counts cache (issue #35).

Cache entries live under ``<root>/resources/cache/counts/<cache_key>/`` (or an
explicit ``cache_dir``) with ``manifest.json`` and ``matrix.rds``.  Hidden
``.tmp-*``/``.invalid-*``/``.prune-*`` directories are never cache hits.
Readers create short-lived ``.in-use-<pid>-<token>`` markers while loading an
entry; ``prune_cache`` skips entries with an active (live pid or fresh) lock
marker and deletes selected entries atomically by renaming them to a hidden
``.prune-*`` directory before recursive removal (restoring on failure).

This module is pure Python/stdlib so listing, inspection, pruning and cache
footprint/hit-miss summaries work without R and can be shared by the CLI
(``bin/rtrans-cache.py``), ``rtrans_cli/cache.py`` (through
``cache_adapter.py``), ``run_manifest.py`` and tests.
"""

from __future__ import annotations

import json
import os
import secrets
import shutil
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from .hashing import hash_file

HIDDEN_PREFIXES = (".tmp-", ".invalid-", ".prune-")
LOCK_PREFIX = ".in-use-"
DEFAULT_LOCK_STALE_SECONDS = 600
DEFAULT_MIN_AGE_SECONDS = 300
# Keep in sync with count_cache.R COUNTS_CACHE_AUTO_SMALL_MAX_BYTES and the
# default counts.cache_auto_max_bytes schema default (issue #59).
DEFAULT_AUTO_SMALL_INPUT_BYTES = 1048576
DEFAULT_AUTO_SMALL_INPUT_FILES = 16


def default_cache_root(root) -> Path:
    return Path(root) / "resources" / "cache" / "counts"


def _iso(ts: float | None) -> str | None:
    if ts is None:
        return None
    return datetime.fromtimestamp(float(ts), tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _now_ts(now=None) -> float:
    if now is None:
        return time.time()
    if isinstance(now, (int, float)):
        return float(now)
    return float(now.timestamp())


def _pid_alive(pid: int) -> bool:
    if pid <= 0:
        return False
    try:
        if Path("/proc").is_dir():
            return Path(f"/proc/{pid}").exists()
        if os.name == "posix":
            os.kill(pid, 0)
            return True
        if os.name == "nt":  # pragma: no cover - Windows branch
            import ctypes

            PROCESS_QUERY_LIMITED_INFORMATION = 0x1000
            windll = getattr(ctypes, "windll", None)
            if windll is None:
                return True
            handle = windll.kernel32.OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, False, int(pid))
            if handle:
                windll.kernel32.CloseHandle(handle)
                return True
            return False
    except Exception:
        return True
    return True


def _parse_lock_pid(name: str) -> int | None:
    if not name.startswith(LOCK_PREFIX):
        return None
    rest = name[len(LOCK_PREFIX) :]
    head = rest.split("-", 1)[0]
    try:
        return int(head)
    except ValueError:
        return None


def _entry_lock_state(
    entry: Path, now_ts: float, lock_stale_seconds: int
) -> tuple[bool, list[str]]:
    markers = []
    try:
        children = sorted(entry.iterdir(), key=lambda p: p.name)
    except OSError:
        return False, []
    active = False
    for child in children:
        if not child.name.startswith(LOCK_PREFIX):
            continue
        markers.append(child.name)
        try:
            age = now_ts - child.stat().st_mtime
        except OSError:
            continue
        pid = _parse_lock_pid(child.name)
        if pid is not None and _pid_alive(pid):
            active = True
        elif age <= float(lock_stale_seconds):
            active = True
    return active, markers


def _scan_entry(entry: Path, now_ts: float, lock_stale_seconds: int) -> dict:
    key = entry.name
    files: list[str] = []
    total_bytes = 0
    latest_mtime: float | None = None
    for child in sorted(entry.rglob("*"), key=lambda p: str(p)):
        if child.is_dir():
            continue
        files.append(child.relative_to(entry).as_posix())
        try:
            st = child.stat()
        except OSError:
            continue
        total_bytes += int(st.st_size)
        if child.name.startswith(LOCK_PREFIX):
            continue
        if latest_mtime is None or st.st_mtime > latest_mtime:
            latest_mtime = st.st_mtime
    in_use, lock_markers = _entry_lock_state(entry, now_ts, lock_stale_seconds)
    manifest_path = entry / "manifest.json"
    matrix_path = entry / "matrix.rds"
    info: dict = {
        "key": key,
        "path": str(entry),
        "status": "valid",
        "valid": False,
        "bytes": int(total_bytes),
        "files": files,
        "locked_files": [f for f in files if Path(f).name.startswith(LOCK_PREFIX)],
        "in_use": in_use,
        "lock_markers": lock_markers,
        "mtime": _iso(latest_mtime),
        "mtime_ts": latest_mtime,
        "created": None,
        "n_genes": None,
        "n_samples": None,
        "input_files": None,
        "input_bytes": None,
        "cache_bytes_reported": None,
        "hash_algorithm": None,
        "fractional_policy": None,
        "schema_version": None,
        "reader_version": None,
        "matrix_sha256": None,
        "samples": None,
        "counts_config": None,
        "manifest_error": None,
    }
    if not manifest_path.is_file() or not matrix_path.is_file():
        missing = [
            name
            for name, p in (("manifest.json", manifest_path), ("matrix.rds", matrix_path))
            if not p.is_file()
        ]
        info["status"] = "incomplete"
        info["manifest_error"] = f"missing {', '.join(missing)}"
        return info
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:
        info["status"] = "invalid"
        info["manifest_error"] = f"cannot parse manifest.json: {exc}"
        return info
    if not isinstance(manifest, dict):
        info["status"] = "invalid"
        info["manifest_error"] = "manifest.json is not a JSON object"
        return info
    info["created"] = manifest.get("created")
    info["n_genes"] = manifest.get("n_genes")
    info["n_samples"] = manifest.get("n_samples")
    info["input_files"] = manifest.get("input_files")
    info["input_bytes"] = manifest.get("input_bytes")
    info["cache_bytes_reported"] = manifest.get("cache_bytes")
    info["hash_algorithm"] = manifest.get("hash_algorithm")
    info["fractional_policy"] = manifest.get("fractional_policy")
    info["schema_version"] = manifest.get("schema_version")
    info["reader_version"] = manifest.get("reader_version")
    info["matrix_sha256"] = manifest.get("matrix_sha256")
    samples = manifest.get("samples")
    if isinstance(samples, list):
        info["samples"] = [str(s) for s in samples]
    fingerprint = manifest.get("fingerprint")
    if isinstance(fingerprint, dict) and isinstance(fingerprint.get("counts_config"), dict):
        info["counts_config"] = fingerprint["counts_config"]
    if manifest.get("kind") != "rtrans_counts_cache":
        info["status"] = "invalid"
        info["manifest_error"] = "manifest kind is not rtrans_counts_cache"
        return info
    if str(manifest.get("cache_key")) != key:
        info["status"] = "invalid"
        info["manifest_error"] = "manifest cache_key does not match directory name"
        return info
    if manifest.get("schema_version") not in (None, 1):
        info["status"] = "invalid"
        info["manifest_error"] = "unsupported schema_version"
        return info
    if manifest.get("matrix_file", "matrix.rds") != "matrix.rds":
        info["status"] = "invalid"
        info["manifest_error"] = "manifest matrix_file is not matrix.rds"
        return info
    info["valid"] = True
    return info


def scan_cache(
    cache_root,
    *,
    now=None,
    lock_stale_seconds: int = DEFAULT_LOCK_STALE_SECONDS,
) -> dict:
    """List cache entries and hidden staging directories with sizes/statuses."""
    root = Path(cache_root)
    now_ts = _now_ts(now)
    result: dict[str, Any] = {
        "schema_version": 1,
        "cache_root": str(root),
        "exists": root.is_dir(),
        "entries": [],
        "hidden": [],
        "entry_count": 0,
        "valid_count": 0,
        "invalid_count": 0,
        "in_use_count": 0,
        "total_bytes": 0,
        "hidden_count": 0,
        "orphan_bytes": 0,
    }
    if not root.is_dir():
        return result
    try:
        children = sorted(root.iterdir(), key=lambda p: p.name)
    except OSError as exc:
        result["error"] = str(exc)
        return result
    for child in children:
        if child.is_dir() and child.name.startswith(HIDDEN_PREFIXES):
            size = 0
            for p in child.rglob("*"):
                if p.is_file():
                    try:
                        size += p.stat().st_size
                    except OSError:
                        pass
            try:
                mtime = child.stat().st_mtime
            except OSError:
                mtime = None
            result["hidden"].append(
                {
                    "name": child.name,
                    "path": str(child),
                    "bytes": int(size),
                    "mtime": _iso(mtime),
                    "mtime_ts": mtime,
                }
            )
            result["orphan_bytes"] += int(size)
            continue
        if child.is_dir():
            entry = _scan_entry(child, now_ts, lock_stale_seconds)
            result["entries"].append(entry)
            result["total_bytes"] += int(entry["bytes"])
            if entry["valid"]:
                result["valid_count"] += 1
            else:
                result["invalid_count"] += 1
            if entry["in_use"]:
                result["in_use_count"] += 1
    result["entry_count"] = len(result["entries"])
    result["hidden_count"] = len(result["hidden"])
    return result


def verify_matrix_checksum(entry_path, manifest: dict, *, algorithm: str | None = None) -> dict:
    """Verify ``matrix.rds`` against the manifest checksum.

    Supports manifest ``hash_algorithm`` sha256 (default when omitted) and md5.
    Returns explicit ``matches``/``error`` fields; never raises on IO errors.
    """
    entry_path = Path(entry_path)
    algo = algorithm if algorithm is not None else manifest.get("hash_algorithm")
    if algo is None:
        algo = "sha256"
    expected = manifest.get("matrix_sha256")
    out: dict[str, Any] = {
        "algorithm": algo,
        "expected": expected,
        "actual": None,
        "matches": False,
        "error": None,
    }
    if algo not in ("sha256", "md5"):
        out["error"] = f"unsupported hash_algorithm: {algo!r}"
        return out
    try:
        actual = hash_file(entry_path / "matrix.rds", algo)
    except Exception as exc:
        out["error"] = str(exc)
        return out
    out["actual"] = actual
    out["matches"] = bool(expected) and actual == expected
    return out


def inspect_cache_entry(cache_root, key: str, *, verify: bool = True) -> dict | None:
    """Return entry metadata for one key, optionally verifying matrix checksum."""
    root = Path(cache_root)
    key = str(key)
    entry_path = root / key
    if not key or "/" in key or "\\" in key or key in (".", "..") or not entry_path.is_dir():
        return None
    entry = _scan_entry(entry_path, _now_ts(None), DEFAULT_LOCK_STALE_SECONDS)
    manifest = None
    manifest_path = entry_path / "manifest.json"
    if manifest_path.is_file():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except Exception:
            manifest = None
    entry["manifest"] = manifest
    entry["checksum_ok"] = None
    if verify and entry.get("valid") and manifest:
        check = verify_matrix_checksum(entry_path, manifest)
        entry["checksum_algorithm"] = check["algorithm"]
        entry["checksum_actual"] = check["actual"]
        if check["algorithm"] == "sha256" and check["actual"] is not None:
            entry["checksum_sha256"] = check["actual"]
        entry["checksum_ok"] = bool(check["matches"]) if check["error"] is None else False
        if check["error"]:
            entry["checksum_error"] = check["error"]
    return entry


def _safe_age(entry: dict, now_ts: float) -> float:
    mtime = entry.get("mtime_ts")
    if mtime is None:
        return 0.0
    return max(0.0, now_ts - float(mtime))


def prune_cache(
    cache_root,
    *,
    ttl_days: float | None = None,
    max_bytes: int | None = None,
    max_entries: int | None = None,
    dry_run: bool = True,
    now=None,
    min_age_seconds: int = DEFAULT_MIN_AGE_SECONDS,
    lock_stale_seconds: int = DEFAULT_LOCK_STALE_SECONDS,
    clean_orphans: bool = True,
    remove_invalid: bool = True,
) -> dict:
    """Apply TTL/size/entry LRU policies and remove invalid/staging entries.

    Policy precedence: invalid/incomplete entries (when ``remove_invalid``),
    then TTL, then max_entries, then max_bytes.  Entries with active lock
    markers are never deleted.  ``dry_run=True`` reports the planned actions
    without touching the filesystem.  Actual deletions are atomic directory
    renames to hidden ``.prune-*`` paths before recursive removal.
    """
    if ttl_days is None and max_bytes is None and max_entries is None:
        raise ValueError("prune requires at least one policy: ttl_days, max_bytes, max_entries")
    if ttl_days is not None and float(ttl_days) <= 0:
        raise ValueError("ttl_days must be > 0")
    if max_bytes is not None and int(max_bytes) < 0:
        raise ValueError("max_bytes must be >= 0")
    if max_entries is not None and int(max_entries) < 0:
        raise ValueError("max_entries must be >= 0")
    now_ts = _now_ts(now)
    scan = scan_cache(cache_root, now=now_ts, lock_stale_seconds=lock_stale_seconds)
    root = Path(cache_root)
    entries = sorted(scan["entries"], key=lambda e: (e.get("mtime_ts") or 0.0, e["key"]))
    remove_reasons: dict[str, str] = {}
    skipped_in_use: list[dict] = []
    for entry in entries:
        if entry["in_use"]:
            skipped_in_use.append(
                {
                    "key": entry["key"],
                    "bytes": entry["bytes"],
                    "lock_markers": entry["lock_markers"],
                    "reason": "in_use",
                }
            )
            continue
        if not entry["valid"] and remove_invalid:
            remove_reasons[entry["key"]] = "invalid"
    if ttl_days is not None:
        ttl_seconds = float(ttl_days) * 86400.0
        for entry in entries:
            key = entry["key"]
            if key in remove_reasons or entry["in_use"]:
                continue
            if _safe_age(entry, now_ts) > ttl_seconds:
                remove_reasons[key] = "ttl"
    if max_entries is not None:
        remaining = [e for e in entries if e["key"] not in remove_reasons and not e["in_use"]]
        protected = [e for e in entries if e["in_use"] and e["key"] not in remove_reasons]
        total_kept = len(remaining) + len(protected)
        for entry in remaining:
            if total_kept <= int(max_entries):
                break
            remove_reasons[entry["key"]] = "max_entries"
            total_kept -= 1
    if max_bytes is not None:

        def kept_bytes() -> int:
            return sum(int(e["bytes"]) for e in entries if e["key"] not in remove_reasons)

        for entry in entries:
            if kept_bytes() <= int(max_bytes):
                break
            if entry["key"] in remove_reasons or entry["in_use"]:
                continue
            if _safe_age(entry, now_ts) < float(min_age_seconds):
                continue
            remove_reasons[entry["key"]] = "max_bytes"
    # max_bytes should also evict fresh entries if still over budget and no protected
    if max_bytes is not None:
        for entry in entries:
            if sum(int(e["bytes"]) for e in entries if e["key"] not in remove_reasons) <= int(
                max_bytes
            ):
                break
            if entry["key"] in remove_reasons or entry["in_use"]:
                continue
            remove_reasons[entry["key"]] = "max_bytes"

    entry_by_key = {e["key"]: e for e in entries}
    removed: list[dict] = []
    errors: list[str] = []
    orphans_to_clean = []
    for hidden in scan["hidden"]:
        mtime = hidden.get("mtime_ts")
        if not clean_orphans or mtime is None:
            continue
        if now_ts - float(mtime) >= float(min_age_seconds):
            orphans_to_clean.append(hidden)

    for key, reason in sorted(remove_reasons.items(), key=lambda kv: (kv[1], kv[0])):
        entry = entry_by_key[key]
        record = {
            "key": key,
            "reason": reason,
            "status": entry["status"],
            "bytes": entry["bytes"],
            "path": entry["path"],
            "removed": False,
        }
        if dry_run:
            record["removed"] = False
            record["planned"] = True
            removed.append(record)
            continue
        src = root / key
        if not src.exists():
            record["removed"] = True
            record["note"] = "already absent"
            removed.append(record)
            continue
        tmp = root / f".prune-{key}-{os.getpid()}-{secrets.token_hex(4)}"
        try:
            os.replace(src, tmp)
        except OSError as exc:
            record["error"] = f"atomic rename failed: {exc}"
            errors.append(f"{key}: {record['error']}")
            removed.append(record)
            continue
        try:
            shutil.rmtree(tmp)
        except OSError as exc:
            restore_error = None
            try:
                os.replace(tmp, src)
            except OSError as restore_exc:  # pragma: no cover - defensive
                restore_error = str(restore_exc)
            record["error"] = f"delete failed: {exc}" + (
                f"; restore failed: {restore_error}" if restore_error else "; restored"
            )
            errors.append(f"{key}: {record['error']}")
        else:
            record["removed"] = True
        removed.append(record)

    orphans_removed: list[dict] = []
    for hidden in orphans_to_clean:
        item = {"name": hidden["name"], "bytes": hidden["bytes"], "removed": False}
        if dry_run:
            item["planned"] = True
            orphans_removed.append(item)
            continue
        path = root / hidden["name"]
        try:
            if path.is_dir():
                shutil.rmtree(path)
            else:
                path.unlink()
            item["removed"] = True
        except OSError as exc:
            item["error"] = str(exc)
            errors.append(f"{hidden['name']}: {exc}")
        orphans_removed.append(item)

    removed_bytes = sum(int(r["bytes"]) for r in removed if r.get("planned") or r.get("removed"))
    orphan_bytes = sum(
        int(o["bytes"]) for o in orphans_removed if o.get("planned") or o.get("removed")
    )
    bytes_before = int(scan["total_bytes"]) + int(scan["orphan_bytes"])
    bytes_after = max(0, bytes_before - removed_bytes - orphan_bytes)
    protected_bytes = sum(int(e["bytes"]) for e in entries if e["in_use"])
    target_met = True
    remaining_after = [e for e in entries if e["key"] not in remove_reasons]
    if max_entries is not None and len(remaining_after) > int(max_entries):
        target_met = False
    if max_bytes is not None:
        remaining_bytes = sum(int(e["bytes"]) for e in remaining_after)
        if remaining_bytes > int(max_bytes):
            target_met = False
    status = "ok"
    if errors:
        status = "partial" if any(r.get("removed") for r in removed) else "error"
    if not remove_reasons and not orphans_removed:
        status = "ok"
    return {
        "schema_version": 1,
        "kind": "rtrans_counts_cache_prune",
        "cache_root": str(root),
        "dry_run": bool(dry_run),
        "policy": {
            "ttl_days": ttl_days,
            "max_bytes": max_bytes,
            "max_entries": max_entries,
            "remove_invalid": bool(remove_invalid),
            "clean_orphans": bool(clean_orphans),
            "min_age_seconds": int(min_age_seconds),
            "lock_stale_seconds": int(lock_stale_seconds),
        },
        "scanned_entries": len(entries),
        "valid_entries": int(scan["valid_count"]),
        "invalid_entries": int(scan["invalid_count"]),
        "in_use_entries": int(scan["in_use_count"]),
        "skipped_in_use": skipped_in_use,
        "removed": removed,
        "removed_count": len(removed),
        "removed_bytes": int(removed_bytes),
        "orphans_removed": orphans_removed,
        "orphans_removed_count": len(orphans_removed),
        "orphans_removed_bytes": int(orphan_bytes),
        "bytes_before": bytes_before,
        "bytes_after_estimated": bytes_after,
        "protected_bytes": int(protected_bytes),
        "target_met": bool(target_met),
        "status": status,
        "errors": errors,
    }


def summarize_cache_usage(
    cache_infos,
    *,
    cache_root=None,
    now=None,
) -> dict:
    """Aggregate cache statuses from step manifests and cache-store footprint."""
    infos = [i for i in (cache_infos or []) if isinstance(i, dict)]
    statuses = {"hit": 0, "miss": 0, "fallback": 0, "disabled": 0, "bypassed": 0, "other": 0}
    published_entries = 0
    input_bytes_total = 0
    input_bytes_avoided = 0
    cache_bytes_reported = 0
    for info in infos:
        status = str(info.get("status") or "other")
        if status in statuses:
            statuses[status] += 1
        else:
            statuses["other"] += 1
        if info.get("published") is True:
            published_entries += 1
        input_bytes = info.get("input_bytes")
        if isinstance(input_bytes, (int, float)) and not isinstance(input_bytes, bool):
            input_bytes_total += int(input_bytes)
            if status == "hit":
                input_bytes_avoided += int(input_bytes)
        cache_bytes = info.get("cache_bytes")
        if isinstance(cache_bytes, (int, float)) and not isinstance(cache_bytes, bool):
            cache_bytes_reported += int(cache_bytes)
    footprint = {
        "exists": False,
        "entry_count": 0,
        "valid_count": 0,
        "invalid_count": 0,
        "in_use_count": 0,
        "total_bytes": 0,
        "orphan_count": 0,
        "orphan_bytes": 0,
    }
    if cache_root is not None:
        scan = scan_cache(cache_root, now=now)
        footprint = {
            "exists": bool(scan.get("exists")),
            "entry_count": int(scan.get("entry_count", 0)),
            "valid_count": int(scan.get("valid_count", 0)),
            "invalid_count": int(scan.get("invalid_count", 0)),
            "in_use_count": int(scan.get("in_use_count", 0)),
            "total_bytes": int(scan.get("total_bytes", 0)),
            "orphan_count": int(scan.get("hidden_count", 0)),
            "orphan_bytes": int(scan.get("orphan_bytes", 0)),
        }
    return {
        "schema_version": 1,
        "kind": "rtrans_counts_cache_summary",
        "reads": len(infos),
        "hits": statuses["hit"],
        "misses": statuses["miss"],
        "fallbacks": statuses["fallback"],
        "disabled": statuses["disabled"],
        "bypassed": statuses["bypassed"],
        "other": statuses["other"],
        "published_entries": published_entries,
        "input_bytes_total": input_bytes_total,
        "input_bytes_avoided_by_hits": input_bytes_avoided,
        "cache_bytes_reported": cache_bytes_reported,
        "footprint": footprint,
    }
