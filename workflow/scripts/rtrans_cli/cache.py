"""``rtrans cache`` command: read-only counts-cache views and prune (#35/#57).

Data access and validation delegate to :mod:`rtrans_core.cache` through the
shared adapter in :mod:`rtrans_core.cache_adapter`.  This module only formats
the CLI output and maps CLI flags.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from rtrans_core.cache import (
    DEFAULT_LOCK_STALE_SECONDS,
    DEFAULT_MIN_AGE_SECONDS,
    prune_cache,
)
from rtrans_core.cache_adapter import (
    entry_info,
    entry_info_from_cache,
    manifest_summary,
    max_bytes_from_mb,
    resolve_counts_cache_dir,
    scan_counts_cache,
)

from .common import EXIT_ERROR, EXIT_OK, _ArgumentParser, _emit_error, _json_print, _REPO_ROOT

# Backward-compatible private aliases (tests/characterization import these).
_scan_cache = scan_counts_cache
_cache_entry_info = entry_info
_cache_manifest_summary = manifest_summary
_counts_cache_dir = resolve_counts_cache_dir


def _cache_output_payload(command: str, root: Path, scan: dict) -> dict:
    return {
        "ok": scan.get("error") is None,
        "command": command,
        "root": str(root),
        "cache_dir": scan["cache_dir"],
        "cache_dir_display": scan["cache_dir_display"],
        "exists": scan["exists"],
        "read_only": True,
        "totals": scan["totals"],
        "entries": scan["entries"],
        "error": scan.get("error"),
        "note": (
            "Read-only inspection. List/info never modify the cache; lifecycle "
            "cleanup is available separately via 'rtrans cache prune'."
        ),
    }


def _print_cache_list(payload: dict) -> None:
    state = "found" if payload["exists"] else "not found"
    print(f"Counts cache: {payload['cache_dir']} ({state})")
    totals = payload["totals"]
    print(
        f"Entries: {totals['entries']} (ok {totals['valid_entries']}, "
        f"invalid/incomplete {totals['invalid_entries']}, hidden {totals['hidden_entries']}); "
        f"bytes={totals['bytes']}"
    )
    if payload.get("error"):
        print(f"error: {payload['error']}", file=sys.stderr)
    entries = payload["entries"]
    if entries:
        width = max([len("cache_key")] + [len(e["cache_key"]) for e in entries])
        print(
            f"{'cache_key':<{width}}  {'status':<13} {'samples':>7} {'genes':>7} "
            f"{'bytes':>10}  created"
        )
        for entry in entries:
            manifest = entry.get("manifest") or {}
            n_samples = manifest.get("n_samples")
            n_genes = manifest.get("n_genes")
            print(
                f"{entry['cache_key']:<{width}}  {entry['status']:<13} "
                f"{str(n_samples if n_samples is not None else '-'):>7} "
                f"{str(n_genes if n_genes is not None else '-'):>7} "
                f"{entry['bytes']:>10}  {manifest.get('created') or '-'}"
            )
    print(
        "Read-only: list shows manifest metadata without hashing matrix.rds; "
        "use 'rtrans cache info CACHE_KEY' to verify matrix checksum, or "
        "'rtrans cache prune ...' for explicit cleanup."
    )


def _cmd_cache_list(args) -> int:
    root = Path(args.root).resolve() if args.root else _REPO_ROOT
    cache_dir = resolve_counts_cache_dir(root, args.cache_dir)
    scan = scan_counts_cache(cache_dir, root, verify_checksum=False)
    payload = _cache_output_payload("cache list", root, scan)
    if args.json:
        _json_print(payload)
    else:
        _print_cache_list(payload)
    return EXIT_OK if payload["ok"] else EXIT_ERROR


def _print_cache_info(payload: dict) -> None:
    entry = payload["entry"]
    print(f"Cache key: {entry['cache_key']}")
    print(f"Path: {entry['path']}")
    print(f"Status: {entry['status']}")
    if entry.get("error"):
        print(f"Reason: {entry['error']}")
    print(f"Bytes: {entry['bytes']}")
    manifest = entry.get("manifest")
    if manifest:
        print(f"Schema: v{manifest.get('schema_version')} ({manifest.get('kind')})")
        print(f"Created: {manifest.get('created')}")
        print(f"Hash algorithm: {manifest.get('hash_algorithm')}")
        print(f"Reader version: {manifest.get('reader_version')}")
        print(f"Dimensions: {manifest.get('n_samples')} samples x {manifest.get('n_genes')} genes")
        if manifest.get("counts_config"):
            print(f"Counts config: {manifest['counts_config']}")
        print(f"Fractional policy: {manifest.get('fractional_policy')}")
        print(f"Input files: {manifest.get('input_files')} ({manifest.get('input_bytes')} bytes)")
        samples = manifest.get("samples")
        if samples:
            print(f"Samples: {', '.join(samples)}")
    matrix = entry.get("matrix")
    if matrix:
        print(f"Matrix: {matrix['file']} exists={matrix['exists']} bytes={matrix.get('bytes')}")
        if entry.get("checksum_checked"):
            print(
                f"Checksum ({matrix.get('algorithm')}): "
                f"matches_manifest={matrix.get('checksum_matches_manifest')}"
            )
    print(
        "Read-only inspection; cleanup is explicit via 'rtrans cache prune' (dry-run by default)."
    )


def _cmd_cache_info(args) -> int:
    root = Path(args.root).resolve() if args.root else _REPO_ROOT
    cache_dir = resolve_counts_cache_dir(root, args.cache_dir)
    key = str(args.key)
    if not key or key in (".", "..") or "/" in key or "\\" in key or Path(key).name != key:
        return _emit_error(
            f"invalid cache key (expected a single directory name): {key!r}",
            command="cache info",
            as_json=args.json,
        )
    if not cache_dir.is_dir():
        return _emit_error(
            f"cache directory not found: {cache_dir}",
            command="cache info",
            as_json=args.json,
        )
    info = entry_info_from_cache(
        cache_dir, key, root, verify_checksum=not getattr(args, "no_verify", False)
    )
    if info is None:
        return _emit_error(
            f"cache entry not found: {key} in {cache_dir}",
            command="cache info",
            as_json=args.json,
        )
    payload = {
        "ok": True,
        "command": "cache info",
        "root": str(root),
        "cache_dir": str(cache_dir),
        "entry": info,
        "read_only": True,
        "note": (
            "Read-only inspection. Use 'rtrans cache prune' for explicit "
            "TTL/size/entry cleanup (dry-run by default)."
        ),
    }
    if args.json:
        _json_print(payload)
    else:
        _print_cache_info(payload)
    return EXIT_OK


def _print_cache_prune(result: dict, dry_run: bool) -> None:
    mode = "DRY-RUN (use --apply to delete)" if dry_run else "APPLIED"
    print(f"prune {result['cache_root']} [{mode}] status={result['status']}")
    print(
        f"scanned={result['scanned_entries']} valid={result['valid_entries']} "
        f"invalid={result['invalid_entries']} in_use={result['in_use_entries']}"
    )
    print(
        f"bytes_before={result['bytes_before']} removed={result['removed_bytes']} "
        f"orphans_removed={result['orphans_removed_bytes']} "
        f"bytes_after_estimated={result['bytes_after_estimated']}"
    )
    for item in result["removed"]:
        outcome = (
            "planned" if item.get("planned") else ("removed" if item.get("removed") else "failed")
        )
        if item.get("error"):
            outcome += f" ({item['error']})"
        print(f"{item['key']}\t{item['reason']}\t{item['bytes']}\t{outcome}")
    for item in result["skipped_in_use"]:
        print(f"skipped in-use: {item['key']} bytes={item['bytes']} markers={item['lock_markers']}")
    if result["orphans_removed"]:
        print(f"hidden staging dirs cleaned: {result['orphans_removed_count']}")
    if not result["target_met"]:
        print(
            "warning: target footprint not met (protected in-use entries or fresh entries)",
            file=sys.stderr,
        )
    for err in result["errors"]:
        print(f"error: {err}", file=sys.stderr)


def _cmd_cache_prune(args) -> int:
    root = Path(args.root).resolve() if args.root else _REPO_ROOT
    cache_dir = resolve_counts_cache_dir(root, args.cache_dir)
    max_bytes = args.max_bytes
    if args.max_mb is not None:
        max_bytes = max_bytes_from_mb(args.max_mb)
    dry_run = not args.apply
    try:
        result = prune_cache(
            cache_dir,
            ttl_days=args.ttl_days,
            max_bytes=max_bytes,
            max_entries=args.max_entries,
            dry_run=dry_run,
            min_age_seconds=args.min_age_seconds,
            lock_stale_seconds=args.lock_stale_seconds,
            clean_orphans=args.clean_orphans,
            remove_invalid=args.remove_invalid,
        )
    except ValueError as exc:
        if args.json:
            print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False))
        else:
            print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.json:
        _json_print(result)
    else:
        _print_cache_prune(result, dry_run)
    return EXIT_ERROR if result["status"] == "error" else EXIT_OK


def _add_cache_common_arguments(ap) -> None:
    ap.add_argument(
        "--root",
        default=None,
        metavar="DIR",
        help="Project root for default cache dir "
        "(default: repository root; cache at resources/cache/counts)",
    )
    ap.add_argument(
        "--cache-dir",
        default=None,
        metavar="DIR",
        help="Explicit counts cache directory (overrides RTRANS_COUNTS_CACHE_DIR)",
    )
    ap.add_argument("--json", action="store_true", help="Print machine-readable JSON")


def _add_cache_prune_arguments(ap) -> None:
    ap.add_argument("--ttl-days", type=float, default=None, help="remove entries older than N days")
    ap.add_argument("--max-bytes", type=int, default=None, help="keep total valid entry bytes <= N")
    ap.add_argument(
        "--max-mb", type=float, default=None, help="keep total valid entry bytes <= N MiB"
    )
    ap.add_argument("--max-entries", type=int, default=None, help="keep at most N entries")
    group = ap.add_mutually_exclusive_group()
    group.add_argument(
        "--dry-run",
        dest="apply",
        action="store_false",
        help="report planned deletions without changing files (default)",
    )
    group.add_argument(
        "--apply", dest="apply", action="store_true", help="perform atomic deletions"
    )
    ap.set_defaults(apply=False)
    ap.add_argument(
        "--remove-invalid",
        dest="remove_invalid",
        action="store_true",
        default=True,
        help="remove invalid/incomplete entries (default)",
    )
    ap.add_argument(
        "--no-remove-invalid",
        dest="remove_invalid",
        action="store_false",
        help="keep invalid/incomplete entries",
    )
    ap.add_argument(
        "--clean-orphans",
        dest="clean_orphans",
        action="store_true",
        default=True,
        help="remove old hidden .tmp-*/.invalid-*/.prune-* staging dirs (default)",
    )
    ap.add_argument(
        "--no-clean-orphans",
        dest="clean_orphans",
        action="store_false",
        help="leave hidden staging directories untouched",
    )
    ap.add_argument(
        "--min-age-seconds",
        type=int,
        default=DEFAULT_MIN_AGE_SECONDS,
        help="protect staging dirs/fresh entries younger than N seconds",
    )
    ap.add_argument(
        "--lock-stale-seconds",
        type=int,
        default=DEFAULT_LOCK_STALE_SECONDS,
        help="treat lock markers without a live pid as active if younger than N seconds",
    )


def _build_cache_parser() -> _ArgumentParser:
    ap = _ArgumentParser(
        prog="rtrans cache",
        description=(
            "Inspection and explicit lifecycle management of the validated "
            "raw-counts cache (resources/cache/counts). Actions: list, info, prune. "
            "list/info are read-only; prune is dry-run unless --apply is passed."
        ),
    )
    sub = ap.add_subparsers(dest="action", metavar="ACTION")
    p_list = sub.add_parser(
        "list",
        help="List cache entries with manifest metadata (read-only)",
        description="List cache entries under the counts cache directory (read-only).",
    )
    _add_cache_common_arguments(p_list)
    p_list.set_defaults(handler=_cmd_cache_list)
    p_info = sub.add_parser(
        "info",
        help="Show one cache entry with checksum verification (read-only)",
        description=(
            "Show metadata for one cache entry and verify the recorded matrix "
            "checksum against matrix.rds (read-only)."
        ),
    )
    _add_cache_common_arguments(p_info)
    p_info.add_argument(
        "key",
        metavar="CACHE_KEY",
        help="Cache entry key (directory name under the counts cache)",
    )
    p_info.add_argument(
        "--no-verify",
        action="store_true",
        help="skip matrix.rds checksum verification",
    )
    p_info.set_defaults(handler=_cmd_cache_info)
    p_prune = sub.add_parser(
        "prune",
        help="Apply TTL/size/entry LRU cleanup (dry-run by default)",
        description="Explicit cache cleanup; dry-run unless --apply is passed.",
    )
    _add_cache_common_arguments(p_prune)
    _add_cache_prune_arguments(p_prune)
    p_prune.set_defaults(handler=_cmd_cache_prune)
    return ap


def cmd_cache(argv) -> int:
    parser = _build_cache_parser()
    args = parser.parse_args(argv)
    handler = getattr(args, "handler", None)
    if handler is None:
        parser.print_help(sys.stderr)
        return EXIT_ERROR
    return handler(args)
