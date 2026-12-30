#!/usr/bin/env python3
"""Inspect and prune the shared validated raw-counts cache (issue #35).

Usage:
  python bin/rtrans-cache.py [--root ROOT] [--cache-dir PATH] [--json] list
  python bin/rtrans-cache.py [--root ROOT] [--cache-dir PATH] [--json] info KEY [--no-verify]
  python bin/rtrans-cache.py [--root ROOT] [--cache-dir PATH] [--json] prune \
      [--ttl-days N] [--max-bytes N] [--max-mb N] [--max-entries N] \
      [--dry-run | --apply] [--no-remove-invalid] \
      [--clean-orphans | --no-clean-orphans] [--min-age-seconds N]

`prune` is dry-run by default; pass `--apply` to perform atomic deletions.
Hidden `.tmp-*`/`.invalid-*`/`.prune-*` directories are never cache entries.
Entries with active `.in-use-<pid>-*` reader markers are skipped by prune.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from rtrans_core.cache import (  # noqa: E402
    DEFAULT_LOCK_STALE_SECONDS,
    DEFAULT_MIN_AGE_SECONDS,
    inspect_cache_entry,
    prune_cache,
    scan_cache,
)
from rtrans_core.cache_adapter import (  # noqa: E402
    max_bytes_from_mb,
    resolve_counts_cache_dir,
)


def _resolve_root(value) -> Path:
    if value is None:
        return ROOT
    return Path(value).resolve()


def _cache_root(args) -> Path:
    return resolve_counts_cache_dir(_resolve_root(args.root), args.cache_dir, env={})


def _human_bytes(value) -> str:
    n = float(value or 0)
    for unit in ("B", "KB", "MB", "GB"):
        if abs(n) < 1024 or unit == "GB":
            return f"{n:.1f} {unit}" if unit != "B" else f"{int(n)} B"
        n /= 1024.0
    return f"{n:.1f} GB"


def cmd_list(args) -> int:
    cache_root = _cache_root(args)
    result = scan_cache(cache_root, lock_stale_seconds=args.lock_stale_seconds)
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2, default=str))
    else:
        print(f"cache root: {result['cache_root']} (exists={result['exists']})")
        print(
            f"entries={result['entry_count']} valid={result['valid_count']} "
            f"invalid={result['invalid_count']} in_use={result['in_use_count']} "
            f"bytes={result['total_bytes']} ({_human_bytes(result['total_bytes'])}) "
            f"orphans={result['hidden_count']} orphan_bytes={result['orphan_bytes']}"
        )
        if result["entries"]:
            print("key\tstatus\tbytes\tmtime\tn_genes\tn_samples\tin_use")
            for entry in result["entries"]:
                print(
                    f"{entry['key']}\t{entry['status']}\t{entry['bytes']}\t"
                    f"{entry['mtime'] or ''}\t{entry['n_genes']}\t"
                    f"{entry['n_samples']}\t{str(entry['in_use']).lower()}"
                )
        if result["hidden"]:
            print("hidden:")
            for hidden in result["hidden"]:
                print(f"  {hidden['name']}\t{hidden['bytes']}\t{hidden['mtime']}")
    return 0


def cmd_info(args) -> int:
    cache_root = _cache_root(args)
    entry = inspect_cache_entry(cache_root, args.key, verify=not args.no_verify)
    if entry is None:
        if args.json:
            print(json.dumps({"ok": False, "error": f"cache entry not found: {args.key}"}))
        else:
            print(f"error: cache entry not found: {args.key}", file=sys.stderr)
        return 1
    payload = {"ok": True, "cache_root": str(cache_root), "entry": entry}
    if args.json:
        print(json.dumps(payload, ensure_ascii=False, indent=2, default=str))
    else:
        print(f"key: {entry['key']}")
        print(f"path: {entry['path']}")
        print(f"status: {entry['status']} valid={entry['valid']}")
        print(f"bytes: {entry['bytes']} ({_human_bytes(entry['bytes'])})")
        print(f"mtime: {entry['mtime']} created: {entry['created']}")
        print(f"n_genes: {entry['n_genes']} n_samples: {entry['n_samples']}")
        print(f"input_files: {entry['input_files']} input_bytes: {entry['input_bytes']}")
        print(
            f"hash_algorithm: {entry['hash_algorithm']} fractional_policy: {entry['fractional_policy']}"
        )
        print(f"in_use: {entry['in_use']} lock_markers={entry['lock_markers']}")
        if entry.get("checksum_ok") is not None:
            print(f"matrix_checksum_ok: {entry['checksum_ok']}")
        if entry.get("manifest_error"):
            print(f"error: {entry['manifest_error']}")
    return 0


def cmd_prune(args) -> int:
    max_bytes = args.max_bytes
    if args.max_mb is not None:
        max_bytes = max_bytes_from_mb(args.max_mb)
    cache_root = _cache_root(args)
    dry_run = not args.apply
    try:
        result = prune_cache(
            cache_root,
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
            print(json.dumps({"ok": False, "error": str(exc)}))
        else:
            print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2, default=str))
    else:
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
        if result["removed"]:
            print("key\treason\tbytes\tresult")
            for item in result["removed"]:
                outcome = (
                    "planned"
                    if item.get("planned")
                    else ("removed" if item.get("removed") else "failed")
                )
                if item.get("error"):
                    outcome += f" ({item['error']})"
                print(f"{item['key']}\t{item['reason']}\t{item['bytes']}\t{outcome}")
        if result["skipped_in_use"]:
            for item in result["skipped_in_use"]:
                print(
                    f"skipped in-use: {item['key']} bytes={item['bytes']} markers={item['lock_markers']}"
                )
        if result["orphans_removed"]:
            print(f"hidden staging dirs cleaned: {result['orphans_removed_count']}")
        if not result["target_met"]:
            print(
                "warning: target footprint not met (protected in-use entries or fresh entries)",
                file=sys.stderr,
            )
        for err in result["errors"]:
            print(f"error: {err}", file=sys.stderr)
    if result["status"] == "error":
        return 1
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=None, help="project root (default: repository root)")
    parser.add_argument(
        "--cache-dir",
        default=None,
        help="explicit counts cache directory (default: <root>/resources/cache/counts)",
    )
    parser.add_argument("--json", action="store_true", help="machine-readable JSON output")
    sub = parser.add_subparsers(dest="command", required=True)

    p_list = sub.add_parser("list", help="list cache entries and hidden staging directories")
    p_list.add_argument("--lock-stale-seconds", type=int, default=DEFAULT_LOCK_STALE_SECONDS)
    p_list.set_defaults(func=cmd_list)

    p_info = sub.add_parser(
        "info", help="show one cache entry and optionally verify matrix checksum"
    )
    p_info.add_argument("key")
    p_info.add_argument(
        "--no-verify", action="store_true", help="skip matrix.rds SHA-256 verification"
    )
    p_info.set_defaults(func=cmd_info)

    p_prune = sub.add_parser("prune", help="apply TTL/size/entry LRU cleanup (dry-run by default)")
    p_prune.add_argument(
        "--ttl-days", type=float, default=None, help="remove entries older than N days"
    )
    p_prune.add_argument(
        "--max-bytes", type=int, default=None, help="keep total valid entry bytes <= N"
    )
    p_prune.add_argument(
        "--max-mb", type=float, default=None, help="keep total valid entry bytes <= N MiB"
    )
    p_prune.add_argument("--max-entries", type=int, default=None, help="keep at most N entries")
    group = p_prune.add_mutually_exclusive_group()
    group.add_argument(
        "--dry-run",
        dest="apply",
        action="store_false",
        help="report planned deletions without changing files (default)",
    )
    group.add_argument(
        "--apply", dest="apply", action="store_true", help="perform atomic deletions"
    )
    p_prune.set_defaults(apply=False)
    p_prune.add_argument(
        "--remove-invalid",
        dest="remove_invalid",
        action="store_true",
        default=True,
        help="remove invalid/incomplete entries (default)",
    )
    p_prune.add_argument(
        "--no-remove-invalid",
        dest="remove_invalid",
        action="store_false",
        help="keep invalid/incomplete entries",
    )
    p_prune.add_argument(
        "--clean-orphans",
        dest="clean_orphans",
        action="store_true",
        default=True,
        help="remove old hidden .tmp-*/.invalid-*/.prune-* staging dirs (default)",
    )
    p_prune.add_argument(
        "--no-clean-orphans",
        dest="clean_orphans",
        action="store_false",
        help="leave hidden staging directories untouched",
    )
    p_prune.add_argument(
        "--min-age-seconds",
        type=int,
        default=DEFAULT_MIN_AGE_SECONDS,
        help="protect staging dirs/fresh entries younger than N seconds",
    )
    p_prune.add_argument(
        "--lock-stale-seconds",
        type=int,
        default=DEFAULT_LOCK_STALE_SECONDS,
        help="treat lock markers without a live pid as active if younger than N seconds",
    )
    p_prune.set_defaults(func=cmd_prune)
    return parser


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
