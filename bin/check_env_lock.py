#!/usr/bin/env python3
"""Validate the production conda environment and its explicit lockfile (#36).

Checks that every dependency in ``workflow/envs/rtrans.yaml`` is present in
``workflow/envs/rtrans.lock.linux-64.txt`` with a version satisfying the
declared constraint, that the lockfile is an ``@EXPLICIT`` linux-64/noarch
package URL list from the allowed channels, and reports its SHA-256.

Usage:
  python bin/check_env_lock.py [--env-file PATH] [--lockfile PATH] [--json]

Exit code 1 if any mismatch or malformed lockfile entry is found.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from env_lock import (  # noqa: E402
    DEFAULT_ENV_REL,
    DEFAULT_LOCK_REL,
    DEFAULT_PLATFORM,
    validate_env_lock_files,
)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--env-file",
        default=str(ROOT / DEFAULT_ENV_REL),
        help=f"conda environment YAML (default: {DEFAULT_ENV_REL})",
    )
    ap.add_argument(
        "--lockfile",
        default=str(ROOT / DEFAULT_LOCK_REL),
        help=f"explicit conda lockfile (default: {DEFAULT_LOCK_REL})",
    )
    ap.add_argument(
        "--platform",
        default=DEFAULT_PLATFORM,
        help=f"expected lock platform (default: {DEFAULT_PLATFORM})",
    )
    ap.add_argument("--json", action="store_true", help="print JSON summary")
    args = ap.parse_args(argv)

    result = validate_env_lock_files(
        Path(args.env_file), Path(args.lockfile), expected_platform=args.platform
    )
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
    elif result.get("ok"):
        print(
            "OK: {env} matches explicit lock {lock} "
            "({platform}, {pkgs} packages, {deps} dependencies, sha256={sha})".format(
                env=result.get("env_path"),
                lock=result.get("lock_path"),
                platform=result.get("lock_platform"),
                pkgs=result.get("package_count"),
                deps=result.get("env_dependency_count"),
                sha=(result.get("lock_sha256") or "")[:16],
            )
        )
    else:
        print(
            f"FAILED: environment/lockfile validation found "
            f"{len(result.get('issues') or [])} issue(s):",
            file=sys.stderr,
        )
        for issue in result.get("issues") or []:
            print(f"  - {issue}", file=sys.stderr)
    return 0 if result.get("ok") else 1


if __name__ == "__main__":
    sys.exit(main())
