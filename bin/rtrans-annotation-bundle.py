#!/usr/bin/env python3
"""Export/import a checksummed annotation bundle for offline reproducibility (#37).

Usage:
  python bin/rtrans-annotation-bundle.py [--root ROOT] [--json] \
      export --organism CODE_OR_PROFILE [--out BUNDLE.tar.gz] [--force]
  python bin/rtrans-annotation-bundle.py [--root ROOT] [--json] \
      import --bundle BUNDLE.tar.gz [--code CODE] [--force]
  python bin/rtrans-annotation-bundle.py [--root ROOT] [--json] \
      verify --bundle BUNDLE.tar.gz

The bundle is a tar.gz archive containing ``bundle.json`` (inventory with
SHA-256 of every file and a content digest) plus ``files/<project-relative
path>`` for the organism's annotation cache (annotation.tsv, sets, id_mappings,
annotation.manifest.json) and referenced raw downloads/meta sidecars.
Import verifies archive and manifest checksums before writing atomically; a
clean annotation cache can then be rebuilt offline with the pinned profile.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from rtrans_core.annotation_bundle import (  # noqa: E402
    AnnotationBundleError,
    export_bundle,
    import_bundle,
    resolve_organism_code,
    verify_bundle,
)


def _emit(payload: dict, as_json: bool) -> None:
    if as_json:
        print(json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True))
        return
    if payload.get("command") == "export":
        print(
            f"OK: exported annotation bundle {payload['bundle']} "
            f"({payload['file_count']} files, {payload['total_bytes']} bytes, "
            f"sha256={payload['bundle_sha256']})"
        )
        for warn in payload.get("warnings") or []:
            print(f"warning: {warn}", file=sys.stderr)
    elif payload.get("command") == "import":
        print(
            f"OK: imported annotation bundle for organism {payload['organism']} "
            f"({payload['imported']} files written, "
            f"{payload['skipped_identical']} identical skipped)"
        )
        for warn in payload.get("warnings") or []:
            print(f"warning: {warn}", file=sys.stderr)
    elif payload.get("command") == "verify":
        org = (payload.get("organism") or {}).get("code") or "?"
        print(
            f"OK: bundle verified (organism={org}, {payload['file_count']} files, "
            f"content_sha256={payload['content_sha256']})"
        )
        for warn in payload.get("warnings") or []:
            print(f"warning: {warn}", file=sys.stderr)
    else:
        print(json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True))


def _cmd_export(args, root: Path) -> dict:
    code = resolve_organism_code(root, organism=args.organism, code=args.code)
    out = Path(args.out) if args.out else Path(f"rtrans-annotation-bundle-{code}.tar.gz")
    result = export_bundle(root, code, out, force=args.force)
    result["command"] = "export"
    return result


def _cmd_import(args, root: Path) -> dict:
    result = import_bundle(root, Path(args.bundle), code=args.code, force=args.force)
    result["command"] = "import"
    return result


def _cmd_verify(args, root: Path) -> dict:
    info = verify_bundle(Path(args.bundle))
    info.pop("meta", None)
    info["command"] = "verify"
    return info


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=None, help="project root (default: repository root)")
    parser.add_argument("--json", action="store_true", help="machine-readable JSON output")
    sub = parser.add_subparsers(dest="command", required=True)

    p_exp = sub.add_parser("export", help="create a checksummed annotation bundle")
    p_exp.add_argument("--organism", default=None, help="organism profile key/alias or cache code")
    p_exp.add_argument("--code", default=None, help="explicit annotation cache code")
    p_exp.add_argument("--out", default=None, help="output .tar.gz path")
    p_exp.add_argument("--force", action="store_true", help="overwrite existing bundle")
    p_exp.set_defaults(func=_cmd_export)

    p_imp = sub.add_parser("import", help="verify and import an annotation bundle")
    p_imp.add_argument("--bundle", required=True, help="bundle .tar.gz path")
    p_imp.add_argument("--code", default=None, help="expected organism cache code")
    p_imp.add_argument(
        "--force", action="store_true", help="overwrite existing files with different content"
    )
    p_imp.set_defaults(func=_cmd_import)

    p_ver = sub.add_parser("verify", help="verify bundle inventory/checksums without writing")
    p_ver.add_argument("--bundle", required=True, help="bundle .tar.gz path")
    p_ver.set_defaults(func=_cmd_verify)
    return parser


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    root = Path(args.root).resolve() if args.root else ROOT
    try:
        payload = args.func(args, root)
    except AnnotationBundleError as exc:
        if args.json:
            print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False))
        else:
            print(f"error: {exc}", file=sys.stderr)
        return 1
    except Exception as exc:  # explicit unexpected failure
        if args.json:
            print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False))
        else:
            print(f"error: {exc}", file=sys.stderr)
        return 1
    payload.setdefault("ok", True)
    _emit(payload, args.json)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
