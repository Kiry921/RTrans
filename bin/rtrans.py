#!/usr/bin/env python3
"""rtrans command line entry point (``bin/rtrans.py`` / ``bin/rtrans``).

Currently implements the ``compare`` subcommand (issue #20):

    rtrans compare RUN_A RUN_B [options]
    python bin/rtrans.py compare RUN_A RUN_B [options]

``bin/rtrans`` is a POSIX executable launcher (shebang) that runs this file,
so on POSIX systems ``bin/rtrans`` can be placed on PATH; on Windows use
``python bin/rtrans.py compare ...`` or ``python bin/rtrans compare ...``.
Exit codes for ``compare``: 0 compatible (identical/changed), 2 incompatible
(or ``--allow-incompatible`` returns 0), 1 usage/IO/manifest error.
"""
from __future__ import annotations

import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parent.parent
_SCRIPTS_DIR = _REPO_ROOT / "workflow" / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from compare_runs import _ArgumentParser, compare_command_main  # noqa: E402


def _top_parser() -> _ArgumentParser:
    ap = _ArgumentParser(
        prog="rtrans",
        description=(
            "RTrans command line utilities.\n\n"
            "Commands:\n"
            "  compare     Compare two runs and explain changes in results (issue #20).\n\n"
            "Run 'rtrans compare --help' for compare options."
        ),
        formatter_class=__import__("argparse").RawDescriptionHelpFormatter,
    )
    ap.add_argument("--version", action="store_true", help="Print rtrans CLI version")
    return ap


def main(argv=None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    if not raw:
        _top_parser().print_help(sys.stderr)
        return 1
    if raw[0] in ("-h", "--help"):
        _top_parser().print_help(sys.stdout)
        return 0
    if raw[0] == "--version":
        print("rtrans CLI (issue #20 compare)")
        return 0
    if raw[0] == "compare":
        return compare_command_main(raw[1:], prog="rtrans compare")
    sys.stderr.write(f"rtrans: error: unknown command {raw[0]!r}; expected 'compare'\n")
    _top_parser().print_help(sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
