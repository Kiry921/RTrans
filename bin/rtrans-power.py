#!/usr/bin/env python3
"""Command-line entry point for prospective power / sample-size analysis (#44).

Usage:
  python bin/rtrans-power.py --help
  python bin/rtrans-power.py --config examples/power_analysis/example_config.yaml \
      --out-dir power_out
  python bin/rtrans-power.py --design two_group --baseline-mean 50 \
      --dispersion 0.1 --log2fc 1 --n-per-group 10 --simulations 1000 --seed 1 \
      --out-dir power_out --json

The implementation lives in ``workflow/scripts/power_analysis.py`` and uses
only the Python standard library (PyYAML is optional for YAML config files).
Exit codes: 0 success (including an explicit target_unreachable result),
1 validation/input/output error, 2 argparse usage error.
"""

from __future__ import annotations

import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parent.parent
_SCRIPTS_DIR = _REPO_ROOT / "workflow" / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from power_analysis import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
