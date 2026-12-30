"""Publication step constants shared by the publication package."""

from __future__ import annotations

import sys
from pathlib import Path

_SCRIPTS_DIR = Path(__file__).resolve().parents[1]
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from step_registry import PUBLICATION_STEP_OUTPUTS  # noqa: E402

PUBLICATION_SCHEMA_VERSION = 1
PUBLICATION_STEP = "publication"
PUBLICATION_OUTPUTS = list(PUBLICATION_STEP_OUTPUTS)
