from __future__ import annotations

import csv
import hashlib
import json
import tempfile
from pathlib import Path

from openpyxl import Workbook

ROOT = Path(__file__).resolve().parent.parent
REPO_PLAN_FIXTURE = ROOT / "tests" / "reference" / "repo_analysis_plan.json"


def counts_table_for_samples(samples_path, *, n_genes: int = 2):
    """Create/reuse a tiny counts table whose sample columns match samples_path.

    Validation now checks counts/sample alignment by default; unit tests for
    unrelated features often use synthetic samples with a repository-relative
    counts.dir.  This helper writes a deterministic table under the system temp
    directory (never in the repository) and returns its path so those fixtures
    stay valid.
    """
    p = Path(samples_path)
    names = []
    try:
        with open(p, "r", encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
    except Exception:
        return None
    if not rows:
        return None
    header = [h.strip() for h in rows[0]]
    idx = header.index("Sample names") if "Sample names" in header else 0
    for row in rows[1:]:
        if idx < len(row):
            val = row[idx].strip()
            if val and val not in names:
                names.append(val)
    if not names:
        return None
    cache_dir = Path(tempfile.gettempdir()) / "rtrans_test_counts_tables"
    cache_dir.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha256(
        ("|".join(names) + f"|{n_genes}").encode("utf-8")
    ).hexdigest()[:16]
    out = cache_dir / f"counts_{key}.tsv"
    if not out.is_file():
        lines = ["\t".join(["gene_id", *names])]
        for gi in range(1, n_genes + 1):
            lines.append(
                "\t".join(
                    [f"TESTG{gi}", *[str(gi + si) for si in range(len(names))]]
                )
            )
        out.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return out


def load_repo_plan_fixture():
    """Load the tracked drift-check plan for repository config/profiles.

    This is a test reference fixture (not a runtime output); the canonical
    runtime plan is <results_dir>/analysis_plan.json.
    """
    return json.loads(REPO_PLAN_FIXTURE.read_text(encoding="utf-8"))


def write_minimal_run_manifest(results_dir, run_id="run-test", artifacts=None):
    """Write a minimal structurally valid run_manifest.json for check tests."""
    results_dir = Path(results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": 1,
        "kind": "rtrans_run_manifest",
        "run_id": run_id,
        "mode": "new",
        "status": "completed",
        "parent_run_id": None,
        "experiment_fingerprint": "0" * 64,
        "resolved_config": {},
        "resolved_config_sha256": "0" * 64,
        "analysis_plan": {"sha256": "0" * 64},
        "git": {},
        "environment": {},
        "package_versions": {},
        "annotation_versions": {},
        "inputs": {},
        "artifacts": {"files": list(artifacts or [])},
        "timings": {},
        "warnings": [],
        "fallbacks": [],
    }
    (results_dir / "run_manifest.json").write_text(
        json.dumps(payload), encoding="utf-8"
    )
    return payload


def make_workbook(path, samples_header, sample_rows, basic_pairs=None,
                  organism_rows=None, design_rows=None, wgcna_rows=None):
    """Create a minimal RTrans parameter workbook for converter tests."""
    wb = Workbook()
    ws = wb.active
    ws.title = "Basic parameters"
    pairs = basic_pairs or [("Species", "human")]
    for key, value in pairs:
        ws.append([key, value])

    ws_samples = wb.create_sheet("Sample setup")
    ws_samples.append(list(samples_header))
    for row in sample_rows:
        ws_samples.append(list(row))

    if organism_rows is not None:
        ws_org = wb.create_sheet("Organism")
        for row in organism_rows:
            ws_org.append(list(row))

    if design_rows is not None:
        ws_design = wb.create_sheet("Model design")
        for row in design_rows:
            ws_design.append(list(row))

    if wgcna_rows is not None:
        ws_wgcna = wb.create_sheet("WGCNA groups")
        for row in wgcna_rows:
            ws_wgcna.append(list(row))

    wb.save(path)
    return path
