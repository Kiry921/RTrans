from __future__ import annotations

from pathlib import Path

from openpyxl import Workbook

ROOT = Path(__file__).resolve().parent.parent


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
