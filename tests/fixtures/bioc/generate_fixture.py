#!/usr/bin/env python3
"""Regenerate the small deterministic Bioconductor integration fixture.

The fixture is intentionally tiny (80 genes x 8 samples) and fully synthetic:
  * 10 genes are up 4x in treatment vs control (G001..G010);
  * 10 genes are down 4x in treatment vs control (G011..G020);
  * three co-expression blocks of 20 genes support WGCNA module detection;
  * remaining genes carry no strong module signal.

The committed files under tests/fixtures/bioc/ are the source of truth for CI;
run this script only when intentionally changing the fixture, then review and
update tests/reference/bioc/baseline.json with tests/bioc/update_baselines.R.
"""
from __future__ import annotations

import argparse
import math
import random
from pathlib import Path

SEED = 20261218
N_GENES = 80
SAMPLES = ["ctrl_1", "ctrl_2", "ctrl_3", "ctrl_4",
           "treat_1", "treat_2", "treat_3", "treat_4"]
CONDITIONS = ["control"] * 4 + ["treatment"] * 4
BATCH = [0, 1, 0, 1, 0, 1, 0, 1]
UP_GENES = [f"G{i:03d}" for i in range(1, 11)]
DOWN_GENES = [f"G{i:03d}" for i in range(11, 21)]
GENES = [f"G{i:03d}" for i in range(1, N_GENES + 1)]

# Latent sample profiles shared by genes of a co-expression block.
BLOCK_PROFILES = [
    [0.70, -0.50, 0.40, -0.20, -0.60, 0.80, 0.10, -0.70],
    [-0.40, 0.60, -0.50, 0.30, 0.70, -0.20, -0.60, 0.10],
    [0.20, 0.30, -0.70, 0.50, -0.10, -0.50, 0.60, -0.30],
]
LIB_FACTORS = [1.00, 1.15, 0.90, 1.05, 1.10, 0.95, 1.20, 0.85]


def build_counts() -> dict[str, list[int]]:
    rng = random.Random(SEED)
    matrix: dict[str, list[int]] = {s: [] for s in SAMPLES}
    for g_idx, gene in enumerate(GENES):
        block = g_idx // 20
        base_mu = 60.0 * (130.0 ** (g_idx / (N_GENES - 1)))
        gene_effect = math.exp(rng.gauss(0.0, 0.08))
        if gene in UP_GENES:
            treat_mult, control_mult = 4.0, 1.0
        elif gene in DOWN_GENES:
            treat_mult, control_mult = 0.25, 1.0
        else:
            treat_mult, control_mult = 1.0, 1.0
        for s_idx, sample in enumerate(SAMPLES):
            latent = BLOCK_PROFILES[block][s_idx] if block < len(BLOCK_PROFILES) else 0.0
            noise = math.exp(rng.gauss(0.0, 0.10))
            cond_mult = control_mult if sample.startswith("ctrl_") else treat_mult
            mu = base_mu * gene_effect * math.exp(latent) * noise * cond_mult * LIB_FACTORS[s_idx]
            matrix[sample].append(max(1, int(round(mu))))
    return matrix


def write_tsv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", default=str(Path(__file__).resolve().parent))
    args = parser.parse_args()
    out = Path(args.out_dir)
    counts = build_counts()

    write_tsv(
        out / "samples.tsv",
        ["Sample names", "Condition"],
        [[s, c] for s, c in zip(SAMPLES, CONDITIONS)],
    )
    write_tsv(
        out / "wgcna_groups.tsv",
        ["Sample names", "Condition", "Batch"],
        [[s, c, str(b)] for s, c, b in zip(SAMPLES, CONDITIONS, BATCH)],
    )
    write_tsv(
        out / "counts.tsv",
        ["gene_id"] + SAMPLES,
        [[g] + [str(counts[s][i]) for s in SAMPLES] for i, g in enumerate(GENES)],
    )

    # Legacy Prepare()-style CPMs.tsv (header = sample names, rows gene + CPM).
    lib_sizes = {s: sum(counts[s]) for s in SAMPLES}
    cpm_rows = []
    for i, g in enumerate(GENES):
        vals = []
        for s in SAMPLES:
            cpm = counts[s][i] / lib_sizes[s] * 1e6
            vals.append(f"{cpm:.6f}")
        cpm_rows.append([g] + vals)
    write_tsv(out / "legacy" / "CPMs.tsv", SAMPLES, cpm_rows)


if __name__ == "__main__":
    main()
