#!/usr/bin/env python3
"""Deterministic validation fixtures for issue #58 (offline, no network).

Generates the reproducible fixtures used by the issue #58 validation reports:

* ``time_course/`` - a realistic deterministic negative-binomial longitudinal
  dataset (2 groups x 4 subjects x 3 timepoints = 24 samples, 200 synthetic
  genes) with repeated subjects, gene-specific dispersion, unequal library
  sizes, zero genes, low-count genes and time/group/group-by-time effects.
  It is synthetic (``SYNTC`` identifiers) and is **not** biological data; it is
  a realistic published-style longitudinal design for validation only.
* ``featurecounts/`` - a realistic multi-sample featureCounts matrix plus
  per-sample tables with versioned synthetic Ensembl-style gene IDs,
  annotation-only genes, extra annotation/metadata columns, featureCounts
  header comments and explicit version/fraction edge-case inputs.
* ``power/scenarios.json`` - dispersion/effect/sample-size scenarios spanning
  two-group, paired and multi-group designs for independent power validation.

The fixtures are fully deterministic (fixed seeds, no timestamps) so
regenerating them yields byte-identical files.  Use::

    python benchmarks/validation_fixtures.py generate \
        --out-dir tests/fixtures/validation

    python benchmarks/validation_fixtures.py verify \
        --out-dir tests/fixtures/validation
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from power_analysis import draw_nb2_count  # noqa: E402

TIME_COURSE_SEED = 58058
TIME_COURSE_GENES = 200
TIME_COURSE_SUBJECTS_PER_GROUP = 4
TIME_COURSE_TIMES = (0, 3, 14)

FEATURECOUNTS_SAMPLES = (
    ("CTRL_1", "ctrl_1.bam", "control", "B1", "S01", "liver"),
    ("CTRL_2", "ctrl_2.bam", "control", "B2", "S02", "liver"),
    ("CTRL_3", "ctrl_3.bam", "control", "B1", "S03", "liver"),
    ("TREAT_1", "treat_1.bam", "treated", "B2", "S04", "liver"),
    ("TREAT_2", "treat_2.bam", "treated", "B1", "S05", "liver"),
    ("TREAT_3", "treat_3.bam", "treated", "B2", "S06", "liver"),
)

# Versioned synthetic Ensembl-style identifiers (not real genes).
# (gene_id, gene_name, biotype, chr, start, end, strand, length,
#  control counts x3, treated counts x3)
FEATURECOUNTS_GENES = (
    (
        "ENSG_SYN00001.19",
        "SYN_A",
        "protein_coding",
        "chr1",
        1000,
        4200,
        "+",
        1801,
        (420, 455, 401, 890, 840, 915),
    ),
    (
        "ENSG_SYN00002.22",
        "SYN_B",
        "protein_coding",
        "chr1",
        8000,
        11200,
        "-",
        1201,
        (1250, 1180, 1310, 1290, 1225, 1260),
    ),
    (
        "ENSG_SYN00003.7",
        "SYN_C",
        "protein_coding",
        "chr1",
        20000,
        21800,
        "+",
        801,
        (18, 22, 15, 240, 265, 238),
    ),
    (
        "ENSG_SYN00004.14",
        "SYN_D",
        "protein_coding",
        "chr2",
        4000,
        6600,
        "-",
        1001,
        (0, 1, 0, 2, 1, 0),
    ),
    (
        "ENSG_SYN00005.11",
        "SYN_E",
        "lncRNA",
        "chr2",
        15000,
        18300,
        "+",
        1501,
        (310, 295, 330, 318, 301, 342),
    ),
    (
        "ENSG_SYN00006.3",
        "SYN_F",
        "protein_coding",
        "chr3",
        1200,
        3400,
        "-",
        1201,
        (95, 88, 101, 82, 91, 78),
    ),
    (
        "ENSG_SYN00007.18",
        "SYN_G",
        "protein_coding",
        "chr3",
        9000,
        11800,
        "+",
        1401,
        (7, 9, 6, 8, 11, 10),
    ),
    ("ENSG_SYN00008.2", "SYN_H", "pseudogene", "chr3", 25000, 26400, "-", 401, (0, 0, 0, 0, 0, 1)),
    (
        "ENSG_SYN00009.9",
        "SYN_I",
        "protein_coding",
        "chr4",
        3300,
        5800,
        "+",
        1201,
        (640, 605, 660, 635, 680, 618),
    ),
    (
        "ENSG_SYN00010.16",
        "SYN_J",
        "protein_coding",
        "chr4",
        18000,
        21200,
        "-",
        1701,
        (42, 39, 45, 150, 142, 158),
    ),
)

# Annotation-only genes (no counts in the featureCounts outputs).
FEATURECOUNTS_ANNOTATION_ONLY = (
    ("ENSG_SYN00011.12", "SYN_UNMAPPED_1", "protein_coding", "chr5", 1000, 3000, "+", 1001),
    ("ENSG_SYN00012.5", "SYN_UNMAPPED_2", "processed_transcript", "chr5", 7000, 8800, "-", 801),
)


def _time_course_metadata() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    subject_id = 0
    for group in ("A", "B"):
        for _ in range(TIME_COURSE_SUBJECTS_PER_GROUP):
            subject_id += 1
            subject = f"S{subject_id:02d}"
            batch = "B1" if subject_id % 2 == 1 else "B2"
            sex = "F" if subject_id % 2 == 1 else "M"
            for time in TIME_COURSE_TIMES:
                rows.append(
                    {
                        "Sample names": f"{group}_T{time}_{subject}",
                        "time_days": str(time),
                        "subject_id": subject,
                        "group": group,
                        "batch": batch,
                        "sex": sex,
                    }
                )
    return rows


def build_time_course_fixture() -> dict[str, bytes]:
    rng = random.Random(TIME_COURSE_SEED)
    samples = _time_course_metadata()
    n_samples = len(samples)

    base_mu: list[float] = []
    dispersion: list[float] = []
    time_coef: list[float] = []
    group_coef: list[float] = []
    gxt_coef: list[float] = []
    for index in range(TIME_COURSE_GENES):
        mu = math.exp(rng.gauss(math.log(110.0), 1.0))
        phi = min(0.8, max(0.01, math.exp(rng.gauss(math.log(0.075), 0.55))))
        if index < 8:
            mu = 0.0
        elif index < 20:
            mu = min(mu, 1.5 + rng.random() * 2.0)
        base_mu.append(mu)
        dispersion.append(phi)
        # 25% time effect, 15% baseline group effect, 15% group-by-time effect.
        if index >= 20 and index < 20 + int(0.25 * TIME_COURSE_GENES):
            time_coef.append(rng.gauss(0.0, 1.15))
        else:
            time_coef.append(0.0)
        if 20 <= index < 20 + int(0.40 * TIME_COURSE_GENES):
            group_coef.append(rng.gauss(0.0, 0.75))
        else:
            group_coef.append(0.0)
        if 20 <= index < 20 + int(0.55 * TIME_COURSE_GENES):
            gxt_coef.append(rng.gauss(0.0, 1.1))
        else:
            gxt_coef.append(0.0)

    sample_size_factor = [math.exp(rng.gauss(0.0, 0.22)) for _ in range(n_samples)]
    batch_factor = [1.12 if row["batch"] == "B2" else 1.0 for row in samples]
    max_time = float(max(TIME_COURSE_TIMES))

    matrix: list[list[int]] = []
    for gene_index in range(TIME_COURSE_GENES):
        row_counts: list[int] = []
        mu_base = base_mu[gene_index]
        phi = dispersion[gene_index]
        for sample_index, row in enumerate(samples):
            if mu_base <= 0.0:
                row_counts.append(0)
                continue
            time_norm = float(row["time_days"]) / max_time
            group_b = 1.0 if row["group"] == "B" else 0.0
            log2_effect = (
                time_coef[gene_index] * time_norm
                + group_coef[gene_index] * group_b
                + gxt_coef[gene_index] * time_norm * group_b
            )
            mean = (
                mu_base
                * sample_size_factor[sample_index]
                * batch_factor[sample_index]
                * (2.0**log2_effect)
            )
            row_counts.append(draw_nb2_count(rng, mean, phi))
        matrix.append(row_counts)

    sample_header = list(samples[0].keys())
    sample_lines = ["\t".join(sample_header)]
    for row in samples:
        sample_lines.append("\t".join(row[column] for column in sample_header))

    count_lines = ["gene_id\t" + "\t".join(row["Sample names"] for row in samples)]
    for gene_index, counts in enumerate(matrix, start=1):
        count_lines.append(f"SYNTC{gene_index:05d}\t" + "\t".join(str(value) for value in counts))

    readme = "\n".join(
        [
            "# Realistic time-course validation fixture (issue #58)",
            "",
            "Deterministic synthetic longitudinal bulk RNA-seq-style counts generated",
            "by `python benchmarks/validation_fixtures.py generate` with seed "
            f"`{TIME_COURSE_SEED}`.  Synthetic identifiers (`SYNTC*`) make clear",
            "this is **not** biological data; the design and count model are",
            "realistic (negative-binomial counts, gene-specific dispersion, unequal",
            "library sizes, repeated subjects, zero/low-count genes).",
            "",
            "- `realistic_samples.tsv`: 2 groups (A/B) x 4 subjects x 3 timepoints",
            "  (0, 3, 14 days) = 24 samples; repeated measures per subject plus",
            "  unused `batch`/`sex` metadata columns.",
            f"- `realistic_counts.tsv`: {TIME_COURSE_GENES} genes x 24 samples.",
            "",
            "Regenerate/verify (offline):",
            "",
            "```bash",
            "python benchmarks/validation_fixtures.py generate --out-dir tests/fixtures/validation",
            "python benchmarks/validation_fixtures.py verify --out-dir tests/fixtures/validation",
            "```",
            "",
        ]
    )

    return {
        "time_course/README.md": readme.encode("utf-8"),
        "time_course/realistic_samples.tsv": ("\n".join(sample_lines) + "\n").encode("utf-8"),
        "time_course/realistic_counts.tsv": ("\n".join(count_lines) + "\n").encode("utf-8"),
    }


def _featurecounts_annotation() -> bytes:
    lines = ["gene_id\tgene_name\tbiotype\tdescription"]
    for gene in FEATURECOUNTS_GENES:
        gene_id, name, biotype = gene[0], gene[1], gene[2]
        lines.append(f"{gene_id}\t{name}\t{biotype}\tsynthetic versioned validation gene")
    for gene in FEATURECOUNTS_ANNOTATION_ONLY:
        gene_id, name, biotype = gene[0], gene[1], gene[2]
        lines.append(f"{gene_id}\t{name}\t{biotype}\tannotation-only synthetic gene")
    return ("\n".join(lines) + "\n").encode("utf-8")


def _featurecounts_matrix(version: str = "v2.0.6") -> bytes:
    columns = "\t".join(sample[1] for sample in FEATURECOUNTS_SAMPLES)
    bams = " ".join(f'"{sample[1]}"' for sample in FEATURECOUNTS_SAMPLES)
    lines = [
        (
            f'# Program:featureCounts {version}; Command:"featureCounts" "-T" "4" '
            f'"-a" "synthetic_versioned.gtf" "-o" "featurecounts_matrix.txt" {bams}'
        ),
        "# Synthetic realistic featureCounts v2.0.6 output for issue #58 validation.",
        "# Extra comment line without program metadata (must be ignored safely).",
        f"Geneid\tChr\tStart\tEnd\tStrand\tLength\t{columns}",
    ]
    for gene in FEATURECOUNTS_GENES:
        gene_id, _name, _biotype, chrom, start, end, strand, length = gene[:8]
        counts = "\t".join(str(value) for value in gene[8])
        lines.append(f"{gene_id}\t{chrom}\t{start}\t{end}\t{strand}\t{length}\t{counts}")
    return ("\n".join(lines) + "\n").encode("utf-8")


def _featurecounts_unversioned_annotation() -> bytes:
    lines = ["gene_id\tgene_name\tbiotype"]
    for gene in FEATURECOUNTS_GENES + FEATURECOUNTS_ANNOTATION_ONLY:
        base_id = gene[0].rsplit(".", 1)[0]
        lines.append(f"{base_id}\t{gene[1]}\t{gene[2]}")
    return ("\n".join(lines) + "\n").encode("utf-8")


def _featurecounts_fractional_matrix() -> bytes:
    columns = "\t".join(sample[1] for sample in FEATURECOUNTS_SAMPLES)
    lines = [
        (
            '# Program:featureCounts v2.0.6; Command:"featureCounts" "-O" "--fraction" '
            '"-a" "synthetic_versioned.gtf" "-o" "featurecounts_fractional.txt" '
            + " ".join(f'"{sample[1]}"' for sample in FEATURECOUNTS_SAMPLES)
        ),
        f"Geneid\tChr\tStart\tEnd\tStrand\tLength\t{columns}",
    ]
    for gene_index, gene in enumerate(FEATURECOUNTS_GENES):
        gene_id, _name, _biotype, chrom, start, end, strand, length = gene[:8]
        values = []
        for sample_index, value in enumerate(gene[8]):
            if gene_index == 0 and sample_index == 0:
                values.append("419.5")
            elif gene_index == 5 and sample_index == 3:
                values.append("82.25")
            else:
                values.append(str(value))
        lines.append(
            f"{gene_id}\t{chrom}\t{start}\t{end}\t{strand}\t{length}\t" + "\t".join(values)
        )
    return ("\n".join(lines) + "\n").encode("utf-8")


def _featurecounts_tables() -> dict[str, bytes]:
    files: dict[str, bytes] = {}
    for sample_index, sample in enumerate(FEATURECOUNTS_SAMPLES):
        _name, bam, _condition, _batch, _subject, _tissue = sample
        lines = [
            f"# Synthetic featureCounts per-sample output for {bam} (issue #58 validation).",
            (
                '# Program:featureCounts v2.0.6; Command:"featureCounts" "-a" '
                f'"synthetic_versioned.gtf" "-o" "per_sample_{sample_index + 1}.txt" "{bam}"'
            ),
            f"Geneid\tChr\tStart\tEnd\tStrand\tLength\t{bam}",
        ]
        for gene in FEATURECOUNTS_GENES:
            gene_id, _name, _biotype, chrom, start, end, strand, length = gene[:8]
            count = gene[8][sample_index]
            lines.append(f"{gene_id}\t{chrom}\t{start}\t{end}\t{strand}\t{length}\t{count}")
        files[f"featurecounts/per_sample/per_sample_{sample_index + 1}.txt"] = (
            "\n".join(lines) + "\n"
        ).encode("utf-8")
    return files


def build_featurecounts_fixture() -> dict[str, bytes]:
    files: dict[str, bytes] = {}
    files["featurecounts/annotation.tsv"] = _featurecounts_annotation()
    files["featurecounts/annotation_unversioned.tsv"] = _featurecounts_unversioned_annotation()
    files["featurecounts/featurecounts_matrix.txt"] = _featurecounts_matrix()
    files["featurecounts/featurecounts_matrix_fractional.txt"] = _featurecounts_fractional_matrix()

    matrix_lines = [("Sample names\tcount_column\tCondition\tBatch\tSubject\tTissue")]
    table_lines = [("Sample names\tFile names\tCondition\tBatch\tSubject\tTissue")]
    for index, sample in enumerate(FEATURECOUNTS_SAMPLES, start=1):
        name, bam, condition, batch, subject, tissue = sample
        matrix_lines.append(f"{name}\t{bam}\t{condition}\t{batch}\t{subject}\t{tissue}")
        table_lines.append(
            f"{name}\tper_sample_{index}.txt\t{condition}\t{batch}\t{subject}\t{tissue}"
        )
    files["featurecounts/samples_mapping.tsv"] = ("\n".join(matrix_lines) + "\n").encode("utf-8")
    files["featurecounts/samples_mapping_tables.tsv"] = ("\n".join(table_lines) + "\n").encode(
        "utf-8"
    )
    files.update(_featurecounts_tables())

    readme = "\n".join(
        [
            "# Realistic featureCounts validation fixture (issue #58)",
            "",
            "Deterministic synthetic featureCounts gene-level outputs generated by",
            "`python benchmarks/validation_fixtures.py generate`.  Gene symbols and",
            "versioned IDs (`ENSG_SYN*`, e.g. `ENSG_SYN00001.19`) are synthetic and",
            "**not** real genes; they exist to exercise featureCounts parsing and",
            "annotation/version edge cases without claiming biological data.",
            "",
            "Contents:",
            "",
            "- `featurecounts_matrix.txt` - combined 6-sample v2.0.6 matrix",
            "  (standard `Geneid Chr Start End Strand Length` annotation columns,",
            "  multiple `#` comment lines including non-program comments);",
            "- `per_sample/per_sample_1..6.txt` - equivalent per-sample tables;",
            "- `annotation.tsv` - versioned gene IDs with extra columns",
            "  (`gene_name`, `biotype`, `description`) and 2 annotation-only genes;",
            "- `annotation_unversioned.tsv` - same annotation without `.NN` version",
            "  suffixes (explicit version-mismatch edge case; never auto-mapped);",
            "- `samples_mapping.tsv` / `samples_mapping_tables.tsv` - mappings with",
            "  extra metadata columns (`Condition`, `Batch`, `Subject`, `Tissue`);",
            "- `featurecounts_matrix_fractional.txt` - fractional (`--fraction`)",
            "  values for explicit reject/round policy validation.",
            "",
            "Regenerate/verify (offline):",
            "",
            "```bash",
            "python benchmarks/validation_fixtures.py generate --out-dir tests/fixtures/validation",
            "python benchmarks/validation_fixtures.py verify --out-dir tests/fixtures/validation",
            "```",
            "",
        ]
    )
    files["featurecounts/README.md"] = readme.encode("utf-8")
    return files


def build_power_scenarios() -> dict[str, Any]:
    return {
        "schema_version": 1,
        "kind": "rtrans_power_validation_scenarios",
        "note": (
            "Deterministic realistic dispersion/effect/sample-size scenarios for "
            "issue #58 power validation. Each scenario is simulated by rtrans-power "
            "and compared with an independent analytic delta-method reference and "
            "an independent R Monte-Carlo / edgeR-style reference on eimb2."
        ),
        "scenarios": [
            {
                "id": "two_group_lowdisp_smallfc_n8",
                "design": "two_group",
                "baseline_mean": 100,
                "dispersion": 0.02,
                "log2fc": 0.5,
                "n_per_group": 8,
                "alpha": 0.05,
                "alternative": "two_sided",
                "simulations": 4000,
                "seed": 5801,
            },
            {
                "id": "two_group_moddisp_largefc_n8",
                "design": "two_group",
                "baseline_mean": 50,
                "dispersion": 0.1,
                "log2fc": 1.0,
                "n_per_group": 8,
                "alpha": 0.05,
                "alternative": "two_sided",
                "simulations": 4000,
                "seed": 5802,
            },
            {
                "id": "two_group_highdisp_modfc_n16",
                "design": "two_group",
                "baseline_mean": 200,
                "dispersion": 0.3,
                "log2fc": 1.0,
                "n_per_group": 16,
                "alpha": 0.05,
                "alternative": "two_sided",
                "simulations": 4000,
                "seed": 5803,
            },
            {
                "id": "two_group_lowcount_pseudocount_n12",
                "design": "two_group",
                "baseline_mean": 10,
                "dispersion": 0.1,
                "log2fc": 0.8,
                "n_per_group": 12,
                "alpha": 0.05,
                "alternative": "two_sided",
                "simulations": 4000,
                "seed": 5804,
            },
            {
                "id": "two_group_large_n_subtlefc_n30",
                "design": "two_group",
                "baseline_mean": 100,
                "dispersion": 0.05,
                "log2fc": 0.35,
                "n_per_group": 30,
                "alpha": 0.05,
                "alternative": "two_sided",
                "simulations": 4000,
                "seed": 5805,
            },
            {
                "id": "paired_moddisp_lfc0.6_n6",
                "design": "paired",
                "baseline_mean": 100,
                "dispersion": 0.1,
                "log2fc": 0.6,
                "n_per_group": 6,
                "alpha": 0.05,
                "alternative": "two_sided",
                "simulations": 4000,
                "seed": 5806,
            },
            {
                "id": "paired_highdisp_lfc0.8_n10",
                "design": "paired",
                "baseline_mean": 40,
                "dispersion": 0.2,
                "log2fc": 0.8,
                "n_per_group": 10,
                "alpha": 0.05,
                "alternative": "two_sided",
                "simulations": 4000,
                "seed": 5807,
            },
            {
                "id": "multi_group_contrast_disp0.08_n8",
                "design": "multi_group",
                "groups": ["control", "mid", "treated"],
                "group_means": {"control": 50, "mid": 70, "treated": 120},
                "contrast": {"control": -1, "mid": 0, "treated": 1},
                "dispersion": 0.08,
                "n_per_group": 8,
                "alpha": 0.05,
                "alternative": "two_sided",
                "simulations": 4000,
                "seed": 5808,
            },
        ],
    }


def build_all() -> dict[str, bytes]:
    files: dict[str, bytes] = {}
    files.update(build_time_course_fixture())
    files.update(build_featurecounts_fixture())
    scenarios = build_power_scenarios()
    files["power/scenarios.json"] = (
        json.dumps(scenarios, indent=2, sort_keys=False) + "\n"
    ).encode("utf-8")
    return files


def _fixture_bytes_match(existing: bytes, expected: bytes) -> bool:
    """Compare fixture bytes tolerating platform text newline checkout (CRLF)."""
    if existing == expected:
        return True
    if b"\x00" in existing or b"\x00" in expected:
        return False
    return existing.replace(b"\r\n", b"\n") == expected.replace(b"\r\n", b"\n")


def generate(out_dir: Path, *, force: bool = False) -> list[str]:
    files = build_all()
    written: list[str] = []
    for rel, data in sorted(files.items()):
        target = out_dir / rel
        if target.exists() and not force:
            existing = target.read_bytes()
            if not _fixture_bytes_match(existing, data):
                raise SystemExit(
                    f"{target.as_posix()} differs from deterministic generator output; "
                    "pass --force to overwrite"
                )
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
        written.append(rel)
    return written


def verify(out_dir: Path) -> list[str]:
    files = build_all()
    issues: list[str] = []
    for rel, data in sorted(files.items()):
        target = out_dir / rel
        if not target.is_file():
            issues.append(f"missing fixture file: {rel}")
        elif not _fixture_bytes_match(target.read_bytes(), data):
            issues.append(f"fixture differs from deterministic generator: {rel}")
    return issues


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("generate", "verify"))
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "tests" / "fixtures" / "validation",
    )
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)
    out_dir = args.out_dir if args.out_dir.is_absolute() else Path.cwd() / args.out_dir
    if args.command == "generate":
        written = generate(out_dir.resolve(), force=args.force)
        print(f"wrote {len(written)} fixture file(s) under {out_dir.as_posix()}")
        return 0
    issues = verify(out_dir.resolve())
    if issues:
        for issue in issues:
            print(issue)
        return 1
    print(f"OK: fixtures under {out_dir.as_posix()} match deterministic generator")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
