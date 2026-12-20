"""Tests for the optional featureCounts counts import adapter (issue #47)."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from datetime import datetime, timezone
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import counts_import as ci  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402

CLI = ROOT / "bin" / "rtrans-import-counts.py"
FIXTURES = ROOT / "tests" / "fixtures" / "counts_import"
MATRIX = FIXTURES / "featurecounts_matrix.txt"
SAMPLES_MATRIX = FIXTURES / "samples_mapping.tsv"
TABLES_DIR = FIXTURES / "featurecounts_tables"
SAMPLES_TABLES = FIXTURES / "samples_mapping_tables.tsv"
ANNOTATION = FIXTURES / "annotation.tsv"
SCHEMA = ROOT / "workflow" / "schemas" / "config.schema.yaml"

FIXED_NOW = datetime(2026, 12, 20, 12, 0, 0, tzinfo=timezone.utc)
EXPECTED_GENES = [f"SYN_GENE_{index:03d}" for index in range(1, 9)]
EXPECTED_COUNTS = {
    "SYN_S1": [10, 0, 100, 7, 50, 3, 1000, 21],
    "SYN_S2": [12, 1, 95, 8, 48, 4, 980, 19],
    "SYN_S3": [40, 0, 110, 1, 52, 3, 1020, 60],
    "SYN_S4": [44, 2, 105, 0, 49, 5, 990, 58],
}
EXPECTED_SAMPLES_TSV = (
    "Sample names\tCondition\tBatch\n"
    "SYN_S1\tcontrol\tB1\n"
    "SYN_S2\tcontrol\tB2\n"
    "SYN_S3\ttreated\tB1\n"
    "SYN_S4\ttreated\tB2\n"
)


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path


def read_tsv(path):
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return [row for row in csv.reader(fh, delimiter="\t")]


def make_options(tmp, **overrides):
    params = {
        "source_format": "featurecounts-matrix",
        "counts_path": MATRIX,
        "samples_path": SAMPLES_MATRIX,
        "annotation_path": ANNOTATION,
        "out_dir": Path(tmp) / "out",
    }
    params.update(overrides)
    return ci.ImportOptions(**params)


def count_lines(path):
    text = Path(path).read_text(encoding="utf-8")
    return [line.split("\t") for line in text.splitlines()]


def _load_common_smk_counts_helpers():
    """Execute the pure-Python counts input helpers from common.smk."""
    text = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
    start = text.index("def merge_samples_separator():")
    end = text.index("def rscript(")
    ns = {"os": os}
    exec(text[start:end], ns)  # noqa: S102
    return ns


class CountsImportTestCase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def mutated_matrix(self, old, new):
        text = MATRIX.read_text(encoding="utf-8")
        self.assertIn(old, text)
        return write_text(self.tmp / "matrix_mutated.txt", text.replace(old, new, 1))

    def mutated_annotation(self, transform):
        text = ANNOTATION.read_text(encoding="utf-8")
        return write_text(self.tmp / "annotation_mutated.tsv", transform(text))

    def mutated_mapping(self, transform, source=SAMPLES_MATRIX):
        text = source.read_text(encoding="utf-8")
        return write_text(self.tmp / "mapping_mutated.tsv", transform(text))

    def assert_import_error(self, options, *needles):
        with self.assertRaises(ci.CountsImportError) as ctx:
            ci.import_counts(options, now=FIXED_NOW)
        message = str(ctx.exception)
        for needle in needles:
            self.assertIn(needle, message)
        self.assertFalse(options.out_dir.exists(), "failed import must not create output")
        return message

    def run_cli(self, *args):
        return subprocess.run(
            [sys.executable, str(CLI), *map(str, args)],
            cwd=ROOT,
            capture_output=True,
            text=True,
            encoding="utf-8",
        )


class CountsImportFixtureTests(CountsImportTestCase):
    def test_fixture_is_synthetic_and_self_consistent(self):
        readme = (FIXTURES / "README.md").read_text(encoding="utf-8")
        self.assertIn("issue #47", readme)
        self.assertIn("synthetic", readme.lower())
        annotation_rows = read_tsv(ANNOTATION)
        self.assertEqual(annotation_rows[0], ["gene_id", "gene_name", "biotype"])
        self.assertEqual([row[0] for row in annotation_rows[1:]], EXPECTED_GENES)
        for row in annotation_rows[1:]:
            self.assertTrue(row[0].startswith("SYN_"))
        mapping = read_tsv(SAMPLES_MATRIX)
        self.assertEqual(mapping[0], ["Sample names", "count_column", "Condition", "Batch"])
        samples = [row[0] for row in mapping[1:]]
        self.assertEqual(samples, list(EXPECTED_COUNTS))
        self.assertTrue(all(sample.startswith("SYN_") for sample in samples))
        self.assertFalse(any("," in sample for sample in samples))
        matrix_text = MATRIX.read_text(encoding="utf-8")
        self.assertIn("# Program:featureCounts v2.0.6;", matrix_text)
        self.assertEqual(list(EXPECTED_COUNTS.values())[0], [10, 0, 100, 7, 50, 3, 1000, 21])

    def test_import_featurecounts_matrix_end_to_end(self):
        options = make_options(self.tmp)
        manifest = ci.import_counts(options, now=FIXED_NOW)
        out = options.out_dir

        self.assertEqual(manifest["schema_version"], ci.IMPORT_SCHEMA_VERSION)
        self.assertEqual(manifest["kind"], ci.IMPORT_KIND)
        self.assertEqual(manifest["status"], "ok")
        self.assertEqual(manifest["created_at"], "2026-12-20T12:00:00Z")
        self.assertEqual(manifest["tool"]["name"], ci.IMPORT_TOOL_NAME)
        self.assertEqual(manifest["tool"]["version"], ci.IMPORT_TOOL_VERSION)
        self.assertEqual(manifest["source"]["format"], "featurecounts-matrix")
        self.assertEqual(manifest["source"]["featurecounts"]["tool_name"], "featureCounts")
        self.assertEqual(manifest["source"]["featurecounts"]["tool_version"], "2.0.6")
        self.assertEqual(manifest["source"]["featurecounts"]["detected_in_files"], 1)
        self.assertEqual(manifest["source"]["featurecounts"]["source"], "header_comment")
        self.assertEqual(manifest["parameters"]["fractional_policy"], "reject")
        self.assertEqual(manifest["parameters"]["sample_column"], "Sample names")
        self.assertEqual(manifest["parameters"]["source_column"], "count_column")
        self.assertEqual(manifest["parameters"]["suffix"], ".txt")

        samples_path = out / "samples.tsv"
        self.assertEqual(samples_path.read_text(encoding="utf-8"), EXPECTED_SAMPLES_TSV)
        self.assertNotIn("count_column", samples_path.read_text(encoding="utf-8"))

        counts_dir = out / "counts"
        for sample, expected in EXPECTED_COUNTS.items():
            count_path = counts_dir / f"{sample}.txt"
            self.assertTrue(count_path.is_file(), count_path)
            parsed = count_lines(count_path)
            self.assertEqual(len(parsed), len(EXPECTED_GENES))
            self.assertEqual([row[0] for row in parsed], EXPECTED_GENES)
            self.assertEqual([int(row[1]) for row in parsed], expected)
            for row in parsed:
                self.assertEqual(len(row), 2)
                self.assertRegex(row[1], r"^\d+$")
            sample_entry = next(s for s in manifest["samples"] if s["sample"] == sample)
            self.assertEqual(sample_entry["output_file"], f"counts/{sample}.txt")
            self.assertEqual(sample_entry["source"], f"s{sample[-1]}.bam")
            self.assertEqual(sample_entry["sha256"], sha256_file(count_path))
            self.assertEqual(sample_entry["bytes"], count_path.stat().st_size)
            self.assertEqual(sample_entry["n_genes"], len(EXPECTED_GENES))
            self.assertEqual(sample_entry["library_size"], sum(expected))
        self.assertFalse((counts_dir / "samples.tsv").exists())

        # Manifest inputs provenance: exact SHA-256 and sizes of all inputs.
        inputs = {entry["role"]: entry for entry in manifest["inputs"]}
        self.assertEqual(set(inputs), {"samples_mapping", "annotation", "counts_matrix"})
        for role, path in (
            ("samples_mapping", SAMPLES_MATRIX),
            ("annotation", ANNOTATION),
            ("counts_matrix", MATRIX),
        ):
            self.assertEqual(inputs[role]["sha256"], sha256_file(path))
            self.assertEqual(inputs[role]["bytes"], path.stat().st_size)
            self.assertEqual(inputs[role]["path"], path.as_posix())
        self.assertIn(
            "-a",
            inputs["counts_matrix"]["featurecounts"]["command"],
        )
        self.assertIn(
            "synthetic_annotation.gtf",
            inputs["counts_matrix"]["featurecounts"]["command"],
        )

        # Output files and hashes recorded in the manifest.
        expected_output_paths = {"samples.tsv"} | {
            f"counts/{sample}.txt" for sample in EXPECTED_COUNTS
        }
        self.assertEqual(
            {entry["path"] for entry in manifest["outputs"]["files"]},
            expected_output_paths,
        )
        for entry in manifest["outputs"]["files"]:
            target = out / entry["path"]
            self.assertEqual(entry["sha256"], sha256_file(target))
            self.assertEqual(entry["bytes"], target.stat().st_size)
        self.assertEqual(manifest["outputs"]["samples_tsv"]["sha256"], sha256_file(samples_path))
        self.assertEqual(manifest["outputs"]["samples_tsv"]["path"], "samples.tsv")
        self.assertIsNone(manifest["outputs"]["unmapped_annotation_genes"])
        self.assertIsNone(manifest["outputs"]["report"])
        self.assertEqual(manifest["outputs"]["manifest"], "import_manifest.json")
        self.assertEqual(
            sorted(p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file()),
            sorted(expected_output_paths | {"import_manifest.json"}),
        )

        self.assertEqual(manifest["counts"]["n_genes"], 8)
        self.assertEqual(manifest["counts"]["n_samples"], 4)
        self.assertEqual(
            manifest["counts"]["total_counts"],
            sum(sum(values) for values in EXPECTED_COUNTS.values()),
        )
        self.assertEqual(manifest["counts"]["zero_count_values"], 3)
        self.assertEqual(len(manifest["counts"]["genes_sha256"]), 64)
        self.assertEqual(manifest["annotation"]["n_genes"], 8)
        self.assertEqual(manifest["annotation"]["n_count_genes"], 8)
        self.assertEqual(manifest["annotation"]["n_annotation_genes_without_counts"], 0)
        fractional = manifest["validation"]["fractional_counts"]
        self.assertEqual(fractional["policy"], "reject")
        self.assertEqual(fractional["n_values"], 32)
        self.assertEqual(fractional["n_affected"], 0)
        self.assertEqual(fractional["action"], "none")
        self.assertEqual(fractional["examples"], [])
        self.assertEqual(manifest["validation"]["warnings"], [])
        self.assertEqual(manifest["validation"]["ignored_count_files"], [])
        checks = {entry["name"]: entry["status"] for entry in manifest["validation"]["checks"]}
        self.assertTrue(checks)
        self.assertTrue(all(status == "passed" for status in checks.values()))
        self.assertIn("annotation_id_compatibility", checks)
        self.assertIn("fractional_counts_policy", checks)
        self.assertIn("sample_source_mapping", checks)
        self.assertEqual(
            manifest["rtrans_config"]["counts"],
            {"dir": "counts", "suffix": ".txt", "table": None},
        )
        self.assertEqual(manifest["rtrans_config"]["samples"], "samples.tsv")

        # The emitted samples.tsv/counts directory/reference config pass the
        # existing Python config validator (schema, samples, models) directly.
        cfg = {
            "species": "human",
            "results_dir": "results",
            "samples": manifest["rtrans_config"]["samples"],
            "counts": manifest["rtrans_config"]["counts"],
            "models": [{"name": "Condition", "slug": "condition"}],
        }
        report = validate_workflow_config(cfg, out, schema_path=SCHEMA, enforce_consistency=False)
        self.assertTrue(report["valid"])
        statuses = {entry["name"]: entry["status"] for entry in report["checks"]}
        self.assertEqual(statuses["schema"], "passed")
        self.assertEqual(statuses["models_and_samples"], "passed")
        self.assertEqual(report["warnings"], [])

        # Snakemake counts_inputs() resolves exactly the generated per-sample files.
        ns = _load_common_smk_counts_helpers()
        ns["ROOT"] = str(self.tmp)
        ns["config"] = {"counts": {"dir": "out/counts", "suffix": ".txt", "table": None}}
        ns["sample_names"] = lambda: list(EXPECTED_COUNTS)
        inputs_from_smok = ns["counts_inputs"]()
        self.assertEqual(
            [Path(path).name for path in inputs_from_smok],
            [f"{sample}.txt" for sample in EXPECTED_COUNTS],
        )
        self.assertTrue(all(Path(path).is_file() for path in inputs_from_smok))

    def test_import_featurecounts_tables_end_to_end(self):
        options_matrix = make_options(self.tmp, out_dir=self.tmp / "out_matrix")
        manifest_matrix = ci.import_counts(options_matrix, now=FIXED_NOW)
        options_tables = make_options(
            self.tmp,
            source_format="featurecounts-tables",
            counts_path=TABLES_DIR,
            samples_path=SAMPLES_TABLES,
            out_dir=self.tmp / "out_tables",
        )
        manifest_tables = ci.import_counts(options_tables, now=FIXED_NOW)
        self.assertEqual(manifest_tables["source"]["format"], "featurecounts-tables")
        self.assertEqual(manifest_tables["source"]["featurecounts"]["tool_version"], "2.0.6")
        self.assertEqual(manifest_tables["source"]["featurecounts"]["detected_in_files"], 4)
        self.assertEqual(manifest_tables["source"]["featurecounts"]["total_count_files"], 4)
        self.assertEqual(
            {entry["role"] for entry in manifest_tables["inputs"]},
            {"samples_mapping", "annotation", "count_table"},
        )
        table_inputs = [
            entry for entry in manifest_tables["inputs"] if entry["role"] == "count_table"
        ]
        self.assertEqual([entry["sample"] for entry in table_inputs], list(EXPECTED_COUNTS))
        for entry in table_inputs:
            self.assertEqual(entry["source"], f"sample_s{entry['sample'][-1]}.txt")
            self.assertEqual(entry["featurecounts"]["tool_version"], "2.0.6")
        self.assertEqual(manifest_tables["validation"]["fractional_counts"]["n_values"], 32)
        checks = {
            entry["name"]: entry["status"] for entry in manifest_tables["validation"]["checks"]
        }
        self.assertEqual(checks["gene_set_consistency"], "passed")
        self.assertTrue(all(status == "passed" for status in checks.values()))

        for sample, expected in EXPECTED_COUNTS.items():
            self.assertEqual(
                (options_tables.out_dir / "counts" / f"{sample}.txt").read_bytes(),
                (options_matrix.out_dir / "counts" / f"{sample}.txt").read_bytes(),
            )
            self.assertEqual(
                [
                    int(row[1])
                    for row in count_lines(options_tables.out_dir / "counts" / f"{sample}.txt")
                ],
                expected,
            )
        self.assertEqual(
            (options_tables.out_dir / "samples.tsv").read_text(encoding="utf-8"),
            EXPECTED_SAMPLES_TSV,
        )
        self.assertEqual(
            manifest_tables["counts"]["total_counts"],
            manifest_matrix["counts"]["total_counts"],
        )
        self.assertEqual(
            manifest_tables["counts"]["genes_sha256"],
            manifest_matrix["counts"]["genes_sha256"],
        )

    def test_tables_mode_extra_files_require_explicit_flag(self):
        tables_copy = self.tmp / "tables"
        shutil.copytree(TABLES_DIR, tables_copy)
        write_text(tables_copy / "notes.txt", "not a featureCounts table\n")
        options = make_options(
            self.tmp,
            source_format="featurecounts-tables",
            counts_path=tables_copy,
            samples_path=SAMPLES_TABLES,
            out_dir=self.tmp / "out_extra",
        )
        message = self.assert_import_error(
            options,
            "not referenced by the samples mapping",
            "notes.txt",
            "--allow-extra-count-files",
        )
        self.assertIn("1 file", message)
        allowed = make_options(
            self.tmp,
            source_format="featurecounts-tables",
            counts_path=tables_copy,
            samples_path=SAMPLES_TABLES,
            out_dir=self.tmp / "out_extra_allowed",
            allow_extra_count_files=True,
        )
        manifest = ci.import_counts(allowed, now=FIXED_NOW)
        self.assertEqual(manifest["validation"]["ignored_count_files"], ["notes.txt"])
        warnings = manifest["validation"]["warnings"]
        self.assertEqual([w["code"] for w in warnings], ["extra_count_files_ignored"])
        self.assertIn("notes.txt", warnings[0]["message"])
        self.assertTrue((allowed.out_dir / "counts" / "SYN_S1.txt").is_file())

    def test_custom_column_names_and_metadata_preservation(self):
        mapping = write_text(
            self.tmp / "mapping_custom.tsv",
            "sample_id\tbam\tCondition\tBatch\n"
            "SYN_S1\ts1.bam\tcontrol\tB1\n"
            "SYN_S2\ts2.bam\tcontrol\t\n"
            "SYN_S3\ts3.bam\ttreated\tB1\n"
            "SYN_S4\ts4.bam\ttreated\tB2\n",
        )
        options = make_options(
            self.tmp,
            samples_path=mapping,
            sample_column="sample_id",
            source_column="bam",
            out_dir=self.tmp / "out_custom",
        )
        manifest = ci.import_counts(options, now=FIXED_NOW)
        self.assertEqual(manifest["parameters"]["sample_column"], "sample_id")
        self.assertEqual(manifest["parameters"]["source_column"], "bam")
        rows = read_tsv(options.out_dir / "samples.tsv")
        self.assertEqual(rows[0], ["Sample names", "Condition", "Batch"])
        self.assertEqual(rows[1], ["SYN_S1", "control", "B1"])
        self.assertEqual(rows[2], ["SYN_S2", "control", ""])
        self.assertEqual(rows[3], ["SYN_S3", "treated", "B1"])
        self.assertEqual(rows[4], ["SYN_S4", "treated", "B2"])

    def test_cli_json_report_and_exit_codes(self):
        out_json = self.tmp / "cli_out_json"
        proc = self.run_cli(
            "--format",
            "featurecounts-matrix",
            "--counts",
            MATRIX.relative_to(ROOT).as_posix(),
            "--samples",
            SAMPLES_MATRIX.relative_to(ROOT).as_posix(),
            "--annotation",
            ANNOTATION.relative_to(ROOT).as_posix(),
            "--out-dir",
            out_json,
            "--report",
            "report.html",
            "--json",
        )
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        payload = json.loads(proc.stdout)
        manifest = json.loads((out_json / "import_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(payload, manifest)
        self.assertEqual(manifest["status"], "ok")
        report_path = out_json / "report.html"
        self.assertTrue(report_path.is_file())
        report_text = report_path.read_text(encoding="utf-8")
        self.assertIn("RTrans counts import report", report_text)
        self.assertIn("SYN_S1", report_text)
        self.assertIn("featureCounts", report_text)
        self.assertIn("Genes: 8", report_text)
        self.assertEqual(manifest["outputs"]["report"]["path"], "report.html")
        self.assertEqual(manifest["outputs"]["report"]["sha256"], sha256_file(report_path))
        self.assertIn(
            {
                "path": "report.html",
                "sha256": sha256_file(report_path),
                "bytes": report_path.stat().st_size,
            },
            manifest["outputs"]["files"],
        )

        out_text = self.tmp / "cli_out_text"
        proc_text = self.run_cli(
            "--format",
            "featurecounts-matrix",
            "--counts",
            MATRIX,
            "--samples",
            SAMPLES_MATRIX,
            "--annotation",
            ANNOTATION,
            "--out-dir",
            out_text,
        )
        self.assertEqual(proc_text.returncode, 0, proc_text.stdout + proc_text.stderr)
        self.assertIn("OK: imported 8 genes x 4 samples", proc_text.stdout)
        self.assertIn("samples:", proc_text.stdout)
        self.assertIn("manifest:", proc_text.stdout)
        self.assertEqual(proc_text.stderr, "")

        # Validation failure with --json: exit 1, JSON error, no output directory.
        bad_matrix = self.mutated_matrix(
            "SYN_GENE_001\tchr1\t100\t600\t+\t501\t10",
            "SYN_GENE_001\tchr1\t100\t600\t+\t501\t10.5",
        )
        bad_out = self.tmp / "cli_bad_out"
        proc_bad = self.run_cli(
            "--counts",
            bad_matrix,
            "--samples",
            SAMPLES_MATRIX,
            "--annotation",
            ANNOTATION,
            "--out-dir",
            bad_out,
            "--json",
        )
        self.assertEqual(proc_bad.returncode, 1)
        error_payload = json.loads(proc_bad.stdout)
        self.assertEqual(error_payload["status"], "error")
        self.assertIn("fractional", error_payload["error"])
        self.assertIn("error:", proc_bad.stderr)
        self.assertIn("fractional", proc_bad.stderr)
        self.assertFalse(bad_out.exists())

        proc_bad_text = self.run_cli(
            "--counts",
            bad_matrix,
            "--samples",
            SAMPLES_MATRIX,
            "--annotation",
            ANNOTATION,
            "--out-dir",
            self.tmp / "cli_bad_out2",
        )
        self.assertEqual(proc_bad_text.returncode, 1)
        self.assertEqual(proc_bad_text.stdout, "")
        self.assertIn("error:", proc_bad_text.stderr)
        self.assertIn("fractional", proc_bad_text.stderr)

        # CLI usage error (missing required argument) uses argparse exit code 2.
        proc_usage = self.run_cli()
        self.assertEqual(proc_usage.returncode, 2)

    def test_fractional_round_cli_warns_and_records_manifest(self):
        rounded_matrix = write_text(
            self.tmp / "matrix_fractional.txt",
            MATRIX.read_text(encoding="utf-8").replace(
                "SYN_GENE_001\tchr1\t100\t600\t+\t501\t10\t12\t40\t44",
                "SYN_GENE_001\tchr1\t100\t600\t+\t501\t10.6\t12.5\t40\t44",
                1,
            ),
        )
        out = self.tmp / "out_round_cli"
        proc = self.run_cli(
            "--counts",
            rounded_matrix,
            "--samples",
            SAMPLES_MATRIX,
            "--annotation",
            ANNOTATION,
            "--out-dir",
            out,
            "--fractional-policy",
            "round",
            "--json",
        )
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("warning: fractional_counts_rounded:", proc.stderr)
        manifest = json.loads(proc.stdout)
        self.assertEqual(manifest["parameters"]["fractional_policy"], "round")
        fractional = manifest["validation"]["fractional_counts"]
        self.assertEqual(fractional["policy"], "round")
        self.assertEqual(fractional["n_values"], 32)
        self.assertEqual(fractional["n_affected"], 2)
        self.assertEqual(fractional["action"], "rounded")
        self.assertEqual(
            fractional["examples"],
            [
                {
                    "gene_id": "SYN_GENE_001",
                    "sample": "SYN_S1",
                    "value": 10.6,
                    "rounded": 11,
                },
                {
                    "gene_id": "SYN_GENE_001",
                    "sample": "SYN_S2",
                    "value": 12.5,
                    "rounded": 12,
                },
            ],
        )
        self.assertEqual(
            [w["code"] for w in manifest["validation"]["warnings"]],
            ["fractional_counts_rounded"],
        )
        rows = count_lines(out / "counts" / "SYN_S1.txt")
        self.assertEqual(rows[0], ["SYN_GENE_001", "11"])
        rows_s2 = count_lines(out / "counts" / "SYN_S2.txt")
        self.assertEqual(rows_s2[0], ["SYN_GENE_001", "12"])
        for sample in EXPECTED_COUNTS:
            for row in count_lines(out / "counts" / f"{sample}.txt"):
                self.assertRegex(row[1], r"^\d+$")

    def test_provenance_sha256_and_deterministic_output(self):
        out1 = self.tmp / "det1"
        out2 = self.tmp / "det2"
        manifest1 = ci.import_counts(make_options(self.tmp, out_dir=out1), now=FIXED_NOW)
        manifest2 = ci.import_counts(make_options(self.tmp, out_dir=out2), now=FIXED_NOW)
        self.assertEqual(manifest1, manifest2)
        self.assertEqual(
            (out1 / "import_manifest.json").read_bytes(),
            (out2 / "import_manifest.json").read_bytes(),
        )
        files1 = sorted(p.relative_to(out1).as_posix() for p in out1.rglob("*") if p.is_file())
        files2 = sorted(p.relative_to(out2).as_posix() for p in out2.rglob("*") if p.is_file())
        self.assertEqual(files1, files2)
        for rel in files1:
            self.assertEqual((out1 / rel).read_bytes(), (out2 / rel).read_bytes(), rel)

        # The output directory path itself is not embedded in the manifest.
        manifest_text = (out1 / "import_manifest.json").read_text(encoding="utf-8")
        self.assertNotIn(str(out1), manifest_text)
        self.assertNotIn("det1", manifest_text)
        self.assertRegex(manifest1["created_at"], r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z$")
        for entry in manifest1["inputs"]:
            path = Path(entry["path"])
            if not path.is_absolute():
                path = ROOT / path
            self.assertEqual(entry["sha256"], sha256_file(path))
        self.assertEqual(manifest1["source"]["featurecounts"]["tool_version"], "2.0.6")
        self.assertIn(
            "featureCounts",
            manifest1["source"]["featurecounts"]["names_observed"],
        )
        self.assertEqual(manifest1["source"]["featurecounts"]["source"], "header_comment")

        # Different timestamps change only created_at.
        other_now = datetime(2026, 12, 21, 0, 0, 0, tzinfo=timezone.utc)
        manifest3 = ci.import_counts(
            make_options(self.tmp, out_dir=self.tmp / "det3"), now=other_now
        )
        self.assertEqual(manifest3["created_at"], "2026-12-21T00:00:00Z")
        manifest1_without_time = dict(manifest1)
        manifest3_without_time = dict(manifest3)
        manifest1_without_time.pop("created_at")
        manifest3_without_time.pop("created_at")
        self.assertEqual(manifest1_without_time, manifest3_without_time)

    def test_refuses_to_overwrite_non_empty_output(self):
        out = self.tmp / "occupied"
        out.mkdir()
        keep = write_text(out / "keep.txt", "keep me\n")
        options = make_options(self.tmp, out_dir=out)
        with self.assertRaises(ci.CountsImportError) as ctx:
            ci.import_counts(options, now=FIXED_NOW)
        message = str(ctx.exception)
        for needle in ("not empty", "refusing to overwrite"):
            self.assertIn(needle, message)
        self.assertIn("keep.txt", message)
        self.assertEqual(keep.read_text(encoding="utf-8"), "keep me\n")
        self.assertFalse((out / "counts").exists())

        file_out = write_text(self.tmp / "out_file", "already a file\n")
        with self.assertRaises(ci.CountsImportError) as ctx:
            ci.import_counts(make_options(self.tmp, out_dir=file_out), now=FIXED_NOW)
        self.assertIn("not a directory", str(ctx.exception))
        self.assertEqual(file_out.read_text(encoding="utf-8"), "already a file\n")


class CountsImportValidationTests(CountsImportTestCase):
    def test_sample_mapping_errors(self):
        # Duplicate sample names.
        mapping = self.mutated_mapping(
            lambda text: text.replace("SYN_S2\ts2.bam", "SYN_S1\ts2.bam", 1)
        )
        self.assert_import_error(
            make_options(self.tmp, samples_path=mapping),
            "duplicate sample name",
            "SYN_S1",
        )

        # Empty sample name.
        mapping = self.mutated_mapping(lambda text: text.replace("SYN_S2\ts2.bam", "\ts2.bam", 1))
        self.assert_import_error(
            make_options(self.tmp, samples_path=mapping),
            "empty or missing sample name",
        )

        # Missing required columns.
        mapping = self.mutated_mapping(
            lambda text: text.replace("Sample names\tcount_column", "sample_id\tcount_column", 1)
        )
        self.assert_import_error(
            make_options(self.tmp, samples_path=mapping),
            "missing required column(s): Sample names",
        )
        mapping = self.mutated_mapping(
            lambda text: (
                "\n".join(
                    "\t".join(line.split("\t")[:1] + line.split("\t")[2:])
                    for line in text.splitlines()
                )
                + "\n"
            )
        )
        self.assert_import_error(
            make_options(self.tmp, samples_path=mapping),
            "missing required column(s): count_column",
        )

        # Empty source value.
        mapping = self.mutated_mapping(lambda text: text.replace("SYN_S2\ts2.bam", "SYN_S2\t", 1))
        self.assert_import_error(
            make_options(self.tmp, samples_path=mapping),
            "empty or missing source",
            "SYN_S2",
        )

        # Unknown source column in matrix.
        mapping = self.mutated_mapping(
            lambda text: text.replace("SYN_S4\ts4.bam", "SYN_S4\ts9.bam", 1)
        )
        self.assert_import_error(
            make_options(self.tmp, samples_path=mapping),
            "not present in featureCounts matrix",
            "s9.bam",
        )

        # Unmapped matrix count column (silently dropping a sample is forbidden).
        mapping = self.mutated_mapping(
            lambda text: (
                "\n".join(line for line in text.splitlines() if not line.startswith("SYN_S4\t"))
                + "\n"
            )
        )
        self.assert_import_error(
            make_options(self.tmp, samples_path=mapping),
            "not mapped in samples mapping",
            "s4.bam",
        )

        # Two samples mapping to the same count column.
        mapping = self.mutated_mapping(
            lambda text: text.replace("SYN_S4\ts4.bam", "SYN_S4\ts1.bam", 1)
        )
        self.assert_import_error(
            make_options(self.tmp, samples_path=mapping),
            "mapped to multiple samples",
            "s1.bam",
        )

        # Unsafe sample name and case-only collision.
        mapping = self.mutated_mapping(
            lambda text: text.replace("SYN_S2\ts2.bam", "../SYN_S2\ts2.bam", 1)
        )
        self.assert_import_error(
            make_options(self.tmp, samples_path=mapping),
            "invalid sample name",
            "unsupported character",
        )
        mapping = self.mutated_mapping(
            lambda text: text.replace("SYN_S2\ts2.bam", "sYn_S1\ts2.bam", 1)
        )
        self.assert_import_error(
            make_options(self.tmp, samples_path=mapping),
            "differ only by case",
        )

        # Invalid --source-column configuration.
        self.assert_import_error(
            make_options(self.tmp, source_column="Sample names"),
            "must be different columns",
        )
        self.assert_import_error(
            make_options(self.tmp, suffix=""),
            "invalid counts suffix",
        )

    def test_identifier_and_annotation_errors(self):
        # Duplicate gene ID.
        bad = self.mutated_matrix("SYN_GENE_002\tchr1\t1000", "SYN_GENE_001\tchr1\t1000")
        self.assert_import_error(
            make_options(self.tmp, counts_path=bad),
            "duplicate gene ID 'SYN_GENE_001'",
        )

        # Missing/empty gene ID.
        bad = self.mutated_matrix("SYN_GENE_002\tchr1\t1000", "\tchr1\t1000")
        self.assert_import_error(
            make_options(self.tmp, counts_path=bad),
            "empty or missing gene ID",
        )

        # Unknown count gene ID vs annotation.
        bad = self.mutated_matrix("SYN_GENE_002\tchr1\t1000", "SYN_GENE_999\tchr1\t1000")
        self.assert_import_error(
            make_options(self.tmp, counts_path=bad),
            "annotation compatibility failed",
            "SYN_GENE_999",
            "not present in annotation",
            "never stripped",
        )

        # Annotation missing required column.
        annotation = self.mutated_annotation(
            lambda text: text.replace("gene_id\tgene_name", "gene\tgene_name", 1)
        )
        self.assert_import_error(
            make_options(self.tmp, annotation_path=annotation),
            "missing required gene ID column 'gene_id'",
        )

        # Annotation duplicate gene ID.
        annotation = self.mutated_annotation(
            lambda text: text + "SYN_GENE_001\tSYN_DUP\tprotein_coding\n"
        )
        self.assert_import_error(
            make_options(self.tmp, annotation_path=annotation),
            "duplicate gene ID 'SYN_GENE_001'",
        )

        # Annotation table with a missing gene ID cell.
        annotation = self.mutated_annotation(
            lambda text: text.replace("SYN_GENE_002\tSYN_B", "\tSYN_B", 1)
        )
        self.assert_import_error(
            make_options(self.tmp, annotation_path=annotation),
            "empty or missing gene ID",
        )

    def test_annotation_only_genes_listed_or_rejected(self):
        annotation = self.mutated_annotation(lambda text: text + "SYN_GENE_009\tSYN_I\tlncRNA\n")
        options = make_options(
            self.tmp, annotation_path=annotation, out_dir=self.tmp / "out_annot_only"
        )
        manifest = ci.import_counts(options, now=FIXED_NOW)
        self.assertEqual(manifest["annotation"]["n_annotation_genes_without_counts"], 1)
        unmapped = manifest["annotation"]["unmapped_annotation_genes"]
        self.assertEqual(unmapped["count"], 1)
        self.assertEqual(unmapped["examples"], ["SYN_GENE_009"])
        self.assertEqual(unmapped["file"], ci.UNMAPPED_ANNOTATION_FILENAME)
        sidecar = options.out_dir / ci.UNMAPPED_ANNOTATION_FILENAME
        self.assertTrue(sidecar.is_file())
        self.assertEqual(
            sidecar.read_text(encoding="utf-8"),
            "gene_id\tgene_name\nSYN_GENE_009\tSYN_I\n",
        )
        self.assertEqual(unmapped["sha256"], sha256_file(sidecar))
        self.assertEqual(unmapped["bytes"], sidecar.stat().st_size)
        self.assertEqual(
            manifest["outputs"]["unmapped_annotation_genes"]["file"],
            ci.UNMAPPED_ANNOTATION_FILENAME,
        )
        self.assertEqual(
            [w["code"] for w in manifest["validation"]["warnings"]],
            ["annotation_genes_without_counts"],
        )
        self.assertIn("SYN_GENE_009", manifest["validation"]["warnings"][0]["message"])
        self.assertIn(
            {
                "path": ci.UNMAPPED_ANNOTATION_FILENAME,
                "sha256": sha256_file(sidecar),
                "bytes": sidecar.stat().st_size,
            },
            manifest["outputs"]["files"],
        )

        strict = make_options(
            self.tmp,
            annotation_path=annotation,
            out_dir=self.tmp / "out_annot_strict",
            require_all_annotation_genes=True,
        )
        self.assert_import_error(
            strict,
            "annotation compatibility failed",
            "SYN_GENE_009",
            "--require-all-annotation-genes",
        )

    def test_tables_gene_set_and_order_mismatch(self):
        tables_copy = self.tmp / "tables_gene_mismatch"
        shutil.copytree(TABLES_DIR, tables_copy)
        s2_path = tables_copy / "sample_s2.txt"
        text_s2 = s2_path.read_text(encoding="utf-8")
        self.assertIn("SYN_GENE_008", text_s2)
        write_text(
            s2_path,
            text_s2.replace("SYN_GENE_008\tchr4", "SYN_GENE_999\tchr4", 1),
        )
        self.assert_import_error(
            make_options(
                self.tmp,
                source_format="featurecounts-tables",
                counts_path=tables_copy,
                samples_path=SAMPLES_TABLES,
                out_dir=self.tmp / "out_gene_mismatch",
            ),
            "identical gene IDs in identical order",
            "1 missing",
            "1 extra",
            "SYN_GENE_999",
        )

        tables_order = self.tmp / "tables_order_mismatch"
        shutil.copytree(TABLES_DIR, tables_order)
        s3_path = tables_order / "sample_s3.txt"
        lines = s3_path.read_text(encoding="utf-8").splitlines()
        # Swap the first two data rows (keeping header/comments intact).
        first_data = next(i for i, line in enumerate(lines) if line.startswith("SYN_GENE_"))
        lines[first_data], lines[first_data + 1] = lines[first_data + 1], lines[first_data]
        write_text(s3_path, "\n".join(lines) + "\n")
        self.assert_import_error(
            make_options(
                self.tmp,
                source_format="featurecounts-tables",
                counts_path=tables_order,
                samples_path=SAMPLES_TABLES,
                out_dir=self.tmp / "out_order_mismatch",
            ),
            "identical gene IDs in identical order",
            "same gene set but different gene order",
        )

    def test_count_value_errors_and_fractional_reject(self):
        matrix_text = MATRIX.read_text(encoding="utf-8")
        first_cells = "SYN_GENE_001\tchr1\t100\t600\t+\t501\t10\t12\t40\t44"
        self.assertIn(first_cells, matrix_text)

        def bad_value(new_cells):
            return self.mutated_matrix(first_cells, new_cells)

        cases = [
            (
                "SYN_GENE_001\tchr1\t100\t600\t+\t501\tabc\t12\t40\t44",
                ("non-numeric or non-finite count value 'abc'", "SYN_GENE_001", "SYN_S1"),
            ),
            (
                "SYN_GENE_001\tchr1\t100\t600\t+\t501\tNA\t12\t40\t44",
                ("missing/NA count value 'NA'", "never zero-filled"),
            ),
            (
                "SYN_GENE_001\tchr1\t100\t600\t+\t501\t\t12\t40\t44",
                ("missing/NA count value ''", "never zero-filled"),
            ),
            (
                "SYN_GENE_001\tchr1\t100\t600\t+\t501\t-5\t12\t40\t44",
                ("negative count value -5", "SYN_GENE_001", "SYN_S1"),
            ),
            (
                "SYN_GENE_001\tchr1\t100\t600\t+\t501\tInf\t12\t40\t44",
                ("non-numeric or non-finite count value 'Inf'",),
            ),
            (
                "SYN_GENE_001\tchr1\t100\t600\t+\t501\t10.6\t12\t40\t44",
                (
                    "Non-integer (fractional) count values",
                    "policy='reject'",
                    "SYN_GENE_001/SYN_S1=10.6",
                    "--fractional-policy round",
                ),
            ),
        ]
        for index, (cells, needles) in enumerate(cases):
            with self.subTest(index=index, needles=needles):
                bad_matrix = bad_value(cells)
                self.assert_import_error(
                    make_options(
                        self.tmp,
                        counts_path=bad_matrix,
                        out_dir=self.tmp / f"out_bad_value_{index}",
                    ),
                    *needles,
                )

        # Fractional counts rejected by default even with explicit policy name.
        bad_matrix = bad_value("SYN_GENE_001\tchr1\t100\t600\t+\t501\t10.6\t12\t40\t44")
        self.assert_import_error(
            make_options(
                self.tmp,
                counts_path=bad_matrix,
                fractional_policy="reject",
                out_dir=self.tmp / "out_reject_explicit",
            ),
            "Non-integer (fractional) count values",
        )

    def test_featurecounts_structure_errors(self):
        text = MATRIX.read_text(encoding="utf-8")
        missing_geneid = write_text(
            self.tmp / "missing_geneid.txt",
            text.replace("Geneid\tChr", "Gene\tChr", 1),
        )
        self.assert_import_error(
            make_options(self.tmp, counts_path=missing_geneid),
            "missing required first column 'Geneid'",
        )

        bad_prefix = write_text(
            self.tmp / "bad_prefix.txt",
            '# Program:featureCounts v2.0.6; Command:"featureCounts"\n'
            "Geneid\tChr\tStart\tEnd\tStrand\ts1.bam\n"
            "SYN_GENE_001\tchr1\t100\t600\t+\t10\n",
        )
        self.assert_import_error(
            make_options(self.tmp, counts_path=bad_prefix),
            "unrecognized featureCounts annotation columns",
        )

        bad_columns = write_text(
            self.tmp / "bad_columns.txt",
            "Geneid\tChr\tStart\tEnd\tStrand\tLength\ts1.bam\ts2.bam\ts3.bam\ts4.bam\n"
            "SYN_GENE_001\tchr1\t100\t600\t+\t501\t10\t12\t40\n",
        )
        self.assert_import_error(
            make_options(self.tmp, counts_path=bad_columns),
            "expected 10 tab-separated columns, got 9",
        )

        duplicate_header = write_text(
            self.tmp / "duplicate_header.txt",
            "Geneid\tChr\tStart\tEnd\tStrand\tLength\ts1.bam\ts1.bam\ts3.bam\ts4.bam\n"
            "SYN_GENE_001\tchr1\t100\t600\t+\t501\t10\t12\t40\t44\n",
        )
        self.assert_import_error(
            make_options(self.tmp, counts_path=duplicate_header),
            "duplicate column name(s) in featureCounts header",
            "s1.bam",
        )

        empty_matrix = write_text(
            self.tmp / "empty_matrix.txt",
            '# Program:featureCounts v2.0.6; Command:"featureCounts"\n',
        )
        self.assert_import_error(
            make_options(self.tmp, counts_path=empty_matrix),
            "no featureCounts header found",
        )

        # Matrix passed as tables directory / file, and vice versa.
        self.assert_import_error(
            make_options(self.tmp, counts_path=TABLES_DIR),
            "must be a featureCounts matrix file",
        )
        self.assert_import_error(
            make_options(
                self.tmp,
                source_format="featurecounts-tables",
                counts_path=MATRIX,
                samples_path=SAMPLES_TABLES,
                out_dir=self.tmp / "out_wrong_dir",
            ),
            "must be a directory of per-sample featureCounts tables",
        )

        # Multi-column matrix used as a per-sample table in tables mode.
        tables_multi = self.tmp / "tables_multi"
        tables_multi.mkdir()
        write_text(tables_multi / "sample_s1.txt", text)
        mapping = self.mutated_mapping(
            lambda m: (
                "\n".join(
                    line
                    for line in m.splitlines()
                    if not line.startswith(("SYN_S2\t", "SYN_S3\t", "SYN_S4\t"))
                )
                + "\n"
            ),
            source=SAMPLES_TABLES,
        )
        self.assert_import_error(
            make_options(
                self.tmp,
                source_format="featurecounts-tables",
                counts_path=tables_multi,
                samples_path=mapping,
                out_dir=self.tmp / "out_multi",
            ),
            "must contain exactly one sample count column",
            "--format featurecounts-matrix",
        )

        # Path traversal in File names.
        mapping = self.mutated_mapping(
            lambda m: m.replace("sample_s1.txt", "../sample_s1.txt", 1),
            source=SAMPLES_TABLES,
        )
        self.assert_import_error(
            make_options(
                self.tmp,
                source_format="featurecounts-tables",
                counts_path=TABLES_DIR,
                samples_path=mapping,
                out_dir=self.tmp / "out_traversal",
            ),
            "invalid 'File names' path",
            "traversal",
        )

    def test_missing_inputs_reported_explicitly(self):
        self.assert_import_error(
            make_options(self.tmp, counts_path=self.tmp / "nope.txt"),
            "featureCounts matrix not found",
        )
        self.assert_import_error(
            make_options(self.tmp, samples_path=self.tmp / "nope.tsv"),
            "samples mapping not found",
        )
        self.assert_import_error(
            make_options(self.tmp, annotation_path=self.tmp / "nope.tsv"),
            "annotation table not found",
        )


if __name__ == "__main__":
    unittest.main()
