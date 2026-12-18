from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import splicing_feasibility as sf  # noqa: E402

FIXTURE = ROOT / "tests" / "fixtures" / "splicing"


def _copy_fixture(tmp: Path) -> Path:
    dest = tmp / "splicing"
    shutil.copytree(FIXTURE, dest)
    return dest


def _read_lines(path: Path) -> list[str]:
    return path.read_text(encoding="utf-8").splitlines()


def _write_lines(path: Path, lines: list[str]) -> None:
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def _set_cell(path: Path, row_id: str, column: str, value: str) -> None:
    lines = _read_lines(path)
    header = lines[0].split("\t")
    assert column in header, (column, header)
    idx = header.index(column)
    found = False
    for i in range(1, len(lines)):
        cells = lines[i].split("\t")
        if cells[0] == row_id:
            cells[idx] = value
            lines[i] = "\t".join(cells)
            found = True
            break
    assert found, row_id
    _write_lines(path, lines)


def _codes(report: dict) -> set[str]:
    return {d["code"] for d in report["diagnostics"]}


class SplicingFixtureTests(unittest.TestCase):
    def test_fixture_is_valid_and_computes_expected_psi(self):
        report = sf.validate_splicing_fixture(FIXTURE)
        self.assertEqual(report["kind"], "rtrans_splicing_feasibility")
        self.assertEqual(report["schema_version"], 1)
        self.assertEqual(report["status"], "ok")
        self.assertEqual(report["diagnostics"], [])
        self.assertEqual(report["summary"]["n_errors"], 0)
        self.assertEqual(report["summary"]["n_warnings"], 0)
        self.assertEqual(report["summary"]["n_samples"], 6)
        self.assertEqual(report["summary"]["n_conditions"], 2)
        self.assertEqual(report["summary"]["n_genes"], 2)
        self.assertEqual(report["summary"]["n_transcripts"], 4)
        self.assertEqual(report["summary"]["n_exons"], 6)
        self.assertEqual(report["summary"]["n_junctions"], 6)
        self.assertEqual(report["summary"]["n_events"], 2)
        self.assertEqual(
            report["summary"]["matrices_present"],
            ["exon_counts.tsv", "transcript_counts.tsv", "junction_counts.tsv"],
        )
        self.assertEqual(report["samples"]["condition_order"], ["control", "treated"])
        self.assertEqual(
            report["samples"]["condition_counts"], {"control": 3, "treated": 3}
        )

        ev1 = report["events"]["EV1"]
        self.assertEqual(ev1["target_exon_id"], "E2")
        self.assertEqual(ev1["inclusion_junctions"], ["J1", "J2"])
        self.assertEqual(ev1["skipping_junctions"], ["J3"])
        # ctrl_1: inc=40+38=78, skip=10 -> 78/88
        self.assertAlmostEqual(ev1["psi"]["ctrl_1"], 78 / 88)
        self.assertEqual(ev1["inclusion_reads"]["ctrl_1"], 78)
        self.assertEqual(ev1["skipping_reads"]["ctrl_1"], 10)
        # treat_1: inc=6+5=11, skip=44 -> 11/55
        self.assertAlmostEqual(ev1["psi"]["treat_1"], 11 / 55)
        self.assertIsNone(ev1["psi"].get("NA_sample"))
        self.assertEqual(ev1["reference_condition"], "control")
        self.assertEqual(ev1["comparison_condition"], "treated")
        self.assertLess(ev1["delta_psi"], -0.5)
        self.assertAlmostEqual(
            ev1["mean_psi_by_condition"]["control"],
            (78 / 88 + 84 / 92 + 70 / 82) / 3,
        )
        self.assertAlmostEqual(
            ev1["mean_psi_by_condition"]["treated"],
            (11 / 55 + 11 / 51 + 13 / 55) / 3,
        )
        self.assertAlmostEqual(
            ev1["delta_psi"],
            ev1["mean_psi_by_condition"]["treated"]
            - ev1["mean_psi_by_condition"]["control"],
        )

        ev2 = report["events"]["EV2"]
        self.assertEqual(ev2["target_exon_id"], "E5")
        # ctrl_1: inc=5+4=9, skip=40 -> 9/49 (minus-strand gene)
        self.assertAlmostEqual(ev2["psi"]["ctrl_1"], 9 / 49)
        # treat_1: inc=40+36=76, skip=8 -> 76/84
        self.assertAlmostEqual(ev2["psi"]["treat_1"], 76 / 84)
        self.assertGreater(ev2["delta_psi"], 0.5)

        # Deterministic JSON-serializable report.
        first = json.dumps(report, sort_keys=True)
        second = json.dumps(sf.validate_splicing_fixture(FIXTURE), sort_keys=True)
        self.assertEqual(first, second)

    def test_psi_rows_and_policy(self):
        report = sf.validate_splicing_fixture(FIXTURE)
        rows = sf.psi_rows(report)
        self.assertEqual(len(rows), 12)  # 2 events x 6 samples
        by_key = {(r[0], r[3]): r for r in rows}
        self.assertEqual(by_key[("EV1", "ctrl_1")][4], "control")
        self.assertEqual(by_key[("EV1", "ctrl_1")][5], "78")
        self.assertEqual(by_key[("EV1", "ctrl_1")][6], "10")
        self.assertAlmostEqual(float(by_key[("EV1", "ctrl_1")][7]), 78 / 88, places=5)
        self.assertEqual(report["policy"]["missing_values"],
                         "explicit NA/null only; no zero-fill or imputation")
        self.assertIn("cassette_exon", report["policy"]["event_types"])
        # Catalog covers every documented unsupported-input diagnostic.
        for code in (
            "SPLICING_NO_SPLICE_INPUTS", "SPLICING_MISSING_ANNOTATION",
            "SPLICING_MISSING_JUNCTION_ANNOTATION",
            "SPLICING_MISSING_JUNCTION_COUNTS", "SPLICING_MISSING_EVENTS",
            "SPLICING_ID_MISMATCH", "SPLICING_ID_VERSION_MISMATCH",
            "SPLICING_INSUFFICIENT_REPLICATES",
            "SPLICING_INSUFFICIENT_CONDITIONS",
            "SPLICING_INVALID_COUNTS", "SPLICING_NON_INTEGER_COUNTS",
            "SPLICING_SAMPLE_MISMATCH", "SPLICING_ANNOTATION_INCONSISTENT",
            "SPLICING_INVALID_JUNCTION", "SPLICING_UNSUPPORTED_EVENT_TYPE",
            "SPLICING_AMBIGUOUS_EVENT", "SPLICING_ZERO_DENOMINATOR",
            "SPLICING_ORGANISM_ANNOTATION_UNAVAILABLE",
            "SPLICING_NO_TRANSCRIPTOME", "SPLICING_UNSUPPORTED_METHOD",
        ):
            self.assertIn(code, sf.DIAGNOSTIC_CATALOG)
            self.assertIn(sf.DIAGNOSTIC_CATALOG[code]["severity"],
                          {"error", "warning"})


class SplicingUnsupportedInputTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.fx = _copy_fixture(self.tmp)

    def tearDown(self):
        self._tmp.cleanup()

    def test_missing_junction_counts(self):
        (self.fx / "junction_counts.tsv").unlink()
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_MISSING_JUNCTION_COUNTS", _codes(report))
        self.assertEqual(report["events"], {})
        self.assertFalse(report["summary"]["psi_computed"])

    def test_no_splice_inputs_gene_level_only(self):
        for name in ("exon_counts.tsv", "transcript_counts.tsv",
                     "junction_counts.tsv"):
            (self.fx / name).unlink()
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_NO_SPLICE_INPUTS", _codes(report))
        self.assertIn("SPLICING_MISSING_JUNCTION_COUNTS", _codes(report))

    def test_missing_annotation(self):
        (self.fx / "annotation_exons.tsv").unlink()
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_MISSING_ANNOTATION", _codes(report))

    def test_missing_junction_annotation(self):
        (self.fx / "junctions.tsv").unlink()
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_MISSING_JUNCTION_ANNOTATION", _codes(report))

    def test_missing_events(self):
        (self.fx / "events.tsv").unlink()
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_MISSING_EVENTS", _codes(report))

    def test_missing_samples(self):
        (self.fx / "samples.tsv").unlink()
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_INVALID_SAMPLES", _codes(report))

    def test_feature_id_mismatch(self):
        _set_cell(self.fx / "exon_counts.tsv", "E1", "feature_id", "E1_FAKE")
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        codes = _codes(report)
        self.assertIn("SPLICING_ID_MISMATCH", codes)
        self.assertNotIn("SPLICING_ID_VERSION_MISMATCH", codes)

    def test_feature_id_version_mismatch(self):
        _set_cell(self.fx / "transcript_counts.tsv", "T1_G1", "feature_id",
                  "T1_G1.5")
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        codes = _codes(report)
        self.assertIn("SPLICING_ID_VERSION_MISMATCH", codes)
        self.assertNotIn("SPLICING_ID_MISMATCH", codes)

    def test_fractional_counts_rejected_without_rounding(self):
        _set_cell(self.fx / "exon_counts.tsv", "E1", "ctrl_1", "1.5")
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        codes = _codes(report)
        self.assertIn("SPLICING_NON_INTEGER_COUNTS", codes)
        diag = next(d for d in report["diagnostics"]
                    if d["code"] == "SPLICING_NON_INTEGER_COUNTS")
        self.assertEqual(diag["details"]["n_values"], 1)
        self.assertEqual(diag["details"]["examples"][0]["value"], "1.5")

    def test_na_and_negative_counts_rejected(self):
        _set_cell(self.fx / "exon_counts.tsv", "E1", "ctrl_1", "NA")
        _set_cell(self.fx / "junction_counts.tsv", "J1", "ctrl_1", "-3")
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        diags = [d for d in report["diagnostics"]
                 if d["code"] == "SPLICING_INVALID_COUNTS"]
        self.assertEqual(len(diags), 2)
        self.assertTrue(any(d["details"]["n_values"] == 1 for d in diags))

    def test_sample_column_mismatch(self):
        lines = _read_lines(self.fx / "exon_counts.tsv")
        lines[0] = lines[0].replace("\tctrl_1", "\tctrl_X", 1)
        _write_lines(self.fx / "exon_counts.tsv", lines)
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_SAMPLE_MISMATCH", _codes(report))

    def test_malformed_table(self):
        (self.fx / "exon_counts.tsv").write_text(
            "feature_id\tctrl_1\nE1\t1\textra\n", encoding="utf-8", newline="\n"
        )
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_INVALID_TABLE", _codes(report))

    def test_insufficient_replicates(self):
        lines = _read_lines(self.fx / "samples.tsv")
        lines = [ln for ln in lines
                 if not ln.startswith("ctrl_2\t") and not ln.startswith("ctrl_3\t")]
        _write_lines(self.fx / "samples.tsv", lines)
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        codes = _codes(report)
        self.assertIn("SPLICING_INSUFFICIENT_REPLICATES", codes)
        diag = next(d for d in report["diagnostics"]
                    if d["code"] == "SPLICING_INSUFFICIENT_REPLICATES")
        self.assertEqual(diag["details"]["condition_counts"]["control"], 1)

    def test_insufficient_conditions(self):
        lines = _read_lines(self.fx / "samples.tsv")
        lines = [ln if idx == 0 else ln.replace("\ttreated", "\tcontrol")
                 for idx, ln in enumerate(lines)]
        _write_lines(self.fx / "samples.tsv", lines)
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_INSUFFICIENT_CONDITIONS", _codes(report))

    def test_duplicate_sample_id(self):
        lines = _read_lines(self.fx / "samples.tsv")
        lines.append("ctrl_1\tcontrol")
        _write_lines(self.fx / "samples.tsv", lines)
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_INVALID_SAMPLES", _codes(report))

    def test_annotation_inconsistent_order(self):
        text = (self.fx / "annotation_exons.tsv").read_text(encoding="utf-8")
        text = text.replace(
            "T1_G2\tG2\tE5\t2\tchr2\t4000\t4200\t-",
            "T1_G2\tG2\tE5\t2\tchr2\t4000\t5100\t-",
        )
        (self.fx / "annotation_exons.tsv").write_text(
            text, encoding="utf-8", newline="\n"
        )
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_ANNOTATION_INCONSISTENT", _codes(report))

    def test_invalid_junction(self):
        text = (self.fx / "junctions.tsv").read_text(encoding="utf-8")
        text = text.replace(
            "J1\tG1\tchr1\t+\tE1\tE2", "J1\tG1\tchr1\t+\tE2\tE1"
        )
        (self.fx / "junctions.tsv").write_text(text, encoding="utf-8", newline="\n")
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_INVALID_JUNCTION", _codes(report))

    def test_unsupported_event_type(self):
        text = (self.fx / "events.tsv").read_text(encoding="utf-8")
        text = text.replace("\tcassette_exon\t", "\tretained_intron\t", 1)
        (self.fx / "events.tsv").write_text(text, encoding="utf-8", newline="\n")
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_UNSUPPORTED_EVENT_TYPE", _codes(report))

    def test_ambiguous_event_cross_gene_junction(self):
        _set_cell(self.fx / "events.tsv", "EV1", "skipping_junctions", "J3|J4")
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("SPLICING_AMBIGUOUS_EVENT", _codes(report))

    def test_zero_denominator_psi_is_explicit_null_not_zero(self):
        for jid in ("J1", "J2", "J3"):
            _set_cell(self.fx / "junction_counts.tsv", jid, "ctrl_1", "0")
        report = sf.validate_splicing_fixture(self.fx)
        self.assertEqual(report["status"], "warning")
        self.assertIn("SPLICING_ZERO_DENOMINATOR", _codes(report))
        ev1 = report["events"]["EV1"]
        self.assertIsNone(ev1["psi"]["ctrl_1"])
        self.assertEqual(ev1["inclusion_reads"]["ctrl_1"], 0)
        self.assertEqual(ev1["skipping_reads"]["ctrl_1"], 0)
        self.assertIsNotNone(ev1["mean_psi_by_condition"]["control"])
        self.assertNotEqual(ev1["psi"]["ctrl_1"], 0)
        rows = sf.psi_rows(report)
        row = next(r for r in rows if r[0] == "EV1" and r[3] == "ctrl_1")
        self.assertEqual(row[7], "NA")


class SplicingCliAndDocsTests(unittest.TestCase):
    def test_cli_valid_fixture_report_and_psi_tsv(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            report = tmp_path / "report.json"
            psi = tmp_path / "psi.tsv"
            proc = subprocess.run(
                [sys.executable, str(ROOT / "workflow" / "scripts" /
                                     "splicing_feasibility.py"),
                 "--input-dir", str(FIXTURE),
                 "--report", str(report), "--psi-tsv", str(psi)],
                cwd=ROOT, capture_output=True, text=True,
                env={**__import__("os").environ, "PYTHONIOENCODING": "utf-8"},
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["status"], "ok")
            self.assertEqual(json.loads(report.read_text(encoding="utf-8"))["status"], "ok")
            psi_lines = psi.read_text(encoding="utf-8").splitlines()
            self.assertEqual(psi_lines[0],
                             "event_id\tgene_id\ttarget_exon_id\tsample_id\t"
                             "condition\tinclusion_reads\tskipping_reads\tpsi")
            self.assertEqual(len(psi_lines), 13)

    def test_cli_invalid_fixture_exit_code(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = _copy_fixture(Path(tmp))
            (fx / "junction_counts.tsv").unlink()
            proc = subprocess.run(
                [sys.executable, str(ROOT / "workflow" / "scripts" /
                                     "splicing_feasibility.py"),
                 "--input-dir", str(fx)],
                cwd=ROOT, capture_output=True, text=True,
                env={**__import__("os").environ, "PYTHONIOENCODING": "utf-8"},
            )
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["status"], "error")

    def test_cli_list_diagnostics(self):
        proc = subprocess.run(
            [sys.executable, str(ROOT / "workflow" / "scripts" /
                                 "splicing_feasibility.py"),
             "--list-diagnostics"],
            cwd=ROOT, capture_output=True, text=True,
            env={**__import__("os").environ, "PYTHONIOENCODING": "utf-8"},
        )
        self.assertEqual(proc.returncode, 0)
        catalog = json.loads(proc.stdout)
        self.assertIn("SPLICING_NO_SPLICE_INPUTS", catalog)

    def test_docs_and_links(self):
        doc = (ROOT / "docs" / "feasibility" / "alternative_splicing.md").read_text(
            encoding="utf-8"
        )
        doc_l = doc.lower()
        for needle in (
            "issue #25", "NO-GO", "GO", "rMATS", "SUPPA2", "DEXSeq",
            "DRIMSeq", "leafcutter", "diffSplice", "transcript",
            "exon", "junction", "organism", "annotation_cache",
            "SPLICING_NO_SPLICE_INPUTS", "SPLICING_ID_VERSION_MISMATCH",
            "SPLICING_INSUFFICIENT_REPLICATES",
            "SPLICING_ORGANISM_ANNOTATION_UNAVAILABLE",
            "tests/fixtures/splicing", "splicing.manifest.json",
            "ресурс", "ограничения", "go/no-go",
        ):
            self.assertIn(needle.lower(), doc_l, needle)
        index = (ROOT / "docs" / "feasibility" / "README.md").read_text(
            encoding="utf-8"
        )
        self.assertIn("alternative_splicing.md", index)
        self.assertIn("multi_omics.md", index)
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        readme_l = readme.lower()
        self.assertIn("docs/feasibility/alternative_splicing.md", readme)
        self.assertIn("docs/feasibility/multi_omics.md", readme)
        self.assertIn("issue #25", readme_l)
        self.assertIn("issue #26", readme_l)
        arch = (ROOT / "docs" / "architecture.md").read_text(encoding="utf-8")
        arch_l = arch.lower()
        self.assertIn("issue #25", arch_l)
        self.assertIn("issue #26", arch_l)
        self.assertIn("docs/feasibility/alternative_splicing.md", arch)
        self.assertIn("docs/feasibility/multi_omics.md", arch)
        fixture_readme = (FIXTURE / "README.md").read_text(encoding="utf-8")
        self.assertIn("PSI", fixture_readme)
        self.assertIn("SPLICING_ZERO_DENOMINATOR", fixture_readme)


if __name__ == "__main__":
    unittest.main()
