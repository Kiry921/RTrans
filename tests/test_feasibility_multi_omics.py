from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import multi_omics_feasibility as mo  # noqa: E402

FIXTURE = ROOT / "tests" / "fixtures" / "multi_omics"


def _copy_fixture(tmp: Path) -> Path:
    dest = tmp / "multi_omics"
    shutil.copytree(FIXTURE, dest)
    return dest


def _read_lines(path: Path) -> list[str]:
    return path.read_text(encoding="utf-8").splitlines()


def _write_lines(path: Path, lines: list[str]) -> None:
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def _find_row_index(lines: list[str], key: str, key_col: str = "feature_id") -> int:
    header = lines[0].split("\t")
    assert key_col in header, (key_col, header)
    idx = header.index(key_col)
    for i in range(1, len(lines)):
        cells = lines[i].split("\t")
        if len(cells) > idx and cells[idx] == key:
            return i
    raise AssertionError(f"row {key!r} not found by {key_col}")


def _set_cell(path: Path, key: str, column: str, value: str,
              key_col: str = "feature_id") -> None:
    lines = _read_lines(path)
    header = lines[0].split("\t")
    assert column in header, (column, header)
    col_idx = header.index(column)
    row_idx = _find_row_index(lines, key, key_col)
    cells = lines[row_idx].split("\t")
    while len(cells) < len(header):
        cells.append("")
    cells[col_idx] = value
    lines[row_idx] = "\t".join(cells)
    _write_lines(path, lines)


def _codes(report: dict) -> set[str]:
    return {d["code"] for d in report["diagnostics"]}


class MultiOmicsFixtureTests(unittest.TestCase):
    def test_fixture_alignment_features_missing_and_provenance(self):
        report = mo.validate_multi_omics(FIXTURE)
        self.assertEqual(report["kind"], "rtrans_multi_omics_feasibility")
        self.assertEqual(report["schema_version"], 1)
        self.assertEqual(report["status"], "warnings")
        self.assertEqual(report["summary"]["n_errors"], 0)
        self.assertEqual(
            _codes(report),
            {
                "MULTIOMICS_SAMPLE_ALIAS_RESOLVED",
                "MULTIOMICS_AMBIGUOUS_FEATURE_MAPPING",
                "MULTIOMICS_UNMAPPED_FEATURE",
                "MULTIOMICS_UNMATCHED_ASSAY_SAMPLE",
                "MULTIOMICS_SAMPLE_WITHOUT_ASSAY",
                "MULTIOMICS_MISSING_VALUES_PRESERVED",
            },
        )
        summary = report["summary"]
        self.assertEqual(summary["reference_assay"], "rna_seq")
        self.assertEqual(summary["n_assays"], 2)
        self.assertEqual(summary["n_canonical_samples"], 5)
        self.assertEqual(summary["n_matched_samples_total"], 4)
        self.assertEqual(summary["n_linked_features_total"], 3)
        self.assertEqual(summary["n_missing_values"], 2)

        alignment = report["sample_alignment"]
        self.assertEqual(alignment["reference_samples"],
                         ["RNA_S1", "RNA_S2", "RNA_S3", "RNA_S4", "RNA_S5"])
        self.assertEqual(alignment["assays"]["rna_seq"]["role"], "reference")
        proteo = alignment["assays"]["proteomics"]
        self.assertEqual(proteo["role"], "additional")
        self.assertEqual(proteo["n_assay_samples"], 5)
        self.assertEqual(proteo["n_matched"], 4)
        self.assertEqual(proteo["n_unmatched"], 1)
        self.assertEqual(proteo["samples_without_assay"], ["RNA_S5"])
        self.assertEqual(proteo["n_samples_without_assay"], 1)
        self.assertEqual(proteo["n_unresolved"], 0)
        self.assertEqual(alignment["missing_assay_masks"],
                         {"RNA_S5": ["proteomics"]})
        self.assertEqual(alignment["matched_count_total"], 4)

        by_assay_sample = {m["assay_sample_id"]: m for m in proteo["matched"]}
        self.assertEqual(by_assay_sample["P01"]["canonical_sample_id"], "RNA_S1")
        self.assertFalse(by_assay_sample["P01"]["resolved_via_alias"])
        self.assertEqual(by_assay_sample["P02"]["canonical_sample_id"], "RNA_S2")
        self.assertTrue(by_assay_sample["P02"]["resolved_via_alias"])
        self.assertEqual(by_assay_sample["P02"]["input_rna_sample_id"], "RNA-S2")
        self.assertEqual(by_assay_sample["P03"]["canonical_sample_id"], "RNA_S3")
        self.assertEqual(by_assay_sample["P04"]["canonical_sample_id"], "RNA_S4")
        self.assertEqual(proteo["alias_resolutions"], [{
            "assay": "proteomics", "assay_sample_id": "P02",
            "input_rna_sample_id": "RNA-S2", "canonical_sample_id": "RNA_S2",
        }])
        self.assertEqual(len(proteo["unmatched_assay_samples"]), 1)
        unmatched = proteo["unmatched_assay_samples"][0]
        self.assertEqual(unmatched["assay_sample_id"], "P_EXT")
        self.assertEqual(unmatched["reason"], "explicit_NA_rna_sample_id")
        self.assertEqual(unmatched["subject_id"], "S6")

        self.assertEqual([m["canonical_sample_id"] for m in report["matched_samples"]],
                         ["RNA_S1", "RNA_S2", "RNA_S3", "RNA_S4"])

        feature = report["feature_alignment"]
        self.assertEqual(feature["reference_assay"], "rna_seq")
        self.assertEqual(feature["reference_feature_type"], "gene")
        self.assertEqual(feature["reference_features"],
                         ["G1", "G2", "G3", "G4"])
        prot_map = feature["assays"]["proteomics"]
        self.assertEqual(prot_map["mapping_version"], "map-v1.0")
        self.assertEqual(prot_map["n_mapped"], 3)
        self.assertEqual(prot_map["n_ambiguous"], 1)
        self.assertEqual(prot_map["n_unmapped"], 1)
        self.assertEqual(prot_map["n_linked"], 3)
        self.assertEqual(
            [(m["feature_id"], m["target_feature_id"]) for m in prot_map["mapped"]],
            [("PROT1", "G1"), ("PROT2", "G2"), ("PROT3", "G3")],
        )
        self.assertEqual(
            [(p["source_feature_id"], p["target_feature_id"])
             for p in prot_map["linked_pairs"]],
            [("PROT1", "G1"), ("PROT2", "G2"), ("PROT3", "G3")],
        )
        self.assertEqual(prot_map["ambiguous"][0]["feature_id"], "PROT4")
        self.assertEqual(prot_map["ambiguous"][0]["candidate_target_ids"],
                         ["G4", "G9"])
        self.assertEqual(prot_map["unmapped"][0]["feature_id"], "PROT5")
        self.assertEqual(prot_map["absent_targets"], [])

        missing = report["missing_data"]
        self.assertEqual(missing["imputation"], "none")
        self.assertEqual(missing["zero_fill"], "none")
        self.assertEqual(missing["missing_value_token"], "NA")
        self.assertEqual(missing["n_cells_total"], 45)  # 4*5 + 5*5
        self.assertEqual(missing["n_missing"], 2)
        self.assertEqual(missing["by_assay"], {"rna_seq": 1, "proteomics": 1})
        self.assertEqual(
            [(m["assay"], m["feature_id"], m["sample_id"], m["status"])
             for m in missing["masks"]],
            [
                ("rna_seq", "G4", "RNA_S5", "NA_preserved"),
                ("proteomics", "PROT3", "P04", "NA_preserved"),
            ],
        )

        prov = report["provenance"]
        self.assertTrue(prov["present"])
        self.assertTrue(prov["checksums_verified"])
        self.assertEqual(prov["provenance_id"], "multi-omics-fixture-provenance-1")
        self.assertEqual(prov["rna_run_id"], "run-fixture-rna-1")
        self.assertEqual(prov["n_listed_files"], 6)
        self.assertEqual(prov["n_missing_required_checksums"], 0)
        self.assertEqual(sorted(prov["files"]), [
            "assay_metadata.tsv", "assay_proteomics.samples.tsv",
            "assay_proteomics.tsv", "assay_rna_seq.tsv",
            "feature_mapping_proteomics.tsv", "samples.tsv",
        ])
        for digest in prov["files"].values():
            self.assertEqual(len(digest), 64)

        # Deterministic report.
        self.assertEqual(
            json.dumps(report, sort_keys=True),
            json.dumps(mo.validate_multi_omics(FIXTURE), sort_keys=True),
        )

    def test_normalized_checksum_is_crlf_independent(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = _copy_fixture(Path(tmp))
            for path in fx.iterdir():
                if path.suffix in {".tsv", ".json"}:
                    text = path.read_text(encoding="utf-8").replace("\r\n", "\n")
                    data = text.replace("\n", "\r\n").encode("utf-8")
                    path.write_bytes(data)
            report = mo.validate_multi_omics(fx)
            self.assertEqual(report["status"], "warnings")
            self.assertEqual(report["summary"]["n_errors"], 0)
            self.assertNotIn("MULTIOMICS_PROVENANCE_CHECKSUM_MISMATCH",
                             _codes(report))

    def test_policy_and_catalog(self):
        report = mo.validate_multi_omics(FIXTURE)
        self.assertIn("no implicit subject/timepoint matching",
                      report["policy"]["sample_matching"])
        self.assertEqual(report["policy"]["missing_values"],
                         "explicit NA preserved; no imputation/zero-fill")
        self.assertIn("no silent target choice",
                      report["policy"]["feature_mapping"])
        self.assertIn("CRLF/CR -> LF",
                      report["policy"]["provenance_checksum"])
        for code in (
            "MULTIOMICS_DUPLICATE_SAMPLE_ID", "MULTIOMICS_ALIAS_COLLISION",
            "MULTIOMICS_MISSING_SAMPLE_METADATA",
            "MULTIOMICS_UNRESOLVED_SAMPLE_ID",
            "MULTIOMICS_SAMPLE_METADATA_CONFLICT",
            "MULTIOMICS_DUPLICATE_SAMPLE_MAPPING",
            "MULTIOMICS_MATRIX_SAMPLE_MISMATCH",
            "MULTIOMICS_INVALID_VALUE",
            "MULTIOMICS_MISSING_FEATURE_MAPPING",
            "MULTIOMICS_DUPLICATE_FEATURE_MAPPING",
            "MULTIOMICS_INVALID_FEATURE_MAPPING",
            "MULTIOMICS_NO_MAPPED_FEATURES",
            "MULTIOMICS_SAMPLE_ALIAS_RESOLVED",
            "MULTIOMICS_UNMATCHED_ASSAY_SAMPLE",
            "MULTIOMICS_SAMPLE_WITHOUT_ASSAY",
            "MULTIOMICS_MISSING_VALUES_PRESERVED",
            "MULTIOMICS_AMBIGUOUS_FEATURE_MAPPING",
            "MULTIOMICS_UNMAPPED_FEATURE",
            "MULTIOMICS_TARGET_FEATURE_ABSENT",
            "MULTIOMICS_EXTRA_FEATURE_MAPPING",
            "MULTIOMICS_BATCH_CONDITION_CONFOUNDING",
            "MULTIOMICS_MISSING_PROVENANCE",
            "MULTIOMICS_PROVENANCE_INCOMPLETE",
            "MULTIOMICS_PROVENANCE_MISSING_CHECKSUM",
            "MULTIOMICS_PROVENANCE_MISSING_FILE",
            "MULTIOMICS_PROVENANCE_CHECKSUM_MISMATCH",
            "MULTIOMICS_SINGLE_ASSAY", "MULTIOMICS_NO_MATCHED_SAMPLES",
        ):
            self.assertIn(code, mo.DIAGNOSTIC_CATALOG)
            self.assertIn(mo.DIAGNOSTIC_CATALOG[code]["severity"],
                          {"error", "warning", "info"})


class MultiOmicsSampleIdentityTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.fx = _copy_fixture(Path(self._tmp.name))

    def tearDown(self):
        self._tmp.cleanup()

    def _validate(self):
        return mo.validate_multi_omics(self.fx, verify_checksums=False)

    def test_duplicate_sample_id(self):
        lines = _read_lines(self.fx / "samples.tsv")
        lines.append("RNA_S1\tS9\tV1\tcontrol\tB1\tNA")
        _write_lines(self.fx / "samples.tsv", lines)
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_DUPLICATE_SAMPLE_ID", _codes(report))

    def test_alias_collision_with_alias_and_sample_id(self):
        _set_cell(self.fx / "samples.tsv", "RNA_S2", "aliases", "RNA-S1",
                  key_col="sample_id")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_ALIAS_COLLISION", _codes(report))

        _set_cell(self.fx / "samples.tsv", "RNA_S2", "aliases", "RNA_S3",
                  key_col="sample_id")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_ALIAS_COLLISION", _codes(report))

    def test_missing_sample_metadata(self):
        _set_cell(self.fx / "samples.tsv", "RNA_S1", "subject_id", "NA",
                  key_col="sample_id")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_MISSING_SAMPLE_METADATA", _codes(report))

    def test_duplicate_assay_sample(self):
        lines = _read_lines(self.fx / "assay_proteomics.samples.tsv")
        lines.append("P01\tRNA_S1\tS1\tV1\tcontrol\tB1")
        _write_lines(self.fx / "assay_proteomics.samples.tsv", lines)
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_DUPLICATE_ASSAY_SAMPLE", _codes(report))

    def test_unresolved_sample_id(self):
        _set_cell(self.fx / "assay_proteomics.samples.tsv", "P02",
                  "rna_sample_id", "RNA_UNKNOWN", key_col="assay_sample_id")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_UNRESOLVED_SAMPLE_ID", _codes(report))
        proteo = report["sample_alignment"]["assays"]["proteomics"]
        self.assertEqual(proteo["n_unresolved"], 1)
        self.assertEqual(proteo["unresolved_assay_samples"][0]["assay_sample_id"],
                         "P02")

    def test_empty_rna_sample_id_is_not_unmatched(self):
        _set_cell(self.fx / "assay_proteomics.samples.tsv", "P02",
                  "rna_sample_id", "", key_col="assay_sample_id")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        codes = _codes(report)
        self.assertIn("MULTIOMICS_MISSING_SAMPLE_METADATA", codes)
        proteo = report["sample_alignment"]["assays"]["proteomics"]
        self.assertEqual(proteo["n_unmatched"], 1)  # only P_EXT
        self.assertEqual(proteo["unmatched_assay_samples"][0]["assay_sample_id"],
                         "P_EXT")
        unresolved = {u["assay_sample_id"]: u
                      for u in proteo["unresolved_assay_samples"]}
        self.assertEqual(unresolved["P02"]["reason"], "empty_rna_sample_id")

    def test_subject_and_condition_conflict(self):
        _set_cell(self.fx / "assay_proteomics.samples.tsv", "P01",
                  "subject_id", "S9", key_col="assay_sample_id")
        _set_cell(self.fx / "assay_proteomics.samples.tsv", "P03",
                  "condition", "control", key_col="assay_sample_id")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        diags = [d for d in report["diagnostics"]
                 if d["code"] == "MULTIOMICS_SAMPLE_METADATA_CONFLICT"]
        self.assertEqual(len(diags), 2)
        fields = {tuple(sorted(d["details"]["conflicts"])) for d in diags}
        self.assertEqual(fields, {("subject_id",), ("condition",)})

    def test_duplicate_mapping_to_canonical_sample(self):
        _set_cell(self.fx / "assay_proteomics.samples.tsv", "P02",
                  "rna_sample_id", "RNA_S1", key_col="assay_sample_id")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        codes = _codes(report)
        self.assertIn("MULTIOMICS_DUPLICATE_SAMPLE_MAPPING", codes)
        self.assertEqual(
            report["sample_alignment"]["matched_count_total"], 3
        )

    def test_no_matched_samples(self):
        lines = _read_lines(self.fx / "assay_proteomics.samples.tsv")
        for i in range(1, len(lines)):
            cells = lines[i].split("\t")
            cells[1] = "NA"
            lines[i] = "\t".join(cells)
        _write_lines(self.fx / "assay_proteomics.samples.tsv", lines)
        report = self._validate()
        self.assertEqual(report["status"], "error")
        codes = _codes(report)
        self.assertIn("MULTIOMICS_NO_MATCHED_SAMPLES", codes)
        self.assertIn("MULTIOMICS_UNMATCHED_ASSAY_SAMPLE", codes)
        self.assertEqual(report["sample_alignment"]["matched_count_total"], 0)
        self.assertEqual(report["matched_samples"], [])

    def test_batch_confounding_warning(self):
        for sid, batch in (("RNA_S2", "B1"), ("RNA_S3", "B2"),
                           ("RNA_S4", "B2"), ("RNA_S5", "B2")):
            _set_cell(self.fx / "samples.tsv", sid, "batch", batch,
                      key_col="sample_id")
        for asid, batch in (("P02", "B1"), ("P03", "B2"), ("P04", "B2"),
                            ("P_EXT", "B2")):
            _set_cell(self.fx / "assay_proteomics.samples.tsv", asid, "batch",
                      batch, key_col="assay_sample_id")
        report = self._validate()
        self.assertEqual(report["status"], "warnings")
        diags = [d for d in report["diagnostics"]
                 if d["code"] == "MULTIOMICS_BATCH_CONDITION_CONFOUNDING"]
        self.assertEqual({d["details"]["assay_id"] for d in diags},
                         {"rna_seq", "proteomics"})

    def test_no_matched_aliases_do_not_conflict_if_direct_match(self):
        # P02 via alias resolves; remove alias and it becomes unresolved.
        _set_cell(self.fx / "samples.tsv", "RNA_S2", "aliases", "NA",
                  key_col="sample_id")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_UNRESOLVED_SAMPLE_ID", _codes(report))


class MultiOmicsMatrixAndFeatureTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.fx = _copy_fixture(Path(self._tmp.name))

    def tearDown(self):
        self._tmp.cleanup()

    def _validate(self):
        return mo.validate_multi_omics(self.fx, verify_checksums=False)

    def test_single_assay_and_invalid_metadata(self):
        lines = _read_lines(self.fx / "assay_metadata.tsv")
        _write_lines(self.fx / "assay_metadata.tsv", [lines[0], lines[1]])
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_SINGLE_ASSAY", _codes(report))

    def test_duplicate_assay_metadata(self):
        lines = _read_lines(self.fx / "assay_metadata.tsv")
        lines.append(lines[1])
        _write_lines(self.fx / "assay_metadata.tsv", lines)
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_INVALID_ASSAY_METADATA", _codes(report))

    def test_missing_assay_file(self):
        (self.fx / "assay_proteomics.tsv").unlink()
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_MISSING_ASSAY_FILE", _codes(report))
        # even with checksum verification off, listed missing file is explicit
        self.assertIn("MULTIOMICS_PROVENANCE_MISSING_FILE", _codes(report))

    def test_matrix_sample_mismatch(self):
        lines = _read_lines(self.fx / "assay_rna_seq.tsv")
        lines[0] = lines[0].replace("\tRNA_S5", "\tRNA_X")
        _write_lines(self.fx / "assay_rna_seq.tsv", lines)
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_MATRIX_SAMPLE_MISMATCH", _codes(report))

    def test_invalid_matrix_values(self):
        _set_cell(self.fx / "assay_rna_seq.tsv", "G1", "RNA_S1", "abc")
        _set_cell(self.fx / "assay_rna_seq.tsv", "G2", "RNA_S2", "")
        _set_cell(self.fx / "assay_rna_seq.tsv", "G3", "RNA_S3", "NaN")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        diag = next(d for d in report["diagnostics"]
                    if d["code"] == "MULTIOMICS_INVALID_VALUE")
        self.assertEqual(diag["details"]["n_values"], 3)
        # NA token is not accepted as an error and remains explicit missing.
        self.assertIn("MULTIOMICS_MISSING_VALUES_PRESERVED", _codes(report))

    def test_duplicate_feature_row(self):
        lines = _read_lines(self.fx / "assay_proteomics.tsv")
        lines.append(lines[1])
        _write_lines(self.fx / "assay_proteomics.tsv", lines)
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_INVALID_TABLE", _codes(report))

    def test_missing_mapping_declaration_and_missing_row(self):
        _set_cell(self.fx / "assay_metadata.tsv", "proteomics", "mapping_file",
                  "NA", key_col="assay_id")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_MISSING_FEATURE_MAPPING", _codes(report))

    def test_missing_mapping_row(self):
        lines = _read_lines(self.fx / "feature_mapping_proteomics.tsv")
        lines = [ln for ln in lines if not ln.startswith("PROT1\t")]
        _write_lines(self.fx / "feature_mapping_proteomics.tsv", lines)
        report = self._validate()
        self.assertEqual(report["status"], "error")
        diag = next(d for d in report["diagnostics"]
                    if d["code"] == "MULTIOMICS_MISSING_FEATURE_MAPPING")
        self.assertEqual(diag["details"]["missing_features"], ["PROT1"])

    def test_duplicate_and_invalid_mapping(self):
        lines = _read_lines(self.fx / "feature_mapping_proteomics.tsv")
        lines.append(lines[1])
        _write_lines(self.fx / "feature_mapping_proteomics.tsv", lines)
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_DUPLICATE_FEATURE_MAPPING", _codes(report))

    def test_invalid_mapping_target(self):
        _set_cell(self.fx / "feature_mapping_proteomics.tsv", "PROT1",
                  "target_feature_id", "NA")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_INVALID_FEATURE_MAPPING", _codes(report))

    def test_wrong_target_feature_type(self):
        _set_cell(self.fx / "feature_mapping_proteomics.tsv", "PROT1",
                  "target_feature_type", "transcript")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_INVALID_FEATURE_MAPPING", _codes(report))

    def test_ambiguous_mapping_resolved_lowers_warning(self):
        _set_cell(self.fx / "feature_mapping_proteomics.tsv", "PROT4",
                  "mapping_status", "mapped")
        _set_cell(self.fx / "feature_mapping_proteomics.tsv", "PROT4",
                  "target_feature_id", "G4")
        report = self._validate()
        self.assertEqual(report["status"], "warnings")
        codes = _codes(report)
        self.assertNotIn("MULTIOMICS_AMBIGUOUS_FEATURE_MAPPING", codes)
        prot = report["feature_alignment"]["assays"]["proteomics"]
        self.assertEqual(prot["n_mapped"], 4)
        self.assertEqual(prot["n_linked"], 4)
        self.assertEqual(prot["n_ambiguous"], 0)

    def test_target_absent_from_reference(self):
        _set_cell(self.fx / "feature_mapping_proteomics.tsv", "PROT3",
                  "target_feature_id", "G99")
        report = self._validate()
        self.assertEqual(report["status"], "warnings")
        codes = _codes(report)
        self.assertIn("MULTIOMICS_TARGET_FEATURE_ABSENT", codes)
        prot = report["feature_alignment"]["assays"]["proteomics"]
        self.assertEqual(prot["n_mapped"], 3)
        self.assertEqual(prot["n_linked"], 2)
        self.assertEqual(prot["absent_targets"],
                         [{"feature_id": "PROT3", "target_feature_id": "G99"}])

    def test_extra_mapping_row(self):
        lines = _read_lines(self.fx / "feature_mapping_proteomics.tsv")
        lines.append("PROT_EXTRA\tprotein_group\tgene\tG1\tmapped\tmap-v1.0\tNA\textra")
        _write_lines(self.fx / "feature_mapping_proteomics.tsv", lines)
        report = self._validate()
        self.assertEqual(report["status"], "warnings")
        codes = _codes(report)
        self.assertIn("MULTIOMICS_EXTRA_FEATURE_MAPPING", codes)
        self.assertNotIn("MULTIOMICS_NO_MAPPED_FEATURES", codes)

    def test_no_linked_features(self):
        for fid in ("PROT1", "PROT2", "PROT3"):
            _set_cell(self.fx / "feature_mapping_proteomics.tsv", fid,
                      "mapping_status", "unmapped")
            _set_cell(self.fx / "feature_mapping_proteomics.tsv", fid,
                      "target_feature_id", "NA")
        report = self._validate()
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_NO_MAPPED_FEATURES", _codes(report))
        prot = report["feature_alignment"]["assays"]["proteomics"]
        self.assertEqual(prot["n_linked"], 0)


class MultiOmicsProvenanceTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.fx = _copy_fixture(Path(self._tmp.name))

    def tearDown(self):
        self._tmp.cleanup()

    def test_missing_and_corrupt_provenance(self):
        (self.fx / "provenance.json").unlink()
        report = mo.validate_multi_omics(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_MISSING_PROVENANCE", _codes(report))

        (self.fx / "provenance.json").write_text("{not json", encoding="utf-8")
        report = mo.validate_multi_omics(self.fx)
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_MISSING_PROVENANCE", _codes(report))

    def test_incomplete_provenance_software_and_run_id(self):
        payload = json.loads((self.fx / "provenance.json").read_text(encoding="utf-8"))
        del payload["assays"][1]["software"]
        del payload["rna_run"]["run_id"]
        (self.fx / "provenance.json").write_text(
            json.dumps(payload), encoding="utf-8", newline="\n"
        )
        report = mo.validate_multi_omics(self.fx)
        self.assertEqual(report["status"], "error")
        codes = _codes(report)
        self.assertIn("MULTIOMICS_PROVENANCE_INCOMPLETE", codes)

    def test_missing_required_checksum_entry(self):
        payload = json.loads((self.fx / "provenance.json").read_text(encoding="utf-8"))
        payload["files"] = [f for f in payload["files"]
                            if f["path"] != "samples.tsv"]
        (self.fx / "provenance.json").write_text(
            json.dumps(payload), encoding="utf-8", newline="\n"
        )
        report = mo.validate_multi_omics(self.fx)
        self.assertEqual(report["status"], "error")
        diag = next(d for d in report["diagnostics"]
                    if d["code"] == "MULTIOMICS_PROVENANCE_MISSING_CHECKSUM")
        self.assertEqual(diag["details"]["missing"], ["samples.tsv"])

    def test_listed_file_missing_on_disk(self):
        (self.fx / "feature_mapping_proteomics.tsv").unlink()
        report = mo.validate_multi_omics(self.fx, verify_checksums=False)
        self.assertEqual(report["status"], "error")
        codes = _codes(report)
        self.assertIn("MULTIOMICS_PROVENANCE_MISSING_FILE", codes)
        self.assertIn("MULTIOMICS_MISSING_FEATURE_MAPPING", codes)

    def test_checksum_mismatch_detected_only_when_verify_enabled(self):
        text = (self.fx / "assay_proteomics.tsv").read_text(encoding="utf-8")
        (self.fx / "assay_proteomics.tsv").write_text(
            text + "\n", encoding="utf-8", newline="\n"
        )
        report = mo.validate_multi_omics(self.fx, verify_checksums=True)
        self.assertEqual(report["status"], "error")
        self.assertIn("MULTIOMICS_PROVENANCE_CHECKSUM_MISMATCH", _codes(report))
        diag = next(d for d in report["diagnostics"]
                    if d["code"] == "MULTIOMICS_PROVENANCE_CHECKSUM_MISMATCH")
        self.assertEqual(diag["details"]["path"], "assay_proteomics.tsv")
        report_off = mo.validate_multi_omics(self.fx, verify_checksums=False)
        self.assertNotIn("MULTIOMICS_PROVENANCE_CHECKSUM_MISMATCH",
                         _codes(report_off))


class MultiOmicsCliAndDocsTests(unittest.TestCase):
    def _run(self, args):
        return subprocess.run(
            args, cwd=ROOT, capture_output=True, text=True,
            env={**os.environ, "PYTHONIOENCODING": "utf-8"},
        )

    def test_cli_valid_fixture_and_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            report_path = Path(tmp) / "mo_report.json"
            proc = self._run([
                sys.executable,
                str(ROOT / "workflow" / "scripts" / "multi_omics_feasibility.py"),
                "--input-dir", str(FIXTURE), "--report", str(report_path),
            ])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["status"], "warnings")
            self.assertEqual(payload["summary"]["n_matched_samples_total"], 4)
            self.assertEqual(
                json.loads(report_path.read_text(encoding="utf-8"))["status"],
                "warnings",
            )

    def test_cli_invalid_fixture_exit_code(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = _copy_fixture(Path(tmp))
            _set_cell(fx / "assay_rna_seq.tsv", "G1", "RNA_S1", "abc")
            proc = self._run([
                sys.executable,
                str(ROOT / "workflow" / "scripts" / "multi_omics_feasibility.py"),
                "--input-dir", str(fx),
            ])
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["status"], "error")

    def test_cli_list_diagnostics(self):
        proc = self._run([
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "multi_omics_feasibility.py"),
            "--list-diagnostics",
        ])
        self.assertEqual(proc.returncode, 0)
        catalog = json.loads(proc.stdout)
        self.assertIn("MULTIOMICS_ALIAS_COLLISION", catalog)

    def test_docs_and_links(self):
        doc = (ROOT / "docs" / "feasibility" / "multi_omics.md").read_text(
            encoding="utf-8"
        )
        doc_l = doc.lower()
        for needle in (
            "issue #26", "NO-GO", "GO", "sample identity", "алиас",
            "assay metadata", "feature mapping", "missing-data",
            "provenance", "checksum", "CCA", "DIABLO", "MOFA2", "mixOmics",
            "match", "unmatched", "batch", "MULTIOMICS_SAMPLE_METADATA_CONFLICT",
            "MULTIOMICS_PROVENANCE_CHECKSUM_MISMATCH",
            "MULTIOMICS_BATCH_CONDITION_CONFOUNDING",
            "tests/fixtures/multi_omics", "provenance.json",
            "критерии валидации", "ограничения", "рекомендация",
        ):
            self.assertIn(needle.lower(), doc_l, needle)
        fixture_readme = (FIXTURE / "README.md").read_text(encoding="utf-8")
        for needle in ("P_EXT", "RNA_S5", "PROT4", "PROT5", "provenance.json",
                       "core.autocrlf"):
            self.assertIn(needle, fixture_readme, needle)
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("docs/feasibility/multi_omics.md", readme)
        arch = (ROOT / "docs" / "architecture.md").read_text(encoding="utf-8")
        self.assertIn("docs/feasibility/multi_omics.md", arch)


if __name__ == "__main__":
    unittest.main()
