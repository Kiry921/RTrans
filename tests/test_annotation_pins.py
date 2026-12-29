"""Validation/planning tests for explicit annotation pins (issue #37)."""

from __future__ import annotations

import copy
import hashlib
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import (  # noqa: E402
    annotation_pin_local_inputs,
    build_analysis_plan,
)
from config_validation import (  # noqa: E402
    _validate_annotation_pins_config,
    _validate_custom_annotation_config,
    validate_schema,
    validate_workflow_config,
)

SHA_A = "a" * 64
SHA_B = "b" * 64


class AnnotationPinValidationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base_cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))

    def _pins_cfg(self, organism):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["organism"] = organism
        return cfg

    def test_valid_pins_accepted_by_schema_and_validator(self):
        org = {
            "profile": "human",
            "ensembl": {
                "source": "ensembl",
                "dir": "homo_sapiens",
                "release": "115",
                "sha256": SHA_A,
            },
            "annotation_tsv_sha256": SHA_B,
            "pins": {
                "ensembl_release": "release-115",
                "ensembl_sha256": SHA_A,
                "annotation_tsv_sha256": SHA_B,
                "urls": {
                    "ensembl": (
                        "https://ftp.ensembl.org/pub/release-115/gtf/"
                        "homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz"
                    ),
                    "wikipathways": "https://data.wikipathways.org/current/gmt/x.gmt",
                },
                "sha256": {
                    "kegg_link": SHA_A,
                    "plant_reactome": SHA_B,
                    "https://example.org/go.gaf.gz": SHA_A,
                },
                "release": {"kegg": "2026-01", "wikipathways": 20260102},
            },
        }
        cfg = self._pins_cfg(org)
        validate_schema(cfg, ROOT)
        self.assertEqual(_validate_annotation_pins_config(cfg, ROOT), [])

    def test_repo_config_pins_check_passed(self):
        report = validate_workflow_config(copy.deepcopy(self.base_cfg), ROOT)
        statuses = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(statuses.get("annotation_pins_config"), "passed")

    def test_invalid_and_conflicting_pins_are_rejected(self):
        cases = []
        cases.append(({"profile": "human", "pins": "bad"}, "organism.pins` must be a mapping"))
        cases.append(
            (
                {"profile": "human", "pins": {"unknown_pin": "1"}},
                "unknown key 'unknown_pin'",
            )
        )
        cases.append(
            (
                {"profile": "human", "ensembl": {"source": "ensembl", "release": "abc"}},
                "numeric Ensembl release",
            )
        )
        cases.append(
            (
                {
                    "profile": "human",
                    "ensembl": {"source": "ensembl", "release": "115"},
                    "pins": {"ensembl_release": "116"},
                },
                "Ensembl release pin conflict",
            )
        )
        cases.append(
            (
                {"profile": "human", "pins": {"sha256": {"kegg_link": "not-a-sha"}}},
                "64-character hex SHA-256",
            )
        )
        cases.append(
            (
                {
                    "profile": "human",
                    "ensembl": {"source": "ensembl", "sha256": SHA_A},
                    "pins": {"ensembl_sha256": SHA_B},
                },
                "SHA-256 pin conflict for ensembl",
            )
        )
        cases.append(
            (
                {
                    "profile": "human",
                    "ensembl": {
                        "source": "custom",
                        "url": "https://example.org/a.gtf.gz",
                    },
                    "pins": {"urls": {"ensembl": "https://example.org/b.gtf.gz"}},
                },
                "URL pin conflict for ensembl",
            )
        )
        cases.append(
            (
                {
                    "profile": "human",
                    "annotation_tsv": "https://example.org/a.tsv",
                    "pins": {"urls": {"annotation_tsv": "https://example.org/b.tsv"}},
                },
                "URL pin mismatch for annotation_tsv",
            )
        )
        cases.append(
            (
                {
                    "profile": "human",
                    "annotation_tsv": "inputs/local.tsv",
                    "pins": {"urls": {"annotation_tsv": "https://example.org/b.tsv"}},
                },
                "URL pin mismatch for annotation_tsv",
            )
        )
        cases.append(
            (
                {"profile": "human", "pins": {"release": "2026"}},
                "organism.pins.release` must be a mapping",
            )
        )
        cases.append(
            (
                {
                    "profile": "human",
                    "plant_reactome": {"species": "Arabidopsis thaliana", "sha256": "bad"},
                },
                "organism.plant_reactome.sha256",
            )
        )
        cases.append(
            (
                {
                    "profile": "human",
                    "plaza": {"species": "ath", "mapman_sha256": "bad"},
                },
                "organism.plaza.mapman_sha256",
            )
        )
        for i, (org, needle) in enumerate(cases):
            with self.subTest(case=i, needle=needle):
                cfg = self._pins_cfg(org)
                errors = _validate_annotation_pins_config(cfg, ROOT)
                self.assertTrue(
                    any(needle in err for err in errors),
                    f"expected {needle!r} in {errors!r}",
                )

    def test_schema_rejects_unknown_pin_key(self):
        cfg = self._pins_cfg(
            {
                "profile": "human",
                "pins": {"totally_unknown": "x"},
            }
        )
        with self.assertRaises(Exception) as ctx:
            validate_schema(cfg, ROOT)
        self.assertIn("totally_unknown", str(ctx.exception))

    def test_custom_collection_and_mapping_sha256_release_validation(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            gmt = tmp / "sets.gmt"
            gmt.write_text("P1\tdesc\tG1\tG2\n", encoding="utf-8")
            map_file = tmp / "map.tsv"
            map_file.write_text("from_id\tto_id\nS1\tG1\n", encoding="utf-8")
            q = tmp / "query.faa"
            q.write_text(">SRC1\nMAAA\n", encoding="utf-8")
            s = tmp / "subject.faa"
            s.write_text(">G1\nMBBB\n", encoding="utf-8")
            org = {
                "custom_gene_sets": [
                    {
                        "id": "my_gmt",
                        "path": str(gmt),
                        "format": "gmt",
                        "sha256": SHA_A,
                        "release": "2026-01",
                    }
                ],
                "id_mappings": [
                    {
                        "id": "tbl",
                        "method": "table",
                        "path": str(map_file),
                        "sha256": SHA_B,
                        "release": "v2",
                    },
                    {
                        "id": "dia",
                        "method": "diamond",
                        "query_fasta": str(q),
                        "subject_fasta": str(s),
                        "query_sha256": SHA_A,
                        "subject_sha256": SHA_B,
                    },
                ],
            }
            cfg = {"organism": {"profile": "custom", "code": "toy", **org}}
            self.assertEqual(_validate_custom_annotation_config(cfg, ROOT), [])
            schema_cfg = copy.deepcopy(self.base_cfg)
            schema_cfg["organism"] = cfg["organism"]
            validate_schema(schema_cfg, ROOT)

            bad = copy.deepcopy(org)
            bad["custom_gene_sets"][0]["sha256"] = "xyz"
            cfg_bad = {"organism": {"profile": "custom", "code": "toy", **bad}}
            errors = _validate_custom_annotation_config(cfg_bad, ROOT)
            self.assertTrue(any("sha256" in e and "64-character" in e for e in errors), errors)

            bad2 = copy.deepcopy(org)
            bad2["custom_gene_sets"][0]["release"] = True
            cfg_bad2 = {"organism": {"profile": "custom", "code": "toy", **bad2}}
            errors2 = _validate_custom_annotation_config(cfg_bad2, ROOT)
            self.assertTrue(any("release" in e for e in errors2), errors2)

            bad3 = copy.deepcopy(org)
            bad3["id_mappings"][1]["query_sha256"] = "short"
            cfg_bad3 = {"organism": {"profile": "custom", "code": "toy", **bad3}}
            errors3 = _validate_custom_annotation_config(cfg_bad3, ROOT)
            self.assertTrue(any("query_sha256" in e for e in errors3), errors3)

    def test_analysis_plan_exposes_pins_and_local_pin_inputs(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            gtf = tmp / "toy.gtf"
            gtf.write_text('chr1\ttoy\tgene\t1\t10\t.\t+\t.\tgene_id "G1";\n', encoding="utf-8")
            ann_tsv = tmp / "annotation.tsv"
            ann_tsv.write_text("gene_id\tsymbol\nG1\tsym1\n", encoding="utf-8")
            cfg = {
                "species": "other",
                "organism": {
                    "profile": "custom",
                    "code": "toysp",
                    "ensembl": {
                        "source": "custom",
                        "local_path": str(gtf),
                        "release": "115",
                        "sha256": hashlib.sha256(gtf.read_bytes()).hexdigest(),
                    },
                    "annotation_tsv": str(ann_tsv),
                    "annotation_tsv_sha256": hashlib.sha256(ann_tsv.read_bytes()).hexdigest(),
                    "pins": {"ensembl_release": "115", "release": {"kegg": "2026-01"}},
                    "gene_sets": ["interpro"],
                    "kegg": {"mode": "none"},
                },
                "results_dir": "results",
                "models": [{"name": "M1", "slug": "m1"}],
            }
            plan = build_analysis_plan(cfg, ROOT)
            src = plan["resources"]["annotation"]["expected_profile_sources"]
            self.assertEqual(src["pins"]["release"]["kegg"], "2026-01")
            self.assertIn("annotation_tsv_sha256", src)
            self.assertIn("ensembl", src)
            local = annotation_pin_local_inputs(plan["organism"], ROOT)
            self.assertEqual([p.resolve() for p in local], [gtf.resolve(), ann_tsv.resolve()])
            step_inputs = plan["steps"]["annotation_resources"]["inputs"]
            self.assertIn(gtf.resolve().as_posix(), step_inputs)
            self.assertIn(ann_tsv.resolve().as_posix(), step_inputs)

    def test_reproducibility_docs_cover_pins_bundle_and_drift_policy(self):
        doc = ROOT / "docs" / "annotation_reproducibility.md"
        self.assertTrue(doc.is_file(), "docs/annotation_reproducibility.md must exist")
        text = doc.read_text(encoding="utf-8")
        for needle in (
            "pins.ensembl_release",
            "sha256",
            "rtrans-annotation-bundle.py",
            "Drift policy",
            "Update pins",
            "annotation.manifest.json",
        ):
            self.assertIn(needle, text)


if __name__ == "__main__":
    unittest.main()
