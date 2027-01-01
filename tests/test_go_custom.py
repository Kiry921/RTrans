"""Python-side tests for the gene-to-GO annotation adapter (issue #83).

Covers config validation/schema, checksum/release pins, declared local inputs,
analysis-plan wiring and annotation manifest/bundle consistency for
`format: go_annotation` custom collections (George-compatible GO.custom).
"""

from __future__ import annotations

import copy
import gzip
import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import (  # noqa: E402
    build_analysis_plan,
    custom_annotation_local_inputs,
)
from config_validation import (  # noqa: E402
    _validate_annotation_pins_config,
    _validate_custom_annotation_config,
    validate_schema,
    validate_workflow_config,
)
from rtrans_core import annotation_bundle as ab  # noqa: E402
from run_manifest import collect_input_snapshot  # noqa: E402

SHA_A = hashlib.sha256(b"annotation").hexdigest()
SHA_B = hashlib.sha256(b"descriptions").hexdigest()


class GoCustomValidationTests(unittest.TestCase):
    def _files(self, tmp: Path):
        tmp.mkdir(parents=True, exist_ok=True)
        ann = tmp / "go_annotation.tsv"
        ann.write_text("G1\tGO:0000001,GO:0000002\nG2\tGO:0000003\n", encoding="utf-8")
        desc = tmp / "go_descriptions.tsv"
        desc.write_text("GO:0000001\tterm one\nGO:0000002\tterm two\n", encoding="utf-8")
        map_file = tmp / "map.tsv"
        map_file.write_text("from_id\tto_id\nS1\tG1\n", encoding="utf-8")
        return ann, desc, map_file

    def _org(self, tmp: Path):
        ann, desc, map_file = self._files(tmp)
        return {
            "custom_gene_sets": [
                {
                    "id": "GO.custom",
                    "label": "Curated GO annotation",
                    "format": "go_annotation",
                    "annotation": str(ann),
                    "descriptions": str(desc),
                    "namespace": "GO",
                    "annotation_sha256": hashlib.sha256(ann.read_bytes()).hexdigest(),
                    "descriptions_sha256": hashlib.sha256(desc.read_bytes()).hexdigest(),
                    "release": "2026-01",
                    "id_map": "tbl",
                }
            ],
            "id_mappings": [
                {
                    "id": "tbl",
                    "method": "table",
                    "path": str(map_file),
                    "from_column": "from_id",
                    "to_column": "to_id",
                }
            ],
        }

    def test_valid_go_annotation_config_and_schema(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            org = self._org(tmp)
            cfg = {"organism": {"profile": "custom", "code": "toy", **org}}
            self.assertEqual(_validate_custom_annotation_config(cfg, ROOT), [])
            schema_cfg = yaml.safe_load(
                (ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
            )
            schema_cfg["organism"] = cfg["organism"]
            validate_schema(schema_cfg, ROOT)
            # gene_go alias and mapping-style references are accepted.
            alias = copy.deepcopy(org)
            entry = alias["custom_gene_sets"][0]
            entry["format"] = "gene_go"
            entry["annotation"] = {"path": entry["annotation"]}
            entry["description"] = {"path": entry["descriptions"]}
            entry.pop("descriptions")
            entry.pop("descriptions_sha256")
            entry["description_sha256"] = hashlib.sha256(
                Path(entry["description"]["path"]).read_bytes()
            ).hexdigest()
            alias_cfg = {"organism": {"profile": "custom", "code": "toy", **alias}}
            self.assertEqual(_validate_custom_annotation_config(alias_cfg, ROOT), [])
            # URL references and pins validate without fetching.
            url_org = copy.deepcopy(org)
            url_entry = url_org["custom_gene_sets"][0]
            url_entry["annotation"] = "https://example.org/go/release-2026-01/ann.tsv"
            url_entry["descriptions"] = "https://example.org/go/release-2026-01/desc.tsv"
            url_entry.pop("annotation_sha256")
            url_entry.pop("descriptions_sha256")
            url_cfg = {"organism": {"profile": "custom", "code": "toy", **url_org}}
            self.assertEqual(_validate_custom_annotation_config(url_cfg, ROOT), [])

    def test_invalid_go_annotation_configs_are_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            base = self._org(tmp)
            cases = []

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0].pop("annotation")
            cases.append((org, "requires annotation"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["path"] = org["custom_gene_sets"][0]["annotation"]
            cases.append((org, "use either annotation or path/url"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["annotation"] = str(tmp / "missing.tsv")
            cases.append((org, "custom input file not found"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["annotation"] = {
                "path": str(tmp / "go_annotation.tsv"),
                "url": "https://example.org/a.tsv",
            }
            cases.append((org, "exactly one of path or url"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["annotation"] = {
                "path": str(tmp / "go_annotation.tsv"),
                "unknown": True,
            }
            cases.append((org, "unknown key 'unknown'"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["annotation"] = "ftp://example.org/a.tsv"
            cases.append((org, "must be an http(s) URL"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["descriptions"] = None
            org["custom_gene_sets"][0]["description"] = "https://example.org/d.tsv"
            # Only description alias set is valid.
            cfg_alias = {"organism": {"profile": "custom", "code": "toy", **org}}
            self.assertEqual(_validate_custom_annotation_config(cfg_alias, ROOT), [])

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["description"] = "https://example.org/d.tsv"
            cases.append((org, "use only one of descriptions or description"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["description_sha256"] = SHA_A
            cases.append((org, "use only one of descriptions_sha256 or description_sha256"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["annotation_sha256"] = "xyz"
            cases.append((org, "annotation_sha256"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["descriptions_sha256"] = "short"
            cases.append((org, "descriptions_sha256"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["term_sep"] = ""
            cases.append((org, "term_sep"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"][0]["descriptions_header"] = "yes"
            cases.append((org, "descriptions_header"))

            org = copy.deepcopy(base)
            org["custom_gene_sets"].append(
                {"id": "my_gmt", "path": str(tmp / "sets.gmt"), "format": "gmt",
                 "annotation": str(tmp / "go_annotation.tsv")}
            )
            cases.append((org, "only valid for format 'go_annotation'"))

            for i, (org, needle) in enumerate(cases):
                cfg = {"organism": {"profile": "custom", "code": "toy", **org}}
                errors = _validate_custom_annotation_config(cfg, ROOT)
                msg = "\n".join(errors)
                self.assertTrue(any(needle in e for e in errors),
                                f"case {i}: expected {needle!r}, got {msg!r}")

    def test_go_annotation_pins_url_and_sha_validation(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            org = self._org(tmp)
            entry = org["custom_gene_sets"][0]
            ann_url = "https://example.org/go/release-2026-01/ann.tsv"
            desc_url = "https://example.org/go/release-2026-01/desc.tsv"
            entry["annotation"] = ann_url
            entry["descriptions"] = desc_url
            entry.pop("annotation_sha256")
            entry.pop("descriptions_sha256")
            ok_cfg = {"organism": {"profile": "custom", "code": "toy", **org}}
            self.assertEqual(_validate_annotation_pins_config(ok_cfg, ROOT), [])

            pinned = copy.deepcopy(org)
            pinned_entry = pinned["custom_gene_sets"][0]
            pinned_entry["pins"] = {
                "urls": {"GO.custom": ann_url, "GO.custom:descriptions": desc_url},
                "sha256": {"GO.custom": SHA_A, "GO.custom:descriptions": SHA_B},
                "release": {"GO.custom": "2026-01"},
            }
            ok_pins_cfg = {"organism": {"profile": "custom", "code": "toy", **pinned}}
            self.assertEqual(_validate_annotation_pins_config(ok_pins_cfg, ROOT), [])
            schema_cfg = yaml.safe_load(
                (ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
            )
            schema_cfg["organism"] = ok_pins_cfg["organism"]
            validate_schema(schema_cfg, ROOT)

            bad_org = copy.deepcopy(org)
            bad_org["pins"] = {
                "urls": {"GO.custom": "https://example.org/other/ann.tsv"}
            }
            errors = _validate_annotation_pins_config(
                {"organism": {"profile": "custom", "code": "toy", **bad_org}}, ROOT
            )
            self.assertTrue(any("URL pin mismatch" in e for e in errors), errors)

            bad_desc = copy.deepcopy(org)
            bad_desc["pins"] = {
                "urls": {"GO.custom:descriptions": "https://example.org/other/desc.tsv"}
            }
            errors2 = _validate_annotation_pins_config(
                {"organism": {"profile": "custom", "code": "toy", **bad_desc}}, ROOT
            )
            self.assertTrue(any("URL pin mismatch" in e for e in errors2), errors2)

            bad_sha = copy.deepcopy(org)
            bad_sha["pins"] = {"sha256": {"GO.custom": "not-a-sha"}}
            cfg_bad_sha = {"organism": {"profile": "custom", "code": "toy", **bad_sha}}
            errors3 = _validate_annotation_pins_config(cfg_bad_sha, ROOT)
            self.assertTrue(any("GO.custom" in e and "64-character" in e for e in errors3),
                            errors3)

    def test_validation_report_includes_custom_annotation_check(self):
        cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        report = validate_workflow_config(copy.deepcopy(cfg), ROOT)
        statuses = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(statuses.get("custom_annotation_config"), "passed")


class GoCustomPlanInputsTests(unittest.TestCase):
    def _cfg(self, tmp: Path):
        ann = tmp / "inputs" / "go_annotation.tsv"
        desc = tmp / "inputs" / "go_descriptions.tsv"
        ann.parent.mkdir(parents=True, exist_ok=True)
        ann.write_text("G1\tGO:0000001,GO:0000002\n", encoding="utf-8")
        desc.write_text("GO:0000001\tterm one\n", encoding="utf-8")
        cfg = {
            "species": "other",
            "organism": {
                "profile": "custom",
                "code": "toy",
                "name": "Toy",
                "gene_sets": ["GO.custom", "remote_go"],
                "kegg": {"mode": "none"},
                "custom_gene_sets": [
                    {
                        "id": "GO.custom",
                        "format": "go_annotation",
                        "annotation": str(ann),
                        "descriptions": {"path": str(desc)},
                        "namespace": "GO",
                        "release": "2026-01",
                    },
                    {
                        "id": "remote_go",
                        "format": "go_annotation",
                        "annotation": "https://example.org/go/ann.tsv",
                        "descriptions": "https://example.org/go/desc.tsv",
                    },
                ],
            },
            "results_dir": "results",
            "models": [{"name": "M1", "slug": "m1"}],
        }
        return cfg, ann, desc

    def test_local_go_annotation_files_are_declared_inputs(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            cfg, ann, desc = self._cfg(tmp)
            org = cfg["organism"]
            local = [p.resolve() for p in custom_annotation_local_inputs(org, ROOT)]
            self.assertEqual(local, [ann.resolve(), desc.resolve()])
            # URL-only references produce no local inputs.
            remote = custom_annotation_local_inputs(
                {"custom_gene_sets": [
                    {"id": "r", "format": "go_annotation",
                     "annotation": "https://example.org/a.tsv",
                     "descriptions": "https://example.org/d.tsv"},
                    {"id": "m", "format": "go_annotation",
                     "annotation": {"url": "https://example.org/b.tsv"},
                     "description": {"path": "inputs/go_descriptions.tsv"}},
                ]}, tmp
            )
            self.assertEqual([p.name for p in remote], ["go_descriptions.tsv"])

            plan = build_analysis_plan(cfg, ROOT)
            self.assertEqual(plan["organism"]["custom_gene_sets"][0]["id"], "GO.custom")
            step_inputs = plan["steps"]["annotation_resources"]["inputs"]
            self.assertIn(ann.resolve().as_posix(), step_inputs)
            self.assertIn(desc.resolve().as_posix(), step_inputs)
            self.assertIn("GO.custom", plan["inputs"]["modern_de"]["gene_sets"])
            snap = collect_input_snapshot(ROOT, cfg, plan, [])
            entries = [e for e in snap["files"] if e["role"] == "custom_annotation"]
            self.assertEqual(len(entries), 2)
            self.assertTrue(all(e["exists"] and e["sha256"] for e in entries))

    def test_ci_and_docs_wiring(self):
        ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("Rscript tests/test_go_custom.R", ci)
        self.assertTrue((ROOT / "tests" / "test_go_custom.R").exists())
        self.assertIn("custom_annotation_local_inputs", (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8"))
        guide = (ROOT / "docs" / "user_guide.md").read_text(encoding="utf-8")
        self.assertIn("go_annotation", guide)
        self.assertIn("GO.custom", guide)
        repro = (ROOT / "docs" / "annotation_reproducibility.md").read_text(encoding="utf-8")
        self.assertIn("GO.custom", repro)
        ref = (ROOT / "docs" / "configuration_reference.md").read_text(encoding="utf-8")
        self.assertIn("GO.custom", ref)


class GoCustomManifestBundleTests(unittest.TestCase):
    def test_go_custom_collection_manifest_consistency(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cache = root / "resources" / "annotation_cache" / "toy"
            (cache / "sets").mkdir(parents=True, exist_ok=True)
            (root / "inputs").mkdir(parents=True, exist_ok=True)
            ann_src = root / "inputs" / "go_annotation.tsv"
            desc_src = root / "inputs" / "go_descriptions.tsv"
            ann_src.write_text("G1\tGO:0000001\n", encoding="utf-8")
            desc_src.write_text("GO:0000001\tterm one\n", encoding="utf-8")
            ann_tsv = cache / "annotation.tsv"
            ann_tsv.write_text("gene_id\tsymbol\nG1\tsym1\n", encoding="utf-8")
            set_path = cache / "sets" / "GO.custom.tsv.gz"
            set_path.write_bytes(
                gzip.compress(
                    b"term_id\tterm_name\tnamespace\tgene_id\n"
                    b"GO:0000001\tterm one\tGO\tG1\n",
                    mtime=0,
                )
            )
            ann_sha = ab.sha256_file(ann_src)
            desc_sha = ab.sha256_file(desc_src)
            set_sha = ab.sha256_file(set_path)
            manifest = {
                "step": "annotation_resources",
                "organism": "custom",
                "code": "toy",
                "annotation": {"table": "annotation.tsv",
                               "sha256": ab.sha256_file(ann_tsv),
                               "sources": []},
                "collections": {
                    "GO.custom": {
                        "id": "GO.custom",
                        "format": "go_annotation",
                        "namespace": "GO",
                        "status": "ok (custom go_annotation)",
                        "n_terms": 1,
                        "n_genes": 1,
                        "n_pairs": 1,
                        "source_file": "inputs/go_annotation.tsv",
                        "source_sha256": ann_sha,
                        "descriptions_file": "inputs/go_descriptions.tsv",
                        "descriptions_sha256": desc_sha,
                        "n_source_genes": 1,
                        "n_mapped_source_genes": 1,
                        "n_unmapped_source_genes": 0,
                        "provenance": {
                            "collection_file": "sets/GO.custom.tsv.gz",
                            "collection_sha256": set_sha,
                            "sources": [
                                {
                                    "role": "go_annotation_source",
                                    "source_file": "inputs/go_annotation.tsv",
                                    "sha256": ann_sha,
                                },
                                {
                                    "role": "go_descriptions_source",
                                    "source_file": "inputs/go_descriptions.tsv",
                                    "sha256": desc_sha,
                                },
                            ],
                        },
                    }
                },
            }
            (cache / "annotation.manifest.json").write_text(
                json.dumps(manifest, indent=2), encoding="utf-8"
            )
            self.assertEqual(ab.verify_manifest_consistency(root, "toy", manifest), [])
            sources = ab.manifest_source_files(manifest)
            self.assertIn("inputs/go_annotation.tsv", sources)
            self.assertIn("inputs/go_descriptions.tsv", sources)


if __name__ == "__main__":
    unittest.main()
