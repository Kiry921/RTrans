import copy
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
    resolve_organism_profile,
)
from config_validation import (  # noqa: E402
    _validate_custom_annotation_config,
    validate_schema,
    validate_workflow_config,
)
from run_manifest import collect_input_snapshot  # noqa: E402


class CustomAnnotationValidationTests(unittest.TestCase):
    def _files(self, tmp: Path):
        tmp.mkdir(parents=True, exist_ok=True)
        gmt = tmp / "sets.gmt"
        gmt.write_text("P1\tdesc\tG1\tG2\n", encoding="utf-8")
        table = tmp / "terms.tsv"
        table.write_text("gene\tterm_id\tterm_name\nS1\tT1\tOne\n", encoding="utf-8")
        map_file = tmp / "map.tsv"
        map_file.write_text("from_id\tto_id\nS1\tG1\n", encoding="utf-8")
        q = tmp / "query.faa"
        q.write_text(">SRC1\nMAAA\n", encoding="utf-8")
        s = tmp / "subject.faa"
        s.write_text(">G1\nMBBB\n", encoding="utf-8")
        return gmt, table, map_file, q, s

    def _valid_org(self, tmp: Path):
        gmt, table, map_file, q, s = self._files(tmp)
        return {
            "custom_gene_sets": [
                {"id": "my_gmt", "path": str(gmt), "format": "gmt", "namespace": "custom"},
                {"id": "proj", "path": str(table), "format": "term2gene",
                 "gene_id_column": "gene", "term_id_column": "term_id",
                 "term_name_column": "term_name", "id_map": "tbl"},
                {"id": "proj_dia", "label": "Diamond projected", "path": str(table),
                 "format": "term2gene", "gene_id_column": "gene",
                 "term_id_column": "term_id", "id_map": "dia"},
                {"id": "filtered", "path": str(table), "format": "term2gene",
                 "gene_id_column": "gene", "term_id_column": "term_id",
                 "filter_column": "term_id", "filter_values": ["T1"],
                 "filter_mode": "include"},
            ],
            "id_mappings": [
                {"id": "tbl", "method": "table", "path": str(map_file),
                 "from_column": "from_id", "to_column": "to_id",
                 "score_column": "bitscore", "score_direction": "max",
                 "max_targets": 1, "max_evalue": 1e-5},
                {"id": "dia", "method": "diamond", "query_fasta": str(q),
                 "subject_fasta": str(s), "query_id_strip": r"\.t[0-9]+$",
                 "evalue": 1e-5, "max_targets": 1, "threads": 2,
                 "mode": "fast", "extra_args": ["--no-self"]},
            ],
        }

    def test_valid_custom_config_and_profile_resolution(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            org = self._valid_org(tmp)
            cfg = {"organism": {"profile": "custom", "code": "atlant", **org}}
            self.assertEqual(_validate_custom_annotation_config(cfg, ROOT), [])
            prof = resolve_organism_profile(cfg, ROOT)
            self.assertEqual(prof["custom_gene_sets"][0]["id"], "my_gmt")
            self.assertEqual(prof["id_mappings"][1]["method"], "diamond")
            self.assertEqual(prof["code"], "atlant")
            # JSON schema accepts the documented organism override keys too.
            schema_cfg = yaml.safe_load(
                (ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
            )
            schema_cfg["organism"] = {"profile": "custom", "code": "atlant", **org}
            validate_schema(schema_cfg, ROOT)

    def test_invalid_structures_are_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            base_org = self._valid_org(tmp)
            cases = []

            org = copy.deepcopy(base_org)
            org["custom_gene_sets"][0]["unknown_opt"] = 1
            cases.append((org, "unknown key 'unknown_opt'"))

            org = copy.deepcopy(base_org)
            org["custom_gene_sets"][0]["id"] = "interpro"
            cases.append((org, "collides with a built-in collection"))

            org = copy.deepcopy(base_org)
            org["custom_gene_sets"][1]["id"] = "my_gmt"
            cases.append((org, "duplicate custom gene set id"))

            org = copy.deepcopy(base_org)
            org["custom_gene_sets"][0]["format"] = "xlsx"
            cases.append((org, "must be 'gmt' or 'term2gene'"))

            org = copy.deepcopy(base_org)
            org["custom_gene_sets"][0]["path"] = str(tmp / "missing.gmt")
            cases.append((org, "custom input file not found"))

            org = copy.deepcopy(base_org)
            org["custom_gene_sets"][0]["url"] = "https://example.org/sets.gmt"
            cases.append((org, "exactly one of path or url"))

            org = copy.deepcopy(base_org)
            org["custom_gene_sets"][1]["id_map"] = "does_not_exist"
            cases.append((org, "unknown id mapping"))

            org = copy.deepcopy(base_org)
            org["custom_gene_sets"][3]["filter_values"] = []
            cases.append((org, "filter_values: required"))

            org = copy.deepcopy(base_org)
            org["custom_gene_sets"][3]["filter_mode"] = "drop"
            cases.append((org, "filter_mode: must be 'include' or 'exclude'"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][0]["path"] = None
            org["id_mappings"][0]["url"] = None
            cases.append((org, "exactly one of path or url"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][0]["unknown_key"] = True
            cases.append((org, "unknown key 'unknown_key'"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][0]["max_targets"] = 0
            cases.append((org, "max_targets: must be a positive integer"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][0]["score_direction"] = "up"
            cases.append((org, "score_direction: must be 'min' or 'max'"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][1]["query_fasta"] = None
            cases.append((org, "query_fasta: required"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][1]["query_fasta"] = str(tmp / "missing.faa")
            cases.append((org, "custom input file not found"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][1]["mode"] = "turbo"
            cases.append((org, "mode: must be one of"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][1]["evalue"] = -1
            cases.append((org, "evalue: must be a positive number"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][1]["threads"] = 1.5
            cases.append((org, "threads: must be a positive integer"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][1]["query_id_strip"] = "(["
            cases.append((org, "invalid regex"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][1]["extra_args"] = "--fast"
            cases.append((org, "extra_args: must be a list"))

            org = copy.deepcopy(base_org)
            org["id_mappings"].append(copy.deepcopy(org["id_mappings"][0]))
            cases.append((org, "duplicate id mapping id"))

            org = copy.deepcopy(base_org)
            org["id_mappings"][0]["method"] = "magic"
            cases.append((org, "must be 'table' or 'diamond'"))

            org = copy.deepcopy(base_org)
            # A single mapping object is accepted as one entry; validate its path.
            org["custom_gene_sets"] = {"id": "x", "path": str(tmp / "missing.tsv")}
            cases.append((org, "custom input file not found"))

            for i, (org, needle) in enumerate(cases):
                cfg = {"organism": {"profile": "custom", "code": "atlant", **org}}
                errors = _validate_custom_annotation_config(cfg, ROOT)
                msg = "\n".join(errors)
                self.assertTrue(any(needle in e for e in errors),
                                f"case {i}: expected {needle!r}, got {msg!r}")
                self.assertIn("organism", msg, f"case {i}: errors should name organism path")

    def test_check_is_included_in_validation_report(self):
        cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        report = validate_workflow_config(copy.deepcopy(cfg), ROOT)
        statuses = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(statuses.get("custom_annotation_config"), "passed")


class CustomAnnotationPlanAndWiringTests(unittest.TestCase):
    def _cfg_with_custom_inputs(self, tmp: Path, *, url_set=False):
        gmt, table, map_file, q, s = CustomAnnotationValidationTests()._files(tmp)
        sets = []
        if url_set:
            sets.append({"id": "remote_gmt", "url": "https://example.org/sets.gmt",
                         "format": "gmt"})
        sets.append({"id": "my_gmt", "path": str(gmt), "format": "gmt"})
        return {
            "species": "other",
            "organism": {
                "profile": "custom", "code": "atlant", "name": "Linum Atlant test",
                "gene_sets": ["my_gmt", "proj"], "kegg": {"mode": "none"},
                "custom_gene_sets": sets + [
                    {"id": "proj", "path": str(table), "format": "term2gene",
                     "gene_id_column": "gene", "term_id_column": "term_id",
                     "id_map": "tbl"},
                ],
                "id_mappings": [
                    {"id": "tbl", "path": str(map_file), "from_column": "from_id",
                     "to_column": "to_id"},
                    {"id": "dia", "method": "diamond", "query_fasta": str(q),
                     "subject_fasta": str(s)},
                ],
            },
            "results_dir": "results",
            "models": [{"name": "M1", "slug": "m1"}],
        }, (gmt, table, map_file, q, s)

    def test_plan_declares_custom_inputs_and_expected_sources(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            cfg, files = self._cfg_with_custom_inputs(tmp)
            plan = build_analysis_plan(cfg, ROOT)
            org = plan["organism"]
            self.assertEqual(org["profile_key"], "custom")
            self.assertEqual(org["code"], "atlant")
            self.assertEqual([e["id"] for e in org["custom_gene_sets"]],
                             ["my_gmt", "proj"])
            self.assertEqual(org["id_mappings"][1]["method"], "diamond")
            src = plan["resources"]["annotation"]["expected_profile_sources"]
            self.assertIn("custom_gene_sets", src)
            self.assertIn("id_mappings", src)
            self.assertEqual(src["id_mappings"][1]["id"], "dia")
            st_inputs = plan["steps"]["annotation_resources"]["inputs"]
            for p in files:
                self.assertIn(p.resolve().as_posix(), st_inputs)
            self.assertIn("my_gmt", plan["inputs"]["modern_de"]["gene_sets"])
            # helper resolves all local custom/mapping files, skips URLs, dedups
            local = custom_annotation_local_inputs(org, ROOT)
            self.assertEqual([p.resolve() for p in local],
                             [files[0].resolve(), files[1].resolve(), files[2].resolve(),
                              files[3].resolve(), files[4].resolve()])
            cfg_url, _ = self._cfg_with_custom_inputs(Path(td) / "url", url_set=True)
            local_url = custom_annotation_local_inputs(
                {"custom_gene_sets": [
                    {"id": "r", "url": "https://example.org/a.gmt"},
                    {"id": "l", "path": "local.gmt"},
                ]}, tmp)
            self.assertEqual([p.name for p in local_url], ["local.gmt"])
            # run_manifest input snapshot records SHA-256 of declared custom files.
            snap = collect_input_snapshot(ROOT, cfg, plan, [])
            custom_entries = [e for e in snap["files"]
                              if e["role"] == "custom_annotation"]
            self.assertEqual(len(custom_entries), len(files))
            self.assertTrue(all(e["exists"] and e["sha256"] for e in custom_entries))

    def test_rule_common_wiring_docs_env_and_ci(self):
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        self.assertIn("custom_annotation_local_inputs", common)
        ann_block = common[common.index("def annotation_rule_inputs("):common.index("def annotation_coverage_targets(")]
        self.assertIn("custom_input_{i}", ann_block)
        self.assertIn("config_source_{i}", ann_block)
        cov_block = common[common.index("def annotation_coverage_inputs("):common.index("def pipeline_output_targets(")]
        self.assertIn("config_source_{i}", cov_block)
        rule = (ROOT / "workflow" / "rules" / "annotation_coverage.smk").read_text(encoding="utf-8")
        self.assertIn("config_b64 = effective_config_b64()", rule)
        self.assertIn("--config-b64", rule)
        step = (ROOT / "workflow" / "scripts" / "step_annotation_coverage.R").read_text(encoding="utf-8")
        self.assertIn('args[["config-b64"]]', step)
        self.assertIn("decode_json_b64", step)
        self.assertIn("--config-b64", step)
        env = yaml.safe_load((ROOT / "workflow" / "envs" / "rtrans.yaml").read_text(encoding="utf-8"))
        self.assertIn("diamond", env["dependencies"])
        self.assertIn("custom_gene_sets", (ROOT / "README.md").read_text(encoding="utf-8"))
        self.assertIn("id_mappings", (ROOT / "README.md").read_text(encoding="utf-8"))
        self.assertIn("custom_gene_sets", (ROOT / "docs" / "architecture.md").read_text(encoding="utf-8"))
        self.assertIn("id_mappings", (ROOT / "workflow" / "organisms.yaml").read_text(encoding="utf-8"))
        ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("Rscript tests/test_custom_annotation.R", ci)
        self.assertTrue((ROOT / "tests" / "test_custom_annotation.R").exists())


if __name__ == "__main__":
    unittest.main()
