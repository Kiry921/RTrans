"""Drift tests for the canonical DE method registry (issue #75).

These tests fail if a DE method defined in workflow/scripts/de_method_registry.json
is missing from a Python consumer or if two consumers disagree on method keys,
labels, output files, priority order or effect/threshold/padj/stat columns.
"""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import de_method_registry as reg  # noqa: E402

REQUIRED_FIELDS = (
    "key",
    "feature",
    "family",
    "output_file",
    "label",
    "inferential",
    "descriptive",
    "implemented",
    "priority",
    "primary_candidate",
    "is_shrunken",
    "effect_column",
    "effect_columns",
    "threshold_effect_column",
    "threshold_effect_fallback",
    "padj_column",
    "padj_columns",
    "stat_column",
    "stat_label",
    "stat_columns",
    "pvalue_column",
    "se_column",
    "logcpm_column",
    "ci_supported",
    "ci_method",
    "ci_formula",
    "ci_reason",
    "estimate_type",
    "estimate_display",
    "effect_estimator",
    "estimator_semantics",
    "shrinkage",
    "sheet_name",
    "provenance",
)

EXPECTED_METHODS = (
    "deseq2_apeglm",
    "deseq2_mle",
    "limma_voom",
    "limma_trend",
    "edger_ql",
    "two_sample_log2fc_only",
)


class DeMethodRegistrySchemaTests(unittest.TestCase):
    def test_registry_json_and_accessor_are_in_sync(self):
        self.assertTrue(reg.registry_path().is_file())
        raw = json.loads(reg.registry_path().read_text(encoding="utf-8"))
        self.assertEqual(raw["schema_version"], 1)
        self.assertEqual(raw["registry_kind"], "rtrans_de_method_registry")
        self.assertIn("priority_policy", raw)
        self.assertIn("consumer_method_keys", raw)
        self.assertEqual(list(reg.method_specs()), list(reg.method_specs()))

    def test_required_methods_and_fields_present(self):
        specs = reg.method_specs()
        for key in EXPECTED_METHODS:
            self.assertIn(key, specs, f"registry missing method {key}")
        for key, spec in specs.items():
            self.assertEqual(spec["key"], key)
            for field in REQUIRED_FIELDS:
                self.assertIn(field, spec, f"{key} missing registry field {field}")
            self.assertTrue(spec["output_file"])
            self.assertTrue(spec["label"])
            self.assertTrue(spec["effect_column"])
            self.assertTrue(spec["estimator_semantics"])
            self.assertIsInstance(spec["provenance"], dict)
            self.assertTrue(spec["provenance"])
            self.assertIsInstance(spec["shrinkage"], dict)
        self.assertEqual(len({s["output_file"] for s in specs.values()}), len(specs))
        self.assertEqual(len({s["label"] for s in specs.values()}), len(specs))

    def test_registry_priority_and_primary_policy(self):
        specs = reg.method_specs()
        inferential = [k for k, s in specs.items() if s["inferential"]]
        self.assertEqual(inferential, [k for k in reg.inferential_keys()])
        self.assertEqual(
            reg.primary_keys(), [k for k in inferential if specs[k]["primary_candidate"]]
        )
        priorities = [specs[k]["priority"] for k in inferential]
        self.assertEqual(priorities, sorted(priorities))
        self.assertEqual(reg.descriptive_keys(), ["two_sample_log2fc_only"])
        self.assertFalse(specs["two_sample_log2fc_only"]["primary_candidate"])
        self.assertIsNone(specs["two_sample_log2fc_only"]["priority"])

    def test_edger_ql_definition_prepared_for_issue_73(self):
        spec = reg.get_method("edger_ql")
        self.assertEqual(spec["feature"], "edger_ql")
        self.assertEqual(spec["output_file"], "de_edger_ql.tsv")
        self.assertEqual(spec["effect_column"], "logFC")
        self.assertEqual(spec["effect_units"], "log2FC")
        self.assertEqual(spec["padj_column"], "padj")
        self.assertEqual(spec["stat_column"], "F")
        self.assertEqual(spec["stat_label"], "F")
        self.assertEqual(spec["label"], "edgeR QL F-test")
        self.assertFalse(spec["is_shrunken"])
        self.assertTrue(spec["implemented"])
        self.assertTrue(spec["inferential"])
        semantics = spec["estimator_semantics"].lower()
        self.assertIn("quasi-likelihood", semantics)
        self.assertIn("tmm", semantics)
        self.assertIn("no lfc shrinkage", semantics)
        self.assertIn("moderated quasi-dispersion", semantics)
        self.assertEqual(spec["shrinkage"]["applied"], "never")

    def test_descriptive_descriptor(self):
        spec = reg.get_method("two_sample_log2fc_only")
        self.assertEqual(spec["output_file"], "de_log2fc_only.tsv")
        self.assertEqual(spec["effect_column"], "log2FoldChange")
        self.assertIsNone(spec["padj_column"])
        self.assertIsNone(spec["stat_column"])
        self.assertTrue(spec["descriptive"])
        self.assertFalse(spec["inferential"])
        self.assertFalse(spec["is_shrunken"])
        self.assertFalse(spec["ci_supported"])
        self.assertEqual(spec["ci_method"], "not_applicable")
        self.assertIn("no inferential statistics", spec["ci_reason"])

    def test_ci_metadata_describers(self):
        apex = reg.get_method("deseq2_apeglm")
        self.assertTrue(apex["ci_supported"])
        self.assertEqual(apex["se_column"], "lfcSE")
        self.assertEqual(apex["ci_method"], "wald_normal_approx")
        self.assertIn("1.959964*lfcSE", apex["ci_formula"])
        limma = reg.get_method("limma_voom")
        self.assertTrue(limma["ci_supported"])
        self.assertEqual(limma["ci_method"], "limma_moderated_t")
        self.assertIn("n_samples_used - length(design_columns)", limma["ci_formula"])
        edger = reg.get_method("edger_ql")
        self.assertFalse(edger["ci_supported"])
        self.assertEqual(edger["logcpm_column"], "logCPM")
        self.assertEqual(edger["ci_method"], "not_available")
        self.assertIn("no CI is invented", edger["ci_reason"])
        for key, spec in reg.method_specs().items():
            if spec["inferential"]:
                self.assertIsInstance(spec["ci_supported"], bool, key)
                self.assertTrue(spec["ci_method"], key)

    def test_consumer_subsets_reference_existing_methods(self):
        for consumer in ("gene_panels", "de_uncertainty"):
            keys = reg.consumer_method_keys(consumer)
            self.assertTrue(keys)
            for key in keys:
                self.assertIn(key, reg.method_specs())
        # gene_panels (#76) and de_uncertainty (#80) include all active
        # inferential methods, including edgeR QL.
        self.assertEqual(
            reg.consumer_method_keys("gene_panels"),
            ["deseq2_apeglm", "limma_voom", "limma_trend", "edger_ql"],
        )
        self.assertEqual(
            reg.consumer_method_keys("de_uncertainty"),
            ["deseq2_apeglm", "limma_voom", "limma_trend", "edger_ql"],
        )
        keys = reg.consumer_method_keys("gene_panels")
        for key in keys:
            self.assertTrue(reg.get_method(key)["inferential"])
            self.assertFalse(reg.get_method(key)["descriptive"])


class DeMethodRegistryConsumerDriftTests(unittest.TestCase):
    def test_compare_runs_constants(self):
        import compare_runs  # noqa: F401
        from compare_runs_lib import constants as cc

        specs = reg.method_specs()
        self.assertEqual(set(cc.METHOD_SPECS), set(specs))
        for key, spec in specs.items():
            got = cc.METHOD_SPECS[key]
            self.assertEqual(got["family"], spec["family"], key)
            self.assertEqual(got["label"], spec["label"], key)
            self.assertEqual(got["estimate_type"], spec["estimate_type"], key)
            self.assertEqual(got["is_shrunken"], bool(spec["is_shrunken"]), key)
            self.assertEqual(got["lfc_column"], spec["effect_column"], key)
            self.assertEqual(got["padj_column"], spec["padj_column"], key)
            self.assertEqual(got["inferential"], bool(spec["inferential"]), key)
            self.assertEqual(got["descriptive"], bool(spec["descriptive"]), key)
            self.assertEqual(got["table_file"], spec["output_file"], key)
        self.assertIs(compare_runs.METHOD_SPECS, cc.METHOD_SPECS)

    def test_dashboard_method_specs(self):
        import dashboard

        expected = reg.dashboard_method_specs()
        self.assertEqual([m["key"] for m in dashboard._METHOD_SPECS], [m["key"] for m in expected])
        for got, exp in zip(dashboard._METHOD_SPECS, expected):
            for field in (
                "key",
                "file",
                "label",
                "family",
                "feature",
                "inferential",
                "lfc_candidates",
                "padj_col",
                "stat_candidates",
            ):
                self.assertEqual(got[field], exp[field], f"{exp['key']}:{field}")
        self.assertEqual(dashboard._METHOD_ORDER, reg.method_keys())
        self.assertEqual(
            {f: spec["key"] for f, spec in dashboard._METHOD_BY_FILE.items()},
            reg.file_table(),
        )
        self.assertEqual(dashboard._DESCRIPTIVE_KEY, reg.descriptive_keys()[0])

    def test_gene_panels_methods(self):
        import gene_panels

        keys = reg.consumer_method_keys("gene_panels")
        self.assertEqual(list(gene_panels.METHOD_KEYS), keys)
        specs = reg.method_specs()
        for key, label, filename in gene_panels.METHODS:
            self.assertEqual(label, specs[key]["label"])
            self.assertEqual(filename, specs[key]["output_file"])
        self.assertEqual(gene_panels._PRIMARY_METHOD_KEY, keys[0])

    def test_advanced_steps_method_contracts(self):
        import advanced_steps

        keys = tuple(reg.consumer_method_keys("de_uncertainty"))
        self.assertEqual(advanced_steps._DE_UNCERTAINTY_METHOD_KEYS, keys)
        self.assertIn("edger_ql", keys)
        self.assertEqual(
            advanced_steps._SHRUNKEN_METHOD_KEY,
            next(k for k in reg.inferential_keys() if reg.get_method(k)["is_shrunken"]),
        )
        self.assertEqual(advanced_steps._DE_UNCERTAINTY_PRIMARY_KEY, keys[0])

    def test_de_excel_sheet_names_and_table_columns(self):
        import de_excel  # noqa: F401
        from de_excel_lib import analysis, constants, tables

        specs = reg.method_specs()
        self.assertEqual(
            set(constants.SHEET_NAMES),
            set(specs),
        )
        for key, spec in specs.items():
            self.assertEqual(constants.SHEET_NAMES[key], spec["sheet_name"])
        self.assertEqual(
            analysis._deseq2_files(),
            [s["output_file"] for s in specs.values() if s["family"] == "deseq2"],
        )
        with tempfile.TemporaryDirectory() as td:
            for key, spec in specs.items():
                if spec["descriptive"]:
                    cols = ["gene_id", spec["effect_column"]]
                    values = ["g1", "1.0"]
                else:
                    cols = [
                        "gene_id",
                        spec["effect_column"],
                        spec["padj_column"],
                        spec["stat_column"],
                        spec["pvalue_column"],
                    ]
                    values = ["g1", "1.0", "0.01", "2.5", "0.001"]
                fp = Path(td) / spec["output_file"]
                fp.write_text("\t".join(cols) + "\n" + "\t".join(values) + "\n", encoding="utf-8")
                loaded = tables.load_de_table(fp, key, descriptive=bool(spec["descriptive"]))
                self.assertEqual(loaded["effect_col"], spec["effect_column"], key)
                if spec["padj_column"] is None:
                    self.assertIsNone(loaded["padj_col"], key)
                else:
                    self.assertEqual(loaded["padj_col"], spec["padj_column"], key)
                    self.assertEqual(loaded["pvalue_col"], spec["pvalue_column"], key)

    def test_de_excel_deseq2_file_resolution(self):
        from de_excel_lib import analysis

        specs = reg.method_specs()
        ape = specs["deseq2_apeglm"]["output_file"]
        mle = specs["deseq2_mle"]["output_file"]
        self.assertEqual(analysis._resolve_deseq2_file({"files": [ape]}, []), (ape, "declared"))
        self.assertEqual(analysis._resolve_deseq2_file({"files": [mle]}, []), (mle, "declared"))
        self.assertEqual(
            analysis._resolve_deseq2_file(
                {"files": [ape, mle], "deseq2_shrinkage": {"fallback": True}}, []
            ),
            (mle, "declared_fallback"),
        )

    def test_gene_lookup_method_specs(self):
        import gene_lookup

        specs = reg.method_specs()
        declared = [s["output_file"] for s in specs.values() if s["inferential"]]
        manifest = {"method": "deseq2/limma", "files": declared}
        warnings = []
        _, resolved = gene_lookup._method_specs(manifest, warnings, "m1")
        self.assertEqual(warnings, [])
        by_key = {s["method_key"]: s for s in resolved}
        for key in reg.inferential_keys():
            if key == "deseq2_mle":
                continue  # active DESeq2 table resolved to apeglm when both declared
            self.assertIn(key, by_key, f"gene_lookup missing registry method {key}")
            s = specs[key]
            got = by_key[key]
            self.assertEqual(got["method_label"], s["label"])
            self.assertEqual(got["source_file"], s["output_file"])
            self.assertEqual(got["effect_column"], s["effect_column"])
            self.assertEqual(got["padj_column"], s["padj_column"])
            self.assertEqual(got["is_shrunken"], bool(s["is_shrunken"]))
        mle_manifest = {"method": "deseq2/limma", "files": [specs["deseq2_mle"]["output_file"]]}
        warnings2 = []
        _, resolved_mle = gene_lookup._method_specs(mle_manifest, warnings2, "m1")
        self.assertEqual(resolved_mle[0]["method_key"], "deseq2_mle")
        self.assertEqual(resolved_mle[0]["method_label"], specs["deseq2_mle"]["label"])
        desc_manifest = {
            "method": "two_sample_log2fc_only",
            "files": [specs["two_sample_log2fc_only"]["output_file"]],
        }
        _, resolved_desc = gene_lookup._method_specs(desc_manifest, [], "m1")
        desc = resolved_desc[0]
        dspec = specs["two_sample_log2fc_only"]
        self.assertEqual(desc["method_key"], dspec["key"])
        self.assertEqual(desc["method_label"], dspec["label"])
        self.assertEqual(desc["source_file"], dspec["output_file"])
        self.assertEqual(desc["effect_column"], dspec["effect_column"])
        self.assertIsNone(desc["padj_column"])

    def test_overview_priority_and_descriptive_label(self):
        import overview

        self.assertEqual(overview._METHOD_PRIORITY, reg.priority_map())
        self.assertEqual(overview._DESCRIPTIVE_METHOD_KEY, reg.descriptive_keys()[0])
        self.assertEqual(
            overview._DESCRIPTIVE_METHOD_LABEL,
            reg.get_method(reg.descriptive_keys()[0])["label"],
        )
        ordered = sorted(reg.inferential_keys(), key=overview._method_sort_key)
        self.assertEqual(ordered, reg.inferential_keys())

    def test_publication_facts_presence(self):
        from publication_lib import facts

        specs = reg.method_specs()
        all_files = [s["output_file"] for s in specs.values() if s["inferential"]]
        presence = facts._manifest_de_method_presence(
            {"method": "deseq2/limma", "files": all_files}
        )
        self.assertTrue(presence["has_deseq"])
        self.assertFalse(presence["descriptive"])
        for key in reg.inferential_keys():
            if specs[key]["family"] == "deseq2":
                continue
            self.assertTrue(presence["method_presence"][key], key)
        edger_file = specs["edger_ql"]["output_file"]
        p2 = facts._manifest_de_method_presence({"method": "deseq2/limma", "files": [edger_file]})
        self.assertFalse(p2["has_deseq"])
        self.assertTrue(p2["method_presence"]["edger_ql"])
        self.assertFalse(p2["method_presence"]["limma_voom"])
        desc_file = specs["two_sample_log2fc_only"]["output_file"]
        p3 = facts._manifest_de_method_presence(
            {"method": "two_sample_log2fc_only", "files": all_files + [desc_file]}
        )
        self.assertTrue(p3["descriptive"])
        self.assertFalse(p3["has_deseq"])
        self.assertFalse(any(p3["method_presence"].values()))

    def test_step_registry_modern_features(self):
        import step_registry

        specs = reg.method_specs()
        expected_de = []
        for spec in specs.values():
            if spec["implemented"] and spec["inferential"] and spec["feature"] not in expected_de:
                expected_de.append(spec["feature"])
        expected = tuple(expected_de) + (
            "fgsea",
            "gsva",
            "ssgsea",
            "camera",
            "fry",
            "roast",
            "kegga",
            "goana",
            "plots",
        )
        self.assertEqual(step_registry.MODERN_FEATURES, expected)
        edger = specs["edger_ql"]
        self.assertEqual("edger_ql" in step_registry.MODERN_FEATURES, bool(edger["implemented"]))

    def test_quarto_reports_use_registry(self):
        for rel in ("reports/model_report.qmd", "reports/summary_report.qmd"):
            text = (ROOT / rel).read_text(encoding="utf-8")
            self.assertIn("de_method_registry.R", text, rel)
            self.assertIn("rtrans.de_method_registry", text, rel)
            self.assertIn("de_registry_inferential_keys", text, rel)
            for needle in (
                "de_deseq2_apeglm.tsv",
                "de_deseq2_mle.tsv",
                "de_limma_voom.tsv",
                "de_limma_trend.tsv",
                "de_log2fc_only.tsv",
            ):
                self.assertNotIn(needle, text, f"{rel}: hard-coded DE file {needle}")


if __name__ == "__main__":
    unittest.main()
