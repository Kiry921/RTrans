import copy
import json
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import model_overrides as mo  # noqa: E402
from analysis_plan import (  # noqa: E402
    build_analysis_plan,
    plan_report_summary,
    resolve_modern_gene_sets,
    resolve_organism_profile,
    validate_analysis_plan,
)
from config_validation import validate_workflow_config  # noqa: E402
from report_params import (  # noqa: E402
    load_report_params,
    validate_model_params,
    validate_summary_params,
    write_model_report_params,
    write_summary_report_params,
)
from run_manifest import validate_run_manifest, write_run_manifest  # noqa: E402

RTRANS_PY = ROOT / "bin" / "rtrans.py"


def base_cfg(**extra):
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "config/samples.tsv",
        "counts": {"dir": "counts_data", "suffix": ".txt", "table": None},
        "models": [
            {"name": "M1", "slug": "m1"},
            {"name": "M2", "slug": "m2"},
        ],
    }
    cfg.update(extra)
    return cfg


def two_model_cfg(**extra):
    cfg = base_cfg(
        modern_de={
            "features": ["deseq2", "limma_voom", "limma_trend", "plots"],
            "gene_sets": ["H"],
        },
        de_comparison={"padj_cutoff": 0.05, "lfc_cutoff": 1.0},
        de_excel={"padj_threshold": 0.05, "lfc_threshold": 1.0, "top_n": [100, 50]},
        model_overrides={
            "m1": {
                "modern_de": {"features": ["deseq2", "plots"], "gene_sets": "H,go_bp"},
                "de_comparison": {
                    "padj_cutoff": 0.01,
                    "lfc_cutoff": 0.5,
                    "max_upset_intersections": 10,
                    "consensus": {"enabled": True, "min_methods": 3, "padj_cutoff": 0.02},
                },
                "de_excel": {
                    "padj_threshold": 0.01,
                    "lfc_threshold": 0.5,
                    "top_n": [25],
                    "max_genes": 10,
                    "compact_visuals": True,
                },
            },
            "m2": {
                "modern_de": {"features": ["limma_voom", "plots"]},
                "de_comparison": {"consensus": {"enabled": False}},
                "de_excel": {"padj_threshold": 0.2, "lfc_threshold": 2.0, "top_n": [500]},
            },
        },
    )
    cfg.update(extra)
    return cfg


def schema_override_leaves():
    schema = yaml.safe_load(
        (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
    )
    defn = schema["$defs"]["model_override"]

    def walk(node, prefix=""):
        out = []
        for key, spec in (node.get("properties") or {}).items():
            dotted = f"{prefix}.{key}" if prefix else key
            if isinstance(spec, dict) and "properties" in spec:
                out.extend(walk(spec, dotted))
            else:
                out.append(dotted)
        return out

    return set(walk(defn))


def write_tsv(path: Path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(str(x) for x in header) + "\n")
        for row in rows:
            fh.write("\t".join("" if x is None else str(x) for x in row) + "\n")


def de_excel_files():
    return {
        "de_deseq2_apeglm.tsv": (
            "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\t"
            "log2FoldChange_MLE\tsymbol\tbiotype\n"
            "G1\t100\t2.5\t0.2\t5\t0.001\t0.01\t2.4\tSYM1\tprotein_coding\n"
            "G2\t50\t-2.0\t0.3\t-4\t0.0001\t0.001\t-2.1\tSYM2\tprotein_coding\n"
            "G3\t10\t0.5\t0.5\t1\t0.2\t0.5\t0.5\tSYM3\tprotein_coding\n"
        ),
        "de_limma_voom.tsv": (
            "gene_id\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\tsymbol\n"
            "G1\t5\t2.4\t4\t0.002\t0.02\t1\tSYM1\n"
            "G2\t4\t-2.1\t5\t0.0002\t0.002\t2\tSYM2\n"
            "G3\t3\t0.4\t0.5\t0.3\t0.6\t0\tSYM3\n"
        ),
        "de_limma_trend.tsv": (
            "gene_id\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\tsymbol\n"
            "G1\t5\t2.3\t3.5\t0.003\t0.03\t1\tSYM1\n"
            "G2\t4\t-2.0\t4.5\t0.0003\t0.003\t2\tSYM2\n"
            "G3\t3\t0.4\t0.5\t0.3\t0.6\t0\tSYM3\n"
        ),
        "cpm_matrix.tsv": (
            "gene_id\ts1\ts2\ts3\ts4\n"
            "G1\t10\t100\t0\t50\n"
            "G2\t5\t100\t20\t30\n"
            "G3\t1\t2\t3\t4\n"
        ),
    }


def build_de_excel_project(root: Path, overrides=None):
    import de_excel_lib  # noqa: F401  (ensure package importable)

    results = root / "results"
    samples = root / "samples.tsv"
    write_tsv(
        samples,
        ["Sample names", "Condition", "Batch"],
        [
            ["s1", "control", "B1"],
            ["s2", "treatment", "B1"],
            ["s3", "control", "B2"],
            ["s4", "treatment", "B2"],
        ],
    )
    files = de_excel_files()
    for slug, name in (("m1", "M1"), ("m2", "M2")):
        modern = results / "models" / slug / "modern"
        modern.mkdir(parents=True, exist_ok=True)
        sizes = {}
        for rel, content in files.items():
            p = modern / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(content, encoding="utf-8", newline="\n")
            sizes[rel] = p.stat().st_size
        manifest = {
            "step": "modern_de",
            "model": name,
            "slug": slug,
            "organism": "hsa",
            "files": list(files.keys()),
            "file_sizes": sizes,
            "method": "deseq2/limma",
            "features": ["deseq2", "limma_voom", "limma_trend"],
            "design_formula": "~ Condition + Batch",
            "design_formula_used": "~ Condition + Batch",
            "formula_source": "config",
            "coefficient": "Conditiontreatment",
            "limma_effect": "Condition:treatment_vs_control",
            "contrast": {
                "factor": "Condition",
                "numerator": "treatment",
                "denominator": "control",
            },
            "effect_description": "Condition: treatment vs control",
            "deseq2_output_file": "de_deseq2_apeglm.tsv",
            "deseq2_shrinkage": {
                "requested": "apeglm",
                "actual": "apeglm",
                "applied": True,
                "fallback": False,
                "coefficient_sign": 1,
            },
            "samples_used": ["s1", "s2", "s3", "s4"],
        }
        (modern / "modern_de.manifest.json").write_text(
            json.dumps(manifest, indent=2), encoding="utf-8", newline="\n"
        )
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "samples.tsv",
        "counts": {"dir": "counts", "suffix": ".txt", "table": None},
        "models": [{"name": "M1", "slug": "m1"}, {"name": "M2", "slug": "m2"}],
        "steps": {"de_excel": True},
        "de_excel": {"padj_threshold": 0.05, "lfc_threshold": 1.0, "top_n": [100, 50]},
    }
    if overrides is not None:
        cfg["model_overrides"] = overrides
    cfg_path = root / "config" / "config.yaml"
    cfg_path.parent.mkdir(parents=True, exist_ok=True)
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8", newline="\n")
    return results, samples, cfg_path, cfg


class ModelOverridesWhitelistTests(unittest.TestCase):
    def test_whitelist_matches_schema_and_excludes_protected_keys(self):
        self.assertEqual(mo.WHITELIST_VERSION, 1)
        self.assertEqual(len(mo.WHITELIST_SHA256), 64)
        self.assertEqual(set(mo.WHITELIST), schema_override_leaves())
        self.assertNotIn("samples", mo.WHITELIST)
        self.assertNotIn("results_dir", mo.WHITELIST)
        self.assertNotIn("counts.dir", mo.WHITELIST)
        self.assertNotIn("resources.de_threads", mo.WHITELIST)
        self.assertNotIn("steps.modern_de", mo.WHITELIST)
        self.assertNotIn("de_excel.gene_order_file", mo.WHITELIST)
        self.assertNotIn("de_excel.max_models", mo.WHITELIST)
        self.assertNotIn("reporting.redaction", mo.WHITELIST)
        for key in (
            "samples",
            "counts",
            "resources",
            "results_dir",
            "steps",
            "reporting",
            "models",
            "de_excel.gene_order_file",
            "de_excel.max_models",
        ):
            self.assertIn(key, mo.NON_OVERRIDABLE_REASONS)
        # Whitelisted defaults mirror the global consumers' constants.
        from de_excel_lib import constants as de_const

        self.assertEqual(mo.DEFAULT_DE_EXCEL_TOP_N, de_const.DEFAULT_TOP_N)
        self.assertEqual(mo.DEFAULT_DE_EXCEL_PADJ, de_const.DEFAULT_PADJ_THRESHOLD)
        self.assertEqual(mo.DEFAULT_DE_EXCEL_LFC, de_const.DEFAULT_LFC_THRESHOLD)
        self.assertEqual(
            mo.DEFAULT_DE_EXCEL_MAX_FORMATTED_CELLS,
            de_const.DEFAULT_MAX_FORMATTED_CELLS,
        )
        self.assertEqual(
            mo.DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_ROWS,
            de_const.DEFAULT_COMPACT_VISUALS_MAX_ROWS,
        )
        self.assertEqual(
            mo.DEFAULT_DE_EXCEL_COMPACT_VISUALS_MAX_COLUMNS,
            de_const.DEFAULT_COMPACT_VISUALS_MAX_COLUMNS,
        )
        r_text = (ROOT / "workflow" / "scripts" / "de_comparison.R").read_text(
            encoding="utf-8"
        )
        expected_r = {
            "DC_PADJ_CUTOFF_DEFAULT": mo.DEFAULT_DE_COMPARISON_PADJ,
            "DC_LFC_CUTOFF_DEFAULT": mo.DEFAULT_DE_COMPARISON_LFC,
            "DC_MAX_UPSET_INTERSECTIONS_DEFAULT": mo.DEFAULT_DE_COMPARISON_MAX_UPSET,
            "DC_CONSENSUS_ENABLED_DEFAULT": True,
            "DC_CONSENSUS_MIN_METHODS_DEFAULT": mo.DEFAULT_DE_COMPARISON_CONSENSUS_MIN_METHODS,
        }
        for name, expected in expected_r.items():
            match = re.search(rf"{name}\s*<-\s*([^\n]+)", r_text)
            self.assertIsNotNone(match, name)
            value = match.group(1).strip().rstrip("L")
            parsed = {"TRUE": True, "FALSE": False}.get(value.upper())
            if parsed is None:
                parsed = float(value) if "." in value else int(value)
            self.assertEqual(parsed, expected, name)


class ModelOverridesResolutionTests(unittest.TestCase):
    def test_two_models_differ_without_mutating_global_config(self):
        cfg = two_model_cfg()
        before = copy.deepcopy(cfg)
        res = mo.resolve_model_overrides(cfg, profile={"msigdb": True})
        self.assertTrue(res["configured"])
        self.assertEqual(res["errors"], [])
        self.assertEqual(cfg, before)
        m1 = res["models"]["m1"]
        m2 = res["models"]["m2"]
        self.assertNotEqual(
            m1["effective_config"]["de_excel"]["padj_threshold"],
            m2["effective_config"]["de_excel"]["padj_threshold"],
        )
        self.assertEqual(m1["effective_config"]["de_excel"]["padj_threshold"], 0.01)
        self.assertEqual(m2["effective_config"]["de_excel"]["padj_threshold"], 0.2)
        self.assertEqual(
            m1["effective_config"]["modern_de"]["features"], ["deseq2", "plots"]
        )
        self.assertEqual(
            m2["effective_config"]["modern_de"]["features"], ["limma_voom", "plots"]
        )
        self.assertEqual(
            m1["effective_config"]["modern_de"]["gene_sets"], ["H", "go_bp"]
        )
        # Base gene_sets remain for m2.
        self.assertEqual(m2["effective_config"]["modern_de"]["gene_sets"], ["H"])
        self.assertEqual(
            m1["effective_config"]["de_comparison"]["consensus"]["min_methods"], 3
        )
        self.assertFalse(
            m2["effective_config"]["de_comparison"]["consensus"]["enabled"]
        )
        self.assertNotEqual(m1["effective_config_sha256"], m2["effective_config_sha256"])
        self.assertEqual(m1["base_config_sha256"], m2["base_config_sha256"])
        self.assertEqual(m1["diff"]["de_excel.padj_threshold"]["base"], 0.05)
        self.assertEqual(m1["diff"]["de_excel.padj_threshold"]["effective"], 0.01)
        self.assertIn("de_excel.padj_threshold", m1["applied_overrides"])
        self.assertIn("de_excel.padj_threshold", m2["changed_keys"])
        self.assertNotIn("de_excel.max_genes", m2["changed_keys"])
        self.assertNotIn("de_excel.max_genes", m2["applied_overrides"])
        # Helpers also return copies without mutating config.
        sec1 = mo.effective_model_section(cfg, "m1", "de_excel", resolution=res)
        sec2 = mo.effective_model_section(cfg, "m2", "de_excel", resolution=res)
        self.assertEqual(sec1["padj_threshold"], 0.01)
        self.assertEqual(sec2["padj_threshold"], 0.2)
        sec1["padj_threshold"] = 99.0
        self.assertEqual(cfg, before)
        settings1 = mo.effective_modern_de_settings(
            cfg, "m1", profile={"msigdb": True}, resolution=res
        )
        settings2 = mo.effective_modern_de_settings(
            cfg, "m2", profile={"msigdb": True}, resolution=res
        )
        self.assertEqual(settings1["features"], ["deseq2", "plots"])
        self.assertEqual(settings2["features"], ["limma_voom", "plots"])
        self.assertEqual(cfg, before)

    def test_precedence_base_profile_then_model_override(self):
        human = resolve_organism_profile(base_cfg(), ROOT)
        arab = resolve_organism_profile(base_cfg(species="arabidopsis", organism="arabidopsis"), ROOT)
        cfg = base_cfg(
            species="arabidopsis",
            organism="arabidopsis",
            modern_de={"features": ["deseq2"], "gene_sets": ["H"]},
            de_excel={"padj_threshold": 0.1},
            model_overrides={
                "m1": {"modern_de": {"gene_sets": ["go_bp"]}},
                "m2": {},
            },
        )
        res = mo.resolve_model_overrides(cfg, profile=arab)
        expected_base_gs = resolve_modern_gene_sets(cfg, arab)
        # For non-msigdb profiles, resolve_modern_gene_sets replaces the
        # legacy `H` default with the profile collections; the resolver keeps
        # exactly the same base/profile-derived default.
        expected_profile_default = resolve_modern_gene_sets({"modern_de": {}}, arab)
        self.assertIn("go_bp", expected_profile_default)
        self.assertEqual(expected_base_gs, expected_profile_default)
        self.assertEqual(
            res["models"]["m2"]["effective_config"]["modern_de"]["gene_sets"],
            expected_base_gs,
        )
        self.assertEqual(
            res["models"]["m1"]["effective_config"]["modern_de"]["gene_sets"],
            ["go_bp"],
        )
        # Profile default (no base gene_sets) then override.
        cfg2 = base_cfg(
            species="arabidopsis",
            organism="arabidopsis",
            model_overrides={"m1": {"modern_de": {"gene_sets": ["go_cc"]}}},
        )
        res2 = mo.resolve_model_overrides(cfg2, profile=arab)
        self.assertEqual(
            res2["models"]["m2"]["effective_config"]["modern_de"]["gene_sets"],
            expected_profile_default,
        )
        self.assertEqual(
            res2["models"]["m1"]["effective_config"]["modern_de"]["gene_sets"],
            ["go_cc"],
        )
        # Default (no base config) -> default 0.05 -> override 0.01.
        cfg3 = base_cfg(
            model_overrides={"m1": {"de_excel": {"padj_threshold": 0.01}}}
        )
        res3 = mo.resolve_model_overrides(cfg3, profile=human)
        self.assertEqual(
            res3["models"]["m1"]["diff"]["de_excel.padj_threshold"]["base"], 0.05
        )
        self.assertEqual(
            res3["models"]["m1"]["effective_config"]["de_excel"]["padj_threshold"], 0.01
        )
        self.assertEqual(
            res3["models"]["m2"]["effective_config"]["de_excel"]["padj_threshold"], 0.05
        )
        plan = build_analysis_plan(cfg, ROOT)
        self.assertEqual(plan["inputs"]["modern_de"]["gene_sets"], expected_profile_default)
        self.assertEqual(
            plan["model_overrides"]["models"]["m1"]["effective_config"]["modern_de"][
                "gene_sets"
            ],
            ["go_bp"],
        )
        self.assertEqual(
            plan["model_overrides"]["models"]["m2"]["effective_config"]["modern_de"][
                "gene_sets"
            ],
            expected_base_gs,
        )
        self.assertNotIn("model_overrides", plan["inputs"]["modern_de"])

    def test_canonical_hash_and_diff_determinism(self):
        cfg_a = two_model_cfg()
        res_a = mo.resolve_model_overrides(cfg_a, profile={"msigdb": True})
        res_b = mo.resolve_model_overrides(copy.deepcopy(cfg_a), profile={"msigdb": True})
        self.assertEqual(res_a, res_b)
        # Reordered override mapping keys produce identical hashes.
        cfg_reordered = copy.deepcopy(cfg_a)
        cfg_reordered["model_overrides"] = {
            "m2": {
                "de_excel": {"top_n": [500], "lfc_threshold": 2.0, "padj_threshold": 0.2},
                "de_comparison": {"consensus": {"enabled": False}},
                "modern_de": {"features": ["plots", "limma_voom"]},
            },
            "m1": {
                "de_excel": {
                    "compact_visuals": True,
                    "max_genes": 10,
                    "top_n": [25],
                    "lfc_threshold": 0.5,
                    "padj_threshold": 0.01,
                },
                "modern_de": {"gene_sets": "H,go_bp", "features": ["plots", "deseq2"]},
                "de_comparison": {
                    "consensus": {"padj_cutoff": 0.02, "min_methods": 3, "enabled": True},
                    "max_upset_intersections": 10,
                    "lfc_cutoff": 0.5,
                    "padj_cutoff": 0.01,
                },
            },
        }
        res_reordered = mo.resolve_model_overrides(cfg_reordered, profile={"msigdb": True})
        self.assertEqual(
            res_a["models"]["m1"]["effective_config_sha256"],
            res_reordered["models"]["m1"]["effective_config_sha256"],
        )
        self.assertEqual(
            res_a["models"]["m1"]["provenance_sha256"],
            res_reordered["models"]["m1"]["provenance_sha256"],
        )
        # Reordering the model list does not change per-model hashes.
        cfg_models_reordered = copy.deepcopy(cfg_a)
        cfg_models_reordered["models"] = list(reversed(cfg_models_reordered["models"]))
        res_models = mo.resolve_model_overrides(cfg_models_reordered, profile={"msigdb": True})
        self.assertEqual(
            res_a["models"]["m1"]["effective_config_sha256"],
            res_models["models"]["m1"]["effective_config_sha256"],
        )
        # Changing an override changes effective/provenance hashes.
        cfg_changed = copy.deepcopy(cfg_a)
        cfg_changed["model_overrides"]["m1"]["de_excel"]["padj_threshold"] = 0.001
        res_changed = mo.resolve_model_overrides(cfg_changed, profile={"msigdb": True})
        self.assertNotEqual(
            res_a["models"]["m1"]["effective_config_sha256"],
            res_changed["models"]["m1"]["effective_config_sha256"],
        )
        self.assertNotEqual(
            res_a["models"]["m1"]["provenance_sha256"],
            res_changed["models"]["m1"]["provenance_sha256"],
        )
        self.assertEqual(
            res_a["models"]["m2"]["effective_config_sha256"],
            res_changed["models"]["m2"]["effective_config_sha256"],
        )
        # Base change changes base hash; an overridden leaf shadows the base
        # change for that model (provenance hash changes, effective values do
        # not), while a non-overridden base leaf changes effective config.
        cfg_base_changed = copy.deepcopy(cfg_a)
        cfg_base_changed["de_excel"]["padj_threshold"] = 0.02
        res_base_changed = mo.resolve_model_overrides(
            cfg_base_changed, profile={"msigdb": True}
        )
        self.assertNotEqual(
            res_a["models"]["m2"]["base_config_sha256"],
            res_base_changed["models"]["m2"]["base_config_sha256"],
        )
        self.assertEqual(
            res_a["models"]["m2"]["effective_config_sha256"],
            res_base_changed["models"]["m2"]["effective_config_sha256"],
        )
        cfg_base_changed2 = copy.deepcopy(cfg_a)
        cfg_base_changed2["de_comparison"]["lfc_cutoff"] = 2.0
        res_base_changed2 = mo.resolve_model_overrides(
            cfg_base_changed2, profile={"msigdb": True}
        )
        self.assertNotEqual(
            res_a["models"]["m2"]["effective_config_sha256"],
            res_base_changed2["models"]["m2"]["effective_config_sha256"],
        )
        # An override equal to the base value keeps the effective hash (same
        # effective values as not declaring it) but is still recorded as an
        # applied override with a distinct override/provenance hash.
        cfg_equal = copy.deepcopy(cfg_a)
        del cfg_equal["model_overrides"]["m2"]["de_excel"]["padj_threshold"]
        res_equal = mo.resolve_model_overrides(cfg_equal, profile={"msigdb": True})
        cfg_same = copy.deepcopy(cfg_equal)
        cfg_same["model_overrides"]["m2"]["de_excel"]["padj_threshold"] = 0.05
        res_same = mo.resolve_model_overrides(cfg_same, profile={"msigdb": True})
        m2 = res_same["models"]["m2"]
        self.assertEqual(
            m2["effective_config_sha256"],
            res_equal["models"]["m2"]["effective_config_sha256"],
        )
        self.assertNotEqual(
            m2["effective_config_sha256"],
            res_a["models"]["m2"]["effective_config_sha256"],
        )
        self.assertNotIn("de_excel.padj_threshold", m2["diff"])
        self.assertIn("de_excel.padj_threshold", m2["applied_overrides"])
        self.assertIsNotNone(m2["override_sha256"])
        self.assertNotEqual(
            m2["provenance_sha256"], res_equal["models"]["m2"]["provenance_sha256"]
        )
        self.assertNotIn("de_excel.padj_threshold", m2["changed_keys"])


class ModelOverridesValidationTests(unittest.TestCase):
    def _errors(self, overrides):
        cfg = base_cfg(model_overrides=overrides)
        _, errors, warnings, _configured = mo.validate_model_overrides(cfg)
        return errors, warnings

    def test_unknown_model_and_keys_rejected(self):
        cases = [
            ("not_mapping", ["m1"], "must be a mapping"),
            ("unknown_model", {"nope": {}}, "unknown model slug"),
            ("model_name_instead_of_slug", {"M1": {}}, "must be model slugs"),
            ("model_value_not_mapping", {"m1": "fast"}, "must be a mapping"),
            ("unknown_section", {"m1": {"de_excel": {}, "bogus": {}}}, "unknown override section"),
            (
                "unknown_nested_key",
                {"m1": {"de_excel": {"bogus": 1}}},
                "not in the model_overrides whitelist",
            ),
            (
                "unknown_nested_consensus_key",
                {"m1": {"de_comparison": {"consensus": {"bogus": 1}}}},
                "not in the model_overrides whitelist",
            ),
            (
                "consensus_not_mapping",
                {"m1": {"de_comparison": {"consensus": "yes"}}},
                "must be a mapping with whitelisted key",
            ),
        ]
        for label, overrides, needle in cases:
            with self.subTest(case=label):
                errors, _warnings = self._errors(overrides)
                self.assertTrue(errors, label)
                self.assertIn(needle, " ".join(errors), errors)

    def test_global_and_protected_keys_rejected(self):
        protected = [
            "samples",
            "counts",
            "resources",
            "results_dir",
            "log_dir",
            "steps",
            "models",
            "species",
            "organism",
            "reporting",
            "dashboard",
            "cross_model",
            "merged_models",
            "run_manifest",
            "preset",
            "formula",
            "contrast",
            "reference_levels",
            "de_excel.gene_order_file",
            "de_excel.group_column",
            "de_excel.include_genes",
            "de_excel.exclude_genes",
            "de_excel.max_models",
        ]
        for key in protected:
            with self.subTest(key=key):
                if "." in key:
                    section, leaf = key.split(".", 1)
                    overrides = {"m1": {section: {leaf: "x"}}}
                else:
                    overrides = {"m1": {key: "x"}}
                errors, _warnings = self._errors(overrides)
                self.assertTrue(errors, key)
                joined = " ".join(errors)
                self.assertIn("intentionally not overridable", joined)
                self.assertIn(key, joined)

    def test_type_range_and_list_validation(self):
        cases = [
            ("features_string", {"modern_de": {"features": "deseq2"}}, "must be a list"),
            ("features_empty", {"modern_de": {"features": []}}, "at least one feature"),
            (
                "features_unknown",
                {"modern_de": {"features": ["not_a_feature"]}},
                "unknown feature",
            ),
            (
                "features_duplicate",
                {"modern_de": {"features": ["deseq2", "deseq2"]}},
                "duplicate feature",
            ),
            ("gene_sets_empty_list", {"modern_de": {"gene_sets": []}}, "non-empty"),
            ("gene_sets_empty_str", {"modern_de": {"gene_sets": " "}}, "non-empty"),
            (
                "gene_sets_dup",
                {"modern_de": {"gene_sets": ["H", "H"]}},
                "non-empty",
            ),
            ("top_n_type", {"de_excel": {"top_n": "5000"}}, "list of positive integers"),
            ("top_n_empty", {"de_excel": {"top_n": []}}, "non-empty list"),
            ("top_n_zero", {"de_excel": {"top_n": [0]}}, "positive integers"),
            ("top_n_dup", {"de_excel": {"top_n": [10, 10]}}, "duplicate value"),
            ("padj_type", {"de_excel": {"padj_threshold": "0.05"}}, "finite number"),
            ("padj_high", {"de_excel": {"padj_threshold": 1.5}}, "<= 1"),
            ("padj_bool", {"de_excel": {"padj_threshold": True}}, "finite number"),
            ("lfc_negative", {"de_excel": {"lfc_threshold": -0.1}}, ">= 0"),
            ("max_genes_zero", {"de_excel": {"max_genes": 0}}, ">= 1"),
            ("max_genes_float", {"de_excel": {"max_genes": 1.5}}, "integer or null"),
            ("max_cells_neg", {"de_excel": {"max_formatted_cells": -1}}, ">= 0"),
            ("compact_type", {"de_excel": {"compact_visuals": "yes"}}, "boolean"),
            (
                "compact_rows_neg",
                {"de_excel": {"compact_visuals_max_rows": -1}},
                ">= 0",
            ),
            ("dc_padj_zero", {"de_comparison": {"padj_cutoff": 0}}, "> 0"),
            ("dc_padj_high", {"de_comparison": {"padj_cutoff": 2}}, "<= 1"),
            ("dc_lfc_zero", {"de_comparison": {"lfc_cutoff": 0}}, "> 0"),
            (
                "dc_upset_zero",
                {"de_comparison": {"max_upset_intersections": 0}},
                ">= 1",
            ),
            (
                "dc_consensus_enabled_type",
                {"de_comparison": {"consensus": {"enabled": "yes"}}},
                "boolean",
            ),
            (
                "dc_consensus_min_zero",
                {"de_comparison": {"consensus": {"min_methods": 0}}},
                ">= 1",
            ),
            (
                "dc_consensus_padj_zero",
                {"de_comparison": {"consensus": {"padj_cutoff": 0}}},
                "> 0",
            ),
            (
                "dc_consensus_lfc_zero",
                {"de_comparison": {"consensus": {"lfc_cutoff": 0}}},
                "> 0",
            ),
        ]
        for label, model_map, needle in cases:
            with self.subTest(case=label):
                errors, _warnings = self._errors({"m1": model_map})
                self.assertTrue(errors, label)
                joined = " ".join(errors)
                self.assertIn("model_overrides.m1.", joined)
                self.assertIn(needle, joined)

    def test_warnings_for_conflicts_and_ranges(self):
        errors, warnings = self._errors(
            {
                "m1": {
                    "de_comparison": {
                        "consensus": {"enabled": False, "padj_cutoff": 0.01}
                    },
                    "de_excel": {"max_genes": 10, "top_n": [5, 100], "padj_threshold": 0.0},
                }
            }
        )
        self.assertEqual(errors, [])
        codes = {w["code"] for w in warnings}
        self.assertIn("consensus_disabled_threshold_override", codes)
        self.assertIn("top_n_capped_by_max_genes", codes)
        self.assertIn("padj_threshold_zero", codes)
        for warning in warnings:
            self.assertEqual(warning["component"], "model_overrides")
            self.assertEqual(warning["model"], "m1")
        _errors2, warnings2 = self._errors({"m1": {}})
        self.assertIn("empty_model_override", {w["code"] for w in warnings2})

    def test_workflow_config_validation_integration(self):
        base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        cfg = copy.deepcopy(base)
        first_slug = cfg["models"][0]["slug"]
        second_slug = cfg["models"][1]["slug"]
        cfg["model_overrides"] = {
            first_slug: {
                "modern_de": {"features": ["deseq2", "plots"]},
                "de_excel": {"padj_threshold": 0.01, "top_n": [50]},
                "de_comparison": {"consensus": {"enabled": False, "min_methods": 3}},
            },
            second_slug: {"de_excel": {"lfc_threshold": 0.5}},
        }
        report = validate_workflow_config(copy.deepcopy(cfg), ROOT)
        check = next(
            c for c in report["checks"] if c["name"] == "model_overrides_config"
        )
        self.assertEqual(check["status"], "passed")
        self.assertIn(first_slug, check["detail"])
        self.assertIn(
            "consensus_disabled_threshold_override",
            {w.get("code") for w in report["warnings"]},
        )
        # Invalid overrides fail with actionable messages (pre-schema path).
        bad = copy.deepcopy(base)
        bad["model_overrides"] = {first_slug: {"samples": "other.tsv"}}
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(bad, ROOT)
        self.assertIn("intentionally not overridable", str(ctx.exception))
        self.assertIn("samples", str(ctx.exception))
        bad2 = copy.deepcopy(base)
        bad2["model_overrides"] = {first_slug: {"de_excel": {"padj_threshold": 2}}}
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(bad2, ROOT)
        self.assertIn("de_excel.padj_threshold", str(ctx.exception))
        bad3 = copy.deepcopy(base)
        bad3["model_overrides"] = {"nope": {}}
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(bad3, ROOT)
        self.assertIn("unknown model slug", str(ctx.exception))
        # Explicit empty/null mapping is valid and a no-op.
        for empty in ({}, None):
            cfg_empty = copy.deepcopy(base)
            cfg_empty["model_overrides"] = empty
            rep = validate_workflow_config(cfg_empty, ROOT)
            check = next(
                c for c in rep["checks"] if c["name"] == "model_overrides_config"
            )
            self.assertIn("empty/null", check["detail"])


class ModelOverridesDefaultAndProvenanceTests(unittest.TestCase):
    def test_default_and_empty_overrides_leave_plan_and_params_unchanged(self):
        cfg = base_cfg()
        plan = build_analysis_plan(cfg, ROOT)
        validate_analysis_plan(plan)
        self.assertNotIn("model_overrides", plan)
        self.assertNotIn("model_overrides", plan_report_summary(plan, slug="m1"))
        self.assertNotIn("model_overrides", plan_report_summary(plan))
        for empty in (None, {}):
            cfg_empty = base_cfg(model_overrides=empty)
            res = mo.resolve_model_overrides(cfg_empty, profile={"msigdb": True})
            self.assertFalse(res["configured"])
            self.assertIsNone(mo.resolution_summary(res))
            self.assertIsNone(mo.model_metadata(res, "m1"))
            plan_empty = build_analysis_plan(cfg_empty, ROOT)
            self.assertNotIn("model_overrides", plan_empty)
            self.assertEqual(plan_empty, plan)

    def test_plan_report_params_and_cli_expose_provenance(self):
        cfg = two_model_cfg()
        plan = build_analysis_plan(cfg, ROOT)
        validate_analysis_plan(plan)
        self.assertIn("model_overrides", plan)
        self.assertEqual(plan["model_overrides"]["whitelist_version"], 1)
        self.assertEqual(set(plan["model_overrides"]["whitelist"]), set(mo.WHITELIST))
        models = plan["model_overrides"]["models"]
        self.assertIn("m1", models)
        self.assertIn("m2", models)
        self.assertNotEqual(
            models["m1"]["effective_config_sha256"],
            models["m2"]["effective_config_sha256"],
        )
        self.assertEqual(models["m1"]["applied_overrides"]["de_excel.top_n"], [25])
        self.assertEqual(
            models["m1"]["effective_config"]["modern_de"]["features"],
            ["deseq2", "plots"],
        )
        model_summary = plan_report_summary(plan, slug="m1")
        self.assertIn("model_overrides", model_summary)
        self.assertEqual(model_summary["model_overrides"]["model"], "m1")
        summary = plan_report_summary(plan)
        self.assertEqual(set(summary["model_overrides"]["models"]), {"m1", "m2"})
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            model_params = tmp / "model_report_params.json"
            write_model_report_params(
                model_params,
                root=".",
                results_dir="results",
                slug="m1",
                model="M1",
                organism="human (hsa)",
                manifests={"modern": "results/models/m1/modern/modern_de.manifest.json"},
                analysis_plan=model_summary,
                model_overrides=model_summary["model_overrides"],
            )
            loaded = load_report_params(model_params, kind="model")
            self.assertEqual(loaded["model_overrides"]["model"], "m1")
            self.assertEqual(
                loaded["model_overrides"]["effective_config_sha256"],
                models["m1"]["effective_config_sha256"],
            )
            summary_params = tmp / "summary_report_params.json"
            write_summary_report_params(
                summary_params,
                root=".",
                results_dir="results",
                models=cfg["models"],
                manifests={
                    "m1": {
                        "modern": "results/models/m1/modern/modern_de.manifest.json"
                    },
                    "m2": {
                        "modern": "results/models/m2/modern/modern_de.manifest.json"
                    },
                },
                analysis_plan=summary,
                model_overrides=summary["model_overrides"],
            )
            loaded_summary = load_report_params(summary_params, kind="summary")
            self.assertEqual(
                set(loaded_summary["model_overrides"]["models"]), {"m1", "m2"}
            )
            # Invalid provenance payloads are rejected.
            base_model = loaded
            bad_hashes = [
                {**base_model, "model_overrides": {**base_model["model_overrides"],
                 "effective_config_sha256": "not-a-sha"}},
                {**base_model, "model_overrides": {**base_model["model_overrides"],
                 "applied_overrides": {"samples": "x"}}},
                {**base_model, "model_overrides": {**base_model["model_overrides"],
                 "whitelist_version": 2}},
                {**base_model, "model_overrides": {**base_model["model_overrides"],
                 "bogus": 1}},
            ]
            for case in bad_hashes:
                with self.subTest(case=case):
                    with self.assertRaises(ValueError):
                        validate_model_params(case)
            base_summary = loaded_summary
            with self.assertRaises(ValueError):
                validate_summary_params(
                    {**base_summary, "model_overrides": {"whitelist_version": 1}}
                )
            with self.assertRaises(ValueError):
                validate_summary_params(
                    {
                        **base_summary,
                        "model_overrides": {
                            "whitelist_version": 1,
                            "models": {"m1": {"model": "m2"}},
                        },
                    }
                )
            # CLI plan output exposes effective-config provenance.
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
            proc = subprocess.run(
                [
                    sys.executable,
                    str(RTRANS_PY),
                    "plan",
                    "--root",
                    str(ROOT),
                    "--config",
                    str(cfg_path),
                    "--stdout",
                ],
                capture_output=True,
                text=True,
                encoding="utf-8",
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            cli_plan = json.loads(proc.stdout)
            self.assertEqual(
                cli_plan["model_overrides"]["models"]["m1"]["applied_overrides"],
                plan["model_overrides"]["models"]["m1"]["applied_overrides"],
            )
            self.assertNotIn("Wrote", proc.stdout)

    def test_run_manifest_provenance_and_rerun_invalidation(self):
        import shutil

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            project = tmp / "project"
            (project / "config").mkdir(parents=True)
            (project / "workflow" / "envs").mkdir(parents=True)
            shutil.copy(
                ROOT / "workflow" / "organisms.yaml",
                project / "workflow" / "organisms.yaml",
            )
            (project / "workflow" / "envs" / "rtrans.yaml").write_text(
                "name: demo\nchannels:\n  - conda-forge\n"
                "dependencies:\n  - python=3.12\n  - r-base=4.5\n",
                encoding="utf-8",
            )
            write_tsv(
                project / "samples.tsv",
                ["Sample names", "Condition"],
                [["s1", "control"], ["s2", "treatment"]],
            )
            (project / "counts").mkdir()
            (project / "counts" / "s1.txt").write_text(
                "gene_id\tcount\ng1\t10\n", encoding="utf-8"
            )
            (project / "counts" / "s2.txt").write_text(
                "gene_id\tcount\ng1\t12\n", encoding="utf-8"
            )
            base = {
                "species": "human",
                "organism": "human",
                "results_dir": "results",
                "samples": "samples.tsv",
                "counts": {"dir": "counts", "suffix": ".txt", "table": None},
                "models": [{"name": "M1", "slug": "m1"}, {"name": "M2", "slug": "m2"}],
                "steps": {"run_manifest": True},
            }
            cfg_path = project / "config" / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(base), encoding="utf-8")
            plan_default = build_analysis_plan(base, project)
            manifest_default = write_run_manifest(
                project,
                config=base,
                results_dir=project / "results_default",
                plan=plan_default,
                config_files=[cfg_path],
                mode="new",
                options={"collect_r_packages": False},
            )["manifest"]
            validate_run_manifest(manifest_default)
            self.assertNotIn("model_overrides", manifest_default)
            self.assertNotIn("model_overrides", manifest_default["analysis_plan"])

            cfg = copy.deepcopy(base)
            cfg["model_overrides"] = {
                "m1": {
                    "modern_de": {"features": ["deseq2", "plots"]},
                    "de_excel": {"padj_threshold": 0.01},
                },
                "m2": {"de_excel": {"padj_threshold": 0.2}},
            }
            cfg_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
            plan = build_analysis_plan(cfg, project)
            res1 = write_run_manifest(
                project,
                config=cfg,
                results_dir=project / "results_a",
                plan=plan,
                config_files=[cfg_path],
                mode="new",
                options={"collect_r_packages": False},
            )["manifest"]
            validate_run_manifest(res1)
            self.assertIn("model_overrides", res1)
            self.assertEqual(
                res1["model_overrides"]["models"]["m1"]["applied_overrides"],
                plan["model_overrides"]["models"]["m1"]["applied_overrides"],
            )
            self.assertEqual(
                res1["analysis_plan"]["model_overrides"],
                plan["model_overrides"],
            )
            self.assertNotEqual(
                res1["experiment_fingerprint"], manifest_default["experiment_fingerprint"]
            )
            cfg2 = copy.deepcopy(cfg)
            cfg2["model_overrides"]["m1"]["de_excel"]["padj_threshold"] = 0.02
            cfg_path.write_text(yaml.safe_dump(cfg2), encoding="utf-8")
            plan2 = build_analysis_plan(cfg2, project)
            res2 = write_run_manifest(
                project,
                config=cfg2,
                results_dir=project / "results_b",
                plan=plan2,
                config_files=[cfg_path],
                mode="new",
                options={"collect_r_packages": False},
            )["manifest"]
            validate_run_manifest(res2)
            self.assertNotEqual(
                res1["experiment_fingerprint"], res2["experiment_fingerprint"]
            )
            self.assertNotEqual(
                res1["analysis_plan"]["sha256"], res2["analysis_plan"]["sha256"]
            )
            self.assertNotEqual(
                res1["model_overrides"]["models"]["m1"]["effective_config_sha256"],
                res2["model_overrides"]["models"]["m1"]["effective_config_sha256"],
            )
            self.assertEqual(
                res1["model_overrides"]["models"]["m2"]["effective_config_sha256"],
                res2["model_overrides"]["models"]["m2"]["effective_config_sha256"],
            )
            # validate_run_manifest rejects malformed model_overrides blocks.
            bad = copy.deepcopy(res1)
            bad["model_overrides"]["models"]["m1"]["effective_config_sha256"] = "x"
            with self.assertRaises(ValueError):
                validate_run_manifest(bad)
            bad2 = copy.deepcopy(res1)
            bad2["model_overrides"]["whitelist_version"] = True
            with self.assertRaises(ValueError):
                validate_run_manifest(bad2)


class ModelOverridesConsumerTests(unittest.TestCase):
    def test_de_excel_per_model_and_joint_consume_effective_options(self):
        from de_excel import run_joint_step, run_model_step

        overrides = {
            "m1": {
                "de_excel": {
                    "padj_threshold": 0.05,
                    "lfc_threshold": 0.5,
                    "top_n": [2],
                },
                "modern_de": {"features": ["deseq2", "plots"]},
            },
            "m2": {
                "de_excel": {
                    "padj_threshold": 0.001,
                    "lfc_threshold": 1.5,
                    "top_n": [1],
                },
                "modern_de": {"features": ["limma_voom", "plots"]},
            },
        }
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results, samples, cfg_path, cfg_before = build_de_excel_project(
                root, overrides=overrides
            )
            cfg_text_before = cfg_path.read_text(encoding="utf-8")
            res_m1 = run_model_step(
                root=root,
                results_dir=results,
                config_path=cfg_path,
                samples_path=samples,
                slug="m1",
                model="M1",
                organism="hsa",
            )
            res_m2 = run_model_step(
                root=root,
                results_dir=results,
                config_path=cfg_path,
                samples_path=samples,
                slug="m2",
                model="M2",
                organism="hsa",
            )
            m1 = res_m1["manifest"]
            m2 = res_m2["manifest"]
            self.assertEqual(m1["thresholds"]["padj_threshold"], 0.05)
            self.assertEqual(m1["thresholds"]["lfc_threshold"], 0.5)
            self.assertEqual(m2["thresholds"]["padj_threshold"], 0.001)
            self.assertEqual(m2["thresholds"]["lfc_threshold"], 1.5)
            self.assertEqual(m1["options"]["top_n"], [2])
            self.assertEqual(m2["options"]["top_n"], [1])
            self.assertEqual(
                m1["model_overrides"]["effective_config"]["de_excel"]["padj_threshold"],
                0.05,
            )
            self.assertEqual(
                m2["model_overrides"]["effective_config"]["de_excel"]["lfc_threshold"],
                1.5,
            )
            self.assertNotEqual(
                m1["model_overrides"]["effective_config_sha256"],
                m2["model_overrides"]["effective_config_sha256"],
            )
            self.assertEqual(
                m1["model_overrides"]["applied_overrides"]["de_excel.top_n"], [2]
            )
            # Workbook Summary sheet records the effective per-model thresholds.
            import openpyxl

            wb = openpyxl.load_workbook(res_m1["workbook_path"], read_only=True)
            ws = wb["Summary"]
            rows = [list(r) for r in ws.iter_rows(values_only=True)]
            wb.close()
            threshold_map = {
                (r[0], r[1]): r[2]
                for r in rows
                if len(r) >= 3 and r[0] in ("thresholds", "options")
            }
            self.assertEqual(
                str(threshold_map[("thresholds", "padj_threshold")]), "0.05"
            )
            self.assertEqual(
                str(threshold_map[("thresholds", "lfc_threshold")]), "0.5"
            )
            self.assertEqual(str(threshold_map[("options", "top_n")]), "[2]")
            # Joint workbook consumes per-model effective options and records
            # provenance without mutating the config file/dict parsed from it.
            joint = run_joint_step(
                root=root,
                results_dir=results,
                config_path=cfg_path,
                samples_path=samples,
                models=cfg_before["models"],
                organism="hsa",
            )
            jm = joint["manifest"]
            self.assertEqual(jm["scope"], "joint")
            self.assertIn("model_overrides", jm)
            self.assertEqual(
                jm["effective_model_options"]["m1"]["padj_threshold"], 0.05
            )
            self.assertEqual(
                jm["effective_model_options"]["m2"]["padj_threshold"], 0.001
            )
            self.assertIn(
                "model_overrides_applied",
                {w.get("code") for w in jm["warnings"]},
            )
            # Joint ranking/significance uses each model's effective thresholds.
            wb_j = openpyxl.load_workbook(joint["workbook_path"], read_only=True)
            ws_models = wb_j["Models"]
            model_rows = [list(r) for r in ws_models.iter_rows(values_only=True)]
            wb_j.close()
            headers = model_rows[0]
            slug_i = headers.index("slug")
            n_sig_i = headers.index("n_significant")
            n_sig_by_slug = {
                r[slug_i]: r[n_sig_i]
                for r in model_rows[1:]
                if r[slug_i] in ("m1", "m2")
            }
            self.assertEqual(int(n_sig_by_slug["m1"]), 2)
            self.assertEqual(int(n_sig_by_slug["m2"]), 0)
            self.assertEqual(cfg_path.read_text(encoding="utf-8"), cfg_text_before)
            # Per-model manifests are written (paths include model_overrides).
            self.assertTrue(
                (results / "models" / "m1" / "de_excel" / "de_excel.manifest.json").exists()
            )
            self.assertTrue(
                (results / "models" / "m2" / "de_excel" / "de_excel.manifest.json").exists()
            )
            # Default config without overrides keeps manifests free of the
            # model_overrides field.
            with tempfile.TemporaryDirectory() as td2:
                root2 = Path(td2)
                results2, samples2, cfg_path2, _cfg2 = build_de_excel_project(root2)
                res_default = run_model_step(
                    root=root2,
                    results_dir=results2,
                    config_path=cfg_path2,
                    samples_path=samples2,
                    slug="m1",
                    model="M1",
                    organism="hsa",
                )
                self.assertNotIn("model_overrides", res_default["manifest"])

    def test_rule_and_script_wiring(self):
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        modern = (ROOT / "workflow" / "rules" / "modern_de.smk").read_text(
            encoding="utf-8"
        )
        de_comp = (ROOT / "workflow" / "rules" / "de_comparison.smk").read_text(
            encoding="utf-8"
        )
        de_excel = (ROOT / "workflow" / "rules" / "de_excel.smk").read_text(
            encoding="utf-8"
        )
        reports = (ROOT / "workflow" / "rules" / "reports.smk").read_text(
            encoding="utf-8"
        )
        for needle in (
            "def model_overrides_manifest_b64(slug):",
            "def model_overrides_joint_b64():",
            "def model_overrides_report_metadata(slug):",
            "def model_overrides_report_summary():",
            "def de_comparison_model_config_b64(slug):",
            "def de_excel_model_config_b64(slug):",
            "def modern_de_features(slug=None):",
            "def modern_gene_sets(slug=None):",
            "MODEL_OVERRIDES = _resolve_model_overrides(",
            "model_overrides.py",
        ):
            self.assertIn(needle, common, needle)
        self.assertIn("modern_de_features(wildcards.model)", modern)
        self.assertIn("modern_gene_sets(wildcards.model)", modern)
        self.assertIn("model_overrides_manifest_b64(wildcards.model)", modern)
        self.assertIn("--model-overrides-b64", modern)
        self.assertIn("de_comparison_model_config_b64(wildcards.model)", de_comp)
        self.assertIn("--model-overrides-b64", de_comp)
        self.assertIn("de_excel_model_config_b64(wildcards.model)", de_excel)
        self.assertIn("model_overrides_manifest_b64(wildcards.model)", de_excel)
        self.assertIn("model_overrides_joint_b64()", de_excel)
        self.assertIn("model_overrides_report_metadata(wildcards.model)", reports)
        self.assertIn("model_overrides_report_summary()", reports)
        self.assertIn("model_overrides.py", reports)
        rule_de_excel = (
            ROOT / "workflow" / "scripts" / "rule_de_excel.py"
        ).read_text(encoding="utf-8")
        self.assertIn("model_overrides_b64", rule_de_excel)
        self.assertIn("model_overrides=_model_overrides", rule_de_excel)
        r_shared = (
            ROOT / "workflow" / "scripts" / "modern_de_shared.R"
        ).read_text(encoding="utf-8")
        self.assertIn("model-overrides-b64", r_shared)
        self.assertIn("model_overrides = model_overrides_meta", r_shared)
        r_modern_manifest = (
            ROOT / "workflow" / "scripts" / "modern_de_manifest_impl.R"
        ).read_text(encoding="utf-8")
        self.assertIn("model_overrides_extra", r_modern_manifest)
        r_de_comp = (
            ROOT / "workflow" / "scripts" / "step_de_comparison.R"
        ).read_text(encoding="utf-8")
        self.assertIn("model-overrides-b64", r_de_comp)
        self.assertIn("model_overrides_extra", r_de_comp)
        rule_report = (
            ROOT / "workflow" / "scripts" / "rule_report_params.py"
        ).read_text(encoding="utf-8")
        self.assertIn("model_overrides", rule_report)
        rule_summary = (
            ROOT / "workflow" / "scripts" / "rule_summary_report_params.py"
        ).read_text(encoding="utf-8")
        self.assertIn("model_overrides", rule_summary)


if __name__ == "__main__":
    unittest.main()
