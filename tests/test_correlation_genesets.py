import copy
import sys
import unittest

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan, resolve_modern_features  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402
from step_registry import (  # noqa: E402
    MODERN_FEATURES,
    MODERN_FEATURES_DEFAULT,
    MODERN_OPT_IN_FEATURES,
)

OPT_IN = ("camera", "fry", "roast", "kegga", "goana")
LEGACY_DEFAULT = (
    "deseq2",
    "limma_voom",
    "limma_trend",
    "fgsea",
    "gsva",
    "ssgsea",
    "plots",
)
CONFIG_DEFAULT = (
    "deseq2",
    "limma_voom",
    "limma_trend",
    "fgsea",
    "ssgsea",
    "gsva",
    "plots",
)


class CorrelationGeneSetRegistryTests(unittest.TestCase):
    def test_feature_registry_marks_new_features_opt_in(self):
        for feat in OPT_IN:
            self.assertIn(feat, MODERN_FEATURES)
            self.assertIn(feat, MODERN_OPT_IN_FEATURES)
        self.assertEqual(tuple(MODERN_FEATURES_DEFAULT), LEGACY_DEFAULT)
        self.assertEqual(resolve_modern_features({}), list(LEGACY_DEFAULT))
        self.assertEqual(
            resolve_modern_features(
                {"modern_de": {"features": ["goana", "camera", "deseq2", "plots"]}}
            ),
            ["deseq2", "camera", "goana", "plots"],
        )

    def test_default_config_feature_list_is_unchanged(self):
        cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        features = cfg["modern_de"]["features"]
        self.assertEqual(tuple(features), CONFIG_DEFAULT)
        for feat in OPT_IN:
            self.assertNotIn(feat, features)

    def test_schema_accepts_opt_in_features_and_config_validates(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        enum = schema["properties"]["modern_de"]["properties"]["features"]["items"]["enum"]
        for feat in OPT_IN:
            self.assertIn(feat, enum)
        self.assertIn(
            "opt-in",
            schema["properties"]["modern_de"]["properties"]["features"]["description"].lower(),
        )
        cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        cfg_with_new = copy.deepcopy(cfg)
        cfg_with_new["modern_de"]["features"] = list(LEGACY_DEFAULT[:-1]) + list(OPT_IN) + ["plots"]
        validate_workflow_config(cfg_with_new, ROOT)
        plan = build_analysis_plan(cfg_with_new, ROOT)
        self.assertEqual(
            plan["inputs"]["modern_de"]["features"],
            [
                "deseq2",
                "limma_voom",
                "limma_trend",
                "fgsea",
                "gsva",
                "ssgsea",
                "camera",
                "fry",
                "roast",
                "kegga",
                "goana",
                "plots",
            ],
        )

    def test_genesets_stage_wiring_and_outputs(self):
        impl = (ROOT / "workflow" / "scripts" / "modern_de_genesets_impl.R").read_text(
            encoding="utf-8"
        )
        for needle in (
            "modern_de_prepare_dgelist",
            "normLibSizes",
            "calcNormFactors",
            "estimateDisp",
            "camera.DGEList",
            "fry.DGEList",
            "roast.DGEList",
            "limma::kegga",
            "limma::goana",
            "getGeneKEGGLinks",
            "getKEGGPathwayNames",
            "MODERN_DE_FRY_SEED",
            "MODERN_DE_ROAST_SEED",
            "MODERN_DE_ROAST_NROT",
            "modern_de_build_correlation_table",
            "modern_de_build_ora_table",
            "skipped (not applicable",
            "not equivalent to gene-sampling GSEA",
        ):
            self.assertIn(needle, impl, needle)
        for filename in ('sprintf("%s_%s.tsv", m', '"kegga_%s.tsv"', '"goana_%s.tsv"'):
            self.assertIn(filename, impl, filename)
        step = (ROOT / "workflow" / "scripts" / "step_modern_de_genesets.R").read_text(
            encoding="utf-8"
        )
        self.assertIn(r"^(fgsea|ssgsea|gsva|camera|fry|roast|kegga|goana)_.*\\.tsv$", step)
        manifest = (ROOT / "workflow" / "scripts" / "modern_de_manifest_impl.R").read_text(
            encoding="utf-8"
        )
        self.assertIn("geneset_settings", manifest)
        shared = (ROOT / "workflow" / "scripts" / "modern_de_shared.R").read_text(encoding="utf-8")
        self.assertIn('c("camera", "fry", "roast", "kegga", "goana")', shared)

    def test_docs_ci_and_publication_wiring(self):
        doc = ROOT / "docs" / "correlation_aware_genesets.md"
        self.assertTrue(doc.is_file())
        doc_text = doc.read_text(encoding="utf-8")
        for needle in (
            "camera",
            "fry",
            "roast",
            "kegga",
            "goana",
            "inter-gene correlation",
            "ORA-like",
            "not equivalent",
            "geneset_settings",
            "skipped (not applicable",
        ):
            self.assertIn(needle, doc_text, needle)
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("docs/correlation_aware_genesets.md", readme)
        methods = (ROOT / "docs" / "methods_and_limitations.md").read_text(encoding="utf-8")
        self.assertIn("correlation_aware_genesets.md", methods)
        self.assertIn("camera", methods)
        ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("Rscript tests/test_correlation_genesets.R", ci)
        self.assertIn("Rscript tests/test_correlation_genesets_bioc.R", ci)
        self.assertTrue((ROOT / "tests" / "test_correlation_genesets.R").is_file())
        self.assertTrue((ROOT / "tests" / "test_correlation_genesets_bioc.R").is_file())
        facts = (ROOT / "workflow" / "scripts" / "publication_lib" / "facts.py").read_text(
            encoding="utf-8"
        )
        for needle in (
            "correlation_methods",
            "ora_methods",
            "gene_set_ora",
            "gene_set_enrichment_correlation_aware",
        ):
            self.assertIn(needle, facts, needle)
        pub = (ROOT / "workflow" / "scripts" / "publication.py").read_text(encoding="utf-8")
        self.assertIn("ORA-like, thresholded DE list", pub)


if __name__ == "__main__":
    unittest.main()
