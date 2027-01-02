import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import dashboard as dashboard_module  # noqa: E402
import overview as overview_module  # noqa: E402
from analysis_plan import build_analysis_plan, validate_analysis_plan  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402
from de_excel import run_model_step  # noqa: E402
from input_mode import (  # noqa: E402
    classify_mirna_id,
    labels_for_mode,
    resolve_input_mode,
    resolve_mirna_annotation_config,
    summarize_feature_classes,
)
from report_params import validate_model_params  # noqa: E402


def _write_counts(counts_dir: Path, ids, samples=None, value=10):
    if samples is None:
        # Default repository samples table (config/samples.tsv) so shared
        # counts/sample alignment validation accepts the fixture.
        samples = []
        with open(ROOT / "config" / "samples.tsv", "r", encoding="utf-8-sig", newline="") as fh:
            rows = list(__import__("csv").reader(fh, delimiter="\t"))
        idx = rows[0].index("Sample names") if rows and "Sample names" in rows[0] else 0
        for row in rows[1:]:
            if idx < len(row) and row[idx].strip():
                samples.append(row[idx].strip())
    counts_dir.mkdir(parents=True, exist_ok=True)
    for s in samples:
        (counts_dir / f"{s}.txt").write_text(
            "\n".join(f"{fid}\t{value + i}" for i, fid in enumerate(ids)) + "\n",
            encoding="utf-8",
            newline="\n",
        )


def _mirna_cfg(counts_dir: Path, **extra):
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "config/samples.tsv",
        "models": [{"name": "M1", "slug": "m1"}],
        "counts": {"dir": str(counts_dir).replace("\\", "/"), "suffix": ".txt", "table": None},
        "steps": {
            "prepare": False, "de": False, "heatmaps": False, "indetails": False,
            "kegg_viz": False, "enrichment": {}, "expression_profiles": {},
            "summaries": False, "wgcna": False, "modern_de": True,
            "de_comparison": True, "de_excel": True, "enrichplot_viz": False,
            "cross_model": True, "annotation_coverage": True, "qc": True,
            "gene_families": True, "gene_lookup": True, "dashboard": True,
            "overview": True, "run_manifest": True, "reports": False,
            "publication": False,
        },
    }
    cfg.update(extra)
    return cfg


class MirnaIdDetectionTests(unittest.TestCase):
    def test_identifier_classes_preserve_mature_precursor_primary(self):
        ids = [
            "hsa-miR-21-5p", "mmu-miR-29b-3p", "hsa-let-7a-5p", "miR-21",
            "hsa-mir-21", "hsa-pre-mir-21", "pre-miR-21",
            "hsa-pri-mir-21", "pri-miR-21",
            "TP53", "Mir21", "ENSG000001",
        ]
        summary = summarize_feature_classes(ids)
        self.assertEqual(summary["identifier_classes"]["mature"], 4)
        self.assertEqual(summary["identifier_classes"]["precursor"], 3)
        self.assertEqual(summary["identifier_classes"]["primary"], 2)
        self.assertEqual(summary["n_mirna_features"], 9)
        self.assertEqual(summary["n_unmatched_features"], 3)
        # Mouse gene symbol Mir21 is not mislabelled as mature miRNA (case sensitive).
        compiled = __import__("input_mode")._compile_patterns(summary["patterns"])
        self.assertIsNone(classify_mirna_id("Mir21", compiled))
        self.assertEqual(classify_mirna_id("hsa-miR-21-5p", compiled), "mature")
        self.assertEqual(classify_mirna_id("hsa-mir-21", compiled), "precursor")
        self.assertEqual(classify_mirna_id("hsa-pri-mir-21", compiled), "primary")
        # Identifiers are preserved verbatim (no collapsing pre/mature).
        self.assertIn("hsa-miR-21-5p", summary["identifier_class_examples"]["mature"])
        self.assertIn("hsa-mir-21", summary["identifier_class_examples"]["precursor"])

    def test_threshold_boundary_and_override(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            base_ids = ["hsa-miR-21-5p", "hsa-mir-21", "hsa-pri-mir-21",
                        "hsa-let-7a-5p", "hsa-miR-29b-3p", "hsa-miR-122-5p",
                        "hsa-miR-155-5p"]
            # 7/10 == 0.70 exactly -> miRNA (>= boundary)
            ids = base_ids + ["GENE1", "GENE2", "GENE3"]
            _write_counts(tmp / "counts", ids)
            cfg = _mirna_cfg(tmp / "counts")
            res = resolve_input_mode(cfg, ROOT)
            self.assertEqual(res["mode"], "mirna")
            self.assertEqual(res["source"], "auto")
            self.assertAlmostEqual(res["detection"]["mirna_fraction"], 0.70)
            self.assertEqual(res["detection"]["status"], "detected")
            # 6/10 = 0.60 < 0.70 -> mRNA for supported species
            ids = base_ids[:6] + ["GENE1", "GENE2", "GENE3", "GENE4"]
            _write_counts(tmp / "counts", ids)
            res = resolve_input_mode(cfg, ROOT)
            self.assertEqual(res["mode"], "mrna")
            self.assertEqual(res["detection"]["status"], "detected")
            # configurable threshold 0.5 resolves miRNA for 6/10
            cfg2 = copy.deepcopy(cfg)
            cfg2["mirna_detection"] = {"threshold": 0.5, "ambiguous_min_fraction": 0.1}
            res = resolve_input_mode(cfg2, ROOT)
            self.assertEqual(res["mode"], "mirna")
            self.assertEqual(res["detection"]["threshold"], 0.5)
            # minimum_features boundary: 4 features == minimum 4 allowed; 5 requires >4 -> unavailable
            cfg3 = copy.deepcopy(cfg)
            cfg3["mirna_detection"] = {"threshold": 0.7, "minimum_features": 5}
            _write_counts(tmp / "counts", base_ids[:4])
            res = resolve_input_mode(cfg3, ROOT)
            self.assertEqual(res["mode"], "mrna")
            self.assertEqual(res["detection"]["status"], "unavailable")

    def test_custom_patterns_and_explicit_overrides(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            ids = ["MIR0001", "MIR0002", "MIR0003", "MIR0004"]
            _write_counts(tmp / "counts", ids)
            cfg = _mirna_cfg(tmp / "counts")
            # default patterns do not match arbitrary MIR0001 ids
            self.assertEqual(resolve_input_mode(cfg, ROOT)["mode"], "mrna")
            cfg_custom = copy.deepcopy(cfg)
            cfg_custom["mirna_detection"] = {"patterns": {"mature": [r"^MIR\d+$"]}}
            res = resolve_input_mode(cfg_custom, ROOT)
            self.assertEqual(res["mode"], "mirna")
            # explicit overrides:
            cfg_mrna = copy.deepcopy(cfg_custom)
            cfg_mrna["input_type"] = "mrna"
            res = resolve_input_mode(cfg_mrna, ROOT)
            self.assertEqual((res["mode"], res["source"]), ("mrna", "explicit"))
            self.assertEqual(res["detection"]["status"], "explicit")
            cfg_mirna = copy.deepcopy(cfg)
            cfg_mirna["mirna_mode"] = True
            res = resolve_input_mode(cfg_mirna, ROOT)
            self.assertEqual((res["mode"], res["source"]), ("mirna", "explicit"))
            cfg_false = copy.deepcopy(cfg_custom)
            cfg_false["mirna_mode"] = "false"
            res = resolve_input_mode(cfg_false, ROOT)
            self.assertEqual((res["mode"], res["source"]), ("mrna", "explicit"))
            # conflict is a clear error
            cfg_conflict = copy.deepcopy(cfg)
            cfg_conflict["input_type"] = "mrna"
            cfg_conflict["mirna_mode"] = True
            res = resolve_input_mode(cfg_conflict, ROOT)
            self.assertTrue(any("conflicts" in e for e in res["errors"]), res["errors"])


class MirnaValidationAndPlanTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base_cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))

    def test_validation_conflict_and_other_species_ambiguous(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            cfg = copy.deepcopy(self.base_cfg)
            cfg["input_type"] = "mrna"
            cfg["mirna_mode"] = True
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(cfg, ROOT, enforce_consistency=False)
            self.assertIn("conflicts", str(ctx.exception))
            self.assertIn("input_type", str(ctx.exception))

            # species other/custom with ambiguous miRNA fraction requires explicit mode
            _write_counts(tmp / "counts", ["hsa-miR-21-5p", "hsa-mir-21", "GENE1", "GENE2", "GENE3"])
            cfg = copy.deepcopy(self.base_cfg)
            cfg["species"] = "other"
            cfg["organism"] = "custom"
            cfg["counts"] = {"dir": str(tmp / "counts").replace("\\", "/"), "suffix": ".txt", "table": None}
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(cfg, ROOT, enforce_consistency=False)
            msg = str(ctx.exception)
            self.assertIn("ambiguous", msg)
            self.assertIn("input_type", msg)
            # explicit choice resolves without ambiguity error and records warning/source
            cfg_explicit = copy.deepcopy(cfg)
            cfg_explicit["input_type"] = "mrna"
            report = validate_workflow_config(cfg_explicit, ROOT, enforce_consistency=False)
            self.assertEqual(report["input_mode"]["mode"], "mrna")
            self.assertEqual(report["input_mode"]["source"], "explicit")
            # species other with zero miRNA IDs warns, never silently switches to miRNA
            _write_counts(tmp / "counts", ["GENE1", "GENE2", "GENE3", "GENE4"])
            report = validate_workflow_config(copy.deepcopy(cfg), ROOT, enforce_consistency=False)
            self.assertEqual(report["input_mode"]["mode"], "mrna")
            codes = {w.get("code") for w in report.get("warnings") or []}
            self.assertIn("input_mode_unsupported_organism_auto", codes)

    def test_mirna_annotation_validation_and_preservation(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            good = tmp / "mirna.tsv"
            good.write_text(
                "mirna_id\tmirna_type\tsymbol\n"
                "hsa-miR-21-5p\tmature\tmiR-21-5p\n"
                "hsa-mir-21\tprecursor\tmir-21\n"
                "hsa-pri-mir-21\tprimary\tpri-mir-21\n",
                encoding="utf-8",
                newline="\n",
            )
            targets = tmp / "targets.tsv"
            targets.write_text("gene\tmirna\nTP53\thsa-miR-21-5p\n", encoding="utf-8", newline="\n")
            direct = tmp / "direct.tsv"
            direct.write_text("mirna_id\tterm_id\nhsa-miR-21-5p\tGO:0006915\n", encoding="utf-8", newline="\n")
            cfg = {
                "mirna_annotation": {
                    "format": "mirbase_tsv",
                    "table": {"path": str(good).replace("\\", "/")},
                    "id_column": "mirna_id",
                    "type_column": "mirna_type",
                    "symbol_column": "symbol",
                    "target_genes": {
                        "path": str(targets).replace("\\", "/"),
                        "gene_column": "gene",
                        "mirna_column": "mirna",
                        "direction": "gene_to_mirna",
                    },
                    "direct_annotation": {
                        "path": str(direct).replace("\\", "/"),
                    },
                }
            }
            res = resolve_mirna_annotation_config(cfg, ROOT)
            self.assertEqual(res["errors"], [])
            info = res["info"]
            self.assertEqual(info["status"], "configured")
            self.assertEqual(info["n_unique_ids"], 3)
            self.assertEqual(info["identifier_classes"], {"mature": 1, "precursor": 1, "primary": 1})
            self.assertTrue(info["target_genes"]["configured"])
            self.assertEqual(info["target_genes"]["label"], "gene -> miRNA")
            self.assertEqual(info["target_genes"]["direction"], "gene_to_mirna")
            policy = info["enrichment_policy"]
            self.assertEqual(policy["target_relation_label"], "gene -> miRNA")
            self.assertNotEqual(
                policy["direct_mirna_go_enrichment"],
                policy["target_gene_enrichment"],
            )
            self.assertIn("not_computed", policy["target_gene_enrichment"])

            bad_cases = []
            # missing required table
            bad_cases.append({})
            # unknown format
            bad_cases.append({"format": "fasta", "table": str(good)})
            # missing id column
            bad_cases.append({"table": str(good), "id_column": "nope"})
            # wrong direction
            bad_cases.append({"table": str(good), "target_genes": {
                "path": str(targets), "direction": "mirna_to_gene"}})
            # missing file
            bad_cases.append({"table": str(tmp / "missing.tsv")})
            for raw in bad_cases:
                with self.subTest(raw=raw):
                    out = resolve_mirna_annotation_config({"mirna_annotation": raw}, ROOT)
                    self.assertTrue(out["errors"], raw)
            # conflicting type for same ID must be rejected (no collapse)
            conflict = tmp / "conflict.tsv"
            conflict.write_text(
                "mirna_id\tmirna_type\nhsa-miR-21\tmature\nhsa-miR-21\tprecursor\n",
                encoding="utf-8", newline="\n",
            )
            out = resolve_mirna_annotation_config({"mirna_annotation": {"table": str(conflict)}}, ROOT)
            self.assertTrue(any("conflicting types" in e for e in out["errors"]), out["errors"])

    def test_plan_mirna_skips_mrna_resources_and_records_metadata(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            ids = ["hsa-miR-21-5p", "hsa-miR-29b-3p", "hsa-mir-21", "hsa-pri-mir-21"]
            _write_counts(tmp / "counts", ids)
            cfg = _mirna_cfg(tmp / "counts", input_type="mirna")
            plan = build_analysis_plan(cfg, ROOT)
            validate_analysis_plan(plan)
            im = plan["input_mode"]
            self.assertEqual(im["mode"], "mirna")
            self.assertEqual(im["source"], "explicit")
            self.assertEqual(im["labels"]["feature_transition"], "gene -> miRNA")
            self.assertEqual(im["labels"]["feature"], "miRNA")
            self.assertEqual(im["detection"]["status"], "explicit")
            # default config had legacy steps enabled; miRNA mode disables them explicitly
            for sid in ("prepare", "de", "enrichment_go_classic", "summaries"):
                self.assertFalse(plan["steps"][sid]["enabled"], sid)
                self.assertEqual(
                    plan["skip_reasons"][sid]["code"], "not_applicable_for_input_mode", sid
                )
            # annotation resources unavailable explicitly, no fabrication
            self.assertFalse(plan["steps"]["annotation_resources"]["enabled"])
            self.assertEqual(
                plan["skip_reasons"]["annotation_resources"]["code"],
                "annotation_unavailable_in_mirna_mode",
            )
            self.assertFalse(plan["steps"]["annotation_coverage"]["enabled"])
            self.assertEqual(
                plan["skip_reasons"]["annotation_coverage"]["code"],
                "not_applicable_for_input_mode",
            )
            self.assertFalse(plan["steps"]["enrichplot_viz"]["enabled"])
            self.assertEqual(
                plan["skip_reasons"]["enrichplot_viz"]["code"],
                "not_applicable_for_input_mode",
            )
            self.assertFalse(plan["steps"]["gene_families"]["enabled"])
            self.assertEqual(
                plan["skip_reasons"]["gene_families"]["code"],
                "not_applicable_for_input_mode",
            )
            # modern DE still runs with mRNA gene-set features explicitly skipped
            self.assertTrue(plan["steps"]["modern_de"]["enabled"])
            self.assertNotIn("fgsea", plan["inputs"]["modern_de"]["features"])
            self.assertNotIn("gsva", plan["inputs"]["modern_de"]["features"])
            self.assertIn("deseq2", plan["inputs"]["modern_de"]["features"])
            self.assertEqual(plan["inputs"]["modern_de"]["gene_sets"], [])
            self.assertTrue(plan["inputs"]["modern_de"]["skipped_features"])
            skipped = {item["step"] for item in plan["resources"]["skipped_mrna_only_resources"]}
            self.assertIn("annotation_coverage", skipped)
            self.assertIn("enrichplot_viz", skipped)
            self.assertIn("annotation_resources", skipped)

    def test_mirna_custom_annotation_source_and_enrichment_policy(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            ids = ["hsa-miR-21-5p", "hsa-mir-21"]
            _write_counts(tmp / "counts", ids)
            table = tmp / "mirna.tsv"
            table.write_text(
                "mirna_id\tmirna_type\nhsa-miR-21-5p\tmature\nhsa-mir-21\tprecursor\n",
                encoding="utf-8", newline="\n",
            )
            targets = tmp / "targets.tsv"
            targets.write_text("gene\tmirna\nTP53\thsa-miR-21-5p\n", encoding="utf-8", newline="\n")
            cfg = _mirna_cfg(tmp / "counts", input_type="mirna")
            cfg["mirna_annotation"] = {
                "table": {"path": str(table).replace("\\", "/")},
                "type_column": "mirna_type",
                "target_genes": {"path": str(targets).replace("\\", "/")},
            }
            plan = build_analysis_plan(cfg, ROOT)
            validate_analysis_plan(plan)
            self.assertTrue(plan["steps"]["annotation_resources"]["enabled"])
            ann = plan["resources"]["mirna_annotation"]
            self.assertEqual(ann["status"], "configured")
            self.assertEqual(ann["identifier_classes"], {"mature": 1, "precursor": 1})
            self.assertEqual(ann["target_genes"]["label"], "gene -> miRNA")
            self.assertEqual(
                plan["input_mode"]["annotation"]["enrichment_policy"]["target_relation_label"],
                "gene -> miRNA",
            )
            # local annotation/target tables are declared Snakemake plan inputs
            inputs = plan["steps"]["annotation_resources"]["inputs"]
            self.assertIn(str(table).replace("\\", "/"), [str(p).replace("\\", "/") for p in inputs])
            self.assertIn(str(targets).replace("\\", "/"), [str(p).replace("\\", "/") for p in inputs])
            # ``gene -> miRNA`` label is locale aware
            self.assertEqual(labels_for_mode("mirna", "en")["feature_transition"], "gene -> miRNA")
            self.assertEqual(labels_for_mode("mirna", "ru")["feature_transition"], "ген -> miRNA")
            self.assertEqual(labels_for_mode("mrna", "en")["feature_transition"], "gene")

    def test_default_mrna_plan_unchanged_steps(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            _write_counts(tmp / "counts", ["ENSG000001", "ENSG000002", "TP53"])
            cfg = copy.deepcopy(self.base_cfg)
            cfg["counts"] = {
                "dir": str(tmp / "counts").replace("\\", "/"),
                "suffix": ".txt",
                "table": None,
            }
            plan = build_analysis_plan(cfg, ROOT)
            self.assertEqual(plan["input_mode"]["mode"], "mrna")
            self.assertFalse(plan["input_mode"]["detection"]["ambiguous"])
            # legacy human profile still runs prepare/de/enrichment steps as before
            self.assertTrue(plan["steps"]["prepare"]["enabled"])
            self.assertTrue(plan["steps"]["de"]["enabled"])
            self.assertTrue(plan["steps"]["enrichment_go_classic"]["enabled"])
            self.assertIn("deseq2", plan["inputs"]["modern_de"]["features"])


class MirnaReportingLabelTests(unittest.TestCase):
    def test_report_params_accepts_input_mode_metadata(self):
        base = {
            "schema_version": 1,
            "root": "C:/root",
            "results_dir": "results",
            "slug": "slug_1",
            "model": "M",
            "organism": "",
            "manifests": {"modern": "results/models/slug_1/modern/modern_de.manifest.json"},
            "input_mode": {
                "mode": "mirna",
                "source": "explicit",
                "labels": {"feature": "miRNA", "feature_transition": "gene -> miRNA"},
                "detection": {"status": "explicit", "reason": "explicit input_type=mirna"},
                "annotation": {"status": "not_configured", "enrichment_policy": {}},
            },
        }
        validate_model_params(dict(base))
        bad = copy.deepcopy(base)
        bad["input_mode"]["mode"] = "sncRNA"
        with self.assertRaises(ValueError):
            validate_model_params(bad)
        bad2 = copy.deepcopy(base)
        bad2["input_mode"]["unknown_field"] = 1
        with self.assertRaises(ValueError):
            validate_model_params(bad2)

    def test_de_excel_dashboard_overview_mirna_labels(self):
        from test_de_excel import build_simple_inferential

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            ids = ["hsa-miR-21-5p", "hsa-mir-21"]
            _write_counts(root / "counts", ids)
            cfg = _mirna_cfg(root / "counts", input_type="mirna")
            cfg["samples"] = "samples.tsv"
            plan = build_analysis_plan(cfg, ROOT)
            # minimal results tree (standard de_excel fixture + mirna plan)
            results, samples = build_simple_inferential(root)
            cfg_path = root / "config" / "config.yaml"
            cfg_path.parent.mkdir(parents=True, exist_ok=True)
            cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
            plan_path = results / "analysis_plan.json"
            plan_path.write_text(json.dumps(plan, indent=2), encoding="utf-8")
            res = run_model_step(
                root=root,
                results_dir=results,
                config_path=cfg_path,
                samples_path=samples,
                slug="m1",
                model="M1",
                organism="hsa",
                plan_path=plan_path,
            )
            self.assertEqual(res["manifest"]["input_mode"]["mode"], "mirna")
            self.assertEqual(
                res["manifest"]["input_mode"]["labels"]["feature_transition"],
                "gene -> miRNA",
            )
            import openpyxl
            wb = openpyxl.load_workbook(res["workbook_path"])
            summary_text = " ".join(
                str(c) for row in wb["Summary"].iter_rows(values_only=True) for c in row if c
            )
            self.assertIn("gene -> miRNA", summary_text)
            self.assertIn("mirna", summary_text.lower())

            # overview + dashboard payload/manifest include input_mode and label
            ov_manifest, ov_payload = overview_module.generate_overview(
                root, results_dir="results", config=cfg, plan=plan
            )
            self.assertEqual(ov_manifest["input_mode"]["mode"], "mirna")
            self.assertEqual(ov_payload["input_mode"]["mode"], "mirna")
            import html as html_lib
            html_text = html_lib.unescape(
                (root / "results" / "index.html").read_text(encoding="utf-8")
            )
            self.assertIn("gene -> miRNA", html_text)
            self.assertIn("miRNA", html_text)

            dash = dashboard_module.write_dashboard(
                root / "results" / "dashboard" / "dashboard.manifest.json",
                root=root,
                results_dir="results",
                config=cfg,
                plan=plan,
            )
            self.assertEqual(dash["manifest"]["input_mode"]["mode"], "mirna")
            self.assertIn("gene -> miRNA", html_lib.unescape(dash["html_text"]))
            self.assertEqual(dash["payload"]["input_mode"]["labels"]["feature_transition"], "gene -> miRNA")

    def test_run_manifest_ingests_input_mode_warnings(self):
        from run_manifest import collect_warnings_and_fallbacks

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results = root / "results"
            results.mkdir(parents=True, exist_ok=True)
            plan = {
                "input_mode": {
                    "mode": "mirna",
                    "source": "explicit",
                    "warnings": [
                        {"code": "input_mode_test_warning", "message": "test warning"}
                    ],
                    "detection": {"reason": "explicit input_type=mirna"},
                    "annotation": {"status": "unavailable"},
                    "labels": {"feature_transition": "gene -> miRNA"},
                },
                "steps": {},
                "skip_reasons": {},
            }
            out = collect_warnings_and_fallbacks(
                root, {}, plan, {"checks": [], "waivers": []}, results
            )
            codes = {w.get("code") for w in out["warnings"]}
            self.assertIn("input_mode_test_warning", codes)
            self.assertIn("input_mode_mirna", codes)


if __name__ == "__main__":
    unittest.main()
