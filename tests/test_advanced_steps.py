import csv
import gzip
import json
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT
from test_gene_panels import _make_fixture, _write, _tsv

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import advanced_steps as adv  # noqa: E402


def _add_advanced_fixture(root):
    root, config_path, results = _make_fixture(root)
    # enrich annotation with TF/CAZy examples and a counts table for coexpression prior
    ann = root / "resources" / "annotation_cache" / "torg" / "annotation.tsv"
    text = ann.read_text(encoding="utf-8")
    text += "TF1\tTF1\tMYB transcription factor; DNA-binding domain\tprotein_coding\tNA\n"
    text += "TF2\tTF2\tNAC transcription factor; DNA-binding domain\tprotein_coding\tNA\n"
    text += "G9\tG9\tPolygalacturonase 1; Glycoside hydrolase, family 28\tprotein_coding\tNA\n"
    ann.write_text(text, encoding="utf-8")
    # extend annotation file fixture genes list in DE tables
    counts_rows = []
    # 4 samples; TF1/TF2 correlate with G1..G5 pattern
    for gid, vals in [
        ("G1", [100, 110, 20, 22]),
        ("G2", [90, 95, 18, 20]),
        ("G3", [80, 85, 15, 17]),
        ("G4", [70, 75, 12, 14]),
        ("G5", [60, 65, 10, 12]),
        ("G6", [20, 22, 90, 95]),
        ("G7", [30, 31, 80, 82]),
        ("G8", [40, 42, 70, 72]),
        ("TF1", [85, 90, 16, 18]),
        ("TF2", [55, 60, 11, 13]),
    ]:
        counts_rows.append([gid] + vals)
    counts_path = root / "inputs" / "counts.tsv"
    _write(counts_path, _tsv(["gene_id", "S1", "S2", "S3", "S4"], counts_rows))
    samples_path = root / "inputs" / "samples.tsv"
    _write(
        samples_path,
        _tsv(["Sample names", "Condition"], [["S1", "A"], ["S2", "A"], ["S3", "B"], ["S4", "B"]]),
    )
    # shared DB fake members
    db = root / "shared_db"
    _write(
        db / "members.tsv",
        _tsv(
            ["family_id", "profile_key", "code", "gene_id", "protein_id"],
            [
                ["OG1", "arabidopsis", "ath", "AT1G01010", "AT1G01010.1"],
                ["OG1", "medicago", "mtr", "MTR1G01010", "MTR1G01010.1"],
            ],
        ),
    )
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    cfg["counts"] = {"dir": str(root / "inputs"), "suffix": ".tsv", "table": str(counts_path)}
    cfg["samples"] = str(samples_path)
    cfg["gene_families"] = {"sources": "auto", "shared_db": {"path": str(db)}}
    cfg["contrast_meta"] = {
        "contrast_groups": {"org": ["org_a_vs_control", "org_b_vs_control"]},
        "padj_threshold": 0.05,
        "lfc_threshold": 1.0,
    }
    cfg["regulator_activity"] = {"min_targets": 2, "top_targets": 5, "min_correlation": 0.5}
    cfg["steps"] = {name: True for name in adv.STEP_NAMES}
    config_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
    # add TF rows to DE tables for both models
    for slug in ("org_a_vs_control", "org_b_vs_control"):
        mdir = results / "models" / slug / "modern"
        for fn in ("de_deseq2_apeglm.tsv", "de_limma_voom.tsv", "de_limma_trend.tsv"):
            p = mdir / fn
            rows = p.read_text(encoding="utf-8").splitlines()
            header = rows[0].split("\t")
            # ensure lfcSE/stat/t columns for CI testing
            if fn == "de_deseq2_apeglm.tsv":
                new_rows = [rows[0] + "\tlfcSE\tstat"]
                for line in rows[1:]:
                    vals = line.split("\t")
                    lfc = float(vals[1])
                    new_rows.append(line + f"\t{0.25}\t{lfc / 0.25:.4f}")
                new_rows.append("\t".join(["TF1", "2.0", "0.001", "TF1", "0.2", "10.0"]))
                new_rows.append("\t".join(["TF2", "-1.5", "0.002", "TF2", "0.2", "-7.5"]))
                p.write_text("\n".join(new_rows) + "\n", encoding="utf-8")
            else:
                if "t" not in header:
                    new_rows = [rows[0] + "\tt"]
                    for line in rows[1:]:
                        vals = line.split("\t")
                        lfc = float(vals[1])
                        new_rows.append(line + f"\t{lfc / 0.25:.4f}")
                    new_rows.append("\t".join(["TF1", "2.0", "0.001", "TF1", "8.0"]))
                    new_rows.append("\t".join(["TF2", "-1.5", "0.002", "TF2", "-6.0"]))
                    p.write_text("\n".join(new_rows) + "\n", encoding="utf-8")
        # update manifest file sizes irrelevant for tests
    return root, config_path, results


class AdvancedPythonStepsTests(unittest.TestCase):
    def test_all_python_steps_generate_manifests_and_tables(self):
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _add_advanced_fixture(td)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            m, out = adv.generate_de_uncertainty(root, results, config=cfg, config_path=config_path)
            self.assertEqual(m["step"], "de_uncertainty")
            self.assertIn("de_uncertainty.tsv.gz", m["files"])
            self.assertIn("de_uncertainty_summary.tsv", m["files"])
            with gzip.open(out / "de_uncertainty.tsv.gz", "rt", encoding="utf-8") as fh:
                header = fh.readline().rstrip().split("\t")
                rows = [dict(zip(header, line.rstrip().split("\t"))) for line in fh]
            self.assertTrue(rows)
            self.assertTrue(any(r["ci_primary_low"] != "NA" for r in rows))
            self.assertTrue(any(r["consensus"] == "all3" for r in rows))
            self.assertIn("n_methods_available", rows[0])
            self.assertEqual(rows[0]["n_methods_available"], "3")
            self.assertIn("edger_ql", m["method_keys"])
            self.assertEqual(m["method_uncertainty"]["edger_ql"]["ci_computed"], False)
            self.assertTrue(any("edgeR QL CI is not computed" in note for note in m["notes"]))

            m, out = adv.generate_enrichment_modules(root, results, config=cfg)
            self.assertEqual(m["step"], "enrichment_modules")
            self.assertGreater(m["n_modules"], 0)
            self.assertTrue((out / "enrichment_modules.tsv").is_file())

            m, out = adv.generate_plant_annotation(root, results, config=cfg)
            self.assertEqual(m["step"], "plant_annotation")
            self.assertEqual(m["evidence_level"], "exploratory")
            self.assertEqual(m["method_class"], "exploratory")
            self.assertTrue(m["caveats"])
            self.assertIn(m["status"], ("ok", "partial"))
            with open(out / "functional_annotations.tsv", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertTrue(any("MYB" in r["tf_family"] for r in rows))
            self.assertTrue(any("GH28" in r["cazy_family"] for r in rows))
            self.assertTrue(all(r["evidence_level"] == "exploratory" for r in rows))

            m, out = adv.generate_regulator_activity(root, results, config=cfg)
            self.assertEqual(m["step"], "regulator_activity")
            self.assertEqual(m["prior_source"], "coexpression_prior")
            self.assertEqual(m["prior_provenance"]["prior_source"], "coexpression_prior")
            self.assertEqual(m["evidence_level"], "exploratory")
            self.assertEqual(m["method_class"], "exploratory")
            self.assertTrue(m["method_label"])
            self.assertTrue(m["caveats"])
            self.assertIn(m["status"], ("ok", "partial"))
            self.assertTrue((out / "regulator_activity.tsv.gz").is_file())
            self.assertTrue((out / "tf_targets_used.tsv.gz").is_file())
            with gzip.open(out / "regulator_activity.tsv.gz", "rt", encoding="utf-8") as fh:
                ra_header = fh.readline().rstrip().split("\t")
                ra_rows = [dict(zip(ra_header, line.rstrip().split("\t"))) for line in fh]
            for col in (
                "ulm_score",
                "aucell_score",
                "heuristic_score",
                "heuristic_pvalue",
                "heuristic_padj",
                "heuristic_aucell_proxy",
                "method_class",
                "evidence_level",
            ):
                self.assertIn(col, ra_header)
            self.assertTrue(ra_rows)
            self.assertTrue(all(r["method_class"] == "exploratory" for r in ra_rows))
            self.assertTrue(all(r["evidence_level"] == "exploratory" for r in ra_rows))

            m, out = adv.generate_contrast_meta(root, results, config=cfg)
            self.assertEqual(m["step"], "contrast_meta")
            with open(out / "contrast_meta_summary.tsv", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(rows[0]["group"], "org")
            self.assertEqual(rows[0]["n_models_with_de"], "2")

            m, out = adv.generate_external_validation(root, results, config=cfg)
            self.assertEqual(m["step"], "external_validation")
            self.assertGreater(m["n_ortholog_rows"], 0)
            self.assertTrue((out / "external_validation_orthologs.tsv.gz").is_file())

            m, out = adv.generate_reporting_checklist(root, results, config=cfg)
            self.assertEqual(m["step"], "reporting_checklist")
            with open(out / "reporting_checklist.tsv", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertTrue(any(r["item"] == "samples_table" for r in rows))
            by_item = {r["item"]: r for r in rows}
            self.assertTrue(
                by_item["step:regulator_activity"]["value"].startswith("manifest status=")
            )
            self.assertIn("evidence_level=exploratory", by_item["step:regulator_activity"]["note"])
            self.assertIn("method_class=exploratory", by_item["step:plant_annotation"]["note"])

    def test_contrast_meta_consensus_columns_and_summary(self):
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _add_advanced_fixture(td)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))

            def add_consensus(slug, status, per_gene):
                comp_dir = results / "models" / slug / "de_comparison"
                comp_dir.mkdir(parents=True, exist_ok=True)
                header = [
                    "model_slug", "gene_id", "consensus_status",
                    "consensus_direction", "n_methods_available",
                    "n_methods_significant", "n_methods_significant_up",
                    "n_methods_significant_down", "n_methods_agreeing",
                    "min_padj", "max_abs_log2fc", "consensus_score",
                    "consensus_rank", "missing_methods", "significant_methods",
                ]
                rows = []
                for idx, (gid, st, direction, nup, ndown, agree, minp) in enumerate(
                    per_gene, start=1
                ):
                    rows.append([
                        slug, gid, st, direction, "3",
                        str(nup + ndown), str(nup), str(ndown), str(agree),
                        str(minp), "2.0", f"{agree / 3:g}", str(idx), "", "",
                    ])
                genes_txt = (
                    "\t".join(header) + "\n"
                    + "\n".join("\t".join(r) for r in rows) + "\n"
                )
                summary_header = [
                    "model_slug", "model_name", "status", "status_reason",
                    "enabled", "min_methods", "padj_cutoff", "lfc_cutoff",
                    "rule", "n_methods_candidates", "n_methods_usable",
                    "n_methods_missing", "usable_methods", "missing_methods",
                    "n_genes", "n_robust_consensus", "n_robust_consensus_up",
                    "n_robust_consensus_down", "n_direction_conflict",
                    "n_method_disagreement", "n_method_disagreement_up",
                    "n_method_disagreement_down", "n_not_significant",
                    "n_insufficient_methods",
                ]
                n_rob = sum(1 for r in per_gene if r[1] == "robust_consensus")
                n_conf = sum(1 for r in per_gene if r[1] == "direction_conflict")
                n_dis = sum(1 for r in per_gene if r[1] == "method_disagreement")
                n_not = sum(1 for r in per_gene if r[1] == "not_significant")
                summary_row = [
                    slug, slug, "ok", "NA", "TRUE", "2", "0.05", "1",
                    "rule", "3", "3", "0", "a;b;c", "", str(len(per_gene)),
                    str(n_rob), "0", "0", str(n_conf), str(n_dis), "0", "0",
                    str(n_not), "0",
                ]
                summary_txt = (
                    "\t".join(summary_header) + "\n"
                    + "\t".join(summary_row) + "\n"
                )
                (comp_dir / "de_consensus.tsv").write_text(genes_txt, encoding="utf-8")
                (comp_dir / "de_consensus_summary.tsv").write_text(
                    summary_txt, encoding="utf-8"
                )
                manifest = {
                    "step": "de_comparison",
                    "slug": slug,
                    "files": ["de_consensus.tsv", "de_consensus_summary.tsv"],
                    "file_sizes": {
                        "de_consensus.tsv": (comp_dir / "de_consensus.tsv").stat().st_size,
                        "de_consensus_summary.tsv": (
                            comp_dir / "de_consensus_summary.tsv"
                        ).stat().st_size,
                    },
                    "consensus": {
                        "enabled": True,
                        "status": "ok",
                        "status_reason": None,
                        "thresholds": {
                            "min_methods": 2, "padj_cutoff": 0.05, "lfc_cutoff": 1.0,
                        },
                        "rule": "rule",
                        "n_genes": len(per_gene),
                    },
                    "status": "ok",
                }
                (comp_dir / "de_comparison.manifest.json").write_text(
                    json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
                )

            add_consensus("org_a_vs_control", "ok", [
                ("G1", "robust_consensus", "up", 2, 0, 2, 0.001),
                ("G2", "direction_conflict", "mixed", 1, 1, 1, 0.002),
                ("G3", "method_disagreement", "none", 1, 0, 1, 0.01),
                ("G4", "not_significant", "none", 0, 0, 0, 0.5),
                ("G5", "robust_consensus", "down", 0, 2, 2, 0.003),
            ])
            add_consensus("org_b_vs_control", "ok", [
                ("G1", "robust_consensus", "up", 3, 0, 3, 0.001),
                ("G2", "robust_consensus", "down", 0, 2, 2, 0.002),
                ("G3", "method_disagreement", "none", 1, 0, 1, 0.02),
                ("G4", "direction_conflict", "mixed", 1, 1, 1, 0.004),
                ("G5", "insufficient_methods", "none", 0, 0, 0, 0.5),
            ])
            m, out = adv.generate_contrast_meta(root, results, config=cfg)
            self.assertEqual(m["step"], "contrast_meta")
            with open(out / "contrast_meta_genes.tsv", encoding="utf-8") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                rows = {r["gene_id"]: r for r in reader}
                header = reader.fieldnames
            for col in (
                "consensus_status", "consensus_direction",
                "n_models_with_consensus", "n_models_robust_consensus",
                "n_models_consensus_up", "n_models_consensus_down",
                "n_models_direction_conflict", "n_models_method_disagreement",
                "max_methods_agreeing", "mean_methods_agreeing",
            ):
                self.assertIn(col, header)
            g1 = rows["G1"]
            self.assertEqual(g1["consensus_status"], "robust_consensus")
            self.assertEqual(g1["consensus_direction"], "up")
            self.assertEqual(g1["n_models_with_consensus"], "2")
            self.assertEqual(g1["n_models_robust_consensus"], "2")
            self.assertEqual(g1["n_models_consensus_up"], "2")
            self.assertEqual(g1["max_methods_agreeing"], "3")
            g2 = rows["G2"]
            self.assertEqual(g2["consensus_status"], "direction_conflict")
            self.assertEqual(g2["consensus_direction"], "mixed")
            self.assertEqual(g2["n_models_direction_conflict"], "1")
            g3 = rows["G3"]
            self.assertEqual(g3["consensus_status"], "method_disagreement")
            self.assertEqual(g3["n_models_method_disagreement"], "2")
            g4 = rows["G4"]
            self.assertEqual(g4["consensus_status"], "direction_conflict")
            self.assertEqual(g4["n_models_not_significant"], "1")
            self.assertEqual(g4["n_models_direction_conflict"], "1")
            tf1 = rows["TF1"]
            self.assertEqual(tf1["consensus_status"], "not_available")
            self.assertEqual(tf1["n_models_with_consensus"], "0")
            with open(out / "contrast_meta_summary.tsv", encoding="utf-8") as fh:
                srows = list(csv.DictReader(fh, delimiter="\t"))
            s = srows[0]
            self.assertEqual(s["n_models_with_consensus"], "2")
            self.assertEqual(
                s["consensus_model_statuses"],
                "org_a_vs_control:ok;org_b_vs_control:ok",
            )
            self.assertGreaterEqual(int(s["n_genes_robust_consensus"]), 1)
            self.assertGreaterEqual(int(s["n_genes_direction_conflict"]), 1)
            self.assertIn("consensus_by_model", m)
            self.assertEqual(
                m["consensus_by_model"]["org_a_vs_control"]["status"], "ok"
            )
            self.assertEqual(
                m["consensus_by_model"]["org_a_vs_control"]["summary"]["n_genes"], 5.0
            )

    def test_plantregmap_orthology_prior_projection_and_evidence_filter(self):
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _add_advanced_fixture(td)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            # produce plant_annotation tf_family table for TF1/TF2
            adv.generate_plant_annotation(root, results, config=cfg, config_path=config_path)
            # shared orthogroups: OG1 includes TF1/G1/G2, OG2 TF2/G3/G4, OG3 G5/G6
            db = root / "shared_db"
            _write(
                db / "members.tsv",
                _tsv(
                    ["family_id", "profile_key", "code", "gene_id", "protein_id"],
                    [
                        ["OG1", "arabidopsis", "ath", "AT1G01010", "AT1G01010.1"],
                        ["OG1", "arabidopsis", "ath", "AT1G01011", "AT1G01011.1"],
                        ["OG2", "arabidopsis", "ath", "AT1G02010", "AT1G02010.1"],
                        ["OG3", "arabidopsis", "ath", "AT1G03010", "AT1G03010.1"],
                        ["OG1", "medicago", "mtr", "MTR1G01010", "MTR1G01010.1"],
                    ],
                ),
            )
            gf_dir = results / "gene_families"
            gf_dir.mkdir(parents=True, exist_ok=True)
            _write(
                gf_dir / "gene_families.tsv",
                _tsv(
                    [
                        "family_id",
                        "family_name",
                        "family_source",
                        "family_source_version",
                        "gene_id",
                        "gene_symbol",
                    ],
                    [
                        ["OG1", "OG1", "shared_orthofinder_db_diamond", "v", "TF1", "TF1"],
                        ["OG1", "OG1", "shared_orthofinder_db_diamond", "v", "G1", "G1"],
                        ["OG1", "OG1", "shared_orthofinder_db_diamond", "v", "G2", "G2"],
                        ["OG2", "OG2", "shared_orthofinder_db_diamond", "v", "TF2", "TF2"],
                        ["OG2", "OG2", "shared_orthofinder_db_diamond", "v", "G3", "G3"],
                        ["OG2", "OG2", "shared_orthofinder_db_diamond", "v", "G4", "G4"],
                        ["OG3", "OG3", "shared_orthofinder_db_diamond", "v", "G5", "G5"],
                        ["OG3", "OG3", "shared_orthofinder_db_diamond", "v", "G6", "G6"],
                        ["self_x", "self_x", "diamond_self_clusters", "v", "G7", "G7"],
                    ],
                ),
            )
            _write(
                gf_dir / "gene_families.manifest.json", json.dumps({"files": ["gene_families.tsv"]})
            )
            prm = root / "regulation_merged_Ath.txt"
            prm.write_text(
                "AT1G01010\tregulates\tAT1G02010\tArabidopsis thaliana\tFunTFBS, motif\n"
                "AT1G01011\tregulates\tAT1G02010\tArabidopsis thaliana\tChIP-seq (seedling)\n"
                "AT1G01010\tregulates\tAT1G03010\tArabidopsis thaliana\tmotif\n"
                "AT1G02010\tregulates\tAT1G03010\tArabidopsis thaliana\tliterature\n",
                encoding="utf-8",
            )
            cfg["regulator_activity"] = {
                "plantregmap_file": str(prm),
                "plantregmap_profile": "arabidopsis",
                "plantregmap_evidence": ["FunTFBS", "literature", "ChIP-seq"],
                "max_targets_per_tf": 500,
                "min_targets": 2,
                "top_targets": 5,
                "min_correlation": 0.5,
            }
            config_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
            m, out = adv.generate_regulator_activity(
                root, results, config=cfg, config_path=config_path
            )
            self.assertEqual(m["prior_source"], "plantregmap_orthology")
            self.assertEqual(m["prior_info"]["n_family_pairs"], 2)
            self.assertEqual(
                m["prior_info"]["evidence_filter"], ["chip-seq", "funtfbs", "literature"]
            )
            self.assertEqual(m["n_tfs_with_prior"], 2)
            self.assertEqual(m["evidence_level"], "exploratory")
            self.assertEqual(m["method_class"], "exploratory")
            self.assertTrue(m["method_label"])
            self.assertTrue(m["caveats"])
            self.assertEqual(m["prior_provenance"]["prior_source"], "plantregmap_orthology")
            self.assertEqual(
                m["prior_provenance"]["prior_info"]["source_profile"],
                "arabidopsis",
            )
            self.assertIn(m["status"], ("ok", "partial"))
            with gzip.open(out / "tf_targets_used.tsv.gz", "rt", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            targets = {}
            for r in rows:
                targets.setdefault(r["tf_id"], set()).add(r["target_id"])
                self.assertEqual(r["prior_source"], "plantregmap_orthology")
            self.assertEqual(targets["TF1"], {"TF2", "G3", "G4"})
            self.assertEqual(targets["TF2"], {"G5", "G6"})
            self.assertFalse(any(w["code"] == "coexpression_prior_fallback" for w in m["warnings"]))
            with gzip.open(out / "regulator_activity.tsv.gz", "rt", encoding="utf-8") as fh:
                header = fh.readline().rstrip().split("\t")
            for col in (
                "heuristic_score",
                "heuristic_pvalue",
                "heuristic_padj",
                "heuristic_aucell_proxy",
                "method_class",
                "evidence_level",
            ):
                self.assertIn(col, header)

    def test_de_uncertainty_edger_ql_columns_na_ci_and_dynamic_consensus(self):
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _add_advanced_fixture(td)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            slug = "org_a_vs_control"
            mdir = results / "models" / slug / "modern"
            with open(mdir / "de_limma_voom.tsv", encoding="utf-8") as fh:
                voom_rows = list(csv.DictReader(fh, delimiter="\t"))
            header = ["gene_id", "logFC", "logCPM", "F", "pvalue", "padj", "symbol"]
            out_rows = []
            for r in voom_rows:
                padj = float(r["padj"])
                # explicit one-method disagreement for G1 (edger non-significant
                # while the other three are significant) -> 3 of 4 majority.
                if r["gene_id"] == "G1":
                    padj = 0.5
                out_rows.append([
                    r["gene_id"], r["logFC"], "5.0", "12.5",
                    str(min(1.0, padj * 2)), str(padj), r.get("symbol", r["gene_id"]),
                ])
            _write(mdir / "de_edger_ql.tsv", _tsv(header, out_rows))
            man_path = mdir / "modern_de.manifest.json"
            man = json.loads(man_path.read_text(encoding="utf-8"))
            files = list(man.get("files") or [])
            if "de_edger_ql.tsv" not in files:
                files.append("de_edger_ql.tsv")
            man["files"] = files
            man["de_methods_run"] = ["deseq2", "limma_voom", "limma_trend", "edger_ql"]
            man["n_samples_used"] = 6
            man["design_columns"] = ["(Intercept)", "ConditionA"]
            _write(man_path, json.dumps(man))

            m, out = adv.generate_de_uncertainty(root, results, config=cfg)
            self.assertEqual(m["status"], "ok", m["status_detail"])
            self.assertIn("edger_ql", m["method_keys"])
            self.assertEqual(m["method_uncertainty"]["edger_ql"]["ci_computed"], False)
            by_model = {b["model_slug"]: b for b in m["methods_by_model"]}
            self.assertEqual(by_model[slug]["n_available"], 4)
            self.assertIn("edger_ql", by_model[slug]["available"])
            self.assertEqual(by_model["org_b_vs_control"]["n_available"], 3)
            missing_b = {
                item["method"]: item
                for item in by_model["org_b_vs_control"]["missing_or_skipped"]
            }
            self.assertEqual(missing_b["edger_ql"]["status"], "not_declared")
            self.assertIn("reason", missing_b["edger_ql"])
            with gzip.open(out / "de_uncertainty.tsv.gz", "rt", encoding="utf-8") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                header_row = reader.fieldnames
                rows = list(reader)
            for col in (
                "log2FC_edger_ql", "ci_low_edger_ql", "ci_high_edger_ql",
                "padj_edger_ql", "sig_edger_ql", "pvalue_edger_ql",
                "stat_edger_ql", "F_edger_ql", "logCPM_edger_ql",
                "n_methods_available", "methods_available", "ci_primary_method",
            ):
                self.assertIn(col, header_row)
            org_a = [r for r in rows if r["model_slug"] == slug]
            self.assertTrue(org_a)
            self.assertTrue(all(r["n_methods_available"] == "4" for r in org_a))
            self.assertTrue(all(r["methods_available"].endswith("edger_ql") for r in org_a))
            self.assertTrue(all(r["ci_low_edger_ql"] == "NA" for r in org_a))
            self.assertTrue(all(r["ci_high_edger_ql"] == "NA" for r in org_a))
            self.assertTrue(all(r["F_edger_ql"] != "NA" for r in org_a))
            self.assertTrue(all(r["logCPM_edger_ql"] != "NA" for r in org_a))
            self.assertTrue(any(r["consensus"] == "all4" for r in org_a))
            self.assertTrue(any(r["consensus"] == "majority3" for r in org_a))
            org_b = [r for r in rows if r["model_slug"] == "org_b_vs_control"]
            self.assertTrue(org_b)
            self.assertTrue(all(r["n_methods_available"] == "3" for r in org_b))
            self.assertTrue(
                any(r["consensus"] in ("all3", "majority2", "any", "none") for r in org_b)
            )
            with open(out / "de_uncertainty_summary.tsv", encoding="utf-8") as fh:
                summary = list(csv.DictReader(fh, delimiter="\t"))
            methods_a = {r["method"] for r in summary if r["model_slug"] == slug}
            self.assertIn("edger_ql", methods_a)
            self.assertIn("deseq2_apeglm", methods_a)
            self.assertIn("all4", methods_a)
            self.assertIn("majority3", methods_a)
            self.assertTrue(any(
                r["method"] == "majority3" and int(r["n_significant"]) >= 1
                for r in summary if r["model_slug"] == slug
            ))

    def test_derive_status_precedence_and_warning_severity(self):
        info = adv._warn("note", "info only", severity="info")
        warn = adv._warn("problem", "warning")
        self.assertEqual(adv._derive_status([info], n_results=3), ("ok", "ok"))
        self.assertEqual(adv._derive_status([warn], n_results=3), ("partial", "warnings: problem"))
        self.assertEqual(adv._derive_status([], n_results=0), ("empty", "0 result rows"))
        self.assertEqual(
            adv._derive_status([], unavailable_detail="no input"), ("unavailable", "no input")
        )
        self.assertEqual(
            adv._derive_status([], skipped_detail="not applicable"), ("skipped", "not applicable")
        )
        self.assertEqual(adv._derive_status([], error_detail="boom"), ("error", "boom"))
        self.assertEqual(adv._derive_status([warn], error_detail="boom")[0], "error")
        self.assertEqual(
            adv._derive_status([warn], n_results=0, unavailable_detail="no input")[0],
            "unavailable",
        )
        self.assertEqual(adv._derive_status([info], n_results=0)[0], "empty")
        with tempfile.TemporaryDirectory() as td:
            m = adv._finish_manifest("x", td, [], {"n_rows": 0}, warnings=[])
            self.assertEqual(m["status"], "empty")
            m = adv._finish_manifest("x", td, [], {"n_rows": 5}, warnings=[warn])
            self.assertEqual(m["status"], "partial")
            m = adv._finish_manifest("x", td, [], {"n_rows": 5}, warnings=[info])
            self.assertEqual(m["status"], "ok")

    def test_empty_and_unavailable_python_step_statuses(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results = root / "results"
            results.mkdir()
            empty_cfg = {"models": [], "steps": {name: True for name in adv.STEP_NAMES}}
            for fn in (
                adv.generate_de_uncertainty,
                adv.generate_enrichment_modules,
                adv.generate_contrast_meta,
                adv.generate_regulator_activity,
            ):
                m, _ = fn(root, results, config=empty_cfg)
                self.assertEqual(m["status"], "skipped", m["step"])
            for fn in (adv.generate_plant_annotation, adv.generate_external_validation):
                m, _ = fn(root, results, config=empty_cfg)
                self.assertEqual(m["status"], "unavailable", m["step"])
            checklist_cfg = {"models": [], "steps": {name: True for name in adv.STEP_NAMES}}
            m, _ = adv.generate_reporting_checklist(root, results, config=checklist_cfg)
            self.assertEqual(m["status"], "ok")

            model_cfg = {
                "models": [{"name": "m1", "slug": "m1"}],
                "steps": {name: True for name in adv.STEP_NAMES},
            }
            for fn in (
                adv.generate_de_uncertainty,
                adv.generate_enrichment_modules,
                adv.generate_contrast_meta,
                adv.generate_regulator_activity,
                adv.generate_external_validation,
            ):
                m, _ = fn(root, results, config=model_cfg)
                self.assertEqual(m["status"], "unavailable", m["step"])

            # Valid manifests + header-only DE tables -> empty (no fabricated ok).
            modern = results / "models" / "m1" / "modern"
            modern.mkdir(parents=True)
            _write(
                modern / "modern_de.manifest.json",
                json.dumps(
                    {
                        "model": "m1",
                        "files": [
                            "de_deseq2_apeglm.tsv",
                            "de_limma_voom.tsv",
                            "de_limma_trend.tsv",
                        ],
                    }
                ),
            )
            _write(modern / "de_deseq2_apeglm.tsv", "gene_id\tlog2FoldChange\tpadj\tlfcSE\tstat\n")
            _write(modern / "de_limma_voom.tsv", "gene_id\tlogFC\tpadj\tt\n")
            _write(modern / "de_limma_trend.tsv", "gene_id\tlogFC\tpadj\tt\n")
            m, _ = adv.generate_de_uncertainty(root, results, config=model_cfg)
            self.assertEqual(m["status"], "empty")
            self.assertEqual(m["n_detail_rows"], 0)

    def test_warning_level_issues_yield_partial(self):
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _add_advanced_fixture(td)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            cfg["plant_annotation"] = {"tf_mapping": str(root / "missing_mapping.tsv")}
            m, _ = adv.generate_plant_annotation(root, results, config=cfg)
            self.assertEqual(m["status"], "partial")
            self.assertIn("missing_external_mapping", m["status_detail"])

    def test_reporting_checklist_reflects_manifest_status_and_labels(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results = root / "results"
            cases = {
                "de_uncertainty": "ok",
                "enrichment_modules": "partial",
                "pathway_activity_de": "empty",
                "plant_annotation": "unavailable",
                "regulator_activity": "error",
                "contrast_meta": "skipped",
            }
            for sid, mstatus in cases.items():
                d = results / sid
                d.mkdir(parents=True)
                manifest = {
                    "schema_version": 1,
                    "step": sid,
                    "status": mstatus,
                    "status_detail": f"{sid} {mstatus}",
                }
                if sid in ("plant_annotation", "regulator_activity"):
                    manifest.update(
                        {
                            "evidence_level": "exploratory",
                            "method_class": "exploratory",
                            "method_label": f"{sid} exploratory label",
                        }
                    )
                _write(d / f"{sid}.manifest.json", json.dumps(manifest))
            cfg = {"models": [], "steps": {sid: True for sid in cases}}
            m, out = adv.generate_reporting_checklist(root, results, config=cfg)
            self.assertEqual(m["step"], "reporting_checklist")
            with open(out / "reporting_checklist.tsv", encoding="utf-8") as fh:
                rows = {r["item"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(rows["step:de_uncertainty"]["status"], "ok")
            self.assertIn("manifest status=ok", rows["step:de_uncertainty"]["value"])
            for sid in ("enrichment_modules", "pathway_activity_de", "plant_annotation"):
                self.assertEqual(rows[f"step:{sid}"]["status"], "warning", sid)
                self.assertIn(f"manifest status={cases[sid]}", rows[f"step:{sid}"]["value"])
            self.assertEqual(rows["step:regulator_activity"]["status"], "error")
            self.assertIn("manifest status=error", rows["step:regulator_activity"]["value"])
            self.assertIn("evidence_level=exploratory", rows["step:regulator_activity"]["note"])
            self.assertIn("method_class=exploratory", rows["step:regulator_activity"]["note"])
            self.assertIn("evidence_level=exploratory", rows["step:plant_annotation"]["note"])
            self.assertEqual(rows["step:contrast_meta"]["status"], "skipped")
            self.assertEqual(rows["step:isoform_dtu"]["status"], "not_configured")

    def test_isoform_unavailable_manifest_contract(self):
        self.assertIn("isoform_dtu", adv.STEP_NAMES)
        self.assertIn("isoform_dtu", adv.R_STEP_SCRIPTS)


if __name__ == "__main__":
    unittest.main()
