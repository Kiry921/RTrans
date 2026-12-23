import csv
import gzip
import json
import sys
import tempfile
import unittest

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
        ("G1", [100, 110, 20, 22]), ("G2", [90, 95, 18, 20]),
        ("G3", [80, 85, 15, 17]), ("G4", [70, 75, 12, 14]),
        ("G5", [60, 65, 10, 12]), ("G6", [20, 22, 90, 95]),
        ("G7", [30, 31, 80, 82]), ("G8", [40, 42, 70, 72]),
        ("TF1", [85, 90, 16, 18]), ("TF2", [55, 60, 11, 13]),
    ]:
        counts_rows.append([gid] + vals)
    counts_path = root / "inputs" / "counts.tsv"
    _write(counts_path, _tsv(["gene_id", "S1", "S2", "S3", "S4"], counts_rows))
    samples_path = root / "inputs" / "samples.tsv"
    _write(samples_path, _tsv(["Sample names", "Condition"],
                              [["S1", "A"], ["S2", "A"], ["S3", "B"], ["S4", "B"]]))
    # shared DB fake members
    db = root / "shared_db"
    _write(db / "members.tsv", _tsv(
        ["family_id", "profile_key", "code", "gene_id", "protein_id"],
        [["OG1", "arabidopsis", "ath", "AT1G01010", "AT1G01010.1"],
         ["OG1", "medicago", "mtr", "MTR1G01010", "MTR1G01010.1"]],
    ))
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    cfg["counts"] = {"dir": str(root / "inputs"), "suffix": ".tsv",
                     "table": str(counts_path)}
    cfg["samples"] = str(samples_path)
    cfg["gene_families"] = {"sources": "auto", "shared_db": {"path": str(db)}}
    cfg["contrast_meta"] = {
        "contrast_groups": {"org": ["org_a_vs_control", "org_b_vs_control"]},
        "padj_threshold": 0.05, "lfc_threshold": 1.0,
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
                    new_rows.append(line + f"\t{0.25}\t{lfc/0.25:.4f}")
                new_rows.append("\t".join(["TF1", "2.0", "0.001", "TF1", "0.2", "10.0"]))
                new_rows.append("\t".join(["TF2", "-1.5", "0.002", "TF2", "0.2", "-7.5"]))
                p.write_text("\n".join(new_rows) + "\n", encoding="utf-8")
            else:
                if "t" not in header:
                    new_rows = [rows[0] + "\tt"]
                    for line in rows[1:]:
                        vals = line.split("\t")
                        lfc = float(vals[1])
                        new_rows.append(line + f"\t{lfc/0.25:.4f}")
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

            m, out = adv.generate_enrichment_modules(root, results, config=cfg)
            self.assertEqual(m["step"], "enrichment_modules")
            self.assertGreater(m["n_modules"], 0)
            self.assertTrue((out / "enrichment_modules.tsv").is_file())

            m, out = adv.generate_plant_annotation(root, results, config=cfg)
            self.assertEqual(m["step"], "plant_annotation")
            with open(out / "functional_annotations.tsv", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertTrue(any("MYB" in r["tf_family"] for r in rows))
            self.assertTrue(any("GH28" in r["cazy_family"] for r in rows))

            m, out = adv.generate_regulator_activity(root, results, config=cfg)
            self.assertEqual(m["step"], "regulator_activity")
            self.assertTrue((out / "regulator_activity.tsv.gz").is_file())
            self.assertTrue((out / "tf_targets_used.tsv.gz").is_file())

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

    def test_plantregmap_orthology_prior_projection_and_evidence_filter(self):
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _add_advanced_fixture(td)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            # produce plant_annotation tf_family table for TF1/TF2
            adv.generate_plant_annotation(root, results, config=cfg, config_path=config_path)
            # shared orthogroups: OG1 includes TF1/G1/G2, OG2 TF2/G3/G4, OG3 G5/G6
            db = root / "shared_db"
            _write(db / "members.tsv", _tsv(
                ["family_id", "profile_key", "code", "gene_id", "protein_id"],
                [
                    ["OG1", "arabidopsis", "ath", "AT1G01010", "AT1G01010.1"],
                    ["OG1", "arabidopsis", "ath", "AT1G01011", "AT1G01011.1"],
                    ["OG2", "arabidopsis", "ath", "AT1G02010", "AT1G02010.1"],
                    ["OG3", "arabidopsis", "ath", "AT1G03010", "AT1G03010.1"],
                    ["OG1", "medicago", "mtr", "MTR1G01010", "MTR1G01010.1"],
                ],
            ))
            gf_dir = results / "gene_families"
            gf_dir.mkdir(parents=True, exist_ok=True)
            _write(gf_dir / "gene_families.tsv", _tsv(
                ["family_id", "family_name", "family_source", "family_source_version", "gene_id", "gene_symbol"],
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
            ))
            _write(gf_dir / "gene_families.manifest.json", json.dumps({"files": ["gene_families.tsv"]}))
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
            m, out = adv.generate_regulator_activity(root, results, config=cfg, config_path=config_path)
            self.assertEqual(m["prior_source"], "plantregmap_orthology")
            self.assertEqual(m["prior_info"]["n_family_pairs"], 2)
            self.assertEqual(m["prior_info"]["evidence_filter"], ["chip-seq", "funtfbs", "literature"])
            self.assertEqual(m["n_tfs_with_prior"], 2)
            with gzip.open(out / "tf_targets_used.tsv.gz", "rt", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            targets = {}
            for r in rows:
                targets.setdefault(r["tf_id"], set()).add(r["target_id"])
                self.assertEqual(r["prior_source"], "plantregmap_orthology")
            self.assertEqual(targets["TF1"], {"TF2", "G3", "G4"})
            self.assertEqual(targets["TF2"], {"G5", "G6"})
            self.assertFalse(any(w["code"] == "coexpression_prior_fallback" for w in m["warnings"]))

    def test_isoform_unavailable_manifest_contract(self):
        self.assertIn("isoform_dtu", adv.STEP_NAMES)
        self.assertIn("isoform_dtu", adv.R_STEP_SCRIPTS)


if __name__ == "__main__":
    unittest.main()
