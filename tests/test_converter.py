import copy
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT, counts_table_for_samples, make_workbook

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from config_validation import validate_workflow_config  # noqa: E402

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"


def run_converter(xlsx, out_dir, *extra):
    return subprocess.run(
        [sys.executable, str(CONVERTER), str(xlsx), "--out-dir", str(out_dir), *extra],
        cwd=ROOT, capture_output=True, text=True,
    )


class ConverterTests(unittest.TestCase):
    def test_repo_example_converts_and_validates(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "config"
            res = run_converter(ROOT / "examples" / "RTrans.parameters.xlsx", out)
            self.assertEqual(res.returncode, 0, res.stderr)
            cfg = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(
                [m["name"] for m in cfg["models"]],
                ["M1c vs M1b", "days to last follow up", "days to recurrence", "Bone vs LN"],
            )
            self.assertTrue(cfg["steps"]["prepare"])
            self.assertTrue(cfg["steps"]["annotation_coverage"])
            self.assertTrue(cfg["steps"]["qc"])
            self.assertTrue(cfg["steps"]["run_manifest"])
            self.assertTrue(cfg["steps"]["cross_model"])
            self.assertEqual(cfg["cross_model"]["padj_threshold"], 0.05)
            self.assertEqual(cfg["cross_model"]["lfc_threshold"], 1.0)
            self.assertEqual(cfg["modern_de"]["gene_sets"], ["H"])
            self.assertIn("consistency", cfg)
            self.assertEqual(cfg["consistency"]["converter"], "rtrans-params-to-yaml.py")
            validate_workflow_config(cfg, ROOT)

    def test_vs_filter_and_custom_organism(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            counts_dir = tmp / "counts"
            counts_dir.mkdir()
            for sample in ("s1", "s2", "s3", "s4"):
                (counts_dir / f"{sample}.counts").write_text(
                    "g1\t1\ng2\t2\n", encoding="utf-8"
                )
            xlsx = make_workbook(
                tmp / "params.xlsx",
                ["Sample names", "Atl_vs_Lev_control__root", "Условие", "STAR_mapped_pct"],
                [["s1", 0, "control", 91.2], ["s2", 1, "drought", 90.5],
                 ["s3", 0, "control", 92.0], ["s4", 1, "drought", 89.8]],
                basic_pairs=[("Species", "other"),
                             ("counts dir", str(counts_dir).replace("\\", "/")),
                             ("counts suffix", ".counts"), ("results dir", "results")],
                organism_rows=[
                    ["profile", "custom"],
                    ["code", "atlant"],
                    ["name", "Linum usitatissimum cv. Atlant"],
                    ["legacy", False],
                    ["msigdb", False],
                    ["ensembl.source", "custom"],
                    ["ensembl.local_path", "/tmp/atlant.gtf"],
                    ["annotation_tsv", "/tmp/atlant.annotation.tsv"],
                    ["gene_sets", "[go_bp, kegg]"],
                ],
            )
            out = tmp / "config"
            res = run_converter(xlsx, out)
            self.assertEqual(res.returncode, 0, res.stderr)
            cfg = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual([m["name"] for m in cfg["models"]], ["Atl_vs_Lev_control__root"])
            self.assertEqual(cfg["steps"]["prepare"], False)
            self.assertEqual(cfg["steps"]["modern_de"], True)
            self.assertEqual(cfg["steps"]["qc"], True)
            self.assertEqual(cfg["steps"]["run_manifest"], True)
            self.assertTrue(cfg["steps"]["cross_model"])
            self.assertEqual(cfg["modern_de"]["gene_sets"], ["go_bp", "kegg"])
            self.assertEqual(cfg["organism"]["profile"], "custom")
            self.assertEqual(cfg["organism"]["code"], "atlant")
            self.assertIn("non-analysis columns excluded", res.stderr)
            validate_workflow_config(cfg, ROOT)

    def test_unknown_explicit_organism_profile_fails(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            xlsx = make_workbook(
                tmp / "params.xlsx",
                ["Sample names", "Condition"], [["s1", "a"], ["s2", "b"]],
                organism_rows=[["profile", "does_not_exist"]],
            )
            res = run_converter(xlsx, tmp / "config")
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("does_not_exist", res.stderr)

    def test_model_design_sheet_and_validation(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            rows = [["s1", "control", 21], ["s2", "control", 22], ["s3", "control", 23],
                    ["s4", "treatment", 22], ["s5", "treatment", 24], ["s6", "treatment", 25]]
            xlsx = make_workbook(
                tmp / "params.xlsx",
                ["Sample names", "Condition", "Age"], rows,
                basic_pairs=[("Species", "human"), ("Models to Test", "Condition")],
                design_rows=[
                    ["# model design test"],
                    ["model", "formula", "coefficient", "contrast_factor",
                     "contrast_numerator", "contrast_denominator", "reference_levels"],
                    ["Condition", "~ Condition + Age", "Conditiontreatment", "", "", "",
                     "Condition=control; Age=young"],
                ],
            )
            out = tmp / "config"
            res = run_converter(xlsx, out)
            self.assertEqual(res.returncode, 0, res.stderr)
            cfg = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            model = cfg["models"][0]
            self.assertEqual(model["formula"], "~ Condition + Age")
            self.assertEqual(model["coefficient"], "Conditiontreatment")
            self.assertEqual(model["reference_levels"], {"Condition": "control", "Age": "young"})
            self.assertNotIn("contrast", model)
            cfg_val = copy.deepcopy(cfg)
            table = counts_table_for_samples(out / "samples.tsv")
            if table is not None:
                cfg_val["counts"]["table"] = str(table).replace("\\", "/")
            validate_workflow_config(cfg_val, ROOT)

            # inline contrast mapping + YAML reference levels mapping
            xlsx2 = make_workbook(
                tmp / "params2.xlsx",
                ["Sample names", "Condition", "Age"], rows,
                basic_pairs=[("Species", "human"), ("Models to Test", "Condition")],
                design_rows=[
                    ["model", "formula", "contrast", "reference_levels"],
                    ["Condition", "~ Condition",
                     "{factor: Condition, numerator: treatment, denominator: control}",
                     "{Condition: control}"],
                ],
            )
            out2 = tmp / "config2"
            res2 = run_converter(xlsx2, out2)
            self.assertEqual(res2.returncode, 0, res2.stderr)
            cfg2 = yaml.safe_load((out2 / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(
                cfg2["models"][0]["contrast"],
                {"factor": "Condition", "numerator": "treatment", "denominator": "control"},
            )
            self.assertEqual(cfg2["models"][0]["reference_levels"], {"Condition": "control"})
            cfg2_val = copy.deepcopy(cfg2)
            table2 = counts_table_for_samples(out2 / "samples.tsv")
            if table2 is not None:
                cfg2_val["counts"]["table"] = str(table2).replace("\\", "/")
            validate_workflow_config(cfg2_val, ROOT)

    def test_model_design_errors(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            rows = [["s1", "control", 21], ["s2", "treatment", 22]]
            base_pairs = [("Species", "human"), ("Models to Test", "Condition")]
            # coefficient + contrast conflict
            xlsx = make_workbook(
                tmp / "conflict.xlsx", ["Sample names", "Condition", "Age"], rows,
                basic_pairs=base_pairs,
                design_rows=[
                    ["model", "formula", "coefficient", "contrast_factor",
                     "contrast_numerator", "contrast_denominator"],
                    ["Condition", "~ Condition + Age", "Conditiontreatment",
                     "Condition", "treatment", "control"],
                ],
            )
            res = run_converter(xlsx, tmp / "c1")
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("not both", res.stderr)
            # unknown model in design sheet
            xlsx2 = make_workbook(
                tmp / "unknown.xlsx", ["Sample names", "Condition", "Age"], rows,
                basic_pairs=base_pairs,
                design_rows=[["model", "formula"], ["NoSuchModel", "~ Age"]],
            )
            res2 = run_converter(xlsx2, tmp / "c2")
            self.assertNotEqual(res2.returncode, 0)
            self.assertIn("NoSuchModel", res2.stderr)
            # incomplete contrast columns
            xlsx3 = make_workbook(
                tmp / "incomplete.xlsx", ["Sample names", "Condition", "Age"], rows,
                basic_pairs=base_pairs,
                design_rows=[
                    ["model", "formula", "contrast_factor", "contrast_numerator"],
                    ["Condition", "~ Condition", "Condition", "treatment"],
                ],
            )
            res3 = run_converter(xlsx3, tmp / "c3")
            self.assertNotEqual(res3.returncode, 0)
            self.assertIn("filled together", res3.stderr)


if __name__ == "__main__":
    unittest.main()
