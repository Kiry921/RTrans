import gzip
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "benchmarks"))
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import run_fixture as rf  # noqa: E402
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402


def _load_checker():
    spec = importlib.util.spec_from_file_location(
        "check_e2e_fixture_module", ROOT / "bin" / "check_e2e_fixture.py"
    )
    module = importlib.util.module_from_spec(spec)
    assert spec is not None and spec.loader is not None
    spec.loader.exec_module(module)
    return module


class InferentialFixtureCiWiringTests(unittest.TestCase):
    def test_lockfile_e2e_job_runs_inferential_fixture_with_bounded_timeout(self):
        ci = yaml.safe_load(
            (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        )
        self.assertIn("lockfile-e2e", ci["jobs"])
        job = ci["jobs"]["lockfile-e2e"]
        self.assertIn("timeout-minutes", job)
        steps = job["steps"]
        runs = "\n".join(str(s.get("run", "")) for s in steps)
        self.assertIn("--profile ci_inferential", runs)
        self.assertIn("lock-e2e-inferential", runs)
        self.assertIn("snakemake all --cores 2", runs)
        self.assertIn("bin/check_results.py", runs)
        self.assertIn("bin/check_run.py", runs)
        self.assertIn("bin/check_e2e_fixture.py", runs)
        self.assertIn("--profile ci_inferential", runs)
        self.assertNotIn("workflow/envs/rtrans.yaml", str(steps[0]))

        run_steps = [
            s for s in steps
            if "--profile ci_inferential" in str(s.get("run", ""))
            and "snakemake all --cores 2" in str(s.get("run", ""))
        ]
        self.assertEqual(len(run_steps), 1)
        self.assertIn("timeout-minutes", run_steps[0])
        self.assertLessEqual(int(run_steps[0]["timeout-minutes"]), 30)

        uploads = [
            s for s in steps
            if str(s.get("uses", "")).startswith("actions/upload-artifact@")
        ]
        self.assertEqual(len(uploads), 1)
        upload = uploads[0]
        self.assertEqual(upload.get("if"), "always()")
        path = str(upload["with"]["path"])
        for needle in (
            "lock-e2e-work/snakemake.log",
            "lock-e2e-work/results/",
            "lock-e2e-inferential/snakemake.log",
            "lock-e2e-inferential/config/",
            "lock-e2e-inferential/logs/",
            "lock-e2e-inferential/results/",
            "lock-e2e-inferential/.snakemake/log/",
        ):
            self.assertIn(needle, path)

    def test_pinned_lockfile_contains_inferential_dependencies(self):
        lock = (ROOT / "workflow" / "envs" / "rtrans.lock.linux-64.txt").read_text(
            encoding="utf-8"
        )
        for pkg in (
            "bioconductor-deseq2-",
            "bioconductor-apeglm-",
            "bioconductor-limma-",
            "bioconductor-edger-",
            "bioconductor-fgsea-",
            "bioconductor-gsva-",
            "bioconductor-clusterprofiler-",
            "bioconductor-enrichplot-",
        ):
            self.assertIn(pkg, lock, pkg)

    def test_inferential_fixture_documented(self):
        doc = (ROOT / "docs" / "validation" / "inferential_e2e_fixture.md").read_text(
            encoding="utf-8"
        )
        for needle in (
            "ci_inferential",
            "benchmarks/run_fixture.py generate",
            "bin/check_results.py",
            "bin/check_run.py",
            "bin/check_e2e_fixture.py",
            "timeout-minutes: 25",
            "if: always()",
            "rtrans.lock.linux-64.txt",
        ):
            self.assertIn(needle, doc, needle)
        bench = (ROOT / "benchmarks" / "README.md").read_text(encoding="utf-8")
        for needle in ("ci_inferential", "--profile ci_inferential", "issue #55"):
            self.assertIn(needle, bench, needle)


class InferentialFixtureProfileTests(unittest.TestCase):
    def test_profile_defines_small_inferential_contract(self):
        profile, _ = rf.load_profile("ci_inferential")
        self.assertEqual(profile["name"], "ci_inferential")
        self.assertEqual(len(profile["samples"]), 8)
        self.assertEqual(profile["n_genes"], 100)
        self.assertEqual([m["slug"] for m in profile["models"]], ["condition", "batch"])
        self.assertEqual(
            profile["features"],
            ["deseq2", "limma_voom", "limma_trend", "edger_ql", "fgsea", "gsva", "plots"],
        )
        cond = [s["Condition"] for s in profile["samples"]]
        batch = [s["Batch"] for s in profile["samples"]]
        self.assertEqual(cond.count("control"), 4)
        self.assertEqual(cond.count("treatment"), 4)
        self.assertEqual(batch.count("A"), 4)
        self.assertEqual(batch.count("B"), 4)
        sets = profile["gene_sets"]
        self.assertEqual(
            [s["term_id"] for s in sets],
            ["BENCH_SET_COND_UP", "BENCH_SET_COND_DOWN", "BENCH_SET_BATCH_UP"],
        )
        self.assertEqual([s["size"] for s in sets], [10, 10, 10])

    def test_generated_inferential_project_is_deterministic_and_valid(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            a = rf.generate_project("ci_inferential", tmp / "a", link_mode="copy")
            b = rf.generate_project("ci_inferential", tmp / "b", link_mode="copy")
            for rel in (
                "config/config.yaml",
                "config/samples.tsv",
                "benchmark_fixture.json",
                "data/counts/ci_ctrl_1.txt",
                "data/counts/ci_treat_4.txt",
                "resources/annotation_cache/bench/annotation.tsv",
                "resources/annotation_cache/bench/annotation.manifest.json",
                "resources/annotation_cache/bench/sets/bench_sets.tsv.gz",
            ):
                self.assertEqual((a / rel).read_bytes(), (b / rel).read_bytes(), rel)

            cfg = yaml.safe_load((a / "config" / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(cfg["organism"]["profile"], "custom")
            self.assertFalse(cfg["organism"]["legacy"])
            self.assertEqual(cfg["modern_de"]["features"], [
                "deseq2", "limma_voom", "limma_trend", "edger_ql", "fgsea", "gsva", "plots"
            ])
            self.assertEqual([m["slug"] for m in cfg["models"]], ["condition", "batch"])
            validate_workflow_config(cfg, a)
            plan = build_analysis_plan(cfg, a)
            for step in (
                "prepare", "de", "heatmaps", "indetails", "kegg_viz", "summaries",
                "enrichment_go_classic",
            ):
                self.assertFalse(plan["steps"][step]["enabled"], step)
                self.assertEqual(
                    plan["skip_reasons"][step]["code"], "not_applicable_for_organism", step
                )
            for step in (
                "modern_de", "modern_de_design", "modern_de_de",
                "modern_de_genesets", "modern_de_plots", "de_comparison",
                "enrichplot_viz", "qc", "reports", "dashboard", "overview",
                "run_manifest",
            ):
                self.assertTrue(plan["steps"][step]["enabled"], step)

            # Gene sets map to the deterministic signal blocks.
            with gzip.open(
                a / "resources" / "annotation_cache" / "bench" / "sets" / "bench_sets.tsv.gz",
                "rt", encoding="utf-8",
            ) as fh:
                lines = fh.read().splitlines()
            self.assertEqual(lines[0], "term_id\tterm_name\tgene_id")
            sets = {}
            for line in lines[1:]:
                term_id, term_name, gene = line.split("\t")
                sets.setdefault(term_id, []).append(gene)
            self.assertEqual(sets["BENCH_SET_COND_UP"], [f"BENCH{i:04d}" for i in range(1, 11)])
            self.assertEqual(sets["BENCH_SET_COND_DOWN"], [f"BENCH{i:04d}" for i in range(11, 21)])
            self.assertEqual(sets["BENCH_SET_BATCH_UP"], [f"BENCH{i:04d}" for i in range(31, 41)])

            counts = {}
            for path in sorted((a / "data" / "counts").glob("*.txt")):
                rows = {}
                for line in path.read_text(encoding="utf-8").splitlines():
                    gene, value = line.split("\t")
                    rows[gene] = int(value)
                counts[path.stem] = rows
            self.assertEqual(len(counts), 8)

            def mean(samples, gene):
                return sum(counts[s][gene] for s in samples) / len(samples)

            ctrl = [f"ci_ctrl_{i}" for i in range(1, 5)]
            treat = [f"ci_treat_{i}" for i in range(1, 5)]
            for gene in sets["BENCH_SET_COND_UP"]:
                self.assertGreater(mean(treat, gene), 2.0 * mean(ctrl, gene), gene)
            for gene in sets["BENCH_SET_COND_DOWN"]:
                self.assertGreater(mean(ctrl, gene), 2.0 * mean(treat, gene), gene)
            samples_profile = rf.load_profile("ci_inferential")[0]["samples"]
            batch_a = [s["sample"] for s in samples_profile if s["Batch"] == "A"]
            batch_b = [s["sample"] for s in samples_profile if s["Batch"] == "B"]
            for gene in sets["BENCH_SET_BATCH_UP"]:
                self.assertGreater(mean(batch_b, gene) / mean(batch_a, gene), 1.15, gene)


class InferentialVerifierHelperTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = _load_checker()

    def test_deseq2_apeglm_metadata_accepts_applied_and_flags_fallback(self):
        good = {
            "deseq2_output_file": "de_deseq2_apeglm.tsv",
            "deseq2_shrinkage": {
                "requested": "apeglm",
                "actual": "apeglm",
                "applied": True,
                "fallback": False,
                "method_label": "DESeq2 + apeglm",
                "output_file": "de_deseq2_apeglm.tsv",
            },
        }
        problems = []
        self.mod.check_deseq2_apeglm_metadata(good, problems, "m")
        self.assertEqual(problems, [])

        fallback = {
            "deseq2_output_file": "de_deseq2_mle.tsv",
            "deseq2_shrinkage": {
                "requested": "apeglm",
                "actual": "MLE",
                "applied": False,
                "fallback": True,
                "method_label": "DESeq2 (MLE log2FC; apeglm failed)",
                "output_file": "de_deseq2_mle.tsv",
            },
        }
        problems = []
        self.mod.check_deseq2_apeglm_metadata(fallback, problems, "m")
        joined = "\n".join(problems)
        for needle in ("actual", "applied", "fallback", "method_label", "output_file"):
            self.assertIn(needle, joined)
        self.assertTrue(any("de_deseq2_apeglm.tsv" in p for p in problems))

        problems = []
        self.mod.check_deseq2_apeglm_metadata({}, problems, "m")
        self.assertTrue(any("deseq2_shrinkage" in p for p in problems))

    def test_edger_ql_metadata_accepts_valid_and_flags_missing_or_fallback(self):
        good = {
            "edger_ql_version": "4.10.7",
            "edger_ql_output_file": "de_edger_ql.tsv",
            "edger_ql_effect": "Conditiontreatment",
            "edger_ql_coefficient": "Conditiontreatment",
            "edger_ql": {
                "method": "edger_ql",
                "package": "edgeR",
                "package_version": "4.10.7",
                "package_provenance": {"edgeR": "4.10.7", "R": "4.5.3"},
                "normalization": {
                    "method": "TMM",
                    "function_name": "edgeR::normLibSizes",
                    "fallback": False,
                },
                "robust": True,
                "legacy": False,
                "fallback": False,
                "dispersion": {"method": "estimateDisp", "robust": True},
                "ql_fit": {"method": "glmQLFit", "robust": True, "legacy": False},
                "test": {
                    "method": "glmQLFTest",
                    "statistic": "F",
                    "adjust_method": "BH",
                    "sort_by": "none",
                },
                "effect": {
                    "mode": "coefficient",
                    "label": "Conditiontreatment",
                    "coefficient": "Conditiontreatment",
                    "logfc_scale": "log2",
                },
                "output_file": "de_edger_ql.tsv",
            },
        }
        problems = []
        self.mod.check_edger_ql_metadata(
            good, problems, "m", expected_effect="Conditiontreatment"
        )
        self.assertEqual(problems, [])

        bad = json.loads(json.dumps(good))
        bad["edger_ql"]["fallback"] = True
        bad["edger_ql"]["legacy"] = True
        bad["edger_ql"]["normalization"]["function_name"] = "edgeR::calcNormFactors"
        bad["edger_ql"]["normalization"]["fallback"] = True
        bad["edger_ql"]["normalization"]["fallback_reason"] = None
        problems = []
        self.mod.check_edger_ql_metadata(bad, problems, "m")
        joined = "\n".join(problems)
        for needle in ("fallback", "legacy", "normalization fallback"):
            self.assertIn(needle, joined)

        missing = {}
        problems = []
        self.mod.check_edger_ql_metadata(missing, problems, "m")
        self.assertTrue(any("edger_ql" in p for p in problems))

    def test_effect_direction_rows_detects_reversed_direction(self):
        spec = self.mod.INFERENTIAL_MODEL_SPECS["condition"]
        rows = []
        for i in range(1, 101):
            gene = f"BENCH{i:04d}"
            lfc = 2.0 if i <= 10 else (-2.0 if i <= 20 else 0.1)
            rows.append({
                "gene_id": gene,
                "log2FoldChange": str(lfc),
                "log2FoldChange_MLE": str(lfc * 1.2),
                "padj": "0.001" if i <= 20 else "0.9",
            })
        problems = []
        self.mod.check_effect_direction_rows(
            rows, ["log2FoldChange", "log2FoldChange_MLE"], spec, "condition", problems
        )
        self.assertEqual(problems, [])

        reversed_rows = []
        for row in rows:
            item = dict(row)
            item["log2FoldChange"] = str(-float(row["log2FoldChange"]))
            item["log2FoldChange_MLE"] = str(-float(row["log2FoldChange_MLE"]))
            reversed_rows.append(item)
        problems = []
        self.mod.check_effect_direction_rows(
            reversed_rows, ["log2FoldChange", "log2FoldChange_MLE"], spec, "condition", problems
        )
        self.assertTrue(any("effect direction wrong" in p for p in problems))

        low_sig = [dict(r, padj="0.9") for r in rows]
        problems = []
        self.mod.check_effect_direction_rows(low_sig, ["log2FoldChange"], spec, "condition", problems)
        self.assertTrue(any("padj < 0.05" in p for p in problems))

    def test_fgsea_and_gsva_helpers_verify_direction_and_labels(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fgsea_path = tmp / "fgsea_bench_sets.tsv"
            fgsea_path.write_text(
                "pathway\tpathway_name\tpval\tpadj\tES\tNES\tsize\n"
                "BENCH_SET_COND_UP\tup\t0.001\t0.01\t0.8\t2.1\t10\n"
                "BENCH_SET_COND_DOWN\tdown\t0.002\t0.02\t-0.8\t-2.0\t10\n"
                "BENCH_SET_BATCH_UP\tbatch\t0.4\t0.6\t0.1\t0.2\t10\n",
                encoding="utf-8",
            )
            spec = self.mod.INFERENTIAL_MODEL_SPECS["condition"]
            features = ["fgsea", "gsva"]
            problems = []
            self.mod._check_fgsea_table(fgsea_path, spec, features, problems, label="fgsea")
            self.assertEqual(problems, [])
            fgsea_path.write_text(
                "pathway\tpathway_name\tpval\tpadj\tES\tNES\tsize\n"
                "BENCH_SET_COND_UP\tup\t0.001\t0.01\t-0.8\t-2.1\t10\n"
                "BENCH_SET_COND_DOWN\tdown\t0.002\t0.02\t-0.8\t-2.0\t10\n"
                "BENCH_SET_BATCH_UP\tbatch\t0.4\t0.6\t0.1\t0.2\t10\n",
                encoding="utf-8",
            )
            problems = []
            self.mod._check_fgsea_table(fgsea_path, spec, features, problems, label="fgsea")
            self.assertTrue(any("NES direction wrong for BENCH_SET_COND_UP" in p for p in problems))

            samples = [f"ci_ctrl_{i}" for i in range(1, 5)] + [
                f"ci_treat_{i}" for i in range(1, 5)
            ]
            header = ["gene_set"] + samples
            rows = []
            for term_id, ctrl_val, treat_val in (
                ("BENCH_SET_COND_UP", 0.0, 1.0),
                ("BENCH_SET_COND_DOWN", 1.0, 0.0),
                ("BENCH_SET_BATCH_UP", 0.5, 0.5),
            ):
                row = [term_id] + [str(ctrl_val)] * 4 + [str(treat_val)] * 4
                rows.append("\t".join(row))
            gsva_path = tmp / "gsva_bench_sets.tsv"
            gsva_path.write_text(
                "\t".join(header) + "\n" + "\n".join(rows) + "\n", encoding="utf-8"
            )
            spec_groups = dict(spec)
            spec_groups["high_samples"] = samples[4:]
            spec_groups["low_samples"] = samples[:4]
            problems = []
            self.mod._check_gsva_table(
                gsva_path, spec_groups, features, {}, problems, label="gsva"
            )
            self.assertEqual(problems, [])

            bad_rows = list(rows)
            bad_rows[0] = "\t".join(["BENCH_SET_COND_UP"] + ["1.0"] * 4 + ["0.0"] * 4)
            gsva_path.write_text(
                "\t".join(header) + "\n" + "\n".join(bad_rows) + "\n", encoding="utf-8"
            )
            problems = []
            self.mod._check_gsva_table(
                gsva_path, spec_groups, features, {}, problems, label="gsva"
            )
            self.assertTrue(any("GSVA direction wrong for BENCH_SET_COND_UP" in p for p in problems))

    def test_verify_project_generated_unrun_inferential_fails_fast(self):
        with tempfile.TemporaryDirectory() as td:
            project = rf.generate_project("ci_inferential", Path(td) / "proj", link_mode="copy")
            problems = self.mod.verify_project(project, expected_profile="ci_inferential")
            joined = "\n".join(problems)
            self.assertIn("condition: modern_de.manifest.json", joined)
            self.assertIn("batch: modern_de.manifest.json", joined)
            self.assertIn("de_comparison.manifest.json", joined)
            self.assertNotIn("two_sample_log2fc_only", joined)

            smoke_problem = self.mod.verify_project(project, expected_profile="ci_smoke")
            self.assertTrue(any("benchmark_fixture profile" in p for p in smoke_problem))

            unknown = self.mod.verify_project(project, expected_profile="nope")
            self.assertTrue(any("unknown fixture profile" in p for p in unknown))

            missing = self.mod.verify_project(Path(td) / "missing",
                                              expected_profile="ci_inferential")
            self.assertEqual(missing, [f"project directory not found: {Path(td) / 'missing'}"])


if __name__ == "__main__":
    unittest.main()
