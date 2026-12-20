import csv
import gzip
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
import compare_fixtures as cf  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402
from analysis_plan import build_analysis_plan  # noqa: E402


class BenchmarkFixtureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defaults_data, cls.defaults = rf.load_resource_defaults()

    def test_profiles_define_three_workloads(self):
        desc, _ = rf.load_profile("descriptive")
        rep, _ = rf.load_profile("replicated")
        many, _ = rf.load_profile("many_model")

        self.assertEqual(desc["name"], "descriptive")
        self.assertEqual(len(desc["samples"]), 2)
        self.assertEqual([m["slug"] for m in desc["models"]], ["condition", "contrast2"])
        self.assertEqual(desc["n_genes"], 120)
        for m in desc["models"]:
            vals = [s[m["name"]] for s in desc["samples"]]
            self.assertEqual(len(set(vals)), 2)
            self.assertEqual(len(vals), 2)

        self.assertEqual(rep["name"], "replicated")
        self.assertEqual(len(rep["samples"]), 8)
        self.assertEqual(len(rep["models"]), 2)
        for m in rep["models"]:
            vals = [s[m["name"]] for s in rep["samples"]]
            self.assertEqual(vals.count(vals[0]), 4)
            self.assertEqual(len(set(vals)), 2)

        self.assertEqual(many["name"], "many_model")
        self.assertEqual(len(many["samples"]), 8)
        self.assertEqual(len(many["models"]), 9)
        for m in many["models"]:
            vals = [str(s[m["name"]]) for s in many["samples"]]
            self.assertEqual(len(set(vals)), 2, m["name"])
            first_level_count = sum(1 for v in vals if v == vals[0])
            self.assertEqual(first_level_count, 4, m["name"])
            self.assertEqual(vals.count(vals[0]), 4, m["name"])

        # issue #34: representative workload profile
        representative, _ = rf.load_profile("representative")
        self.assertEqual(representative["name"], "representative")
        self.assertEqual(len(representative["samples"]), 24)
        self.assertEqual(len(representative["models"]), 3)
        self.assertEqual(representative["n_genes"], 2000)
        self.assertEqual(representative["features"],
                         ["deseq2", "limma_voom", "limma_trend", "plots"])
        self.assertTrue({
            "deseq2", "limma_voom", "limma_trend"
        }.issubset(set(representative["features"])))

        for prof in (desc, rep, many):
            self.assertIn("deseq2", prof["features"])
            self.assertIn("limma_voom", prof["features"])
            self.assertIn("fgsea", prof["features"])

    def test_profiles_are_valid_yaml_and_unknown_profile_fails(self):
        with self.assertRaises(SystemExit):
            rf.load_profile("no_such_profile")
        with self.assertRaises(SystemExit):
            rf.validate_profile({"name": "x", "samples": [], "models": [], "n_genes": 1})

    def test_resource_defaults_config_keys(self):
        resources = rf.resource_config_from_defaults(self.defaults)
        self.assertEqual(resources["de_threads"], 1)
        self.assertEqual(resources["de_mem_mb"], 12000)
        self.assertEqual(resources["modern_de_threads"], 1)
        self.assertEqual(resources["modern_de_mem_mb"], 16000)
        self.assertEqual(resources["annotation_mem_mb"], 16000)
        self.assertEqual(resources["wgcna_threads"], 4)
        self.assertEqual(resources["wgcna_mem_mb"], 32000)
        self.assertEqual(resources["report_mem_mb"], 8000)
        # keys without config_key are not emitted into config resources
        self.assertNotIn("benchmark_summary", resources)

    def test_generated_project_is_valid_and_self_contained(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            out = tmp / "descriptive"
            project = rf.generate_project("descriptive", out, link_mode="copy")
            self.assertEqual(project, out)
            for rel in (
                "Snakefile",
                "workflow/rules/benchmarks.smk",
                "workflow/scripts/summarize_benchmarks.py",
                "reports/model_report.qmd",
                "config/config.yaml",
                "config/samples.tsv",
                "benchmark_fixture.json",
                "resources/annotation_cache/bench/annotation.tsv",
                "resources/annotation_cache/bench/annotation.manifest.json",
                "resources/annotation_cache/bench/sets/bench_sets.tsv.gz",
            ):
                self.assertTrue((out / rel).exists(), rel)

            cfg = yaml.safe_load((out / "config" / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(cfg["organism"]["profile"], "custom")
            self.assertEqual(cfg["organism"]["code"], "bench")
            self.assertFalse(cfg["organism"]["legacy"])
            self.assertEqual(cfg["organism"]["gene_sets"], ["bench_sets"])
            self.assertEqual([m["slug"] for m in cfg["models"]], ["condition", "contrast2"])
            self.assertEqual(cfg["modern_de"]["gene_sets"], ["bench_sets"])
            self.assertIn("deseq2", cfg["modern_de"]["features"])
            self.assertTrue(cfg["steps"]["modern_de"])
            self.assertFalse(cfg["steps"]["prepare"])
            self.assertFalse(cfg["steps"]["annotation_coverage"])
            self.assertEqual(cfg["resources"]["modern_de_mem_mb"], 16000)
            self.assertEqual(cfg["resources"]["de_threads"], 1)

            # No workflow network/mutation side effects; generated config is valid.
            validate_workflow_config(cfg, out)
            plan = build_analysis_plan(cfg, out)
            self.assertTrue(plan["steps"]["modern_de"]["enabled"])
            self.assertTrue(plan["steps"]["de_comparison"]["enabled"])
            self.assertTrue(plan["steps"]["enrichplot_viz"]["enabled"])
            self.assertTrue(plan["steps"]["cross_model"]["enabled"])
            self.assertTrue(plan["steps"]["qc"]["enabled"])
            self.assertTrue(plan["steps"]["reports"]["enabled"])
            self.assertFalse(plan["steps"]["prepare"]["enabled"])
            self.assertFalse(plan["steps"]["annotation_coverage"]["enabled"])
            self.assertEqual(len(plan["models"]), 2)

            # Sample table and headerless count files.
            with open(out / "config" / "samples.tsv", "r", encoding="utf-8") as fh:
                header = fh.readline().rstrip("\n").split("\t")
            self.assertEqual(header, ["Sample names", "Condition", "Contrast2"])
            counts_dir = out / "data" / "counts"
            files = sorted(p.name for p in counts_dir.glob("*.txt"))
            self.assertEqual(files, ["desc_ctrl.txt", "desc_treat.txt"])
            first_line = (counts_dir / "desc_ctrl.txt").read_text(encoding="utf-8").splitlines()[0]
            parts = first_line.split("\t")
            self.assertEqual(len(parts), 2)
            self.assertTrue(parts[0].startswith("BENCH"))
            self.assertGreaterEqual(int(parts[1]), 1)
            all_lines = (counts_dir / "desc_ctrl.txt").read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(all_lines), 120)
            # Headerless: first line must not be a header.
            self.assertNotIn("gene", all_lines[0].lower())

            ann_lines = (out / "resources" / "annotation_cache" / "bench" / "annotation.tsv").read_text(
                encoding="utf-8").splitlines()
            self.assertEqual(ann_lines[0].split("\t")[:3], ["gene_id", "symbol", "description"])
            with gzip.open(
                out / "resources" / "annotation_cache" / "bench" / "sets" / "bench_sets.tsv.gz",
                "rt", encoding="utf-8",
            ) as fh:
                set_header = fh.readline().strip().split("\t")
                self.assertEqual(set_header, ["term_id", "term_name", "gene_id"])
                n_set_rows = sum(1 for _ in fh)
            self.assertEqual(n_set_rows, 6 * 15)
            manifest = json.loads(
                (out / "resources" / "annotation_cache" / "bench" / "annotation.manifest.json").read_text(
                    encoding="utf-8")
            )
            self.assertEqual(manifest["code"], "bench")
            self.assertIn("bench_sets", manifest["collections"])
            meta = json.loads((out / "benchmark_fixture.json").read_text(encoding="utf-8"))
            self.assertEqual(meta["profile"], "descriptive")
            self.assertEqual(meta["n_models"], 2)
            self.assertEqual(meta["n_genes"], 120)
            # annotation manifest written last (newer than config)
            self.assertGreaterEqual(
                (out / "resources" / "annotation_cache" / "bench" / "annotation.manifest.json").stat().st_mtime_ns,
                (out / "config" / "config.yaml").stat().st_mtime_ns,
            )

    def test_generator_is_deterministic_and_refuses_overwrite_without_force(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            a = tmp / "a"
            b = tmp / "b"
            rf.generate_project("replicated", a, link_mode="copy")
            rf.generate_project("replicated", b, link_mode="copy")
            for rel in (
                "config/config.yaml",
                "config/samples.tsv",
                "data/counts/ctrl_1.txt",
                "data/counts/treat_4.txt",
                "resources/annotation_cache/bench/annotation.tsv",
                "resources/annotation_cache/bench/annotation.manifest.json",
            ):
                self.assertEqual((a / rel).read_bytes(), (b / rel).read_bytes(), rel)
            with self.assertRaises(SystemExit):
                rf.generate_project("replicated", a, link_mode="copy")
            # --force rewrites deterministic files
            rf.generate_project("replicated", a, link_mode="copy", force=True)

    def test_generate_project_supports_symlink_mode_or_falls_back(self):
        # auto mode must succeed on every platform (symlink if allowed, else copy)
        with tempfile.TemporaryDirectory() as td:
            out = rf.generate_project("descriptive", Path(td) / "auto", link_mode="auto")
            self.assertTrue((out / "Snakefile").exists())
            self.assertTrue((out / "workflow" / "rules" / "common.smk").exists())

    def test_many_model_project_has_expected_models_and_counts(self):
        with tempfile.TemporaryDirectory() as td:
            out = rf.generate_project("many_model", Path(td) / "many", link_mode="copy")
            cfg = yaml.safe_load((out / "config" / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(len(cfg["models"]), 9)
            self.assertEqual(
                [m["slug"] for m in cfg["models"]],
                ["condition"] + [f"response{i}" for i in range(2, 10)],
            )
            validate_workflow_config(cfg, out)
            self.assertEqual(len(list((out / "data" / "counts").glob("*.txt"))), 8)

    def test_build_snakemake_args(self):
        args = rf.build_snakemake_args("/tmp/fixture", cores=4, target="all")
        self.assertEqual(args[:5], ["snakemake", "--snakefile", "Snakefile", "--cores", "4"])
        self.assertIn("--benchmark-extended", args)
        self.assertEqual(args[-1], "all")
        args2 = rf.build_snakemake_args(
            "/tmp/fixture", cores=2, target="modern_de_all",
            benchmark_extended=False, extra_args=("--forcerun", "modern_de"),
        )
        self.assertNotIn("--benchmark-extended", args2)
        self.assertEqual(args2[-3:], ["--forcerun", "modern_de", "modern_de_all"])

    def test_compare_fixtures_explicit_missing_and_ok(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            # one project with a synthetic summary
            proj = tmp / "proj1"
            sdir = proj / "logs" / "benchmarks" / "summary"
            sdir.mkdir(parents=True)
            (sdir / "benchmark_summary.manifest.json").write_text(
                json.dumps({
                    "status": "ok",
                    "unattributable_job_count": 0,
                    "excluded_job_count": 0,
                }),
                encoding="utf-8",
            )
            with open(sdir / "benchmark_by_rule.tsv", "w", encoding="utf-8", newline="") as fh:
                writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
                writer.writerow([
                    "rule", "category", "model_count", "job_count",
                    "elapsed_total_s", "elapsed_share_pct", "cpu_total_s",
                    "peak_rss_mb", "peak_uss_mb", "peak_pss_mb",
                    "io_in_total_bytes", "io_out_total_bytes",
                ])
                writer.writerow(["modern_de", "de", "2", "2", "10", "62.5", "12",
                                 "500", "400", "350", "100", "200"])
                writer.writerow(["report", "reports", "2", "2", "6", "37.5", "2",
                                 "80", "60", "55", "0", "10"])
            out = tmp / "comparison"
            result = cf.write_comparison(
                [
                    cf.load_project("replicated", proj),
                    cf.load_project("descriptive", tmp / "missing"),
                ],
                out,
            )
            profiles = {r["profile"]: r for r in result["profiles"]}
            self.assertEqual(profiles["replicated"]["status"], "ok")
            self.assertEqual(profiles["replicated"]["n_rules"], 2)
            self.assertAlmostEqual(profiles["replicated"]["elapsed_total_s"], 16.0)
            self.assertEqual(profiles["replicated"]["peak_rss_mb"], 500.0)
            self.assertEqual(profiles["replicated"]["unattributable_job_count"], 0)
            self.assertEqual(profiles["descriptive"]["status"], "missing_summary")
            self.assertIsNone(profiles["descriptive"]["elapsed_total_s"])
            self.assertIsNone(profiles["descriptive"]["unattributable_job_count"])
            md = (out / "comparison.md").read_text(encoding="utf-8")
            self.assertIn("replicated", md)
            self.assertIn("missing_summary", md)
            self.assertIn("NA", md)
            with open(out / "comparison.tsv", "r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertTrue(any(r["profile"] == "descriptive" and r["status"] == "missing_summary"
                                for r in rows))
            self.assertTrue(any(r["profile"] == "replicated" and r["rule"] == "modern_de"
                                for r in rows))

    def test_baseline_template_is_explicitly_unmeasured(self):
        template = yaml.safe_load(
            (ROOT / "benchmarks" / "baselines" / "measured_baseline.template.yaml").read_text(
                encoding="utf-8")
        )
        self.assertEqual(template["status"], "unmeasured")
        self.assertIsNone(template["measured_on"])
        for prof in ("descriptive", "replicated", "many_model", "representative"):
            self.assertIsNone(template["profiles"][prof])


if __name__ == "__main__":
    unittest.main()
