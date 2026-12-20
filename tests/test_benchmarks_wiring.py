import re
import unittest

import yaml

from helpers import ROOT


EXPECTED_BENCHMARK_RULES = [
    "analysis_plan", "prepare", "de", "heatmaps", "indetails", "enrichment",
    "topgo_enrichment", "kegg_viz", "profile", "summaries",
    "annotation_resources", "wikipathways_gmt", "annotation_coverage", "qc",
    "modern_de_design", "modern_de_de", "modern_de_genesets", "modern_de_plots",
    "modern_de", "de_comparison", "de_excel", "de_excel_joint", "enrichplot_viz",
    "cross_model", "gene_lookup", "wgcna",
    "report_params", "report", "summary_report_params", "summary_report",
    "dashboard", "run_manifest",
]


def rule_block(text, rule_name):
    pattern = re.compile(
        r"^rule\s+" + re.escape(rule_name) + r"\s*:\s*$.*?(?=^rule\s+|\Z)",
        re.MULTILINE | re.DOTALL,
    )
    m = pattern.search(text)
    return m.group(0) if m else None


class BenchmarksWiringTests(unittest.TestCase):
    def test_snakefile_includes_benchmarks_and_keeps_all_unchanged(self):
        text = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "benchmarks.smk"', text)
        self.assertIn('include: os.path.join(ROOT, "workflow", "rules", "benchmarks.smk")', text)
        bench_smk = (ROOT / "workflow" / "rules" / "benchmarks.smk").read_text(encoding="utf-8")
        self.assertIn("rule benchmarks_all:", bench_smk)
        self.assertIn("benchmark_summary.manifest.json", bench_smk)
        all_block = text[text.index("rule all:"):]
        self.assertIn("all_targets()", all_block)
        self.assertNotIn("benchmarks_all", all_block)
        self.assertNotIn("benchmark_summary", all_block)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        self.assertIn("BENCHMARK_DIR = os.path.join(LOGS, \"benchmarks\")", common)
        self.assertIn("BENCHMARK_SUMMARY_DIR", common)
        self.assertIn("def _root_path(path):", common)
        # summary is opt-in, not part of the default DAG
        pipeline = common[common.index("def pipeline_output_targets():"):
                          common.index("def run_manifest_targets():")]
        self.assertNotIn("benchmark", pipeline)
        all_block_common = common[common.index("def all_targets():"):
                                  common.index("def run_manifest_inputs(")]
        self.assertNotIn("benchmark", all_block_common)

    def test_benchmarked_rules_do_not_use_in_process_run_blocks(self):
        """Issue #33: Snakemake benchmarks ``run:`` blocks as the long-lived
        controller process; every rule that declares ``benchmark:`` must
        execute in an external process (``shell:`` or ``script:``)."""
        rule_files = [ROOT / "Snakefile"] + sorted(
            (ROOT / "workflow" / "rules").glob("*.smk")
        )
        offenders = []
        benchmarked = {}
        for rf in rule_files:
            text = rf.read_text(encoding="utf-8")
            for m in re.finditer(
                r"^rule\s+([A-Za-z0-9_]+)\s*:\s*$.*?(?=^rule\s+|\Z)",
                text, re.MULTILINE | re.DOTALL,
            ):
                name = m.group(1)
                block = m.group(0)
                if not re.search(r"^\s+benchmark:\s*\n", block, re.MULTILINE):
                    continue
                benchmarked[name] = block
                if re.search(r"^\s+run:\s*$", block, re.MULTILINE):
                    offenders.append(name)
                if not re.search(
                    r"^\s+(script|shell):", block, re.MULTILINE
                ):
                    offenders.append(name + " (no external script/shell)")
        self.assertEqual(offenders, [])
        for rule in (
            "analysis_plan", "report_params", "summary_report_params",
            "run_manifest", "dashboard", "de_excel", "de_excel_joint",
        ):
            self.assertIn(rule, benchmarked)
            self.assertIsNotNone(
                re.search(r"^\s+script:", benchmarked[rule], re.MULTILINE),
                msg=rule,
            )

    def test_rule_benchmarks_exist_under_logs_not_results(self):
        rule_dir = ROOT / "workflow" / "rules"
        snakefile = (ROOT / "Snakefile").read_text(encoding="utf-8")
        found = {}
        failures = []
        for smk in sorted(rule_dir.glob("*.smk")):
            text = smk.read_text(encoding="utf-8")
            for m in re.finditer(
                r"^rule\s+([A-Za-z0-9_]+)\s*:\s*$.*?(?=^rule\s+|\Z)",
                text, re.MULTILINE | re.DOTALL,
            ):
                name = m.group(1)
                block = m.group(0)
                bm = re.search(r"^\s+benchmark:\s*\n(\s+[^\n]+)", block, re.MULTILINE)
                if bm:
                    found[name] = bm.group(1)
                    if "RESULTS" in bm.group(1) or "results" in bm.group(1):
                        failures.append((name, "benchmark path references results/"))
                    if "LOGS" not in bm.group(1) or "benchmarks" not in bm.group(1):
                        failures.append((name, "benchmark path not under LOGS/benchmarks"))
        for m in re.finditer(
            r"^rule\s+([A-Za-z0-9_]+)\s*:\s*$.*?(?=^rule\s+|\Z)",
            snakefile, re.MULTILINE | re.DOTALL,
        ):
            name = m.group(1)
            block = m.group(0)
            bm = re.search(r"^\s+benchmark:\s*\n(\s+[^\n]+)", block, re.MULTILINE)
            if bm:
                found[name] = bm.group(1)
                if "LOGS" not in bm.group(1) or "benchmarks" not in bm.group(1):
                    failures.append((name, "benchmark path not under LOGS/benchmarks"))
        for rule in EXPECTED_BENCHMARK_RULES:
            if rule not in found:
                failures.append((rule, "missing benchmark: directive"))
        self.assertEqual(failures, [])
        # Spot-check predictable per-model and global paths.
        self.assertIn('os.path.join(LOGS, "benchmarks", "models", "{model}", "modern_de.tsv")',
                      found["modern_de"])
        for stage in ("design", "de", "genesets", "plots"):
            self.assertIn(
                f'os.path.join(LOGS, "benchmarks", "models", "{{model}}", "modern_de_{stage}.tsv")',
                found[f"modern_de_{stage}"],
            )
        self.assertIn('os.path.join(LOGS, "benchmarks", "models", "{model}", "report.tsv")',
                      found["report"])
        self.assertIn('os.path.join(LOGS, "benchmarks", "annotation_resources.tsv")',
                      found["annotation_resources"])
        self.assertIn('os.path.join(LOGS, "benchmarks", "summary_report.tsv")',
                      found["summary_report"])
        self.assertIn('os.path.join(LOGS, "benchmarks", "models", "{model}", "enrichment_{db}_{kind}.tsv")',
                      found["enrichment"])

    def test_benchmarks_smk_target_and_summarizer_contract(self):
        smk = (ROOT / "workflow" / "rules" / "benchmarks.smk").read_text(encoding="utf-8")
        for needle in (
            "rule benchmark_summary:",
            "unpack(benchmark_summary_inputs)",
            "BENCHMARK_SUMMARY_DIR",
            "benchmark_jobs.tsv",
            "benchmark_summary.tsv",
            "benchmark_by_rule.tsv",
            "benchmark_summary.html",
            "benchmark_summary.manifest.json",
            "from summarize_benchmarks import write_benchmark_summary",
            "resources_config=config.get(\"resources\", {})",
            "rule benchmarks_all:",
        ):
            self.assertIn(needle, smk)
        self.assertIn("mem_mb = 500", smk)
        # Summary inputs skip files inside the summary subdirectory.
        self.assertIn("summary_root", smk)
        self.assertIn("glob", smk)

    def test_resource_defaults_snapshot_matches_rule_fallbacks(self):
        data = yaml.safe_load((ROOT / "benchmarks" / "resource_defaults.yaml").read_text(encoding="utf-8"))
        self.assertEqual(data["schema_version"], 1)
        self.assertEqual(data["status"], "measured_conservative")
        calibration = data["calibration"]
        self.assertEqual(calibration["profile"], "representative")
        self.assertEqual(calibration["defaults_policy"], "retained_conservative_requests")
        self.assertEqual(calibration["recommended_changes"], "none")
        self.assertGreaterEqual(float(calibration["min_default_headroom_x"]), 1.0)
        self.assertTrue((ROOT / calibration["baseline"]).is_file(), calibration["baseline"])
        self.assertTrue((ROOT / calibration["report"]).is_file(), calibration["report"])
        self.assertTrue((ROOT / calibration["raw_summary"]).is_dir(), calibration["raw_summary"])
        defaults = data["defaults"]
        for rule, spec in defaults.items():
            rule_file = ROOT / spec["rule_file"]
            self.assertTrue(rule_file.exists(), rule_file)
            text = rule_file.read_text(encoding="utf-8")
            block = rule_block(text, spec["rule"])
            self.assertIsNotNone(block, f"rule {rule} not found in {spec['rule_file']}")
            # threads
            tinfo = spec["threads"]
            if tinfo.get("config_key"):
                short = tinfo["config_key"].split(".", 1)[1]
                needle = f'get("{short}", {tinfo["default"]})'
                self.assertIn(needle, block, f"{rule} threads fallback drifted")
            else:
                self.assertIsNotNone(
                    re.search(
                        r"^\s+threads:\s*" + re.escape(str(tinfo["default"])) + r"\s*$",
                        block, re.MULTILINE,
                    ),
                    f"{rule} threads literal drifted",
                )
            # mem_mb
            minfo = spec["mem_mb"]
            if minfo.get("config_key"):
                short = minfo["config_key"].split(".", 1)[1]
                needle = f'get("{short}", {minfo["default"]})'
                self.assertIn(needle, block, f"{rule} mem_mb fallback drifted")
            else:
                self.assertIsNotNone(
                    re.search(
                        r"^\s+mem_mb\s*=\s*" + re.escape(str(minfo["default"])) + r"\s*,?\s*$",
                        block, re.MULTILINE,
                    ),
                    f"{rule} mem_mb literal drifted",
                )

    def test_optional_parameters_file_does_not_crash_nonlegacy_dag(self):
        # Non-legacy organisms (custom/plant/...) have no Excel parameters_file;
        # prepare/de rules must not subscript config["parameters_file"] at
        # Snakefile parse time even though those legacy steps are disabled.
        for name in ("prepare.smk", "de.smk"):
            text = (ROOT / "workflow" / "rules" / name).read_text(encoding="utf-8")
            self.assertNotIn('config["parameters_file"]', text)
            self.assertIn('config.get("parameters_file")', text)

    def test_measured_baseline_snapshot_if_present(self):
        path = ROOT / "benchmarks" / "baselines" / "measured_baseline.yaml"
        if not path.exists():
            self.skipTest("no server measurement recorded yet")
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
        self.assertEqual(data["schema_version"], 1)
        self.assertEqual(data["status"], "measured")
        self.assertTrue(data.get("host"))
        self.assertTrue(data.get("measured_on"))
        for prof in ("descriptive", "replicated", "many_model"):
            self.assertIsInstance(data["profiles"][prof], dict)
            self.assertEqual(data["profiles"][prof]["summary_status"], "ok")
            self.assertEqual(
                data["profiles"][prof].get("unattributable_job_count", 0), 0,
                f"{prof} baseline contains unattributable rows",
            )
            # Issue #33: formerly in-process run: rules must not report
            # controller-process CPU above their single-thread wall time.
            for rule in ("analysis_plan", "report_params",
                         "summary_report_params", "run_manifest"):
                entry = (data["profiles"][prof].get("rules") or {}).get(rule)
                if not entry:
                    continue
                cpu = entry.get("cpu_s")
                elapsed = entry.get("elapsed_s")
                if cpu is None or elapsed is None:
                    continue
                self.assertLessEqual(
                    float(cpu), float(elapsed) * 1.25 + 0.05,
                    f"{prof}/{rule} has impossible CPU attribution in baseline",
                )

    def test_defaults_not_changed_without_measurements(self):
        # Issue #11 requires measurements before changing scheduling defaults:
        # these known pre-existing defaults must still be present.
        smk = (ROOT / "workflow" / "rules" / "modern_de.smk").read_text(encoding="utf-8")
        self.assertIn('config.get("resources", {}).get("modern_de_mem_mb", 16000)', smk)
        self.assertIn('config.get("resources", {}).get("modern_de_threads", 1)', smk)
        cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        self.assertEqual(cfg.get("resources", {}).get("de_threads"), 1)
        self.assertEqual(cfg.get("resources", {}).get("wgcna_threads"), 4)


if __name__ == "__main__":
    unittest.main()
