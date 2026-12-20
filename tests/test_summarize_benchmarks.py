import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import summarize_benchmarks as sb  # noqa: E402


def write_bench(path, header, rows, delimiter="\t"):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [delimiter.join(header)]
    for row in rows:
        lines.append(delimiter.join(str(x) for x in row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def read_tsv(path):
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


STANDARD_HEADER = [
    "s", "h:m:s", "max_rss", "max_vms", "max_uss", "max_pss",
    "io_in", "io_out", "mean_load", "cpu_time",
]


class SummarizeBenchmarksTests(unittest.TestCase):
    def test_normal_standard_format_and_manifest_sizes(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bench = tmp / "benchmarks"
            out = tmp / "summary"
            write_bench(
                bench / "qc.tsv", STANDARD_HEADER,
                [["2.5", "0:00:02.5", "120.5", "200.0", "100.0", "90.0",
                  "1000", "2048", "80.0", "2.0"]],
            )
            write_bench(
                bench / "models" / "m1" / "modern_de.tsv", STANDARD_HEADER,
                [["10.0", "0:00:10", "512.0", "700.0", "450.0", "410.0",
                  "4096", "8192", "150.0", "12.5"]],
            )
            write_bench(
                bench / "models" / "m1" / "report.tsv", STANDARD_HEADER,
                [["4.0", "0:00:04", "64.0", "128.0", "50.0", "48.0",
                  "512", "1024", "50.0", "1.0"]],
            )
            result = sb.write_benchmark_summary(
                out_dir=out, benchmarks_dir=bench,
                resources_config={"modern_de_mem_mb": 16000},
                now="2026-01-01T00:00:00+00:00",
            )
            manifest = result["manifest"]
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["job_count"], 3)
            self.assertEqual(manifest["scanned_file_count"], 3)
            self.assertEqual(manifest["error_count"], 0)
            self.assertEqual(manifest["warning_count"], 0)
            self.assertEqual(manifest["resources_config"], {"modern_de_mem_mb": 16000})
            self.assertEqual(
                sorted(manifest["files"]),
                sorted([sb.SUMMARY_TSV, sb.BY_RULE_TSV, sb.JOBS_TSV, sb.HTML_REPORT]),
            )
            for name in manifest["files"]:
                fp = out / name
                self.assertTrue(fp.exists(), name)
                self.assertGreater(fp.stat().st_size, 0)
                self.assertEqual(manifest["file_sizes"][name], fp.stat().st_size)
            self.assertTrue((out / sb.MANIFEST_JSON).exists())

            summary = read_tsv(out / sb.SUMMARY_TSV)
            self.assertEqual(len(summary), 3)
            # sorted by elapsed total descending
            self.assertEqual([r["rule"] for r in summary],
                             ["modern_de", "report", "qc"])
            modern = summary[0]
            self.assertEqual(modern["model"], "m1")
            self.assertEqual(modern["category"], "de")
            self.assertEqual(modern["job_count"], "1")
            self.assertAlmostEqual(float(modern["elapsed_total_s"]), 10.0)
            self.assertAlmostEqual(float(modern["elapsed_share_pct"]), 10.0 / 16.5 * 100, places=4)
            self.assertAlmostEqual(float(modern["peak_rss_mb"]), 512.0)
            self.assertAlmostEqual(float(modern["peak_uss_mb"]), 450.0)
            self.assertAlmostEqual(float(modern["peak_pss_mb"]), 410.0)
            self.assertAlmostEqual(float(modern["cpu_total_s"]), 12.5)
            self.assertAlmostEqual(float(modern["io_in_total_bytes"]), 4096.0)
            self.assertAlmostEqual(float(modern["io_out_total_bytes"]), 8192.0)
            self.assertEqual(modern["n_missing_cpu"], "0")

            by_rule = read_tsv(out / sb.BY_RULE_TSV)
            self.assertEqual([r["rule"] for r in by_rule], ["modern_de", "report", "qc"])
            self.assertAlmostEqual(
                sum(float(r["elapsed_total_s"]) for r in by_rule), 16.5
            )
            self.assertAlmostEqual(
                sum(float(r["elapsed_share_pct"]) for r in by_rule), 100.0, places=5
            )

            jobs = read_tsv(out / sb.JOBS_TSV)
            self.assertEqual(len(jobs), 3)
            self.assertTrue(all(j["status"] == "ok" for j in jobs))

            html_text = (out / sb.HTML_REPORT).read_text(encoding="utf-8")
            self.assertIn("RTrans benchmark summary", html_text)
            self.assertIn("modern_de", html_text)
            self.assertIn("modern_de_mem_mb", html_text)
            self.assertIn("status <span class=\"badge ok\">ok</span>", html_text)

            manifest_disk = json.loads((out / sb.MANIFEST_JSON).read_text(encoding="utf-8"))
            self.assertEqual(manifest_disk["status"], "ok")
            self.assertEqual(manifest_disk["files"], manifest["files"])

    def test_multi_row_jobs_and_many_models_aggregation(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bench = tmp / "benchmarks"
            out = tmp / "summary"
            # One benchmark file with two jobs (aggregation must sum and max).
            write_bench(
                bench / "models" / "m1" / "modern_de.tsv", STANDARD_HEADER,
                [
                    ["2.0", "0:00:02", "100", "120", "90", "80", "10", "20", "50", "1.0"],
                    ["3.0", "0:00:03", "300", "350", "250", "200", "30", "40", "75", "2.5"],
                ],
            )
            for i in range(12):
                write_bench(
                    bench / "models" / f"model_{i:02d}" / "de.tsv", STANDARD_HEADER,
                    [[str(1.0 + i), "0:00:01", str(50 + i), "60", "40", "35",
                      "0", "0", "10", "0.5"]],
                )
            result = sb.write_benchmark_summary(out, bench, now="2026-01-01T00:00:00+00:00")
            self.assertEqual(result["manifest"]["status"], "ok")
            self.assertEqual(result["manifest"]["job_count"], 14)
            by_rule = read_tsv(out / sb.BY_RULE_TSV)
            modern = next(r for r in by_rule if r["rule"] == "modern_de")
            self.assertEqual(modern["model_count"], "1")
            self.assertEqual(modern["job_count"], "2")
            self.assertAlmostEqual(float(modern["elapsed_total_s"]), 5.0)
            self.assertAlmostEqual(float(modern["elapsed_mean_s"]), 2.5)
            self.assertAlmostEqual(float(modern["elapsed_max_s"]), 3.0)
            self.assertAlmostEqual(float(modern["peak_rss_mb"]), 300.0)
            self.assertAlmostEqual(float(modern["cpu_total_s"]), 3.5)
            de = next(r for r in by_rule if r["rule"] == "de")
            self.assertEqual(de["model_count"], "12")
            self.assertEqual(de["job_count"], "12")
            # sum 1..12 = 78
            self.assertAlmostEqual(float(de["elapsed_total_s"]), 78.0)
            self.assertAlmostEqual(float(de["elapsed_max_s"]), 12.0)
            summary = read_tsv(out / sb.SUMMARY_TSV)
            self.assertEqual(len(summary), 13)

    def test_alternate_extended_columns_and_wildcard_model(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bench = tmp / "benchmarks"
            out = tmp / "summary"
            extended_header = [
                "job", "rule", "wildcards", "threads",
                "s", "h:m:s", "max_rss", "max_vms", "max_uss", "max_pss",
                "io_in", "io_out", "mean_load", "cpu_time",
            ]
            write_bench(
                bench / "extended_job.tsv", extended_header,
                [["job1", "modern_de", "model=m_ext, db=go", "2",
                  "5.0", "0:00:05", "256", "300", "200", "180",
                  "1MB", "512KB", "120.5", "6.0"]],
            )
            write_bench(
                bench / "models" / "m2" / "qc.tsv",
                ["h:m:s", "max_rss", "cpu_time"],
                [["0:00:03", "64", "1.5"]],
            )
            result = sb.write_benchmark_summary(out, bench, now="2026-01-01T00:00:00+00:00")
            manifest = result["manifest"]
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["job_count"], 2)
            # Minimal alternate columns produce explicit warnings (not silent).
            self.assertGreaterEqual(manifest["warning_count"], 1)
            self.assertTrue(any("missing optional benchmark column" in i["message"]
                                for i in manifest["issues"]))
            files_detail = {d["file"]: d for d in manifest["files_detail"]}
            self.assertEqual(files_detail["models/m2/qc.tsv"]["status"], "ok")
            self.assertIn("max_vms", files_detail["models/m2/qc.tsv"]["missing_columns"])
            summary = read_tsv(out / sb.SUMMARY_TSV)
            ext = next(r for r in summary if r["model"] == "m_ext")
            self.assertEqual(ext["rule"], "modern_de")
            self.assertAlmostEqual(float(ext["elapsed_total_s"]), 5.0)
            self.assertAlmostEqual(float(ext["peak_rss_mb"]), 256.0)
            self.assertAlmostEqual(float(ext["io_in_total_bytes"]), 1024.0 ** 2)
            self.assertAlmostEqual(float(ext["io_out_total_bytes"]), 512.0 * 1024)
            self.assertAlmostEqual(float(ext["threads_max"]), 2.0)
            self.assertEqual(ext["n_missing_io"], "0")
            qc = next(r for r in summary if r["rule"] == "qc")
            self.assertEqual(qc["model"], "m2")
            self.assertAlmostEqual(float(qc["elapsed_total_s"]), 3.0)
            self.assertEqual(qc["n_missing_io"], "1")
            self.assertEqual(qc["io_in_total_bytes"], "NA")
            # Missing metrics must be NA, never zero.
            self.assertEqual(qc["peak_pss_mb"], "NA")
            self.assertEqual(qc["n_missing_cpu"], "0")
            self.assertEqual(qc["cpu_total_s"], "1.5")

    def test_empty_and_missing_directory_are_explicit(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bench = tmp / "benchmarks"
            bench.mkdir()
            out = tmp / "summary"
            result = sb.write_benchmark_summary(out, bench, now="2026-01-01T00:00:00+00:00")
            manifest = result["manifest"]
            self.assertEqual(manifest["status"], "empty")
            self.assertEqual(manifest["job_count"], 0)
            self.assertGreaterEqual(manifest["warning_count"], 1)
            self.assertTrue(any("no benchmark files" in i["message"] for i in manifest["issues"]))
            self.assertTrue((out / sb.MANIFEST_JSON).exists())
            html_text = (out / sb.HTML_REPORT).read_text(encoding="utf-8")
            self.assertIn("No rows", html_text)
            self.assertEqual(read_tsv(out / sb.SUMMARY_TSV), [])
            self.assertEqual(read_tsv(out / sb.BY_RULE_TSV), [])

            missing = tmp / "does_not_exist"
            result2 = sb.write_benchmark_summary(tmp / "summary2", missing,
                                                 now="2026-01-01T00:00:00+00:00")
            self.assertEqual(result2["manifest"]["status"], "empty")
            self.assertTrue(any("not found" in i["message"]
                                for i in result2["manifest"]["issues"]))
            # --strict treats empty as non-ok
            rc = sb.main([
                "--benchmarks-dir", str(bench),
                "--out-dir", str(tmp / "summary3"),
                "--strict",
            ])
            self.assertEqual(rc, 2)

    def test_broken_and_partial_files(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bench = tmp / "benchmarks"
            out = tmp / "summary"
            write_bench(
                bench / "models" / "m1" / "de.tsv", STANDARD_HEADER,
                [["1.0", "0:00:01", "10", "20", "5", "4", "0", "0", "1", "0.5"]],
            )
            (bench / "models" / "m2").mkdir(parents=True, exist_ok=True)
            (bench / "models" / "m2" / "de.tsv").write_text("", encoding="utf-8")
            (bench / "garbage.tsv").write_text("not a benchmark file\n", encoding="utf-8")
            write_bench(
                bench / "bad_rows.tsv",
                STANDARD_HEADER,
                [["1.0", "0:00:01", "10"], ["abc", "0:00:01", "10", "20", "5", "4", "0", "0", "1", "0.5"]],
            )
            result = sb.write_benchmark_summary(out, bench, now="2026-01-01T00:00:00+00:00")
            manifest = result["manifest"]
            self.assertEqual(manifest["status"], "partial")
            self.assertEqual(manifest["job_count"], 1)
            self.assertGreaterEqual(manifest["error_count"], 3)
            erred = [i for i in manifest["issues"] if i["severity"] == "error"]
            self.assertTrue(any("empty" in i["message"] for i in erred))
            self.assertTrue(any("neither `s` nor `h:m:s`" in i["message"] for i in erred))
            self.assertTrue(any("row 2" in i["message"] or "expected 10 fields" in i["message"]
                                for i in erred))
            details = {d["file"]: d for d in manifest["files_detail"]}
            self.assertEqual(details["models/m1/de.tsv"]["status"], "ok")
            self.assertEqual(details["models/m2/de.tsv"]["status"], "error")
            self.assertEqual(details["garbage.tsv"]["status"], "error")
            self.assertEqual(details["bad_rows.tsv"]["status"], "error")
            # Good job still summarized; errors are visible in manifest/HTML.
            summary = read_tsv(out / sb.SUMMARY_TSV)
            self.assertEqual(len(summary), 1)
            self.assertEqual(summary[0]["rule"], "de")
            html_text = (out / sb.HTML_REPORT).read_text(encoding="utf-8")
            self.assertIn("bad_rows.tsv", html_text)

            # All bad -> failed.
            bad_dir = tmp / "all_bad"
            bad_dir.mkdir()
            (bad_dir / "empty.tsv").write_text("", encoding="utf-8")
            result_bad = sb.write_benchmark_summary(
                tmp / "bad_summary", bad_dir, now="2026-01-01T00:00:00+00:00"
            )
            self.assertEqual(result_bad["manifest"]["status"], "failed")
            self.assertEqual(result_bad["manifest"]["job_count"], 0)

    def test_summary_dir_inside_benchmarks_dir_is_not_scanned(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bench = tmp / "benchmarks"
            out = bench / "summary"
            write_bench(
                bench / "qc.tsv", STANDARD_HEADER,
                [["1.0", "0:00:01", "10", "20", "5", "4", "0", "0", "1", "0.5"]],
            )
            first = sb.write_benchmark_summary(out, bench, now="2026-01-01T00:00:00+00:00")
            self.assertEqual(first["manifest"]["status"], "ok")
            self.assertEqual(first["manifest"]["scanned_file_count"], 1)
            second = sb.write_benchmark_summary(out, bench, now="2026-01-01T00:00:00+00:00")
            self.assertEqual(second["manifest"]["status"], "ok")
            self.assertEqual(second["manifest"]["scanned_file_count"], 1)
            self.assertEqual(second["manifest"]["job_count"], 1)

    def test_html_escapes_content(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bench = tmp / "benchmarks"
            out = tmp / "summary"
            write_bench(
                bench / "qc.tsv", STANDARD_HEADER,
                [["1.0", "0:00:01", "10", "20", "5", "4", "0", "0", "1", "0.5"]],
            )
            sb.write_benchmark_summary(
                out, bench, resources_config={"note": "<script>alert(1)</script>"},
                now="2026-01-01T00:00:00+00:00",
            )
            html_text = (out / sb.HTML_REPORT).read_text(encoding="utf-8")
            self.assertNotIn("<script>alert(1)</script>", html_text)
            self.assertIn("&lt;script&gt;alert(1)&lt;/script&gt;", html_text)

    def test_cli_config_and_json_and_strict(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bench = tmp / "benchmarks"
            out = tmp / "summary"
            write_bench(
                bench / "models" / "m1" / "de.tsv", STANDARD_HEADER,
                [["2.0", "0:00:02", "50", "60", "40", "30", "0", "0", "1", "1.0"]],
            )
            cfg = tmp / "config.yaml"
            cfg.write_text("resources:\n  de_threads: 2\n  de_mem_mb: 9000\n", encoding="utf-8")
            script = ROOT / "workflow" / "scripts" / "summarize_benchmarks.py"
            r = subprocess.run(
                [sys.executable, str(script),
                 "--benchmarks-dir", str(bench), "--out-dir", str(out),
                 "--config", str(cfg), "--json", "--strict"],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            manifest = json.loads(r.stdout)
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["resources_config"],
                             {"de_threads": 2, "de_mem_mb": 9000})
            self.assertIn("de_threads", (out / sb.HTML_REPORT).read_text(encoding="utf-8"))

    def test_impossible_cpu_wall_rows_are_reported_and_excluded(self):
        """Issue #33: long-lived Snakemake process CPU must not be summed."""
        extended_header = [
            "s", "h:m:s", "max_rss", "max_vms", "max_uss", "max_pss",
            "io_in", "io_out", "mean_load", "cpu_time",
            "jobid", "rule_name", "wildcards", "params", "threads",
        ]
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bench = tmp / "benchmarks"
            out = tmp / "summary"
            write_bench(
                bench / "run_manifest.tsv", extended_header,
                [["0.31", "0:00:00.31", "130.89", "200", "93.29", "109.59",
                  "0", "0.01", "4855.0", "15.05",
                  "1", "run_manifest", "", "", "1"]],
            )
            write_bench(
                bench / "models" / "m1" / "qc.tsv", extended_header,
                [["2.0", "0:00:02", "95.59", "150", "73.66", "77.95",
                  "0", "0.06", "50.0", "1.0",
                  "2", "qc", "model=m1", "", "1"]],
            )
            result = sb.write_benchmark_summary(out, bench, now="2026-01-01T00:00:00+00:00")
            manifest = result["manifest"]
            self.assertEqual(manifest["status"], "partial")
            self.assertEqual(manifest["job_count"], 1)
            self.assertEqual(manifest["total_job_rows"], 2)
            self.assertEqual(manifest["unattributable_job_count"], 1)
            self.assertEqual(manifest["excluded_job_count"], 1)
            self.assertGreaterEqual(manifest["error_count"], 1)
            attr_issues = [
                i for i in manifest["issues"]
                if "impossible benchmark attribution" in i["message"]
            ]
            self.assertEqual(len(attr_issues), 1)
            self.assertIn("run_manifest.tsv", attr_issues[0]["file"])
            self.assertEqual(len(manifest["unattributable_jobs"]), 1)
            bad = manifest["unattributable_jobs"][0]
            self.assertEqual(bad["rule"], "run_manifest")
            self.assertAlmostEqual(bad["cpu_wall_ratio"], 15.05 / 0.31, places=3)
            self.assertIn("threads=1", bad["error"])
            self.assertEqual(manifest["attribution_policy"]["cpu_wall_tolerance_factor"],
                             sb.CPU_WALL_TOLERANCE_FACTOR)

            # Aggregates contain only the valid qc row; 15.05 CPU is never summed.
            by_rule = read_tsv(out / sb.BY_RULE_TSV)
            self.assertEqual([r["rule"] for r in by_rule], ["qc"])
            qc = by_rule[0]
            self.assertAlmostEqual(float(qc["elapsed_total_s"]), 2.0)
            self.assertAlmostEqual(float(qc["cpu_total_s"]), 1.0)
            self.assertAlmostEqual(float(qc["elapsed_share_pct"]), 100.0)
            summary = read_tsv(out / sb.SUMMARY_TSV)
            self.assertEqual([r["rule"] for r in summary], ["qc"])

            jobs = read_tsv(out / sb.JOBS_TSV)
            self.assertEqual(len(jobs), 2)
            jobs_by_rule = {j["rule"]: j for j in jobs}
            self.assertEqual(jobs_by_rule["run_manifest"]["status"], "unattributable")
            self.assertIn("impossible benchmark attribution",
                          jobs_by_rule["run_manifest"]["error"])
            self.assertEqual(jobs_by_rule["qc"]["status"], "ok")
            self.assertIn("cpu_wall_ratio", jobs[0])

            details = {d["file"]: d for d in manifest["files_detail"]}
            self.assertEqual(details["run_manifest.tsv"]["rows_unattributable"], 1)
            self.assertEqual(details["run_manifest.tsv"]["rows_parsed"], 0)
            self.assertEqual(details["run_manifest.tsv"]["status"], "error")

            html_text = (out / sb.HTML_REPORT).read_text(encoding="utf-8")
            self.assertIn("Unattributable rows (excluded)", html_text)
            self.assertIn("impossible benchmark attribution", html_text)
            # HTML totals exclude the unattributable 15.05 CPU / 0.31 elapsed.
            self.assertIn('<div class="value">1 s</div>', html_text)
            self.assertIn('<div class="value">2 s</div>', html_text)

            # --strict treats impossible attribution as a non-ok summary.
            rc = sb.main([
                "--benchmarks-dir", str(bench),
                "--out-dir", str(tmp / "summary_strict"),
                "--strict",
            ])
            self.assertEqual(rc, 2)

    def test_attribution_validation_respects_threads_and_mean_load(self):
        extended_header = [
            "s", "h:m:s", "max_rss", "max_vms", "max_uss", "max_pss",
            "io_in", "io_out", "mean_load", "cpu_time",
            "jobid", "rule_name", "wildcards", "params", "threads",
        ]
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bench = tmp / "benchmarks"
            out = tmp / "summary"
            # Multi-threaded CPU > wall is plausible within declared threads.
            write_bench(
                bench / "models" / "m1" / "modern_de.tsv", extended_header,
                [
                    ["10.0", "0:00:10", "500", "700", "450", "410",
                     "0", "0", "150.0", "15.0",
                     "1", "modern_de", "model=m1", "", "2"],
                    ["10.0", "0:00:10", "500", "700", "450", "410",
                     "0", "0", "150.0", "30.0",
                     "2", "modern_de", "model=m1", "", "4"],
                ],
            )
            # Exceeds 2 threads * wall time -> impossible.
            write_bench(
                bench / "models" / "m2" / "modern_de.tsv", extended_header,
                [["10.0", "0:00:10", "500", "700", "450", "410",
                  "0", "0", "400.0", "40.0",
                  "3", "modern_de", "model=m2", "", "2"]],
            )
            # Plausible CPU but impossible mean_load (100% per thread).
            write_bench(
                bench / "models" / "m3" / "qc.tsv", extended_header,
                [["2.0", "0:00:02", "50", "60", "40", "30",
                  "0", "0", "1500.0", "1.0",
                  "4", "qc", "model=m3", "", "1"]],
            )
            result = sb.write_benchmark_summary(out, bench, now="2026-01-01T00:00:00+00:00")
            jobs = { (j["rule"], j["model"]): j for j in result["jobs"] }
            self.assertEqual(jobs[("modern_de", "m1")]["status"], "ok")
            self.assertEqual(jobs[("modern_de", "m2")]["status"], "unattributable")
            self.assertEqual(jobs[("qc", "m3")]["status"], "unattributable")
            self.assertIn("mean_load", jobs[("qc", "m3")]["error"])
            manifest = result["manifest"]
            self.assertEqual(manifest["job_count"], 2)
            self.assertEqual(manifest["unattributable_job_count"], 2)
            # Rows with CPU > wall but no threads column stay accepted when
            # plausible for multi-core (multi-core jobs are legitimate without
            # a thread declaration); extreme ratios are still rejected.
            values = {"elapsed_s": 1.0, "cpu_time_s": 4.0, "mean_load": 400.0,
                      "threads": None}
            self.assertIsNone(sb.benchmark_attribution_error(values))
            extreme = {"elapsed_s": 0.31, "cpu_time_s": 15.05,
                       "mean_load": 4855.0, "threads": None}
            self.assertIn(
                "impossible benchmark attribution",
                sb.benchmark_attribution_error(extreme) or "",
            )

    def test_all_unattributable_rows_fail_summary(self):
        extended_header = [
            "s", "h:m:s", "max_rss", "max_vms", "max_uss", "max_pss",
            "io_in", "io_out", "mean_load", "cpu_time", "threads",
        ]
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bench = tmp / "benchmarks"
            out = tmp / "summary"
            write_bench(
                bench / "analysis_plan.tsv", extended_header,
                [["0.07", "0:00:00", "130.77", "200", "93.15", "101.28",
                  "0", "0", "21314.0", "14.92", "1"]],
            )
            result = sb.write_benchmark_summary(out, bench, now="2026-01-01T00:00:00+00:00")
            manifest = result["manifest"]
            self.assertEqual(manifest["status"], "failed")
            self.assertEqual(manifest["job_count"], 0)
            self.assertEqual(manifest["unattributable_job_count"], 1)
            self.assertEqual(read_tsv(out / sb.SUMMARY_TSV), [])
            self.assertEqual(read_tsv(out / sb.BY_RULE_TSV), [])

    def test_infer_rule_model_paths(self):
        self.assertEqual(sb.infer_rule_model("models/m1/modern_de.tsv"),
                         ("modern_de", "m1"))
        self.assertEqual(sb.infer_rule_model("annotation_resources.tsv"),
                         ("annotation_resources", ""))
        self.assertEqual(sb.infer_rule_model("models/m1/enrichment_go_classic.tsv"),
                         ("enrichment_go_classic", "m1"))
        self.assertEqual(sb.rule_category("enrichment_go_classic"), "enrichment")
        self.assertEqual(sb.rule_category("annotation_resources"), "annotation")
        self.assertEqual(sb.rule_category("summary_report"), "reports")
        self.assertEqual(sb.rule_category("dashboard"), "reports")
        self.assertEqual(sb.rule_category("unknown_rule"), "other")


if __name__ == "__main__":
    unittest.main()
