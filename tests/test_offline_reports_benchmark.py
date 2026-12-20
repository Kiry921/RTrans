import json
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "benchmarks"))
import offline_reports_benchmark as bench  # noqa: E402


class OfflineReportsBenchmarkTests(unittest.TestCase):
    def test_smoke_benchmark_records_time_memory_limits_and_browser_load(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td)
            manifest, payload = bench.run_benchmark(
                out, profile="smoke", models=3, genes=30, samples=2,
                split_files=True, include_compare=True, include_de_excel=True,
            )
            self.assertEqual(manifest["status"], "ok", manifest.get("issues"))
            self.assertEqual(manifest["issues"], [])
            self.assertEqual(payload["kind"], bench.BENCH_KIND)
            for name in (bench.BENCH_TSV, bench.BENCH_JSON, bench.BENCH_MANIFEST):
                self.assertTrue((out / name).is_file(), name)
            disk_manifest = json.loads(
                (out / bench.BENCH_MANIFEST).read_text(encoding="utf-8")
            )
            for name in disk_manifest["files"]:
                self.assertEqual(
                    disk_manifest["file_sizes"][name],
                    (out / name).stat().st_size,
                )
            cases = {(c["case"], bool(c.get("split_files"))): c for c in payload["cases"]}
            for key in (
                ("dashboard", False), ("dashboard", True),
                ("gene_lookup", False), ("gene_lookup", True),
                ("compare", False), ("de_excel", False),
            ):
                self.assertIn(key, cases)
                case = cases[key]
                self.assertEqual(case["status"], "ok", case.get("error"))
                self.assertGreater(case["elapsed_s"], 0)
                self.assertGreaterEqual(case["peak_tracemalloc_mb"], 0)
                self.assertGreater(case["output_bytes"], 0)
                self.assertTrue(case.get("limits"))

            dash_inline = cases[("dashboard", False)]
            dash_split = cases[("dashboard", True)]
            self.assertEqual(dash_inline["payload"]["mode"], "inline")
            self.assertEqual(dash_split["payload"]["mode"], "split_files")
            self.assertTrue(dash_split["payload"]["table_chunks_external"])
            self.assertTrue(dash_split["payload"]["rows_staged_once"])
            self.assertGreater(dash_split["payload"]["table_chunk_count"], 0)
            self.assertLess(
                dash_split["payload"]["html_bytes"],
                dash_inline["payload"]["html_bytes"],
            )
            # Explicit truncation is recorded for dashboard/gene_lookup/compare/de_excel.
            for key in (
                ("dashboard", True), ("gene_lookup", True),
                ("compare", False), ("de_excel", False),
            ):
                trunc = cases[key]["truncation"]
                self.assertTrue(trunc.get("any_truncated"), key)

            gl_inline = cases[("gene_lookup", False)]
            gl_split = cases[("gene_lookup", True)]
            self.assertEqual(gl_inline["payload"]["mode"], "inline_chunks")
            self.assertEqual(gl_split["payload"]["mode"], "split_files")
            self.assertGreaterEqual(gl_inline["payload"]["chunk_count"], 1)
            self.assertGreaterEqual(len(gl_split["payload"]["external_chunk_files"]), 1)
            self.assertTrue(gl_split["limits"]["static_table_truncated"])
            self.assertTrue(gl_split["truncation"]["static_gene_table"]["truncated"])

            # Browser-side decode of inline payloads is measured in Python and
            # (when installed) Node; either way the status is explicit.
            for key in (("dashboard", False), ("dashboard", True),
                        ("gene_lookup", False), ("gene_lookup", True)):
                browser = cases[key]["browser_load"]
                py = browser["python"]
                self.assertEqual(py["status"], "ok", py)
                self.assertGreater(py["chunks"], 0)
                self.assertTrue(
                    py.get("main_genes", 0) > 0 or py.get("main_models", 0) > 0
                    or py.get("main_tables", 0) > 0, py
                )
                node = browser["node"]
                self.assertIn(node["status"], ("ok", "unavailable"))
                if node["status"] == "unavailable":
                    self.assertTrue(node.get("reason"))

            compare = cases[("compare", False)]
            self.assertTrue(compare["truncation"]["effect_gene_changes"]["truncated"])
            self.assertGreater(compare["limits"]["effect_gene_rows_total"], 0)
            self.assertLessEqual(
                compare["limits"]["effect_gene_rows_written"],
                compare["limits"]["effect_gene_rows_limit"],
            )

            # TSV report has one row per case and explicit status column.
            lines = (out / bench.BENCH_TSV).read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines), len(payload["cases"]) + 1)
            self.assertIn("browser_python_status", lines[0].split("\t"))
            self.assertIn("truncated", lines[0].split("\t"))

    def test_browser_load_python_simulation_roundtrips_inline_and_split(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            study = bench.generate_study(
                tmp / "study", models=1, genes=12, samples=2, seed=5
            )
            inline = bench.benchmark_dashboard(study, tmp / "out_inline",
                                               split_files=False)
            split = bench.benchmark_dashboard(study, tmp / "out_split",
                                              split_files=True)
            self.assertEqual(inline["status"], "ok")
            self.assertEqual(split["status"], "ok")
            py_inline = inline["browser_load"]["python"]
            py_split = split["browser_load"]["python"]
            self.assertEqual(py_inline["status"], "ok")
            self.assertEqual(py_split["status"], "ok")
            self.assertGreaterEqual(py_split["chunks"], py_inline["chunks"])
            self.assertGreater(py_split["chunks"], 0)
            self.assertGreater(py_split["rows"], 0)
            self.assertEqual(py_inline["main_models"], py_split["main_models"])


if __name__ == "__main__":
    unittest.main()
