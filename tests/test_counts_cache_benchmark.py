import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "benchmarks"))
import counts_cache_benchmark as b  # noqa: E402


class CountsCacheBenchmarkFixtureTests(unittest.TestCase):
    def test_generate_overlapping_and_disjoint_fixtures(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td)
            gen = b.generate_fixture(
                out, consumers=3, samples=4, genes=30, disjoint_samples=2,
                seed=123, force=True,
            )
            fixture_dir = gen["fixture_dir"]
            self.assertTrue((fixture_dir / "fixture.json").is_file())
            overlap = json.loads(
                (fixture_dir / "overlapping" / "consumers.json").read_text(encoding="utf-8")
            )
            disjoint = json.loads(
                (fixture_dir / "disjoint" / "consumers.json").read_text(encoding="utf-8")
            )
            self.assertEqual(len(overlap), 3)
            self.assertEqual(len(disjoint), 3)
            # Overlapping consumers share sample mapping and count files.
            self.assertEqual({tuple(c["samples"]) for c in overlap},
                             {tuple(overlap[0]["samples"])})
            self.assertEqual(len({c["counts_dir"] for c in overlap}), 1)
            self.assertEqual(len({c["samples_file"] for c in overlap}), 1)
            # Disjoint consumers have distinct samples, dirs and sample lists.
            self.assertEqual(len({tuple(c["samples"]) for c in disjoint}), 3)
            self.assertEqual(len({c["counts_dir"] for c in disjoint}), 3)
            self.assertEqual(len({c["samples_file"] for c in disjoint}), 3)
            for c in overlap + disjoint:
                sfile = (fixture_dir / ("overlapping" if c in overlap else "disjoint")
                         / c["samples_file"])
                self.assertTrue(sfile.is_file(), sfile)
                names = [x for x in sfile.read_text(encoding="utf-8").splitlines() if x]
                self.assertEqual(names, c["samples"])
                cdir = (fixture_dir / ("overlapping" if c in overlap else "disjoint")
                        / c["counts_dir"])
                for s in c["samples"]:
                    f = cdir / f"{s}.txt"
                    self.assertTrue(f.is_file(), f)
                    lines = f.read_text(encoding="utf-8").splitlines()
                    self.assertEqual(len(lines), 30)
                    gene, value = lines[0].split("\t")
                    self.assertTrue(gene.startswith("BENCH"))
                    self.assertGreaterEqual(int(value), 5)

    def test_fixture_is_deterministic_and_requires_force(self):
        with tempfile.TemporaryDirectory() as td:
            a = Path(td) / "a"
            c = Path(td) / "c"
            b.generate_fixture(a, consumers=2, samples=3, genes=20, disjoint_samples=2,
                               seed=7, force=True)
            b.generate_fixture(c, consumers=2, samples=3, genes=20, disjoint_samples=2,
                               seed=7, force=True)
            rel = "overlapping/counts/ov_1.txt"
            self.assertEqual((a / "fixture" / rel).read_bytes(),
                             (c / "fixture" / rel).read_bytes())
            with self.assertRaises(SystemExit):
                b.generate_fixture(a, consumers=2, samples=3, genes=20,
                                   disjoint_samples=2, seed=7, force=False)

    def test_run_benchmark_reports_missing_rscript_without_fabricating_results(self):
        with tempfile.TemporaryDirectory() as td:
            with self.assertRaises(SystemExit) as ctx:
                b.run_benchmark(
                    Path(td) / "bench", consumers=1, samples=2, genes=10,
                    disjoint_samples=2, rscript="definitely_missing_rscript_xyz",
                    repo_root=ROOT,
                )
            self.assertIn("Rscript executable not found", str(ctx.exception))


class CountsCacheBenchmarkSummaryTests(unittest.TestCase):
    def _records(self):
        return [
            {
                "scenario": "overlapping", "mode": "cache", "cache_mode": "auto",
                "consumer": "overlap_01", "status": "miss", "cache_published": True,
                "cache_key": "k1", "elapsed_s": 0.5, "cpu_user_s": 0.4,
                "cpu_sys_s": 0.05, "peak_rss_mb": 80.0, "rchar_bytes": 1000.0,
                "wchar_bytes": 500.0, "read_bytes": 800.0, "write_bytes": 400.0,
                "input_files": 4, "input_bytes": 900, "cache_bytes": 600,
                "n_genes": 10, "n_samples": 4, "matrix_signature": "sigA",
                "hash_algorithm": "sha256", "matrix_equal": True,
            },
            {
                "scenario": "overlapping", "mode": "cache", "cache_mode": "auto",
                "consumer": "overlap_02", "status": "hit", "cache_published": False,
                "cache_key": "k1", "elapsed_s": 0.1, "cpu_user_s": 0.08,
                "cpu_sys_s": 0.01, "peak_rss_mb": 70.0, "rchar_bytes": 700.0,
                "wchar_bytes": 10.0, "read_bytes": 500.0, "write_bytes": 0.0,
                "input_files": 4, "input_bytes": 900, "cache_bytes": 600,
                "n_genes": 10, "n_samples": 4, "matrix_signature": "sigA",
                "hash_algorithm": "sha256", "matrix_equal": True,
            },
            {
                "scenario": "overlapping", "mode": "direct", "cache_mode": "off",
                "consumer": "overlap_01", "status": "disabled", "cache_published": False,
                "cache_key": None, "elapsed_s": 0.4, "cpu_user_s": 0.3,
                "cpu_sys_s": 0.05, "peak_rss_mb": 75.0, "rchar_bytes": 900.0,
                "wchar_bytes": 0.0, "read_bytes": 800.0, "write_bytes": 0.0,
                "input_files": 4, "input_bytes": 900, "cache_bytes": 0,
                "n_genes": 10, "n_samples": 4, "matrix_signature": "sigA",
                "hash_algorithm": None, "matrix_equal": True,
            },
            {
                "scenario": "disjoint", "mode": "cache", "cache_mode": "auto",
                "consumer": "disjoint_01", "status": "miss", "cache_published": True,
                "cache_key": "k2", "elapsed_s": 0.6, "cpu_user_s": 0.5,
                "cpu_sys_s": 0.06, "peak_rss_mb": None, "rchar_bytes": None,
                "wchar_bytes": None, "read_bytes": None, "write_bytes": None,
                "input_files": 2, "input_bytes": 500, "cache_bytes": 400,
                "n_genes": 10, "n_samples": 2, "matrix_signature": "sigB",
                "hash_algorithm": "sha256", "matrix_equal": None,
            },
            {
                "scenario": "small", "mode": "cache", "cache_mode": "auto",
                "consumer": "small_01", "status": "bypassed",
                "cache_published": False, "cache_key": None,
                "cache_auto_policy_decision": "bypass_small_input",
                "cache_auto_policy_threshold_bytes": 1048576,
                "elapsed_s": 0.2, "cpu_user_s": 0.15, "cpu_sys_s": 0.02,
                "peak_rss_mb": 70.0, "rchar_bytes": 500.0, "wchar_bytes": 0.0,
                "read_bytes": 400.0, "write_bytes": 0.0,
                "input_files": 2, "input_bytes": 500, "cache_bytes": 0,
                "n_genes": 10, "n_samples": 2, "matrix_signature": "sigS",
                "hash_algorithm": "sha256", "matrix_equal": True,
            },
            {
                "scenario": "small", "mode": "direct", "cache_mode": "off",
                "consumer": "small_01", "status": "disabled",
                "cache_published": False, "cache_key": None,
                "elapsed_s": 0.2, "cpu_user_s": 0.15, "cpu_sys_s": 0.02,
                "peak_rss_mb": 70.0, "rchar_bytes": 500.0, "wchar_bytes": 0.0,
                "read_bytes": 400.0, "write_bytes": 0.0,
                "input_files": 2, "input_bytes": 500, "cache_bytes": 0,
                "n_genes": 10, "n_samples": 2, "matrix_signature": "sigS",
                "hash_algorithm": None, "matrix_equal": True,
            },
            {
                "scenario": "disjoint", "mode": "direct", "cache_mode": "off",
                "consumer": "disjoint_01", "status": "disabled", "cache_published": False,
                "cache_key": None, "elapsed_s": 0.2, "cpu_user_s": 0.15,
                "cpu_sys_s": 0.02, "peak_rss_mb": None, "rchar_bytes": None,
                "wchar_bytes": None, "read_bytes": None, "write_bytes": None,
                "input_files": 2, "input_bytes": 500, "cache_bytes": 0,
                "n_genes": 10, "n_samples": 2, "matrix_signature": "sigB",
                "hash_algorithm": None, "matrix_equal": None,
            },
        ]

    def test_summarize_records_hits_misses_ratios_and_nas(self):
        result = b.summarize_records(self._records())
        self.assertEqual(result["issues"], [])
        summary = {(r["scenario"], r["mode"]): r for r in result["summary"]}
        ov_cache = summary[("overlapping", "cache")]
        self.assertEqual(ov_cache["cache_hits"], 1)
        self.assertEqual(ov_cache["cache_misses"], 1)
        self.assertEqual(ov_cache["published_entries"], 1)
        self.assertAlmostEqual(ov_cache["elapsed_total_s"], 0.6)
        self.assertAlmostEqual(ov_cache["peak_rss_mb"], 80.0)
        self.assertIs(ov_cache["all_matrices_equal"], True)
        ov_direct = summary[("overlapping", "direct")]
        self.assertEqual(ov_direct["cache_disabled"], 1)
        # Missing memory/IO stays NA instead of zero and is counted explicitly.
        dj_cache = summary[("disjoint", "cache")]
        self.assertIsNone(dj_cache["peak_rss_mb"])
        self.assertEqual(dj_cache["n_missing_memory"], 1)
        self.assertEqual(dj_cache["n_missing_io"], 1)
        sm_cache = summary[("small", "cache")]
        self.assertEqual(sm_cache["cache_bypassed"], 1)
        self.assertEqual(sm_cache["cache_hits"], 0)
        self.assertEqual(sm_cache["cache_misses"], 0)
        self.assertEqual(sm_cache["published_entries"], 0)
        self.assertEqual(sm_cache["n_ok"], 1)
        sm_direct = summary[("small", "direct")]
        self.assertEqual(sm_direct["cache_disabled"], 1)
        comp = {r["scenario"]: r for r in result["comparison"]}
        self.assertAlmostEqual(comp["overlapping"]["elapsed_ratio_cache_vs_direct"], 0.6 / 0.4)
        self.assertEqual(comp["overlapping"]["preferred_by_elapsed"], "direct")
        self.assertEqual(comp["disjoint"]["preferred_by_elapsed"], "direct")
        self.assertAlmostEqual(comp["disjoint"]["elapsed_ratio_cache_vs_direct"], 3.0)
        self.assertIsNone(comp["disjoint"]["io_read_ratio_cache_vs_direct"])

    def test_write_outputs_tsv_markdown_manifest(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td)
            result = b.summarize_records(self._records())
            manifest = b.write_outputs(result, out, meta={"host": "test-host"})
            self.assertEqual(manifest["status"], "ok")
            for name in b.TSV_FILES + (b.MD_FILE,):
                self.assertTrue((out / name).is_file(), name)
                self.assertGreater((out / name).stat().st_size, 0)
            manifest_disk = json.loads(
                (out / b.MANIFEST_FILE).read_text(encoding="utf-8")
            )
            self.assertEqual(manifest_disk["kind"], "rtrans_counts_cache_benchmark")
            self.assertEqual(manifest_disk["status"], "ok")
            self.assertIn("counts_cache_summary.tsv", manifest_disk["files"])
            self.assertIn("file_sizes", manifest_disk)
            with open(out / "counts_cache_benchmark.tsv", "r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(rows), 7)
            self.assertTrue(any(r["status"] == "bypassed" for r in rows))
            overlap_rows = [r for r in rows if r["scenario"] == "overlapping"]
            self.assertTrue(all(r["matrix_equal"] == "true" for r in overlap_rows))
            disjoint_row = [r for r in rows if r["scenario"] == "disjoint"][0]
            self.assertEqual(disjoint_row["matrix_equal"], "NA")
            with open(out / "counts_cache_summary.tsv", "r", encoding="utf-8") as fh:
                srows = list(csv.DictReader(fh, delimiter="\t"))
            dj = [r for r in srows if r["scenario"] == "disjoint" and r["mode"] == "cache"][0]
            self.assertEqual(dj["peak_rss_mb"], "NA")
            sm = [r for r in srows if r["scenario"] == "small" and r["mode"] == "cache"][0]
            self.assertEqual(sm["cache_bypassed"], "1")
            self.assertEqual(sm["cache_mode"], "auto")
            self.assertEqual(dj["rchar_total_bytes"], "NA")
            self.assertEqual(dj["n_missing_memory"], "1")
            md = (out / b.MD_FILE).read_text(encoding="utf-8")
            self.assertIn("overlapping", md)
            self.assertIn("NA", md)
            self.assertIn("Issues", md)

    def test_write_outputs_marks_partial_and_failed(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td)
            rec = {
                "scenario": "overlapping", "mode": "cache", "cache_mode": "auto",
                "consumer": "c1", "status": "miss", "matrix_signature": "sig",
            }
            partial = b.summarize_records([rec, {
                "scenario": "overlapping", "mode": "cache", "cache_mode": "auto",
                "consumer": "c2", "status": "error", "error": "boom",
            }], issues=["overlapping/cache/c2: boom"])
            manifest = b.write_outputs(partial, out)
            self.assertEqual(manifest["status"], "partial")
            self.assertEqual(manifest["issues"], ["overlapping/cache/c2: boom"])
            failed = b.summarize_records([{
                "scenario": "overlapping", "mode": "cache", "consumer": "c1",
                "status": "error", "error": "boom",
            }], issues=["boom"])
            manifest_failed = b.write_outputs(failed, out)
            self.assertEqual(manifest_failed["status"], "failed")

    def test_cli_generate_runs_without_r(self):
        with tempfile.TemporaryDirectory() as td:
            rc = b.main([
                "generate", "--out-dir", td, "--consumers", "2", "--samples", "3",
                "--genes", "15", "--disjoint-samples", "2", "--force",
            ])
            self.assertEqual(rc, 0)
            self.assertTrue((Path(td) / "fixture" / "fixture.json").is_file())

    def test_r_helper_and_docs_exist(self):
        self.assertTrue((ROOT / "benchmarks" / "counts_cache_benchmark.R").is_file())
        helper = (ROOT / "benchmarks" / "counts_cache_benchmark.R").read_text(encoding="utf-8")
        for needle in ("read_counts_validated_cached", "proc.time", "peak_rss_mb",
                       "matrix_signature", "--cache-mode", "/proc/self/io",
                       "cache_auto_policy_decision"):
            self.assertIn(needle, helper, needle)


if __name__ == "__main__":
    unittest.main()
