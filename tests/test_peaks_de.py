"""Tests for opt-in peak-level DE and peak-to-gene aggregation (issue #89)."""

from __future__ import annotations

import copy
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import peaks_de as pd  # noqa: E402
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402
from overview import generate_overview  # noqa: E402
from run_manifest import collect_warnings_and_fallbacks  # noqa: E402

CHECK_RESULTS = ROOT / "bin" / "check_results.py"


def write_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def write_tsv(path, header, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow(row)
    return path


def read_tsv_rows(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def make_root(tmp, samples_text=None):
    root = Path(tmp)
    text = samples_text or (
        "Sample names\tCond\tGroup\n"
        "s1\tctrl\tA\n"
        "s2\tctrl\tA\n"
        "s3\tctrl\tB\n"
        "s4\ttreat\tA\n"
        "s5\ttreat\tA\n"
        "s6\ttreat\tB\n"
    )
    write_text(root / "config" / "samples.tsv", text)
    return root


def base_peaks_table(path):
    return write_tsv(
        path,
        ["peak_id", "s1", "s2", "s3", "s4", "s5", "s6"],
        [
            ["chr1:100-200", 10, 12, 9, 100, 110, 95],
            ["chr1:500-600", 20, 18, 22, 25, 21, 24],
            ["chr2:1000-1100", 5, 6, 4, 50, 55, 45],
            ["chr3:100-200", 1, 2, 1, 2, 1, 2],
        ],
    )


def base_gtf(path):
    return write_text(
        path,
        'chr1\tt\tgene\t150\t400\t.\t+\t.\tgene_id "G1"; gene_name "Gone";\n'
        'chr1\tt\tgene\t550\t700\t.\t-\t.\tgene_id "G2"; gene_name "Gtwo";\n'
        'chr2\tt\tgene\t1050\t1200\t.\t+\t.\tgene_id "G3"; gene_name "Gthree";\n',
    )


def base_config(tmp, **peaks_overrides):
    root = make_root(tmp)
    peaks = base_peaks_table(root / "peaks.tsv")
    gtf = base_gtf(root / "genes.gtf")
    peaks_cfg = {
        "peak_table": str(peaks),
        "gtf": str(gtf),
        "de_engine": "local_welch",
        "aggregation": "most_significant",
        "enrichment_cut": "by_peaks",
        "promoter_upstream": 50,
        "promoter_downstream": 50,
    }
    peaks_cfg.update(peaks_overrides)
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "config/samples.tsv",
        "models": [{"name": "Cond", "slug": "cond"}],
        "steps": {"peaks_de": True},
        "peaks_de": peaks_cfg,
    }
    return root, cfg


class PeakParsingTests(unittest.TestCase):
    def test_parse_peak_id_formats_and_coordinate_systems(self):
        rec, err = pd.parse_peak_id("chr1:1000-2000")
        self.assertIsNone(err)
        self.assertEqual((rec["chrom"], rec["start"], rec["end"], rec["strand"]),
                         ("chr1", 1000, 2000, "."))
        rec, err = pd.parse_peak_id("chr1:1000-2000:+")
        self.assertEqual(rec["strand"], "+")
        rec, err = pd.parse_peak_id("chr1:1000-2000(-)")
        self.assertEqual(rec["strand"], "-")
        rec, err = pd.parse_peak_id("chrUn_gl000220_1500_2500_-")
        self.assertIsNone(err)
        self.assertEqual(rec["chrom"], "chrUn_gl000220")
        self.assertEqual((rec["start"], rec["end"], rec["strand"]), (1500, 2500, "-"))
        rec, err = pd.parse_peak_id("chr1:100-200", coordinate_system="bed")
        self.assertIsNone(err)
        self.assertEqual((rec["start"], rec["end"]), (101, 200))
        rec, err = pd.parse_peak_id("chr1:0-200", coordinate_system="bed")
        self.assertEqual((rec["start"], rec["end"]), (1, 200))
        for bad in (
            "",
            "peak_1",
            "chr1:abc-def",
            "chr1:200-100",
            "chr1:0-100",
            "chr1:100-200:?",
        ):
            _rec, err = pd.parse_peak_id(bad)
            self.assertIsNotNone(err, bad)

    def test_peak_table_coordinate_columns_auto_and_validation(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            path = write_tsv(
                tmp / "peaks.tsv",
                ["chrom", "start", "end", "strand", "s1", "s2"],
                [["chr1", "0", "100", "+", "5", "6"], ["chr1", "200", "300", ".", 7, 8]],
            )
            result, errors, warnings = pd.parse_peaks_table(
                path, coordinate_system="bed", known_samples=["s1", "s2"]
            )
            self.assertEqual(errors, [])
            self.assertEqual(result["peak_format_detected"], "coordinate_columns")
            self.assertEqual(result["peaks"][0]["peak_id"], "chr1:0-100:+")
            self.assertEqual((result["peaks"][0]["start"], result["peaks"][0]["end"]), (1, 100))
            self.assertEqual(result["sample_ids"], ["s1", "s2"])

            bad = write_tsv(
                tmp / "bad.tsv",
                ["peak_id", "s1", "s2"],
                [["chr1:10-20", "1", "-2"], ["chr1:10-20", "3", "4"], ["bad", "1", "2"]],
            )
            result, errors, _ = pd.parse_peaks_table(bad)
            self.assertIsNone(result)
            joined = "\n".join(errors)
            self.assertIn("negative abundance", joined)
            self.assertIn("duplicate peak ID", joined)
            self.assertIn("unsupported peak ID format", joined)

            missing = write_tsv(
                tmp / "missing.tsv",
                ["peak_id", "s1", "s2"],
                [["chr1:10-20", "1", "NA"]],
            )
            result, errors, _ = pd.parse_peaks_table(missing)
            self.assertIsNone(result)
            self.assertIn("missing/non-numeric", errors[0])

            write_tsv(
                tmp / "explicit.csv",
                ["peak_id", "s1", "s2", "s3"],
                [["chr1:10-20", "1", "2", "3"]],
            )
            path = tmp / "explicit.csv"
            path.write_text("peak_id,s1,s2,s3\nchr1:10-20,1,2,3\n", encoding="utf-8")
            result, errors, warnings = pd.parse_peaks_table(
                path, sample_columns=["s1", "s3"], known_samples=["s1", "s2", "s3"]
            )
            self.assertEqual(errors, [])
            self.assertEqual(result["sample_ids"], ["s1", "s3"])
            self.assertEqual(warnings, [])

    def test_gtf_parsing_warnings_and_errors(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            gtf = write_text(
                tmp / "a.gtf",
                '# comment\n'
                'chr1\tt\tgene\t10\t20\t.\t+\t.\tgene_id "G1"; gene_name "One";\n'
                'chr1\tt\tgene\t30\t40\t.\t.\t.\tgene_id "G1";\n'
                'chr1\tt\tgene\t50\t60\t.\t-\t.\tgene_name "NoId";\n'
                'malformed line\n',
            )
            result, errors, warnings = pd.parse_gtf(gtf, feature="gene")
            self.assertEqual(errors, [])
            self.assertEqual(result["n_genes"], 1)
            self.assertEqual(len(result["genes"]), 2)  # two strands kept separately
            codes = {w["code"] for w in warnings}
            self.assertIn("gtf_missing_gene_id", codes)
            self.assertIn("gtf_invalid_rows", codes)
            self.assertIn("gtf_unstranded_genes", codes)

            empty = write_text(tmp / "b.gtf", 'chr1\tt\texon\t1\t2\t.\t+\t.\tgene_id "G";\n')
            result, errors, _ = pd.parse_gtf(empty, feature="gene")
            self.assertIsNone(result)
            self.assertIn("no usable `gene` features", errors[0])
            # Selecting exon merges per gene.
            result, errors, _ = pd.parse_gtf(empty, feature="exon")
            self.assertEqual(errors, [])
            self.assertEqual(result["n_genes"], 1)


class PeakMappingTests(unittest.TestCase):
    def _params(self, **overrides):
        params = dict(pd.DEFAULT_PARAMS)
        params.update({
            "promoter_upstream": 50,
            "promoter_downstream": 50,
            "overlap_mode": "promoter_or_gene_body",
            "strand_rule": "ignore",
            "multi_gene_peak": "assign_all",
            "chromosome_mode": "normalize",
        })
        params.update(overrides)
        return params

    def test_promoter_gene_body_strand_and_strand_rules(self):
        gtf_text = (
            'chr1\tt\tgene\t100\t200\t.\t+\t.\tgene_id "GP"; gene_name "Plus";\n'
            'chr1\tt\tgene\t500\t700\t.\t-\t.\tgene_id "GM"; gene_name "Minus";\n'
        )
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            gtf_path = write_text(tmp / "g.gtf", gtf_text)
            gtf, errors, _ = pd.parse_gtf(gtf_path)
            self.assertEqual(errors, [])
            peaks = [
                {"peak_id": "p_body", "chrom": "chr1", "start": 120, "end": 150, "strand": "+"},
                {"peak_id": "p_prom", "chrom": "chr1", "start": 30, "end": 60, "strand": "+"},
                {"peak_id": "p_minus_prom", "chrom": "chr1", "start": 720, "end": 740, "strand": "-"},
                {"peak_id": "p_anti", "chrom": "chr1", "start": 120, "end": 150, "strand": "-"},
            ]
            # Gene body only: promoter peak does not map.
            _, unmapped, _, _, _, stats = pd.map_peaks_to_genes(
                peaks, gtf, self._params(overlap_mode="gene_body")
            )
            self.assertEqual(stats["unmapped_reasons"].get("no_overlap"), 2)
            # Promoter only (upstream 50, downstream 0): body peak (120-150)
            # does not overlap the [50,100] promoter window; minus-strand TSS
            # window maps 720-740.
            rows, _, _, _, _, stats = pd.map_peaks_to_genes(
                peaks, gtf,
                self._params(overlap_mode="promoter", promoter_downstream=0),
            )
            mapped_pairs = {(r["peak_id"], r["gene_id"]) for r in rows if r["mapped"]}
            self.assertIn(("p_prom", "GP"), mapped_pairs)
            self.assertIn(("p_minus_prom", "GM"), mapped_pairs)
            self.assertNotIn(("p_body", "GP"), mapped_pairs)
            # Antisense and nested flags under ignore.
            rows, _, _, _, _, _ = pd.map_peaks_to_genes(
                peaks, gtf, self._params(overlap_mode="gene_body")
            )
            anti = [r for r in rows if r["peak_id"] == "p_anti" and r["mapped"]]
            self.assertEqual(len(anti), 1)
            self.assertEqual(anti[0]["antisense"], 1)
            # strand_rule=match excludes antisense and unstranded peaks.
            rows, unmapped, _, _, _, stats = pd.map_peaks_to_genes(
                peaks, gtf,
                self._params(overlap_mode="gene_body", strand_rule="match"),
            )
            self.assertNotIn("p_anti", {r["peak_id"] for r in rows if r["mapped"]})
            self.assertEqual(stats["strand_excluded"], 1)
            # strand_rule=opposite maps only the antisense peak for body.
            rows, _, _, _, _, _ = pd.map_peaks_to_genes(
                peaks, gtf,
                self._params(overlap_mode="gene_body", strand_rule="opposite"),
            )
            self.assertEqual(
                {(r["peak_id"], r["gene_id"]) for r in rows if r["mapped"]},
                {("p_anti", "GP")},
            )

    def test_nested_overlapping_multigene_and_multi_policy(self):
        gtf_text = (
            'chr1\tt\tgene\t100\t400\t.\t+\t.\tgene_id "G1"; gene_name "One";\n'
            'chr1\tt\tgene\t300\t600\t.\t+\t.\tgene_id "G2"; gene_name "Two";\n'
        )
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            gtf, errors, _ = pd.parse_gtf(write_text(tmp / "g.gtf", gtf_text))
            self.assertEqual(errors, [])
            peaks = [
                {"peak_id": "p_nested", "chrom": "chr1", "start": 150, "end": 200, "strand": "+"},
                {"peak_id": "p_multi", "chrom": "chr1", "start": 320, "end": 380, "strand": "+"},
                {"peak_id": "p_peak_overlap_1", "chrom": "chr1", "start": 80, "end": 120, "strand": "+"},
                {"peak_id": "p_peak_overlap_2", "chrom": "chr1", "start": 110, "end": 130, "strand": "+"},
            ]
            rows, unmapped, multi, pairs, mapped_genewise, stats = pd.map_peaks_to_genes(
                peaks, gtf, self._params(multi_gene_peak="assign_all")
            )
            self.assertEqual(stats["n_multi_gene_peaks"], 1)
            self.assertEqual(len(multi), 2)
            self.assertEqual(mapped_genewise["G1"], {"p_nested", "p_multi", "p_peak_overlap_1", "p_peak_overlap_2"})
            self.assertIn("G2", mapped_genewise)
            nested = next(r for r in rows if r["peak_id"] == "p_nested" and r["gene_id"] == "G1")
            self.assertEqual(nested["nested_peak_in_gene"], 1)
            self.assertEqual(nested["partial_overlap"], 0)
            self.assertEqual(stats["n_overlapping_peak_pairs"], 1)
            self.assertEqual(pairs[0]["relation"], "partial")
            # Identical/nested peak-pair relation detection.
            pairs2 = pd.find_overlapping_peaks([
                {"peak_id": "a", "chrom": "c", "start": 10, "end": 100, "strand": "."},
                {"peak_id": "b", "chrom": "c", "start": 10, "end": 100, "strand": "."},
                {"peak_id": "c", "chrom": "c", "start": 20, "end": 30, "strand": "."},
            ])
            rels = {(p["peak_id_1"], p["peak_id_2"]): p["relation"] for p in pairs2}
            self.assertEqual(rels[("a", "b")], "identical")
            self.assertEqual(rels[("a", "c")], "nested")
            self.assertEqual(rels[("b", "c")], "nested")
            # multi_gene_peak=exclude reports the peak as unmapped and keeps candidates.
            rows, unmapped, multi, _, mapped_genewise, stats = pd.map_peaks_to_genes(
                peaks, gtf, self._params(multi_gene_peak="exclude")
            )
            self.assertEqual(stats["n_multi_gene_peaks_excluded"], 1)
            self.assertTrue(all(r["assigned"] == 0 for r in multi))
            self.assertNotIn("p_multi", {r["peak_id"] for r in rows if r["mapped"]})
            self.assertIn("p_multi", {r["peak_id"] for r in unmapped})
            self.assertNotIn("p_multi", mapped_genewise.get("G1", set()))

    def test_chromosome_normalization_and_strict_mismatch(self):
        gtf_text = 'chr1\tt\tgene\t100\t200\t.\t+\t.\tgene_id "G1";\n'
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            gtf, _, _ = pd.parse_gtf(write_text(tmp / "g.gtf", gtf_text))
            peaks = [
                {"peak_id": "p1", "chrom": "1", "start": 120, "end": 130, "strand": "."},
                {"peak_id": "p2", "chrom": "chr2", "start": 120, "end": 130, "strand": "."},
            ]
            rows, unmapped, _, _, _, stats = pd.map_peaks_to_genes(
                peaks, gtf, self._params()
            )
            self.assertEqual(stats["chromosome_normalized_matches"], 1)
            self.assertEqual(stats["chromosome_not_in_gtf"], 1)
            self.assertEqual(
                stats["chromosome_normalization_map"], {"1": "chr1"}
            )
            rows, unmapped, _, _, _, stats = pd.map_peaks_to_genes(
                peaks, gtf, self._params(chromosome_mode="strict")
            )
            self.assertEqual(stats["chromosome_normalized_matches"], 0)
            self.assertEqual(stats["chromosome_mismatch"], 1)
            self.assertEqual(stats["chromosome_not_in_gtf"], 1)
            reasons = {r["peak_id"]: r["mapping_reason"] for r in unmapped}
            self.assertEqual(reasons["p1"], "chromosome_mismatch")
            self.assertEqual(reasons["p2"], "chromosome_not_in_gtf")


class AggregationTests(unittest.TestCase):
    def setUp(self):
        self.mapped = {"G1": {"pA", "pB", "pC"}, "G2": {"pD"}}

    def test_most_significant_tie_break_is_deterministic(self):
        peaks = [
            {"peak_id": "pA", "log2FoldChange": 2.0, "pvalue": 0.01, "padj": 0.01, "stat": 1.0},
            {"peak_id": "pB", "log2FoldChange": -3.0, "pvalue": 0.001, "padj": 0.001, "stat": -2.0},
            {"peak_id": "pC", "log2FoldChange": 1.0, "pvalue": 0.001, "padj": 0.001, "stat": 0.5},
            # identical padj/pvalue/|lfc| for pA vs pD tie test below
            {"peak_id": "pD", "log2FoldChange": 2.0, "pvalue": 0.01, "padj": 0.01, "stat": 1.0},
        ]
        rows = pd.aggregate_gene_peaks(["G1", "G2"], peaks, self.mapped, "most_significant", "m")
        by_gene = {r["gene_id"]: r for r in rows}
        # pB and pC tie on padj/pvalue; largest |logFC| picks pB.
        self.assertEqual(by_gene["G1"]["selected_peak_id"], "pB")
        self.assertEqual(by_gene["G1"]["direction"], "down")
        self.assertEqual(by_gene["G1"]["n_peaks_up"], 2)
        self.assertEqual(by_gene["G1"]["n_peaks_down"], 1)
        self.assertEqual(by_gene["G1"]["up_down_conflict"], 1)
        self.assertEqual(by_gene["G2"]["selected_peak_id"], "pD")
        # Tie on padj/pvalue/|lfc| picks lexicographically smallest peak_id.
        tie_mapped = {"G1": {"pB", "pC"}}
        tie_peaks = [
            {"peak_id": "pB", "log2FoldChange": 1.5, "pvalue": 0.02, "padj": 0.04},
            {"peak_id": "pC", "log2FoldChange": -1.5, "pvalue": 0.02, "padj": 0.04},
        ]
        rows = pd.aggregate_gene_peaks(["G1"], tie_peaks, tie_mapped, "most_significant", "m")
        self.assertEqual(rows[0]["selected_peak_id"], "pB")

    def test_max_abs_logfc_tie_break(self):
        peaks = [
            {"peak_id": "pA", "log2FoldChange": 2.0, "pvalue": 0.05, "padj": 0.10},
            {"peak_id": "pB", "log2FoldChange": -2.0, "pvalue": 0.01, "padj": 0.02},
            {"peak_id": "pC", "log2FoldChange": 1.0, "pvalue": 0.001, "padj": 0.001},
            {"peak_id": "pD", "log2FoldChange": None, "pvalue": None, "padj": None},
        ]
        mapped = {"G1": {"pA", "pB", "pC", "pD"}}
        rows = pd.aggregate_gene_peaks(["G1"], peaks, mapped, "max_abs_logfc", "m")
        # pA and pB tie on |logFC|; smaller padj picks pB.
        self.assertEqual(rows[0]["selected_peak_id"], "pB")
        # Tie on |logFC| and padj/pvalue -> smallest peak_id.
        peaks2 = [
            {"peak_id": "pZ", "log2FoldChange": 2.0, "pvalue": 0.05, "padj": 0.1},
            {"peak_id": "pY", "log2FoldChange": -2.0, "pvalue": 0.05, "padj": 0.1},
        ]
        rows = pd.aggregate_gene_peaks(
            ["G1"], peaks2, {"G1": {"pZ", "pY"}}, "max_abs_logfc", "m"
        )
        self.assertEqual(rows[0]["selected_peak_id"], "pY")

    def test_average_logfc_descriptive_no_pvalues(self):
        peaks = [
            {"peak_id": "pA", "log2FoldChange": 2.0, "baseMean": 10.0, "pvalue": 0.01, "padj": 0.01},
            {"peak_id": "pB", "log2FoldChange": -0.5, "baseMean": 20.0, "pvalue": 0.2, "padj": 0.4},
            {"peak_id": "pC", "log2FoldChange": None, "baseMean": 5.0, "pvalue": None, "padj": None},
        ]
        rows = pd.aggregate_gene_peaks(
            ["G1"], peaks, {"G1": {"pA", "pB", "pC"}}, "average_logfc", "m"
        )
        row = rows[0]
        self.assertAlmostEqual(row["log2FoldChange"], 0.75)
        self.assertAlmostEqual(row["baseMean"], (10.0 + 20.0 + 5.0) / 3.0)
        self.assertIsNone(row["pvalue"])
        self.assertIsNone(row["padj"])
        self.assertEqual(row["n_peaks_nonfinite"], 1)
        self.assertEqual(row["n_peaks_up"], 1)
        self.assertEqual(row["n_peaks_down"], 1)
        self.assertEqual(row["up_down_conflict"], 1)
        self.assertEqual(row["direction"], "up")
        self.assertIn("unweighted arithmetic mean", row["aggregation_tie_rule"])
        # No finite log2FC -> direction na.
        rows = pd.aggregate_gene_peaks(
            ["G1"],
            [{"peak_id": "pA", "log2FoldChange": None, "pvalue": None, "padj": None}],
            {"G1": {"pA"}},
            "average_logfc",
            "m",
        )
        self.assertEqual(rows[0]["direction"], "na")
        self.assertIsNone(rows[0]["log2FoldChange"])


class PeakConfigValidationTests(unittest.TestCase):
    def test_valid_and_invalid_options(self):
        cfg = {
            "models": [{"name": "Cond", "slug": "cond"}],
            "peak_table": "peaks.tsv",
        }
        good = {
            "models": [{"name": "Cond", "slug": "cond"}],
            "steps": {"peaks_de": True},
            "peaks_de": {
                "peak_table": "peaks.tsv",
                "gtf": "genes.gtf",
                "aggregation": "max_abs_logfc",
                "overlap_mode": "promoter",
                "strand_rule": "match",
                "enrichment_cut": "by_genes",
                "models": ["cond", {"name": "Expl", "slug": "expl"}],
            },
        }
        self.assertEqual(pd.validate_peaks_de_config(good), [])
        # Default config without peaks_de is valid.
        self.assertEqual(pd.validate_peaks_de_config(cfg), [])

        def errs(mutator):
            bad = copy.deepcopy(good)
            mutator(bad)
            return "\n".join(pd.validate_peaks_de_config(bad))

        self.assertIn("steps.peaks_de` must be a boolean", errs(lambda c: c.update(steps={"peaks_de": "yes"})))
        self.assertIn("requires a `peaks_de:`", errs(lambda c: c.pop("peaks_de")))
        self.assertIn("unknown `peaks_de` configuration key", errs(lambda c: c["peaks_de"].update(bogus=1)))
        for key, val, needle in (
            ("aggregation", "median", "aggregation"),
            ("strand_rule", "sense", "strand_rule"),
            ("overlap_mode", "nearest", "overlap_mode"),
            ("enrichment_cut", "both", "enrichment_cut"),
            ("coordinate_system", "zero_based", "coordinate_system"),
            ("peak_format", "bed", "peak_format"),
            ("multi_gene_peak", "first", "multi_gene_peak"),
            ("chromosome_mode", "loose", "chromosome_mode"),
            ("de_engine", "magic", "de_engine"),
            ("promoter_upstream", -1, "promoter_upstream"),
            ("promoter_downstream", True, "promoter_downstream"),
            ("enrichment_padj_threshold", 2, "enrichment_padj_threshold"),
            ("enrichment_lfc_threshold", -0.5, "enrichment_lfc_threshold"),
        ):
            text = errs(lambda c, k=key, v=val: c["peaks_de"].update({k: v}))
            self.assertIn(needle, text, (key, val, text))
        self.assertIn("peak_table", errs(lambda c: c["peaks_de"].pop("peak_table")))
        self.assertIn("gtf", errs(lambda c: c["peaks_de"].pop("gtf")))
        self.assertIn("unsupported method", errs(lambda c: c["peaks_de"].update(de_methods=["magic"])))
        self.assertIn("duplicate method", errs(lambda c: c["peaks_de"].update(de_methods=["limma_voom", "limma_voom"])))
        self.assertIn("primary_de_method", errs(lambda c: c["peaks_de"].update(primary_de_method="deseq2")))
        self.assertIn("unknown model", errs(lambda c: c["peaks_de"].update(models=["missing"])))
        self.assertIn("duplicate peaks_de model slug", errs(lambda c: c["peaks_de"].update(models=["cond", "cond"])))
        self.assertIn("sample_columns", errs(lambda c: c["peaks_de"].update(sample_columns=[])))
        local_bad = copy.deepcopy(good)
        local_bad["peaks_de"].update(de_engine="local_welch", de_methods=["limma_voom"])
        self.assertIn("local_welch", "\n".join(pd.validate_peaks_de_config(local_bad)))

    def test_schema_and_workflow_validation_wiring(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        self.assertIn("peaks_de", schema["properties"]["steps"]["properties"])
        self.assertIn("peaks_de", schema["properties"])
        repo_cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        cfg = copy.deepcopy(repo_cfg)
        cfg["steps"]["peaks_de"] = True
        cfg["peaks_de"] = {
            "peak_table": "peaks.tsv",
            "gtf": "genes.gtf",
            "models": ["m1c_vs_m1b"],
            "aggregation": "average_logfc",
            "enrichment_cut": "by_peaks",
            "de_engine": "local_welch",
        }
        validate_workflow_config(copy.deepcopy(cfg), ROOT)
        bad = copy.deepcopy(cfg)
        bad["peaks_de"]["aggregation"] = "invalid"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(bad, ROOT)
        self.assertIn("aggregation", str(ctx.exception))
        bad = copy.deepcopy(cfg)
        bad["steps"]["peaks_de"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(bad, ROOT)
        self.assertIn("steps.peaks_de", str(ctx.exception))


class PeakPlanAndWiringTests(unittest.TestCase):
    def test_disabled_by_default_and_enabled_by_block(self):
        repo_cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        plan = build_analysis_plan(repo_cfg, ROOT)
        self.assertFalse(plan["steps"]["peaks_de"]["enabled"])
        self.assertEqual(plan["steps"]["peaks_de"]["skip_reason"]["code"], "not_configured")
        self.assertNotIn("peaks_de", plan["enabled_steps"])

        cfg = {
            "species": "human",
            "organism": "human",
            "results_dir": "results",
            "samples": "config/samples.tsv",
            "models": [{"name": "Cond", "slug": "cond"}],
            "steps": {"peaks_de": True},
            "peaks_de": {"peak_table": "peaks.tsv", "gtf": "genes.gtf", "de_engine": "local_welch"},
        }
        plan = build_analysis_plan(cfg, ROOT)
        self.assertTrue(plan["steps"]["peaks_de"]["enabled"])
        self.assertIn("peaks_de", plan["enabled_steps"])
        self.assertIn("peaks_de", plan["dependencies"]["run_manifest"])
        self.assertIn("peaks_de", plan["dependencies"]["overview"])
        step = plan["steps"]["peaks_de"]
        self.assertIn("results/peaks_de/peaks_de.manifest.json", step["outputs"])
        self.assertIn("peaks_de/models/cond/peaks_de_model.manifest.json", step["results_outputs"])
        self.assertIn(
            {"label": "(peaks_de)", "step": "peaks_de", "path": "peaks_de/peaks_de.manifest.json"},
            plan["expected_outputs"]["top_manifests"],
        )
        # steps.peaks_de=true without block is not_configured with actionable detail.
        bad = copy.deepcopy(cfg)
        bad.pop("peaks_de")
        plan = build_analysis_plan(bad, ROOT)
        self.assertFalse(plan["steps"]["peaks_de"]["enabled"])
        self.assertIn("requires an explicit `peaks_de:`", plan["steps"]["peaks_de"]["skip_reason"]["detail"])
        # Disabled block (steps explicit false) disables step.
        off = copy.deepcopy(cfg)
        off["steps"]["peaks_de"] = False
        plan = build_analysis_plan(off, ROOT)
        self.assertFalse(plan["steps"]["peaks_de"]["enabled"])
        self.assertEqual(plan["steps"]["peaks_de"]["skip_reason"]["code"], "disabled_by_config")

    def test_snakefile_rule_common_targets_and_check_results_wiring(self):
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "peaks_de.smk"', snake)
        self.assertIn("rule peaks_de_all:", snake)
        rules = (ROOT / "workflow" / "rules" / "peaks_de.smk").read_text(encoding="utf-8")
        self.assertIn("rule peaks_de:", rules)
        self.assertIn("peaks_de.manifest.json", rules)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in (
            "def peaks_de_targets(",
            "def peaks_de_inputs(",
            "+ peaks_de_targets()",
        ):
            self.assertIn(needle, common)
        check = (ROOT / "bin" / "check_results.py").read_text(encoding="utf-8")
        self.assertIn('res / "peaks_de"', check)


class PeakPipelineLocalEngineTests(unittest.TestCase):
    def _run(self, tmp, **overrides):
        root, cfg = base_config(tmp, **overrides)
        manifest, out = pd.generate_peaks_de(root=root, results_dir="results", config=cfg)
        return root, cfg, manifest, out

    def test_full_local_engine_outputs_manifests_and_enrichment_consistency(self):
        with tempfile.TemporaryDirectory() as td:
            root, cfg, manifest, out = self._run(td)
            self.assertEqual(manifest["status"], "ok", manifest.get("status_detail"))
            self.assertEqual(manifest["n_models"], 1)
            self.assertEqual(manifest["n_models_ok"], 1)
            self.assertEqual(manifest["engine"], "local_welch")
            self.assertEqual(manifest["mapping"]["n_peaks"], 4)
            self.assertEqual(manifest["mapping"]["n_peaks_mapped"], 3)
            self.assertEqual(manifest["mapping"]["n_peaks_unmapped"], 1)
            self.assertEqual(manifest["mapping"]["unmapped_reasons"]["chromosome_not_in_gtf"], 1)
            peak_path = Path(cfg["peaks_de"]["peak_table"])
            gtf_path = Path(cfg["peaks_de"]["gtf"])
            self.assertEqual(manifest["inputs"]["peak_table"]["sha256"],
                             hashlib.sha256(peak_path.read_bytes()).hexdigest())
            self.assertEqual(manifest["inputs"]["gtf"]["sha256"],
                             hashlib.sha256(gtf_path.read_bytes()).hexdigest())
            # Manifest file list + sizes + hashes match disk.
            for rel in manifest["files"]:
                fp = out / rel
                self.assertTrue(fp.is_file(), rel)
                self.assertEqual(fp.stat().st_size, manifest["file_sizes"][rel], rel)
                self.assertEqual(hashlib.sha256(fp.read_bytes()).hexdigest(),
                                 manifest["file_sha256"][rel], rel)
            model = manifest["models"][0]
            self.assertEqual(model["status"], "ok")
            self.assertEqual(model["n_peaks_tested"], 4)
            self.assertEqual(model["n_genes_aggregated"], 3)
            self.assertEqual(model["enrichment_by_peaks_total"], 4)
            self.assertEqual(model["enrichment_by_peaks_up"], 2)
            self.assertEqual(model["enrichment_by_peaks_down"], 2)
            # Only mapped genes G1/G2/G3 aggregate; unmapped chr3 peak not assigned.
            model_dir = out / "models" / "cond"
            gene_table = (model_dir / "gene_aggregated_local_welch.tsv").read_text(encoding="utf-8")
            self.assertIn("G1", gene_table)
            self.assertNotIn("chr3:100-200", gene_table)
            for suffix in ("", "_up", "_down"):
                self.assertTrue((model_dir / f"gene_aggregated_local_welch{suffix}.tsv").is_file())
            for rel in (
                "enrichment_input.tsv",
                "enrichment_input_by_peaks.tsv",
                "enrichment_input_by_genes.tsv",
                "enrichment_input_up.tsv",
                "enrichment_input_down.tsv",
            ):
                self.assertTrue((model_dir / rel).is_file(), rel)
            model_manifest = json.loads(
                (model_dir / "peaks_de_model.manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(model_manifest["status"], "ok")
            self.assertEqual(model_manifest["aggregation"], "most_significant")
            self.assertIn("design", model_manifest)
            self.assertIn("method_statuses", model_manifest)
            consistency = model_manifest["enrichment"]["consistency"]
            self.assertEqual(consistency["by_peaks_total"], 4)
            self.assertEqual(consistency["by_peaks_up"], 2)
            self.assertEqual(consistency["by_peaks_down"], 2)
            # by_genes selects the single most-significant gene for each of G1/G2/G3 (all p<0.05).
            self.assertEqual(consistency["by_genes_total"], 3)
            self.assertIn("peak_gene_direction_conflict", consistency)
            by_peaks = read_tsv_rows(model_dir / "enrichment_input_by_peaks.tsv")
            unmapped_row = next(r for r in by_peaks if r["feature_id"] == "chr3:100-200")
            self.assertEqual(unmapped_row["mapped_gene_ids"], "")
            self.assertEqual(unmapped_row["n_mapped_genes"], "0")
            # Selected enrichment cut is by_peaks (peak feature IDs).
            selected = read_tsv_rows(model_dir / "enrichment_input.tsv")
            self.assertTrue(selected)
            self.assertTrue(all(r["feature_type"] == "peak" for r in selected))
            # Outputs only under results/peaks_de; no default result dirs created.
            self.assertEqual(
                sorted(p.name for p in (root / "results").iterdir()), ["peaks_de"]
            )
            # Warnings recorded.
            codes = {w["code"] for w in manifest["warnings"]}
            self.assertIn("peaks_unmapped", codes)
            self.assertIn("chromosome_mismatch", codes)

            # check_results scans the isolated directory cleanly.
            (root / "results" / "models").mkdir(exist_ok=True)
            proc = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(root / "results")],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            self.assertIn("peaks_de", proc.stdout)

            # run_manifest ingestion of warnings/summary.
            result = collect_warnings_and_fallbacks(root, cfg, {}, None, root / "results")
            codes = {w["code"] for w in result["warnings"]}
            self.assertIn("peaks_de_peaks_unmapped", codes)
            self.assertTrue(any(w.get("source") == "peaks_de" for w in result["warnings"]))

            # Overview discovery includes peaks_de section and summary.
            write_text(
                root / "workflow" / "organisms.yaml",
                (ROOT / "workflow" / "organisms.yaml").read_text(encoding="utf-8"),
            )
            cfg_overview = copy.deepcopy(cfg)
            cfg_overview["steps"]["overview"] = True
            plan_overview = build_analysis_plan(cfg_overview, root)
            write_text(root / "results" / "analysis_plan.json", json.dumps(plan_overview))
            generate_overview(
                root=root,
                results_dir=root / "results",
                config=cfg_overview,
                plan=plan_overview,
            )
            index = (root / "results" / "index.html").read_text(encoding="utf-8")
            self.assertIn("peaks-de", index)
            overview_data = json.loads(
                (root / "results" / "overview" / "overview_data.json").read_text(encoding="utf-8")
            )
            self.assertEqual(overview_data["quality"]["peaks_de"]["status"], "ok")
            self.assertEqual(overview_data["quality"]["peaks_de"]["mapping"]["n_peaks_mapped"], 3)
            findings = overview_data["findings"]
            self.assertTrue(any(f.get("type") == "peaks_de_model" for f in findings))

    def test_enrichment_cut_by_genes_and_average_policy(self):
        with tempfile.TemporaryDirectory() as td:
            _root, _cfg, manifest, out = self._run(
                td, enrichment_cut="by_genes", aggregation="average_logfc"
            )
            self.assertEqual(manifest["status"], "ok")
            model = manifest["models"][0]
            self.assertEqual(model["enrichment_by_peaks_total"], 4)
            self.assertEqual(model["enrichment_by_genes_total"], 0)
            model_dir = out / "models" / "cond"
            selected = read_tsv_rows(model_dir / "enrichment_input.tsv")
            self.assertEqual(selected, [])
            model_manifest = json.loads(
                (model_dir / "peaks_de_model.manifest.json").read_text(encoding="utf-8")
            )
            # average_logfc has no gene-level p-values; explicit warning recorded.
            codes = {w["code"] for w in model_manifest["warnings"]}
            self.assertIn("aggregation_average_no_pvalues", codes)
            gene = read_tsv_rows(model_dir / "gene_aggregated_local_welch.tsv")[0]
            self.assertEqual(gene["padj"], "")
            self.assertIn("unweighted arithmetic mean", gene["aggregation_tie_rule"])

    def test_multi_gene_exclude_and_strand_rules_in_pipeline(self):
        with tempfile.TemporaryDirectory() as td:
            # Add antisense overlapping gene to trigger antisense/multi flags.
            root, cfg = base_config(
                td, multi_gene_peak="exclude", strand_rule="ignore", promoter_upstream=0,
                promoter_downstream=0,
            )
            _manifest, out = pd.generate_peaks_de(
                root=root, results_dir="results", config=cfg
            )
            # With 0 promoter windows peaks map by gene body only; chr1:100-200 body is G1 only.
            mapping = read_tsv_rows(out / "peak_gene_mapping.tsv")
            self.assertTrue(any(r["peak_id"] == "chr1:100-200" and r["mapped"] == "1" for r in mapping))

    def test_r_engine_missing_rscript_is_explicit_error_no_fallback(self):
        with tempfile.TemporaryDirectory() as td:
            root, cfg = base_config(
                td, de_engine="r_bioc", de_methods=["limma_voom", "edger_ql"],
                rscript=str(Path(td) / "no_such_Rscript"),
            )
            write_text(root / "workflow" / "scripts" / "step_peaks_de_de.R", "# stub\n")
            manifest, out = pd.generate_peaks_de(
                root=root, results_dir="results", config=cfg
            )
            self.assertEqual(manifest["status"], "error")
            self.assertIn("Rscript is not available", manifest["status_detail"])
            self.assertEqual(manifest["models"][0]["status"], "error")
            # No silent fallback tables were produced.
            model_dir = out / "models" / "cond"
            self.assertFalse((model_dir / "peak_de_local_welch.tsv").exists())
            self.assertFalse((model_dir / "peak_de_limma_voom.tsv").exists())
            self.assertTrue((out / "peaks_de.manifest.json").is_file())

    @unittest.skipIf(sys.platform == "win32", "fake executable script needs POSIX shebang")
    def test_r_engine_success_with_fake_rscript_produces_de_tables(self):
        # A minimal fake Rscript verifies the Python orchestration of the R
        # engine contract (the real R script is exercised separately on the
        # server and in tests/test_peaks_de.R).
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg = base_config(
                tmp, de_engine="r_bioc", de_methods=["limma_voom"],
                rscript=str(tmp / "fake_Rscript"),
            )
            write_text(root / "workflow" / "scripts" / "step_peaks_de_de.R", "# stub\n")
            fake = write_text(
                tmp / "fake_Rscript",
                "#!/usr/bin/env python3\n"
                "import json, sys\n"
                "from pathlib import Path\n"
                "args = sys.argv[1:]\n"
                "tasks = json.loads(Path(args[args.index('--tasks')+1]).read_text())\n"
                "for m in tasks['models']:\n"
                "    d = Path(m['out_dir']); d.mkdir(parents=True, exist_ok=True)\n"
                "    for method in tasks['methods']:\n"
                "        rows = ['peak_id\\tchromosome\\tstart\\tend\\tstrand\\tbaseMean\\tlog2FoldChange\\tlfcSE\\tstat\\tpvalue\\tpadj\\tmethod\\tmethod_label\\tmethod_version']\n"
                "        data = [('chr1:100-200','chr1',100,200,'+',10.0,2.0,0.1,3.0,0.01,0.02),\n"
                "                ('chr1:500-600','chr1',500,600,'-',12.0,1.5,0.1,2.0,0.03,0.04)]\n"
                "        for r in data:\n"
                "            rows.append('\\t'.join(map(str, r + (method, method, 'fake-1'))))\n"
                "        (d / f'peak_de_{method}.tsv').write_text('\\n'.join(rows) + '\\n')\n"
                "    info = {'model': m['slug'], 'status': 'ok', 'status_detail': None,\n"
                "            'methods': {mt: {'status': 'ok', 'n_peaks': 2} for mt in tasks['methods']},\n"
                "            'design': {'formula': '~ Cond'}, 'samples_used': ['s1','s2','s3','s4','s5','s6'],\n"
                "            'warnings': [], 'package_versions': {'limma': 'test'}}\n"
                "    (d / 'peak_de_run_info.json').write_text(json.dumps(info))\n",
            )
            fake.chmod(0o755)
            manifest, out = pd.generate_peaks_de(
                root=root, results_dir="results", config=cfg
            )
            self.assertEqual(manifest["status"], "ok", manifest.get("status_detail"))
            model_dir = out / "models" / "cond"
            self.assertTrue((model_dir / "peak_de_limma_voom.tsv").is_file())
            self.assertTrue((model_dir / "gene_aggregated_limma_voom.tsv").is_file())
            # Fake tables only cover two mapped peaks -> gene table rows for G1/G2.
            self.assertGreater(manifest["models"][0]["n_genes_aggregated"], 0)

    def test_empty_inputs_and_gtf_errors_produce_error_manifest(self):
        with tempfile.TemporaryDirectory() as td:
            root, cfg = base_config(td, peak_table=str(Path(td) / "missing.tsv"))
            manifest, out = pd.generate_peaks_de(
                root=root, results_dir="results", config=cfg
            )
            self.assertEqual(manifest["status"], "error")
            self.assertTrue((out / "peaks_de.manifest.json").is_file())


if __name__ == "__main__":
    unittest.main()
