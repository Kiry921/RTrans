"""Tests for multiple named GO/gene-set profiles and enrichment summaries (#85)."""

from __future__ import annotations

import copy
import csv
import gzip
import hashlib
import importlib.util
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

import yaml
from openpyxl import load_workbook

from helpers import ROOT, load_repo_plan_fixture

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import enrichment_summary as es  # noqa: E402
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import (  # noqa: E402
    _validate_enrichment_summary_config,
    validate_schema,
    validate_workflow_config,
)


def _sha_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _write_gz_tsv(path: Path, rows: list[list[str]]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["term_id\tterm_name\tnamespace\tgene_id"]
    lines.extend("\t".join(r) for r in rows)
    data = ("\n".join(lines) + "\n").encode("utf-8")
    path.write_bytes(gzip.compress(data, mtime=0))
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_tsv(path: Path, header: list[str], rows: list[list[object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for row in rows:
            w.writerow(row)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _de_rows(logfc_by_gene: dict[str, float], padj_by_gene: dict[str, float]):
    rows = []
    for gid in sorted(logfc_by_gene):
        rows.append([gid, logfc_by_gene[gid], padj_by_gene[gid], 0.0])
    for i in range(1, 14):
        rows.append([f"F{i}", 0.0, 1.0, 0.0])
    return rows


def build_fixture(tmp: Path):
    root = tmp / "proj"
    cache = root / "resources" / "annotation_cache" / "toy"
    sets_dir = cache / "sets"
    (root / "results").mkdir(parents=True, exist_ok=True)
    (cache / "inputs").mkdir(parents=True, exist_ok=True)
    (cache / "id_mappings").mkdir(parents=True, exist_ok=True)
    (cache / "annotation.tsv").write_text(
        "gene_id\tsymbol\n" + "\n".join(f"G{i}\tsym{i}" for i in range(1, 8)) + "\n",
        encoding="utf-8",
    )
    sha_a = _write_gz_tsv(
        sets_dir / "SetA.tsv.gz",
        [
            ["T1", "term one", "GO", "G1"],
            ["T1", "term one", "GO", "G2"],
            ["T1", "term one", "GO", "G3"],
            ["T1", "term one", "GO", "G4"],
            ["T2", "term two", "GO", "G5"],
            ["T2", "term two", "GO", "G6"],
            ["T3", "term three", "GO", "X1"],
            ["T4", "term four", "GO", "G1"],
            ["T4", "term four", "GO", "G4"],
            ["T4", "term four", "GO", "G7"],
        ],
    )
    sha_b = _write_gz_tsv(
        sets_dir / "SetB.tsv.gz",
        [
            ["B1", "b one", "KEGG", "G1"],
            ["B1", "b one", "KEGG", "G7"],
            ["B2", "b two", "KEGG", "G2"],
            ["B2", "b two", "KEGG", "G5"],
        ],
    )
    sha_empty = _write_gz_tsv(sets_dir / "EmptySet.tsv.gz", [])
    sha_unmatched = _write_gz_tsv(
        sets_dir / "UnmatchedSet.tsv.gz",
        [["U1", "unmatched term", "GO", "X9"], ["U1", "unmatched term", "GO", "X10"]],
    )
    (cache / "id_mappings").joinpath("tbl.tsv").write_text(
        "from_id\tto_id\nS1\tG1\nS2\tG2\n", encoding="utf-8"
    )
    source_sha_a = _sha_text("SetA source table")
    source_sha_b = _sha_text("SetB source table")
    map_sha = hashlib.sha256((cache / "id_mappings" / "tbl.tsv").read_bytes()).hexdigest()
    manifest = {
        "step": "annotation_resources",
        "organism": "custom",
        "code": "toy",
        "collections": {
            "SetA": {
                "id": "SetA",
                "format": "term2gene",
                "status": "ok (custom term2gene)",
                "n_terms": 4,
                "n_genes": 8,
                "n_pairs": 10,
                "source_file": "resources/annotation_cache/toy/inputs/seta.tsv",
                "source_sha256": source_sha_a,
                "release": "2026-01",
                "provenance": {
                    "collection_file": "sets/SetA.tsv.gz",
                    "collection_sha256": sha_a,
                    "sha256": source_sha_a,
                    "source_url": "https://example.org/seta.tsv",
                    "release": "2026-01",
                    "sources": [
                        {
                            "role": "custom_gene_set_source",
                            "source_file": "resources/annotation_cache/toy/inputs/seta.tsv",
                            "sha256": source_sha_a,
                        }
                    ],
                },
            },
            "SetB": {
                "id": "SetB",
                "format": "term2gene",
                "status": "ok (custom term2gene; projected via tbl)",
                "n_terms": 2,
                "n_genes": 4,
                "n_pairs": 4,
                "source_sha256": source_sha_b,
                "id_map": "tbl",
                "n_source_genes": 2,
                "n_mapped_source_genes": 2,
                "n_unmapped_source_genes": 0,
                "mapping_fraction": 1.0,
                "provenance": {
                    "collection_file": "sets/SetB.tsv.gz",
                    "collection_sha256": sha_b,
                    "sha256": source_sha_b,
                    "sources": [
                        {
                            "role": "custom_gene_set_source",
                            "source_file": "resources/annotation_cache/toy/inputs/setb.tsv",
                            "sha256": source_sha_b,
                        },
                        {
                            "role": "id_mapping_projection",
                            "mapping_id": "tbl",
                            "mapping_file": "id_mappings/tbl.tsv",
                            "mapping_status": "ok (table)",
                            "sha256": map_sha,
                        },
                    ],
                },
            },
            "EmptySet": {
                "id": "EmptySet",
                "format": "term2gene",
                "status": "ok (custom term2gene)",
                "n_terms": 0,
                "n_genes": 0,
                "n_pairs": 0,
                "source_sha256": source_sha_a,
                "provenance": {
                    "collection_file": "sets/EmptySet.tsv.gz",
                    "collection_sha256": sha_empty,
                    "source_sha256": [source_sha_a],
                    "sources": [
                        {
                            "role": "custom_gene_set_source",
                            "sha256": source_sha_a,
                        }
                    ],
                },
            },
            "UnmatchedSet": {
                "id": "UnmatchedSet",
                "format": "term2gene",
                "status": "ok (custom term2gene)",
                "n_terms": 1,
                "n_genes": 2,
                "n_pairs": 2,
                "source_sha256": source_sha_a,
                "provenance": {
                    "collection_file": "sets/UnmatchedSet.tsv.gz",
                    "collection_sha256": sha_unmatched,
                    "source_sha256": [source_sha_a],
                    "sources": [
                        {
                            "role": "custom_gene_set_source",
                            "sha256": source_sha_a,
                        }
                    ],
                },
            },
        },
        "id_mappings": {
            "tbl": {
                "id": "tbl",
                "method": "table",
                "status": "ok (table)",
                "file": "id_mappings/tbl.tsv",
                "mapping_sha256": map_sha,
            }
        },
    }
    (cache / "annotation.manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )

    lfc1 = {"G1": 2.0, "G2": -1.5, "G3": 0.5, "G4": 2.5, "G5": -2.0, "G6": 0.1, "G7": 3.0}
    padj1 = {"G1": 0.001, "G2": 0.01, "G3": 0.2, "G4": 0.02, "G5": 0.03, "G6": 0.9, "G7": 0.0001}
    lfc2 = {"G1": -2.0, "G2": 1.5, "G3": 0.5, "G4": -2.5, "G5": 2.0, "G6": 0.1, "G7": -3.0}
    padj2 = dict(padj1)

    def write_model(slug: str, model_name: str, de_file: str, method: str,
                    rows: list[list[object]], header: list[str], features=None):
        modern = root / "results" / "models" / slug / "modern"
        de_path = modern / de_file
        _write_tsv(de_path, header, rows)
        manifest_model = {
            "step": "modern_de",
            "model": model_name,
            "slug": slug,
            "organism": "toy",
            "method": method,
            "files": [de_file],
            "file_sizes": {de_file: de_path.stat().st_size},
            "features": features or ["limma_trend"],
            "contrast": {"factor": "Condition", "numerator": "T", "denominator": "C"},
        }
        (modern / "modern_de.manifest.json").write_text(
            json.dumps(manifest_model, indent=2), encoding="utf-8"
        )

    write_model(
        "m1", "Model One", "de_limma_trend.tsv", "deseq2/limma",
        _de_rows(lfc1, padj1), ["gene_id", "logFC", "padj", "t"], features=["limma_trend"],
    )
    write_model(
        "m2", "Model Two", "de_limma_voom.tsv", "deseq2/limma",
        _de_rows(lfc2, padj2), ["gene_id", "logFC", "padj", "t"], features=["limma_voom"],
    )
    write_model(
        "desc", "Descriptive", "de_log2fc_only.tsv", "two_sample_log2fc_only",
        [["G1", 1.0], ["G2", -1.0]], ["gene_id", "log2FoldChange"], features=[],
    )
    models = [
        {"name": "Model One", "slug": "m1"},
        {"name": "Model Two", "slug": "m2"},
        {"name": "Descriptive", "slug": "desc"},
    ]
    options = {
        "sets": [
            {
                "id": "SetA",
                "label": "Set A",
                "models": ["m1", "m2", "desc"],
                "top_terms": 2,
                "profile": {
                    "ordering": "clustered",
                    "pvalue_weighting": "neg_log10_padj",
                    "pvalue_floor": 1e-300,
                    "cluster_jaccard_threshold": 0.25,
                },
            },
            {
                "id": "SetB",
                "label": "Set B",
                "models": ["Model One"],
                "profile": {
                    "ordering": "sorted",
                    "pvalue_weighting": "none",
                },
            },
            {"id": "EmptySet", "label": "Empty"},
            {"id": "UnmatchedSet", "label": "Unmatched"},
            {"id": "MissingSet", "label": "Missing"},
        ],
        "padj_threshold": 0.05,
        "lfc_threshold": 1.0,
        "min_ora_genes": 1,
        "ora_top_n": 10,
        "min_set_size": 1,
        "max_set_size": 50,
        "top_terms": 2,
        "excel": True,
    }
    return root, models, options, {
        "sha_a": sha_a, "sha_b": sha_b, "sha_empty": sha_empty,
        "sha_unmatched": sha_unmatched, "source_sha_a": source_sha_a,
        "source_sha_b": source_sha_b, "map_sha": map_sha,
    }


class EnrichmentSummaryRunTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.td = tempfile.TemporaryDirectory()
        cls.tmp = Path(cls.td.name)
        (
            cls.root,
            cls.models,
            cls.options,
            cls.hashes,
        ) = build_fixture(cls.tmp)
        cls.result = es.run_enrichment_summary(
            root=cls.root,
            results_dir="results",
            options_raw=cls.options,
            models=cls.models,
            organism={"code": "toy"},
        )
        cls.out = Path(cls.result["out_dir"])
        cls.manifest = cls.result["manifest"]
        cls.summary = _read_tsv(cls.out / "enrichment_summary.tsv")
        cls.top = _read_tsv(cls.out / "top_terms.tsv")
        cls.status = _read_tsv(cls.out / "set_status.tsv")
        cls.prov = _read_tsv(cls.out / "provenance.tsv")
        cls.profile_index = _read_tsv(cls.out / "profile_index.tsv")
        cls.cross = _read_tsv(cls.out / "cross_model_terms.tsv")
        cls.direction = _read_tsv(cls.out / "direction_consistency.tsv")

    @classmethod
    def tearDownClass(cls):
        cls.td.cleanup()

    def _row(self, collection, term, slug):
        for row in self.summary:
            if (
                row["collection_id"] == collection
                and row["term_id"] == term
                and row["slug"] == slug
            ):
                return row
        self.fail(f"missing summary row {collection}/{term}/{slug}")

    def test_two_sets_produce_separate_linked_artifacts(self):
        idx_a = [r for r in self.profile_index
                 if r["collection_id"] == "SetA" and r["slug"] == "m1"]
        idx_b = [r for r in self.profile_index
                 if r["collection_id"] == "SetB" and r["slug"] == "m1"]
        self.assertEqual(len(idx_a), 1)
        self.assertEqual(len(idx_b), 1)
        self.assertEqual(idx_a[0]["status"], "ok")
        self.assertEqual(idx_b[0]["status"], "ok")
        pa = self.out / idx_a[0]["profile_file"]
        pb = self.out / idx_b[0]["profile_file"]
        self.assertTrue(pa.is_file())
        self.assertTrue(pb.is_file())
        self.assertNotEqual(idx_a[0]["profile_file"], idx_b[0]["profile_file"])
        self.assertIn("SetA", idx_a[0]["profile_file"])
        self.assertIn("SetB", idx_b[0]["profile_file"])
        self.assertEqual(idx_a[0]["profile_sha256"], hashlib.sha256(pa.read_bytes()).hexdigest())
        for rel in idx_a[0]["profile_file"], idx_a[0]["enrichment_file"], idx_b[0]["profile_file"]:
            self.assertIn(rel, self.manifest["files"])
            self.assertIn(rel, self.manifest["file_sizes"])
            self.assertTrue((self.out / rel).is_file())
        # Profile layout is deterministic and per-set.
        prof_a = _read_tsv(pa)
        self.assertEqual([r["term_id"] for r in prof_a], ["T4", "T1", "T2"])
        self.assertTrue(all(r["collection_id"] == "SetA" for r in prof_a))

    def test_counts_overlap_direction_and_pvalues(self):
        row = self._row("SetA", "T1", "m1")
        self.assertEqual(int(row["n_genes_in_set"]), 4)
        self.assertEqual(int(row["overlap"]), 3)
        self.assertEqual(int(row["de_up"]), 2)
        self.assertEqual(int(row["de_down"]), 1)
        self.assertEqual(row["direction"], "Mixed")
        self.assertTrue(row["direction_conflict"] == "TRUE")
        self.assertAlmostEqual(float(row["direction_consistency"]), 1 / 3, places=12)
        self.assertAlmostEqual(float(row["overlap_fraction"]), 3 / 4, places=12)
        # Exact hypergeometric expectations: N=20, K=4, n=5, k=3.
        p_t1 = (math.comb(4, 3) * math.comb(16, 2) + math.comb(4, 4) * math.comb(16, 1)) / math.comb(20, 5)
        p_t4 = (math.comb(3, 3) * math.comb(17, 2)) / math.comb(20, 5)
        p_t2 = 1.0 - (math.comb(2, 0) * math.comb(18, 5)) / math.comb(20, 5)
        self.assertAlmostEqual(float(row["pvalue"]), p_t1, places=12)
        self.assertAlmostEqual(float(self._row("SetA", "T4", "m1")["pvalue"]), p_t4, places=12)
        self.assertAlmostEqual(float(self._row("SetA", "T2", "m1")["pvalue"]), p_t2, places=12)
        # BH per model x set over finite p-values: T4 (.0088) < T1 (.032) < T2 (.447).
        self.assertAlmostEqual(float(self._row("SetA", "T4", "m1")["padj"]), p_t4 * 3.0, places=12)
        self.assertAlmostEqual(float(row["padj"]), p_t1 * 3.0 / 2.0, places=12)
        self.assertAlmostEqual(float(self._row("SetA", "T2", "m1")["padj"]), p_t2, places=12)
        # p-value weighted mean log2FC for T1 genes G1(+2,p=.001),G2(-1.5,p=.01),
        # G3(+0.5,p=.2),G4(+2.5,p=.02).
        genes = [("G1", 2.0, 0.001), ("G2", -1.5, 0.01), ("G3", 0.5, 0.2), ("G4", 2.5, 0.02)]
        weights = [-math.log10(p) for _, _, p in genes]
        expected_weighted = sum(w * g[1] for w, g in zip(weights, genes)) / sum(weights)
        self.assertAlmostEqual(float(row["weighted_logfc"]), expected_weighted, places=12)
        self.assertEqual(row["pvalue_weighting"], "neg_log10_padj")
        # pvalue_weighting=none uses weight 1 (SetB B1 genes G1=2, G7=3).
        b1 = self._row("SetB", "B1", "m1")
        self.assertAlmostEqual(float(b1["weighted_logfc"]), 2.5, places=12)
        self.assertEqual(b1["pvalue_weighting"], "none")
        self.assertEqual(b1["direction"], "Up")
        self.assertAlmostEqual(float(b1["direction_consistency"]), 1.0, places=12)

    def test_profile_ordering_clustered_and_sorted_and_top_terms(self):
        prof_a = _read_tsv(self.out / self.profile_index[0]["profile_file"])
        by_term = {r["term_id"]: r for r in prof_a}
        self.assertEqual(by_term["T1"]["cluster_id"], by_term["T4"]["cluster_id"])
        self.assertEqual(by_term["T4"]["cluster_n_terms"], "2")
        self.assertNotEqual(by_term["T2"]["cluster_id"], by_term["T1"]["cluster_id"])
        self.assertEqual([int(r["profile_rank"]) for r in prof_a], [1, 2, 3])
        self.assertEqual([r["term_id"] for r in prof_a], ["T4", "T1", "T2"])
        # top_terms.json order is padj/pvalue/term_id (NA last), independent of clustering.
        top_set_a = [r for r in self.top if r["collection_id"] == "SetA" and r["slug"] == "m1"]
        self.assertEqual([r["term_id"] for r in top_set_a], ["T4", "T1"])
        self.assertEqual([int(r["top_rank"]) for r in top_set_a], [1, 2])
        # SetB sorted ordering: equal p-values => term_id ascending.
        idx_b = next(r for r in self.profile_index
                     if r["collection_id"] == "SetB" and r["slug"] == "m1")
        prof_b = _read_tsv(self.out / idx_b["profile_file"])
        self.assertEqual([r["term_id"] for r in prof_b], ["B1", "B2"])
        self.assertEqual([r["profile_rank"] for r in prof_b], ["1", "2"])
        # Profile genes are linked and include p-value weights where configured.
        gene_rows = _read_tsv(self.out / idx_b["profile_genes_file"])
        self.assertEqual({r["gene_id"] for r in gene_rows}, {"G1", "G7", "G2", "G5"})
        self.assertTrue(all(r["pvalue_weight"] == "1.0" for r in gene_rows))

    def test_empty_unmatched_missing_and_per_model_subset_statuses(self):
        status_by = {(r["collection_id"], r["slug"]): r for r in self.status}
        self.assertEqual(status_by[("EmptySet", "m1")]["status"], "empty_collection")
        self.assertEqual(status_by[("UnmatchedSet", "m1")]["status"], "unmatched")
        self.assertEqual(status_by[("MissingSet", "m1")]["status"], "unavailable")
        self.assertIn("normalized collection cache not found",
                      status_by[("MissingSet", "m1")]["reason"])
        self.assertEqual(status_by[("SetA", "desc")]["status"], "descriptive_no_pvalues")
        self.assertEqual(status_by[("SetB", "m2")]["status"], "skipped_model_not_selected")
        self.assertEqual(status_by[("SetB", "desc")]["status"], "skipped_model_not_selected")
        self.assertEqual(status_by[("SetA", "m1")]["status"], "ok")
        # Empty/unmatched/missing/descriptive sets never contribute term rows.
        bad_collections = {"EmptySet", "UnmatchedSet", "MissingSet"}
        self.assertFalse(any(r["collection_id"] in bad_collections for r in self.summary))
        self.assertFalse(any(r["slug"] == "desc" for r in self.summary))
        self.assertEqual(self.manifest["status"], "partial")
        self.assertTrue(self.manifest["warnings"])

    def test_cross_model_direction_conflicts_and_methods_are_explicit(self):
        by_key = {(r["collection_id"], r["term_id"]): r for r in self.cross}
        self.assertIn(("SetA", "T1"), by_key)
        t1 = by_key[("SetA", "T1")]
        self.assertEqual(t1["n_models"], "2")
        self.assertEqual(t1["models"], "m1;m2")
        self.assertEqual(t1["model_classes"], "inferential;inferential")
        self.assertEqual(t1["method_keys"], "limma_trend;limma_voom")
        self.assertEqual(t1["direction_consensus"], "conflict")
        self.assertEqual(t1["direction_conflict"], "TRUE")
        self.assertEqual(t1["consistent"], "FALSE")
        self.assertIn("m1:Mixed", t1["directions"])
        self.assertIn("m2:Mixed", t1["directions"])
        # Single-model SetB term is explicitly single_model (not mixed across models).
        b1 = by_key[("SetB", "B1")]
        self.assertEqual(b1["n_models"], "1")
        self.assertEqual(b1["direction_consensus"], "single_model")
        self.assertEqual(b1["direction_conflict"], "FALSE")
        # Direction consistency aggregate rows cover every set x model explicitly.
        self.assertEqual(len(self.direction), len(self.status))
        d = next(r for r in self.direction
                 if r["collection_id"] == "SetA" and r["slug"] == "m1")
        self.assertEqual(d["status"], "ok")
        self.assertEqual(d["n_terms_kept"], "3")
        self.assertEqual(d["n_mixed_terms"], "1")
        self.assertEqual(d["n_direction_conflicts"], "1")
        self.assertEqual(d["top_up_term"], "T4")
        self.assertEqual(d["top_down_term"], "T2")

    def test_provenance_and_manifest_hashes(self):
        by_id = {r["collection_id"]: r for r in self.prov}
        seta = by_id["SetA"]
        self.assertEqual(seta["collection_sha256"], self.hashes["sha_a"])
        self.assertEqual(seta["collection_hash_status"], "match")
        self.assertEqual(seta["source_sha256"], self.hashes["source_sha_a"])
        self.assertEqual(seta["source_url"], "https://example.org/seta.tsv")
        self.assertEqual(seta["release"], "2026-01")
        self.assertEqual(seta["id_space_status"], "compatible")
        setb = by_id["SetB"]
        self.assertEqual(setb["id_mapping_id"], "tbl")
        self.assertEqual(setb["id_mapping_sha256"], self.hashes["map_sha"])
        self.assertEqual(setb["id_mapping_status"], "ok (table)")
        self.assertEqual(setb["mapping_fraction"], "1.0")
        # Every summary row carries collection id/source/hash/id-mapping provenance.
        for row in self.summary:
            self.assertTrue(row["collection_id"])
            self.assertTrue(row["collection_file"])
            self.assertTrue(row["collection_sha256"])
            self.assertTrue(row["id_mapping_status"])
        # Manifest records parameters, collection hashes, model inputs and files.
        self.assertEqual(self.manifest["step"], "enrichment_summary")
        self.assertEqual([s["id"] for s in self.manifest["sets"]],
                         ["SetA", "SetB", "EmptySet", "UnmatchedSet", "MissingSet"])
        self.assertEqual(self.manifest["options"]["sets"][0]["order"], 1)
        self.assertEqual(self.manifest["options"]["sets"][0]["models"], ["m1", "m2", "desc"])
        self.assertEqual(self.manifest["options"]["sets"][1]["models"], ["m1"])
        self.assertEqual(self.manifest["parameters"]["padj_threshold"], 0.05)
        self.assertEqual(self.manifest["inputs"]["collections"]["SetA"]["sha256"],
                         self.hashes["sha_a"])
        self.assertEqual(self.manifest["inputs"]["collections"]["SetB"]["id_mapping"]["id"], "tbl")
        self.assertEqual(self.manifest["workbook"]["status"], "ok")
        for rel, size in self.manifest["file_sizes"].items():
            self.assertEqual((self.out / rel).stat().st_size, size)
            self.assertEqual(
                hashlib.sha256((self.out / rel).read_bytes()).hexdigest(),
                self.manifest["file_sha256"][rel],
            )

    def test_workbook_contents(self):
        wb_path = self.out / "enrichment_summary.xlsx"
        self.assertTrue(wb_path.is_file())
        wb = load_workbook(wb_path, read_only=True)
        try:
            for sheet in (
                "Summary", "Top_Terms", "Set_Status", "Provenance",
                "Direction_Consistency", "Cross_Model_Terms", "Profile_Index",
                "Parameters",
            ):
                self.assertIn(sheet, wb.sheetnames)
            summary_ws = wb["Summary"]
            rows = list(summary_ws.iter_rows(values_only=True))
            header = list(rows[0])
            self.assertIn("collection_id", header)
            self.assertIn("direction_consistency", header)
            self.assertIn("pvalue", header)
            t1_idx = header.index("term_id")
            col_idx = header.index("collection_id")
            slug_idx = header.index("slug")
            matching = [r for r in rows[1:]
                        if r[col_idx] == "SetA" and r[t1_idx] == "T1" and r[slug_idx] == "m1"]
            self.assertEqual(len(matching), 1)
            dir_idx = header.index("direction")
            self.assertEqual(matching[0][dir_idx], "Mixed")
            status_ws = wb["Set_Status"]
            srows = list(status_ws.iter_rows(values_only=True))
            sh = list(srows[0])
            c_i = sh.index("collection_id")
            st_i = sh.index("status")
            self.assertTrue(
                any(r[c_i] == "EmptySet" and r[st_i] == "empty_collection" for r in srows[1:])
            )
            prov_ws = wb["Provenance"]
            prows = list(prov_ws.iter_rows(values_only=True))
            ph = list(prows[0])
            setb_row = next(r for r in prows[1:] if r[ph.index("collection_id")] == "SetB")
            self.assertEqual(setb_row[ph.index("id_mapping_id")], "tbl")
            self.assertEqual(setb_row[ph.index("collection_sha256")], self.hashes["sha_b"])
            top_rows = list(wb["Top_Terms"].iter_rows(values_only=True))
            th = list(top_rows[0])
            self.assertEqual(
                [r[th.index("term_id")] for r in top_rows[1:]
                 if r[th.index("collection_id")] == "SetA"
                 and r[th.index("slug")] == "m1"],
                ["T4", "T1"],
            )
        finally:
            wb.close()

    def test_excel_can_be_disabled(self):
        with tempfile.TemporaryDirectory() as td:
            root, models, options, _hashes = build_fixture(Path(td))
            options = copy.deepcopy(options)
            options["excel"] = False
            result = es.run_enrichment_summary(
                root=root,
                results_dir="results",
                options_raw=options,
                models=models,
                organism={"code": "toy"},
            )
            out = Path(result["out_dir"])
            self.assertFalse((out / "enrichment_summary.xlsx").exists())
            self.assertEqual(result["manifest"]["workbook"]["status"], "disabled_by_config")
            self.assertNotIn("enrichment_summary.xlsx", result["manifest"]["files"])


class EnrichmentSummaryConfigAndPlanTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.repo_cfg = yaml.safe_load(
            (ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
        )

    def _valid_block(self):
        return {
            "sets": [
                {"id": "go_bp", "label": "GO BP"},
                {"id": "kegg", "profile": {"ordering": "clustered"}},
            ],
            "padj_threshold": 0.05,
            "lfc_threshold": 1.0,
            "min_ora_genes": 150,
            "ora_top_n": 300,
            "min_set_size": 5,
            "max_set_size": 500,
            "top_terms": 20,
            "excel": True,
        }

    def test_schema_and_valid_config(self):
        cfg = copy.deepcopy(self.repo_cfg)
        cfg["steps"]["enrichment_summary"] = True
        cfg["enrichment_summary"] = self._valid_block()
        validate_schema(cfg, ROOT)
        report = validate_workflow_config(cfg, ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["enrichment_summary_config"], "passed")
        self.assertEqual(_validate_enrichment_summary_config(cfg, ROOT), [])
        # String shorthand sorted entries are accepted.
        shorthand = copy.deepcopy(cfg)
        shorthand["enrichment_summary"] = {"sets": ["kegg", "go_bp"]}
        validate_schema(shorthand, ROOT)
        self.assertEqual(_validate_enrichment_summary_config(shorthand, ROOT), [])

    def test_invalid_configs_are_rejected(self):
        base = copy.deepcopy(self.repo_cfg)
        base["steps"]["enrichment_summary"] = True
        base["enrichment_summary"] = self._valid_block()

        def errs(mutator):
            cfg = copy.deepcopy(base)
            mutator(cfg)
            return _validate_enrichment_summary_config(cfg, ROOT)

        cases = []
        cases.append((lambda c: c["enrichment_summary"].update({"sets": []}), "non-empty list"))
        cases.append((lambda c: c["enrichment_summary"].update({"sets": None}), "non-empty list"))
        cases.append((
            lambda c: c["enrichment_summary"]["sets"].append({"id": "go_bp"}),
            "duplicate set/collection id",
        ))
        cases.append((
            lambda c: c["enrichment_summary"]["sets"].append({"id": "not_a_collection"}),
            "unknown collection id",
        ))
        cases.append((
            lambda c: c["enrichment_summary"].update({"unknown": 1}),
            "unknown `enrichment_summary` configuration key",
        ))
        cases.append((
            lambda c: c["enrichment_summary"]["sets"][0].update({"unknown": 1}),
            "unknown `enrichment_summary.sets[0]` configuration key",
        ))
        cases.append((
            lambda c: c["enrichment_summary"]["sets"][0].update({"profile": {"ordering": "fast"}}),
            "ordering",
        ))
        cases.append((
            lambda c: c["enrichment_summary"]["sets"][0].update(
                {"profile": {"pvalue_weighting": "padj"}}
            ),
            "pvalue_weighting",
        ))
        cases.append((
            lambda c: c["enrichment_summary"].update({"padj_threshold": 0}),
            "padj_threshold",
        ))
        cases.append((
            lambda c: c["enrichment_summary"].update({"min_set_size": 10, "max_set_size": 5}),
            "min_set_size",
        ))
        cases.append((
            lambda c: c["enrichment_summary"]["sets"][0].update({"models": []}),
            "models",
        ))
        cases.append((
            lambda c: c["enrichment_summary"]["sets"][0].update({"models": ["missing_model"]}),
            "unknown model",
        ))
        cases.append((
            lambda c: c["enrichment_summary"].update({"excel": "yes"}),
            "excel",
        ))
        cases.append((
            lambda c: c["steps"].update({"enrichment_summary": "yes"}),
            "steps.enrichment_summary",
        ))
        for i, (mutator, needle) in enumerate(cases):
            with self.subTest(case=i):
                messages = errs(mutator)
                self.assertTrue(any(needle in m for m in messages), messages)

        no_block = copy.deepcopy(self.repo_cfg)
        no_block["steps"]["enrichment_summary"] = True
        no_block.pop("enrichment_summary", None)
        messages = _validate_enrichment_summary_config(no_block, ROOT)
        self.assertTrue(any("no `enrichment_summary:` configuration block" in m
                            for m in messages), messages)
        with self.assertRaises(ValueError):
            validate_workflow_config(no_block, ROOT)

    def _plan_cfg(self, **extra):
        cfg = {
            "species": "human",
            "organism": "human",
            "results_dir": "results",
            "models": [{"name": "M1", "slug": "m1"}, {"name": "M2", "slug": "m2"}],
        }
        cfg.update(extra)
        return cfg

    def test_plan_wiring_and_check_results(self):
        cfg = self._plan_cfg(
            steps={"enrichment_summary": True},
            enrichment_summary={
                "sets": [
                    {"id": "go_bp", "models": ["m2", "m1"]},
                    {"id": "kegg", "profile": {"ordering": "clustered"}},
                ],
                "top_terms": 5,
            },
        )
        plan = build_analysis_plan(cfg, ROOT)
        st = plan["steps"]["enrichment_summary"]
        self.assertTrue(st["enabled"])
        self.assertEqual(st["kind"], "modern")
        self.assertEqual(st["scope"], "global")
        self.assertEqual(plan["dependencies"]["enrichment_summary"],
                         ["modern_de", "annotation_resources"])
        self.assertEqual(plan["inputs"]["enrichment_summary"]["sets"][0]["order"], 1)
        self.assertEqual(plan["inputs"]["enrichment_summary"]["sets"][0]["models"],
                         ["m1", "m2"])
        self.assertEqual(plan["inputs"]["enrichment_summary"]["sets"][1]["profile"]["ordering"],
                         "clustered")
        self.assertEqual(plan["inputs"]["enrichment_summary"]["top_terms"], 5)
        self.assertIn("enrichment_summary/enrichment_summary.manifest.json",
                      st["results_outputs"])
        self.assertIn("enrichment_summary/enrichment_summary.tsv",
                      st["results_outputs"])
        self.assertIn("enrichment_summary/enrichment_summary.xlsx",
                      st["results_outputs"])
        self.assertIn(
            {"label": "(enrichment_summary)", "step": "enrichment_summary",
             "path": "enrichment_summary/enrichment_summary.manifest.json"},
            plan["expected_outputs"]["top_manifests"],
        )
        self.assertIn("enrichment_summary", plan["dependencies"]["reports"])
        self.assertIn("enrichment_summary", plan["dependencies"]["run_manifest"])
        self.assertIn("enrichment_summary", plan["dependencies"]["overview"])
        self.assertIn("enrichment_summary/enrichment_summary.manifest.json",
                      plan["expected_outputs"]["all_results_outputs"])

        spec = importlib.util.spec_from_file_location(
            "check_results_es", ROOT / "bin" / "check_results.py"
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        model_steps, tops, _ = mod.expected_from_config(cfg, root=ROOT)
        self.assertNotIn("enrichment_summary", model_steps["m1"])
        self.assertIn(("(enrichment_summary)",
                       "enrichment_summary/enrichment_summary.manifest.json"), tops)

    def test_plan_disabled_defaults_and_prerequisites(self):
        default = build_analysis_plan(self._plan_cfg(), ROOT)
        self.assertFalse(default["steps"]["enrichment_summary"]["enabled"])
        self.assertEqual(default["skip_reasons"]["enrichment_summary"]["code"],
                         "not_configured")
        self.assertNotIn("(enrichment_summary)",
                         [x["label"] for x in default["expected_outputs"]["top_manifests"]])
        off = build_analysis_plan(
            self._plan_cfg(
                steps={"enrichment_summary": False},
                enrichment_summary={"sets": ["kegg"]},
            ),
            ROOT,
        )
        self.assertFalse(off["steps"]["enrichment_summary"]["enabled"])
        self.assertEqual(off["skip_reasons"]["enrichment_summary"]["code"],
                         "disabled_by_config")
        nomod = build_analysis_plan(
            self._plan_cfg(
                steps={"modern_de": False},
                enrichment_summary={"sets": ["kegg"]},
            ),
            ROOT,
        )
        self.assertFalse(nomod["steps"]["enrichment_summary"]["enabled"])
        self.assertEqual(nomod["skip_reasons"]["enrichment_summary"]["code"],
                         "missing_prerequisite")
        # No block without explicit flag still reports not_configured (opt-in).
        flag_only = build_analysis_plan(
            self._plan_cfg(steps={"enrichment_summary": True}), ROOT
        )
        self.assertFalse(flag_only["steps"]["enrichment_summary"]["enabled"])
        self.assertEqual(flag_only["skip_reasons"]["enrichment_summary"]["code"],
                         "not_configured")
        # excel:false removes the workbook from plan outputs.
        no_xlsx = build_analysis_plan(
            self._plan_cfg(
                enrichment_summary={"sets": ["kegg"], "excel": False}
            ),
            ROOT,
        )
        self.assertNotIn("enrichment_summary/enrichment_summary.xlsx",
                         no_xlsx["steps"]["enrichment_summary"]["results_outputs"])

    def test_repo_plan_snapshot_discovers_optin_step(self):
        snapshot = load_repo_plan_fixture()
        self.assertIn("enrichment_summary", snapshot["steps"])
        self.assertFalse(snapshot["steps"]["enrichment_summary"]["enabled"])
        self.assertEqual(snapshot["skip_reasons"]["enrichment_summary"]["code"],
                         "not_configured")

    def test_custom_collection_id_validation(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            ann = tmp / "go.tsv"
            ann.write_text("G1\tGO:0000001\n", encoding="utf-8")
            cfg = {
                "species": "other",
                "organism": {
                    "profile": "custom",
                    "code": "toy",
                    "gene_sets": ["GO.custom"],
                    "custom_gene_sets": [
                        {
                            "id": "GO.custom",
                            "format": "go_annotation",
                            "annotation": str(ann),
                        }
                    ],
                },
                "steps": {"enrichment_summary": True},
                "enrichment_summary": {
                    "sets": [{"id": "GO.custom", "profile": {"ordering": "clustered"}}]
                },
            }
            self.assertEqual(_validate_enrichment_summary_config(cfg, ROOT), [])
            bad = copy.deepcopy(cfg)
            bad["enrichment_summary"]["sets"].append({"id": "GO.unknown"})
            messages = _validate_enrichment_summary_config(bad, ROOT)
            self.assertTrue(any("unknown collection id 'GO.unknown'" in m for m in messages),
                            messages)

    def test_docs_wiring_overview_and_ci(self):
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "enrichment_summary.smk"', snake)
        self.assertIn("rule enrichment_summary_all:", snake)
        self.assertIn("enrichment_summary_targets()", snake)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in (
            "def enrichment_summary_targets():",
            "def enrichment_summary_inputs(wildcards=None):",
            "enrichment_summary_targets()",
        ):
            self.assertIn(needle, common)
        rule = (ROOT / "workflow" / "rules" / "enrichment_summary.smk").read_text(
            encoding="utf-8"
        )
        for needle in (
            "rule enrichment_summary:",
            "enrichment_summary.manifest.json",
            "rule_enrichment_summary.py",
            "enrichment_summary_mem_mb",
        ):
            self.assertIn(needle, rule)
        self.assertTrue((ROOT / "workflow" / "scripts" / "enrichment_summary.py").is_file())
        self.assertTrue((ROOT / "workflow" / "scripts" / "step_enrichment_summary.py").is_file())
        self.assertTrue(
            (ROOT / "workflow" / "scripts" / "rule_enrichment_summary.py").is_file()
        )
        schema = (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(
            encoding="utf-8"
        )
        for needle in (
            "enrichment_summary:",
            "pvalue_weighting:",
            "cluster_jaccard_threshold:",
            "pvalue_floor:",
        ):
            self.assertIn(needle, schema)
        ref = (ROOT / "docs" / "configuration_reference.md").read_text(encoding="utf-8")
        for needle in (
            "enrichment_summary.sets",
            "enrichment_summary.sets[].profile.ordering",
            "enrichment_summary.profile.pvalue_floor",
            "steps.enrichment_summary",
        ):
            self.assertIn(needle, ref)
        for rel in (
            "docs/enrichment_summary.md",
            "docs/user_guide.md",
            "docs/ru/user_guide.md",
            "docs/methods_and_limitations.md",
            "README.md",
        ):
            text = (ROOT / rel).read_text(encoding="utf-8")
            self.assertIn("enrichment_summary", text, rel)
            self.assertIn("issue #85", text.lower(), rel)
        self.assertIn(
            "Rscript tests/test_enrichment_summary.R",
            (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8"),
        )
        self.assertIn(
            '"id": "enrichment_summary"',
            (ROOT / "workflow" / "scripts" / "overview.py").read_text(encoding="utf-8"),
        )


if __name__ == "__main__":
    unittest.main()
