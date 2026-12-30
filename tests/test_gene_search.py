"""Tests for expanded gene search, bulk lookup, deep links and custom panel export (#79)."""

from __future__ import annotations

import base64
import gzip
import json
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import gene_lookup as gl  # noqa: E402
import gene_panels as gp  # noqa: E402
import i18n  # noqa: E402
from test_gene_lookup import _write_text, _tsv  # noqa: E402
from test_gene_lookup_evidence import _enrich_fixture  # noqa: E402

CLI = ROOT / "bin" / "rtrans-gene-panel"


def _decode_inline_main(html_doc):
    m = re.search(
        r'<script type="application/octet-stream" id="gene-lookup-data" '
        r'data-encoding="gzip\+base64">(.*?)</script>',
        html_doc, re.S,
    )
    if not m:
        raise AssertionError("embedded main payload not found")
    return json.loads(gzip.decompress(base64.b64decode(m.group(1))).decode("utf-8"))


def _write_families(root):
    fdir = Path(root) / "results" / "gene_families"
    fdir.mkdir(parents=True, exist_ok=True)
    rows = [
        ["FAM1", "Family One", "orthofinder", "2026.1", "ENSG00000171862", "PTEN"],
        ["FAM1", "Family One", "orthofinder", "2026.1", "ENSG00000157764", "BRAF"],
        ["FAM2", "Family Two", "hgnc_gene_groups", "2026-01", "ENSG00000141510", "TP53"],
    ]
    content = _tsv(fdir / "gene_families.tsv",
                   gl._FAMILY_DATA_COLUMNS, rows)
    manifest = {
        "step": "gene_families",
        "schema_version": 1,
        "status": "ok",
        "created": "2026-12-21T00:00:00+00:00",
        "sources": [
            {"source": "orthofinder", "status": "ok", "source_version": "2026.1"},
            {"source": "hgnc_gene_groups", "status": "ok", "source_version": "2026-01"},
        ],
        "default_source": "orthofinder",
        "n_families": 2,
        "n_memberships": 3,
        "n_genes": 3,
        "warnings": [],
        "files": ["gene_families.tsv"],
        "file_sizes": {"gene_families.tsv": content.stat().st_size},
    }
    _write_text(fdir / "gene_families.manifest.json",
                json.dumps(manifest, indent=2) + "\n")
    return fdir


def _combined_fixture(root, *, with_consensus=True):
    fx = _enrich_fixture(root, with_consensus=with_consensus)
    _write_families(fx["root"])
    return fx


def _generate(fx, *, out_dir=None, locale="en", **kwargs):
    out = Path(out_dir) if out_dir else Path(fx["root"]) / "results" / "gene_lookup"
    manifest, data = gl.generate_gene_lookup(
        root=fx["root"], results_dir=fx["results"], out_dir=out,
        config={"models": fx["models"], "ui": {"locale": locale}},
        organism=fx["organism"], models=fx["models"],
        max_static_table_rows=50, locale=locale, **kwargs,
    )
    return manifest, data, out


class StructuredSearchParserTests(unittest.TestCase):
    def test_parse_terms_quotes_escapes_operators_and_or(self):
        p = gl.parse_search_query(
            'model:inferential_a method:"edgeR QL F-test" padj<0.05 '
            '|log2FC|>=1 pvalue<=0.01 log2FC<=-1 stat>=4 direction:up'
        )
        self.assertEqual(p["status"], "ok")
        self.assertEqual(len(p["groups"]), 1)
        self.assertEqual(len(p["terms"]), 8)
        facets = {t.get("facet"): t for t in p["facet_terms"]}
        self.assertEqual(facets["model"]["raw_value"], "inferential_a")
        self.assertEqual(facets["method"]["raw_value"], "edgeR QL F-test")
        thresholds = {t["facet"]: t for t in p["threshold_terms"]}
        self.assertEqual(thresholds["padj"]["op"], "<")
        self.assertEqual(thresholds["padj"]["value"], 0.05)
        self.assertEqual(thresholds["abs_log2fc"]["op"], ">=")
        self.assertEqual(thresholds["abs_log2fc"]["value"], 1.0)
        self.assertEqual(thresholds["pvalue"]["op"], "<=")
        self.assertEqual(thresholds["log2fc"]["op"], "<=")
        self.assertEqual(thresholds["log2fc"]["value"], -1.0)
        self.assertEqual(thresholds["stat"]["value"], 4.0)
        # escaped space and quoted family name
        p2 = gl.parse_search_query(r'panel:FAM\ 1 family:"Fam 1"')
        self.assertEqual(p2["status"], "ok")
        vals = [t["raw_value"] for t in p2["facet_terms"]]
        self.assertEqual(vals, ["FAM 1", "Fam 1"])
        # uppercase OR splits alternatives; quoted OR is free text
        p3 = gl.parse_search_query("PTEN padj<0.05 OR BRAF family:FAM1")
        self.assertEqual(p3["status"], "ok")
        self.assertTrue(p3["uses_or"])
        self.assertEqual(len(p3["groups"]), 2)
        self.assertEqual(len(p3["groups"][0]), 2)
        self.assertEqual(len(p3["groups"][1]), 2)
        p4 = gl.parse_search_query('PTEN AND padj<0.05 OR "OR"')
        self.assertEqual(p4["status"], "ok")
        self.assertEqual(len(p4["groups"]), 2)
        self.assertEqual(p4["groups"][1][0]["kind"], "free_text")
        self.assertEqual(p4["groups"][1][0]["raw"], "OR")
        # consensus threshold and status
        p5 = gl.parse_search_query("consensus:>=2/4 consensus:robust_consensus")
        self.assertEqual(p5["status"], "ok")
        ct = p5["consensus_threshold_terms"][0]
        self.assertEqual((ct["op"], ct["k"], ct["n"]), (">=", 2, 4))

    def test_invalid_and_empty_queries_are_explicit(self):
        self.assertEqual(gl.parse_search_query("   ")["status"], "empty_query")
        invalid = [
            "padj:0.05",
            "unknown:foo",
            "padj<2",
            "pvalue<=-0.1",
            "|log2FC|>=-1",
            "direction:sideways",
            "consensus:maybe",
            "consensus:>=5/4",
            "model:",
            "OR PTEN",
            "PTEN OR",
            "PTEN AND",
            'model:"unterminated',
        ]
        for q in invalid:
            with self.subTest(query=q):
                p = gl.parse_search_query(q)
                self.assertEqual(p["status"], "invalid_query", q)
                self.assertTrue(p["message"])


class StructuredSearchEvaluationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._td = tempfile.TemporaryDirectory()
        cls.fx = _combined_fixture(cls._td.name)
        cls.manifest, cls.data, cls.out = _generate(cls.fx)
        cls.genes = cls.data["genes"]
        cls.models = cls.data["models"]

    @classmethod
    def tearDownClass(cls):
        cls._td.cleanup()

    def search(self, q, **kw):
        kw.setdefault("models", self.models)
        return gl.search_genes_structured(q, self.genes, **kw)

    def test_free_text_and_ambiguity(self):
        r = self.search("PTEN")
        self.assertEqual(r["status"], "found")
        self.assertEqual(r["matches"], ["ENSG00000171862"])
        r = self.search("TP53")
        self.assertEqual(r["status"], "ambiguous")
        self.assertEqual(len(r["candidates"]), 2)
        self.assertTrue(all(c["kind"] == "gene" for c in r["candidates"]))
        self.assertEqual(r["matches"], [])
        r = self.search("TP53 padj<0.05")
        self.assertEqual(r["status"], "ambiguous")
        self.assertEqual({c["gene_id"] for c in r["candidates"]},
                         {"ENSG00000141510", "ENSG00000999999"})
        r = self.search("NOT_A_GENE")
        self.assertEqual(r["status"], "not_found")

    def test_model_method_thresholds_and_direction(self):
        r = self.search("model:inferential_a padj<0.05")
        self.assertEqual(r["status"], "found")
        self.assertEqual(set(r["matches"]), {
            "ENSG00000171862", "ENSG00000157764", "NOVEL_GENE_1",
        })
        # model resolved by display name
        r_name = self.search('model:"Model A" padj<0.05')
        self.assertEqual(set(r_name["matches"]), set(r["matches"]))
        # method facet restricts threshold evaluation to that method
        r_m = self.search("model:inferential_a method:limma_trend log2FC<0")
        self.assertEqual(set(r_m["matches"]), {
            "ENSG00000171862", "ENSG00000157764",
        })
        r_edger = self.search('method:"edgeR QL F-test" padj<0.05')
        self.assertEqual(set(r_edger["matches"]), {
            "ENSG00000171862", "ENSG00000157764", "NOVEL_GENE_1",
        })
        r_abs = self.search("|log2FC|>=1")
        self.assertEqual(set(r_abs["matches"]), {
            "ENSG00000171862", "ENSG00000157764",
            "ENSG00000141510", "NOVEL_GENE_1",
        })
        self.assertEqual(set(self.search("abs_log2FC>=1")["matches"]),
                         set(r_abs["matches"]))
        r_p = self.search("model:inferential_a pvalue<0.0005")
        self.assertEqual(set(r_p["matches"]), {
            "ENSG00000157764", "NOVEL_GENE_1",
        })
        r_stat = self.search("model:inferential_a stat<=-4")
        self.assertEqual(set(r_stat["matches"]), {
            "ENSG00000157764", "ENSG00000141510",
        })
        self.assertEqual(set(self.search("direction:down")["matches"]), {
            "ENSG00000171862", "ENSG00000157764", "ENSG00000141510",
        })
        self.assertEqual(set(self.search("direction:zero")["matches"]),
                         {"ENSG00000200001"})
        self.assertEqual(set(self.search("direction:none")["matches"]),
                         {"ENSG00000999999"})
        r_up = self.search("model:inferential_a padj<0.05 direction:up")
        self.assertEqual(set(r_up["matches"]), {
            "ENSG00000171862", "NOVEL_GENE_1",
        })
        # descriptive two-sample model has no inferential padj/pvalue/stat
        self.assertEqual(
            self.search("model:descriptive_b padj<0.05")["status"], "not_found"
        )
        self.assertEqual(
            set(self.search("model:descriptive_b log2FC<=-1")["matches"]),
            {"ENSG00000171862"},
        )

    def test_families_panels_consensus_and_or(self):
        r = self.search("panel:cell_wall")
        self.assertEqual(set(r["matches"]), {
            "ENSG00000171862", "ENSG00000157764",
        })
        r_label = self.search('panel:"Cell wall biogenesis"')
        self.assertEqual(set(r_label["matches"]), set(r["matches"]))
        r_fam = self.search("family:FAM1")
        self.assertEqual(set(r_fam["matches"]), {
            "ENSG00000171862", "ENSG00000157764",
        })
        r_og = self.search("orthogroup:FAM1")
        self.assertEqual(set(r_og["matches"]), set(r_fam["matches"]))
        r_src = self.search("family_source:hgnc_gene_groups family:FAM2")
        self.assertEqual(set(r_src["matches"]), {"ENSG00000141510"})
        # same family id in another source is not returned when source restricts
        self.assertEqual(
            self.search("family_source:hgnc_gene_groups family:FAM1")["status"],
            "not_found",
        )
        # consensus status/threshold (fixture: N=3; PTEN 2, BRAF 3, TP53 0)
        self.assertEqual(
            set(self.search("consensus:>=2/3")["matches"]),
            {"ENSG00000171862", "ENSG00000157764"},
        )
        self.assertEqual(
            set(self.search("consensus:>=3/3")["matches"]),
            {"ENSG00000157764"},
        )
        self.assertEqual(
            set(self.search("consensus:robust_consensus")["matches"]),
            {"ENSG00000171862", "ENSG00000157764"},
        )
        self.assertEqual(
            set(self.search("consensus:not_significant")["matches"]),
            {"ENSG00000141510"},
        )
        self.assertEqual(
            self.search("consensus:>=2/4")["status"], "not_found"
        )
        # OR groups are alternatives
        r_or = self.search(
            "PTEN model:descriptive_b OR BRAF model:inferential_a"
        )
        self.assertEqual(set(r_or["matches"]), {
            "ENSG00000171862", "ENSG00000157764",
        })

    def test_unknown_and_ambiguous_facet_values_have_candidates(self):
        for q in (
            "model:nope",
            "method:nope",
            "panel:nope",
            "family:nope",
            "family_source:nope",
        ):
            with self.subTest(query=q):
                r = self.search(q)
                self.assertEqual(r["status"], "invalid_query", q)
                self.assertTrue(r["candidates"], q)
                self.assertTrue(all(
                    c.get("kind") == "facet_value" for c in r["candidates"]
                ))
        # ambiguous family name across two distinct ids/sources
        genes = {
            "G1": {
                "gene_id": "G1", "symbol": "G1",
                "families": [{"family_source": "s1", "family_id": "F1",
                              "family_name": "Kinase"}],
                "panels": [], "model_data": {},
            },
            "G2": {
                "gene_id": "G2", "symbol": "G2",
                "families": [{"family_source": "s2", "family_id": "F2",
                              "family_name": "Kinase"}],
                "panels": [], "model_data": {},
            },
        }
        r = gl.search_genes_structured("family:Kinase", genes)
        self.assertEqual(r["status"], "ambiguous")
        self.assertEqual({c["value"] for c in r["candidates"]}, {"F1", "F2"})
        # ambiguous model display name
        models = [
            {"slug": "m1", "name": "Same"},
            {"slug": "m2", "name": "Same"},
        ]
        r = gl.search_genes_structured("model:Same", genes, models=models)
        self.assertEqual(r["status"], "ambiguous")
        self.assertEqual({c["value"] for c in r["candidates"]}, {"m1", "m2"})

    def test_result_caps_and_truncation(self):
        r = self.search("model:inferential_a", max_results=2)
        self.assertEqual(r["status"], "found")
        self.assertEqual(r["total_matches"], 6)
        self.assertEqual(r["shown_matches"], 2)
        self.assertEqual(len(r["matches"]), 2)
        self.assertTrue(r["truncated"])
        self.assertEqual(r["max_results"], 2)
        self.assertIn("cap 2", r["message"])
        r0 = self.search("model:inferential_a", max_results=0)
        self.assertEqual(r0["total_matches"], 6)
        self.assertEqual(r0["matches"], [])
        self.assertTrue(r0["truncated"])

    def test_indexed_and_legacy_search_agree(self):
        genes = {g["gene_id"]: g for g in self.genes}
        index = gl.build_gene_search_index(genes)
        queries = [
            "PTEN", "pten", "TP53", "SHAREDALIAS", "5728", "ENSG00000171862",
            "ensg00000171862.9", "NOPE", "   ", "K-RAS", "P53",
        ]
        for q in queries:
            with self.subTest(query=q):
                old = gl.search_genes(q, genes)
                new = gl._search_genes_indexed(q, genes, index)
                self.assertEqual(old, new)

    def test_vocabulary_and_manifest_search_metadata(self):
        self.assertIn("search", self.manifest)
        search = self.manifest["search"]
        self.assertEqual(search["syntax_version"], 1)
        self.assertEqual(search["max_results"], gl.DEFAULT_MAX_SEARCH_RESULTS)
        self.assertIn("model", search["facets"])
        self.assertIn("padj", search["threshold_facets"])
        limits = self.manifest["limits"]
        for key in (
            "max_search_results", "max_bulk_items",
            "max_bulk_candidates_per_item", "max_selection_genes",
        ):
            self.assertIn(key, limits)
        self.assertEqual(search["bulk_tsv_filename"], "gene_lookup_bulk_results.tsv")
        self.assertEqual(search["selection_tsv_filename"], "gene_lookup_selection.tsv")


class BulkAndSelectionHelperTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._td = tempfile.TemporaryDirectory()
        cls.fx = _combined_fixture(cls._td.name)
        cls.manifest, cls.data, cls.out = _generate(cls.fx)
        cls.genes = cls.data["genes"]

    @classmethod
    def tearDownClass(cls):
        cls._td.cleanup()

    def test_bulk_statuses_duplicates_caps_and_empty(self):
        r = gl.bulk_search_genes("PTEN, BRAF\nTP53 TP53 nope\n\n", self.genes)
        self.assertEqual(r["status"], "ok")
        self.assertEqual([row["status"] for row in r["rows"]],
                         ["mapped", "mapped", "ambiguous", "duplicate", "unmapped"])
        dup = r["rows"][3]
        self.assertEqual(dup["duplicate_of"], 3)
        self.assertEqual(dup["input"], "TP53")
        self.assertEqual(r["summary"]["mapped"], 2)
        self.assertEqual(r["summary"]["ambiguous"], 1)
        self.assertEqual(r["summary"]["duplicate"], 1)
        self.assertEqual(r["summary"]["unmapped"], 1)
        self.assertEqual(r["summary"]["processed_inputs"], 5)
        # candidate cap per ambiguous row
        r_cap = gl.bulk_search_genes("TP53", self.genes, max_candidates=1)
        row = r_cap["rows"][0]
        self.assertEqual(len(row["candidates"]), 1)
        self.assertEqual(row["candidates_total"], 2)
        self.assertTrue(row["candidates_truncated"])
        # input cap/truncation explicit
        r_trunc = gl.bulk_search_genes("PTEN BRAF TP53", self.genes, max_items=2)
        self.assertEqual(r_trunc["inputs_total"], 3)
        self.assertEqual(r_trunc["inputs_processed"], 2)
        self.assertEqual(r_trunc["omitted"], 1)
        self.assertTrue(r_trunc["truncated"])
        self.assertEqual(r_trunc["summary"]["omitted_inputs"], 1)
        self.assertIn("max_bulk_items=2", r_trunc["message"])
        # empty input
        r_empty = gl.bulk_search_genes("  ,\n", self.genes)
        self.assertEqual(r_empty["status"], "empty_query")
        self.assertEqual(r_empty["rows"], [])
        # large list capped explicitly (default max_bulk_items=2000)
        big = " ".join(f"UNKNOWN_{i}" for i in range(2500))
        r_big = gl.bulk_search_genes(big, self.genes)
        self.assertEqual(r_big["inputs_total"], 2500)
        self.assertEqual(r_big["inputs_processed"], gl.DEFAULT_MAX_BULK_ITEMS)
        self.assertEqual(r_big["omitted"], 500)
        self.assertTrue(r_big["truncated"])
        self.assertEqual(len(r_big["rows"]), gl.DEFAULT_MAX_BULK_ITEMS)
        self.assertIn("max_bulk_items=2000", r_big["message"])

    def test_bulk_tsv_escaping_and_selection_helpers(self):
        genes = {
            "G1": {
                "gene_id": "G1", "symbol": 'SYM\t"<script>"',
                "biotype": "protein_coding",
                "description": "desc\twith\nnewline <script>alert(1)</script>",
                "entrez": "1", "aliases": ["A<B>", "C\tD"], "model_data": {},
            },
            "G2": {
                "gene_id": "G2", "symbol": "S2", "biotype": None,
                "description": None, "entrez": None, "aliases": [], "model_data": {},
            },
        }
        r = gl.bulk_search_genes("G1, G1, G2", genes)
        tsv = gl.format_bulk_results_tsv(r)
        lines = tsv.splitlines()
        self.assertEqual(len(lines), 1 + len(r["rows"]))
        header = lines[0].split("\t")
        self.assertEqual(header[0], "input")
        self.assertIn("candidates_json", header)
        cells = lines[1].split("\t")
        self.assertEqual(len(cells), len(header))
        self.assertIn('SYM "<script>"', cells[3])
        self.assertIn("desc with newline", cells[5])
        self.assertNotIn("\nnewline", tsv)
        self.assertTrue(tsv.endswith("\n"))
        # selection TSV: gene_id first, dedupe, skip missing, escape cells
        sel = gl.format_gene_selection_tsv(genes, ["G1", "G1", "MISSING", "G2"])
        sel_lines = sel.splitlines()
        self.assertEqual(sel_lines[0].split("\t")[0], "gene_id")
        self.assertEqual(sel_lines[0].split("\t"), gl.GENE_SELECTION_COLUMNS)
        self.assertEqual(len(sel_lines), 3)
        self.assertTrue(sel_lines[1].startswith("G1\t"))
        self.assertIn("A<B>;C D", sel_lines[1])
        self.assertIn("<script>", sel_lines[1])
        self.assertEqual(gl.format_gene_selection_ids(["G1", "G1", "G2", " "]),
                         "G1\nG2\n")
        self.assertEqual(gl.format_gene_selection_ids([]), "")
        cmd = gl.gene_selection_panel_command(
            results_dir="results", selection_filename="gene_lookup_selection.tsv"
        )
        self.assertIn("bin/rtrans-gene-panel", cmd)
        self.assertIn("--genes-file gene_lookup_selection.tsv", cmd)


class HtmlAndDeepLinkTests(unittest.TestCase):
    def test_generated_html_controls_scripts_escaping_localization(self):
        with tempfile.TemporaryDirectory() as td:
            fx = _combined_fixture(td)
            # inject HTML/JS-sensitive annotation fields
            ann_path = fx["root"] / "resources" / "annotation_cache" / "hsa" / "annotation.tsv"
            text = ann_path.read_text(encoding="utf-8").replace(
                "phosphatase and tensin homolog",
                'phosphatase <script>alert("x")</script> & quote',
            )
            ann_path.write_text(text, encoding="utf-8")
            manifest, data, out = _generate(fx)
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertNotIn("<script>alert(\"x\")</script>", html_doc)
            self.assertIn("&lt;script&gt;alert(&quot;x&quot;)&lt;/script&gt;", html_doc)
            # offline
            self.assertIsNone(re.search(r"<script[^>]+\bsrc\s*=", html_doc, re.I))
            self.assertIsNone(re.search(r"<link[^>]+\bhref\s*=", html_doc, re.I))
            self.assertNotIn("cdn.", html_doc.lower())
            # new UI controls / JS functions / caps
            for needle in (
                'id="gene-search"', 'id="search-counts"', 'id="structured-help"',
                'id="selection-panel"', 'id="select-all-results"',
                'id="clear-selection"', 'id="export-selection-tsv"',
                'id="export-selection-ids"', 'id="selection-command"',
                'id="bulk-input"', 'id="bulk-file"', 'id="bulk-run"',
                'id="bulk-clear"', 'id="bulk-export"', 'id="bulk-results-table"',
                "data-select-gene", "FileReader", "gene_lookup_bulk_results.tsv",
                "gene_lookup_selection.tsv", "gene_lookup_selection_ids.txt",
                "--genes-file", "parseStructuredQuery", "evaluateStructuredQuery",
                "searchGenesIndexed", "bulkSearchGenes", "formatBulkResultsTsv",
                "URLSearchParams", '_params.get("gene")', '_params.get("query")',
                '_params.get("q")', '_params.get("model")', "_params.getAll",
                'params.getAll(key)', "family_source",
                'role="status"', "aria-live", "max_search_results",
                "consensus:robust_consensus", "|log2FC|&gt;=1",
            ):
                self.assertIn(needle, html_doc, needle)
            # embedded main payload carries compact search index metadata + _sf
            embedded = _decode_inline_main(html_doc)
            self.assertEqual(embedded["_search_index_meta"]["format"],
                             "compact-facets-v1")
            self.assertIn("model_slugs", embedded["_search_index_meta"])
            gene_map = {g["gene_id"]: g for g in embedded["genes"]}
            pten = gene_map["ENSG00000171862"]
            self.assertIn("_sf", pten)
            self.assertTrue(pten["_sf"]["d"])
            self.assertIn("c", pten["_sf"])
            # manifest includes search/index metadata and limits
            self.assertEqual(manifest["search"]["syntax_version"], 1)
            self.assertEqual(manifest["limits"]["max_search_results"], 500)
            self.assertEqual(manifest["limits"]["max_bulk_items"], 2000)
            self.assertEqual(manifest["limits"]["max_selection_genes"], 5000)
            # node JS syntax check
            node = shutil.which("node")
            if node:
                js_match = re.search(r"<script>\s*(.*?)</script>\s*</body>",
                                     html_doc, re.S)
                self.assertIsNotNone(js_match)
                with tempfile.TemporaryDirectory() as jtd:
                    js_path = Path(jtd) / "gene_lookup_inline.js"
                    js_path.write_text(js_match.group(1), encoding="utf-8")
                    jr = subprocess.run([node, "--check", str(js_path)],
                                        capture_output=True, text=True)
                    self.assertEqual(jr.returncode, 0, jr.stderr)
            # Russian localization renders localized new labels
            manifest_ru, _data_ru, out_ru = _generate(
                fx, out_dir=Path(td) / "ru_out", locale="ru"
            )
            html_ru = (out_ru / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn('lang="ru"', html_ru)
            ru = i18n.catalog_messages("ru")
            self.assertIn(ru["gl.bulk_heading"], html_ru)
            self.assertIn(ru["gl.selection_heading"], html_ru)
            self.assertIn(ru["gl.syntax_help_toggle"], html_ru)
            self.assertEqual(set(i18n.catalog_messages("en")), set(ru))
            for key in (
                "gl.bulk_heading", "gl.selection_heading", "gl.search_counts",
                "gl.syntax_help_toggle", "gl.deep_link_help",
                "gl.select_all", "gl.clear_selection",
            ):
                self.assertTrue(i18n.catalog_messages("en")[key].strip(), key)
                self.assertTrue(ru[key].strip(), key)

    def test_inline_js_runtime_matches_python_queries_bulk_selection(self):
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not installed in this environment")
        with tempfile.TemporaryDirectory() as td:
            fx = _combined_fixture(td)
            manifest, data, out = _generate(fx)
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            js = re.search(r"<script>\s*(.*?)</script>\s*</body>", html_doc, re.S).group(1)
            labels = re.search(
                r'<script type="application/json" id="gene-lookup-labels">(.*?)</script>',
                html_doc, re.S,
            ).group(1)
            main64 = re.search(
                r'<script type="application/octet-stream" id="gene-lookup-data" '
                r'data-encoding="gzip\+base64">(.*?)</script>',
                html_doc, re.S,
            ).group(1)
            payload_path = Path(td) / "payload.json"
            payload_path.write_text(json.dumps(
                {"js": js, "labels": labels, "main64": main64}
            ), encoding="utf-8")
            harness = r"""
const fs = require("fs");
const vm = require("vm");
const payload = JSON.parse(fs.readFileSync(process.argv[2], "utf8"));
function makeEl(id) {
  const attrs = {};
  return {
    id: id || "", textContent: "", value: "", className: "", innerHTML: "",
    options: [], style: {}, files: [],
    classList: { add: function(){}, remove: function(){}, toggle: function(){} },
    setAttribute: function(k, v){ attrs[k] = v; },
    getAttribute: function(k){ return Object.prototype.hasOwnProperty.call(attrs, k) ? attrs[k] : null; },
    hasAttribute: function(k){ return Object.prototype.hasOwnProperty.call(attrs, k); },
    addEventListener: function(){}, appendChild: function(){}, removeChild: function(){},
    remove: function(){}, querySelectorAll: function(){ return []; },
    querySelector: function(){ return null; }, closest: function(){ return null; },
    focus: function(){}, select: function(){}, click: function(){}
  };
}
const elements = {};
const mainEl = makeEl("gene-lookup-data");
mainEl.textContent = payload.main64;
mainEl.setAttribute("data-encoding", "gzip+base64");
elements["gene-lookup-data"] = mainEl;
const labelsEl = makeEl("gene-lookup-labels");
labelsEl.textContent = payload.labels;
elements["gene-lookup-labels"] = labelsEl;
global.window = { location: { search: "" }, addEventListener: function(){} };
global.document = {
  getElementById: function(id) {
    if (!elements[id]) { elements[id] = makeEl(id); }
    return elements[id];
  },
  querySelectorAll: function(){ return []; },
  createElement: function(tag){ return makeEl(tag); },
  body: { appendChild: function(){}, removeChild: function(){} }
};
global.window.document = global.document;
global.navigator = global.navigator || {};
const resultPromise = vm.runInThisContext(payload.js);
Promise.resolve(resultPromise).then(function () {
  return new Promise(function (resolve) { setTimeout(resolve, 30); });
}).then(function () {
  const api = global.window.__RTRANS_GENE_SEARCH__;
  if (!api) { throw new Error("search API was not exported"); }
  const queries = %s;
  const out = { queries: {} };
  queries.forEach(function (q) {
    out.queries[q] = api.evaluateStructuredQuery(api.parseStructuredQuery(q));
  });
  out.bulk = api.bulkSearchGenes("PTEN, BRAF\nTP53 TP53 nope");
  api.toggleSelectedGene("ENSG00000171862", true);
  api.toggleSelectedGene("ENSG00000157764", true);
  api.toggleSelectedGene("ENSG00000171862", true);
  out.selectedIds = api.getSelectedIds();
  out.selectionTsv = api.selectionTsvText();
  out.selectionIds = api.selectionIdsText();
  console.log(JSON.stringify(out));
}).catch(function (err) {
  console.error(err && err.stack || err);
  process.exit(1);
});
""" % json.dumps([
                "PTEN", "model:inferential_a padj<0.05",
                "model:inferential_a method:limma_trend log2FC<0",
                "|log2FC|>=1", "direction:none", "consensus:>=2/3",
                "consensus:not_significant", "family_source:hgnc_gene_groups family:FAM2",
                "panel:cell_wall", "TP53 padj<0.05", "model:nope",
                "padj:0.05", "PTEN model:descriptive_b OR BRAF model:inferential_a",
            ])
            harness_path = Path(td) / "harness.js"
            harness_path.write_text(harness, encoding="utf-8")
            proc = subprocess.run(
                [node, str(harness_path), str(payload_path)],
                capture_output=True, text=True, encoding="utf-8",
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            js_out = json.loads(proc.stdout)
            for q, js_res in js_out["queries"].items():
                py_res = gl.search_genes_structured(
                    q, data["genes"], models=data["models"]
                )
                with self.subTest(query=q):
                    self.assertEqual(js_res["status"], py_res["status"], q)
                    self.assertEqual(js_res.get("matches"), py_res.get("matches"), q)
                    self.assertEqual(js_res.get("total_matches"),
                                     py_res.get("total_matches"), q)
                    self.assertEqual(js_res.get("shown_matches"),
                                     py_res.get("shown_matches"), q)
                    self.assertEqual(js_res.get("truncated"), py_res.get("truncated"), q)
                    if py_res["status"] == "ambiguous" or q == "model:nope":
                        self.assertTrue(js_res.get("candidates"), q)
            py_bulk = gl.bulk_search_genes(
                "PTEN, BRAF\nTP53 TP53 nope", data["genes"]
            )
            self.assertEqual(
                [r["status"] for r in js_out["bulk"]["rows"]],
                [r["status"] for r in py_bulk["rows"]],
            )
            self.assertEqual(
                js_out["bulk"]["summary"], py_bulk["summary"]
            )
            self.assertEqual(js_out["selectedIds"],
                             ["ENSG00000171862", "ENSG00000157764"])
            self.assertEqual(
                js_out["selectionTsv"],
                gl.format_gene_selection_tsv(
                    data["genes"], ["ENSG00000171862", "ENSG00000157764"]
                ),
            )
            self.assertEqual(
                js_out["selectionIds"],
                gl.format_gene_selection_ids(
                    ["ENSG00000171862", "ENSG00000157764"]
                ),
            )

    def test_share_mode_redaction_before_embedding_and_exports(self):
        from test_report_redaction import (
            ALL_SENTINELS, rename_fixture_tokens, write_sentinel_samples,
        )
        with tempfile.TemporaryDirectory() as td:
            fx = _combined_fixture(td)
            root = fx["root"]
            mapping = {"S1": "SENSITIVE_SAMPLE_001", "S2": "SENSITIVE_SAMPLE_002",
                       "S3": "SENSITIVE_SAMPLE_003", "T1": "SENSITIVE_SAMPLE_004",
                       "T2": "SENSITIVE_SAMPLE_005"}
            rename_fixture_tokens(root / "results", mapping)
            write_sentinel_samples(root, list(mapping.values()))
            cfg = {
                "models": fx["models"],
                "samples": "config/samples.tsv",
                "reporting": {
                    "redaction": {"mode": "share",
                                  "sensitive_columns": ["ClinicalStatus"]}
                },
                "ui": {"locale": "en"},
            }
            out = root / "results" / "gene_lookup_share"
            manifest, data = gl.generate_gene_lookup(
                root=root, results_dir=root / "results", out_dir=out,
                config=cfg, organism=fx["organism"], models=fx["models"],
                max_static_table_rows=50, locale="en",
            )
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            data_text = (out / "gene_lookup_data.json").read_text(encoding="utf-8")
            embedded = _decode_inline_main(html_doc)
            combined = "\n".join([html_doc, data_text, json.dumps(embedded)])
            for sentinel in ALL_SENTINELS:
                self.assertNotIn(sentinel, combined)
            self.assertEqual(manifest["redaction"]["status"], "redacted")
            # exports use embedded data only; no additional unredacted fields
            self.assertIn("REDACTED_SAMPLE_", combined)
            self.assertNotIn("SENSITIVE_SAMPLE_001", combined)
            # redacted data still supports structured search and exports
            r = gl.search_genes_structured(
                "model:inferential_a padj<0.05", data["genes"], models=data["models"]
            )
            self.assertEqual(r["status"], "found")
            sel = gl.format_gene_selection_tsv(data["genes"], r["matches"])
            self.assertIn("ENSG00000171862", sel)


class GenePanelsGenesFileTests(unittest.TestCase):
    def test_gene_lookup_url_and_genes_file_cli(self):
        from test_gene_panels import _make_fixture as make_panel_fixture
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = make_panel_fixture(td)
            selection = Path(td) / "gene_lookup_selection.tsv"
            selection.write_text(
                "# exported from gene_lookup\n"
                "gene_id\tsymbol\tbiotype\tdescription\tentrez\taliases\n"
                "G5\tG5\tprotein_coding\tChalcone synthase 1\t\t\n"
                "G1\tG1\tprotein_coding\tCellulose synthase A\t\t\n"
                "G5\tG5\tprotein_coding\tdup\t\t\n"
                "\t\t\t\t\t\n"
                "G999_UNKNOWN\tUNK\t\t\t\t\n",
                encoding="utf-8",
            )
            # loader handles header/first column/duplicates/blank lines
            info = gp.load_genes_file(selection)
            self.assertEqual(info["genes"], ["G5", "G1", "G999_UNKNOWN"])
            self.assertEqual(info["n_duplicates"], 1)
            self.assertEqual(info["column_index"], 0)
            self.assertEqual(info["header"][0], "gene_id")
            self.assertTrue(info["sha256"])
            # one-ID-per-line file without header
            plain = Path(td) / "ids.txt"
            plain.write_text("G5\n\nG1\nG5\n", encoding="utf-8")
            self.assertEqual(gp.load_genes_file(plain)["genes"], ["G5", "G1"])
            # missing/empty files are explicit errors
            with self.assertRaises(ValueError):
                gp.load_genes_file(Path(td) / "missing.tsv")
            empty = Path(td) / "empty.txt"
            empty.write_text("# only comments\n\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                gp.load_genes_file(empty)
            out = results / "gene_panels"
            proc = subprocess.run(
                [
                    sys.executable, str(CLI), "--root", str(root),
                    "--config", str(config_path), "--results", str(results),
                    "--out", str(out), "--panel", "selected",
                    "--genes-file", str(selection),
                ],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            manifest = json.loads(
                (out / "gene_panels.manifest.json").read_text(encoding="utf-8")
            )
            panel = manifest["panels"]["selected"]
            self.assertEqual(panel["n_genes"], 3)
            self.assertTrue((out / "selected.xlsx").is_file())
            # selection provenance in manifest/inputs/panel
            self.assertTrue(manifest["inputs"]["selection_file"].endswith(
                "gene_lookup_selection.tsv"
            ))
            self.assertEqual(manifest["inputs"]["selection_file"],
                             manifest["selection"]["file"])
            self.assertEqual(manifest["selection"]["n_genes"], 3)
            self.assertEqual(manifest["selection"]["n_duplicates"], 1)
            self.assertEqual(manifest["selection"]["genes"],
                             ["G5", "G1", "G999_UNKNOWN"])
            self.assertEqual(panel["selection_source"]["n_genes"], 3)
            self.assertTrue(any(
                w["code"] == "selection_genes_missing_from_annotation"
                for w in manifest["warnings"]
            ))
            # gene_lookup deep links relative to gene_panels output dir
            self.assertEqual(
                panel["gene_lookup_url"],
                "../gene_lookup/gene_lookup.html?query=panel%3Aselected",
            )
            self.assertEqual(
                manifest["links"]["panel_gene_lookup_urls"]["selected"],
                panel["gene_lookup_url"],
            )
            readme = (out / "README.txt").read_text(encoding="utf-8")
            self.assertIn("gene_lookup=../gene_lookup/gene_lookup.html?query=panel%3Aselected",
                          readme)
            self.assertIn("gene_lookup_selection.tsv", readme)
            self.assertIn("sha256=", readme)
            self.assertIn("- selected: Custom panel selected; genes=3;", readme)
            # Sources sheet has selection provenance
            from openpyxl import load_workbook
            wb = load_workbook(out / "selected.xlsx", read_only=True, data_only=True)
            self.assertIn("README", wb.sheetnames)
            readme_cells = "\n".join(
                str(c) for row in wb["README"].iter_rows(values_only=True)
                for c in row if c is not None
            )
            self.assertIn("gene_lookup.html?query=panel%3Aselected", readme_cells)
            src_values = [
                str(c) for row in wb["Sources"].iter_rows(values_only=True)
                for c in row if c is not None
            ]
            self.assertTrue(any("gene_selection_file" in v for v in src_values))
            self.assertTrue(any("G999_UNKNOWN" in v or "gene_selection_file" in v
                                for v in src_values))
            wb.close()
            # --genes and --genes-file combine
            out2 = Path(td) / "out_both"
            proc2 = subprocess.run(
                [
                    sys.executable, str(CLI), "--root", str(root),
                    "--config", str(config_path), "--results", str(results),
                    "--out", str(out2), "--panel", "both",
                    "--genes", "G7", "--genes-file", str(plain),
                ],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(proc2.returncode, 0, proc2.stdout + proc2.stderr)
            m2 = json.loads((out2 / "gene_panels.manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(m2["panels"]["both"]["n_genes"], 3)  # G7 + G5 + G1
            # missing genes-file -> exit 2 with clear message
            proc3 = subprocess.run(
                [
                    sys.executable, str(CLI), "--root", str(root),
                    "--config", str(config_path), "--results", str(results),
                    "--out", str(Path(td) / "bad"), "--panel", "bad",
                    "--genes-file", str(Path(td) / "does_not_exist.tsv"),
                ],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(proc3.returncode, 2)
            self.assertIn("--genes-file", proc3.stderr)


if __name__ == "__main__":
    unittest.main()
