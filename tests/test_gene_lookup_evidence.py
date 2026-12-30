"""Gene card multi-method evidence, CI, panels, provenance and UI tests (#78)."""

from __future__ import annotations

import base64
import gzip
import json
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import gene_lookup as gl  # noqa: E402
import i18n  # noqa: E402
from test_gene_lookup import make_fixture, read_tsv, _write_text  # noqa: E402

ANNOTATION_CODE = "hsa"


def _enrich_fixture(root, *, edger=True, metadata=True, panels=True,
                    with_consensus=False):
    """Add edgeR QL, manifest provenance/design metadata and gene_panels."""
    fx = make_fixture(Path(root), with_consensus=with_consensus)
    results = fx["results"]
    a_dir = results / "models" / "inferential_a" / "modern"
    manifest_path = a_dir / "modern_de.manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if edger:
        edger_text = (
            "gene_id\tlogFC\tlogCPM\tF\tpvalue\tpadj\tsymbol\tbiotype\n"
            "ENSG00000171862\t1.1\t5.2\t7.5\t0.006\t0.02\tPTEN\tprotein_coding\n"
            "ENSG00000157764\t-1.8\t4.5\t9.0\t0.002\t0.004\tBRAF\tprotein_coding\n"
            "ENSG00000133703\t0.3\t3.5\t0.4\t0.6\t0.7\tKRAS\tprotein_coding\n"
            "NOVEL_GENE_1\t2.7\t1.5\t5.0\t0.01\t0.02\tNOVEL\tprotein_coding\n"
        )
        _write_text(a_dir / "de_edger_ql.tsv", edger_text)
        if "de_edger_ql.tsv" not in manifest["files"]:
            manifest["files"].append("de_edger_ql.tsv")
        manifest["file_sizes"]["de_edger_ql.tsv"] = len(edger_text.encode("utf-8"))
        manifest["de_methods_run"] = [
            "deseq2", "limma_voom", "limma_trend", "edger_ql",
        ]
        manifest["features"] = [
            "deseq2", "limma_voom", "limma_trend", "edger_ql",
        ]
        manifest["edger_ql"] = {
            "method": "edger_ql",
            "method_label": "edgeR QL F-test",
            "package": "edgeR",
            "package_version": "4.0.0",
            "output_file": "de_edger_ql.tsv",
            "normalization_method": "TMM",
        }
    if metadata:
        manifest["n_samples_used"] = 3
        manifest["design_columns"] = ["Intercept", "Condition_treatment"]
        manifest["software_versions"] = {
            "DESeq2": {"version": "1.40.0"},
            "limma": {"version": "3.58.0"},
            "edgeR": {"version": "4.0.0"},
            "R": {"version": "4.4.0"},
        }
        manifest["limma_normalization"] = {
            "method": "TMM",
            "edgeR_version": "4.0.0",
            "limma_version": "3.58.0",
        }
    _write_text(manifest_path, json.dumps(manifest, indent=2) + "\n")

    if panels:
        pdir = results / "gene_panels"
        content_cw = (
            "gene_id\tsymbol\tin_cell_wall\tpanel_categories\tmatched_by\n"
            "ENSG00000171862\tPTEN\tTRUE\tcell_wall\tannotation_regex\n"
            "ENSG00000157764\tBRAF\tTRUE\tcell_wall\tannotation_regex\n"
            "ENSG_UNKNOWN_PANEL\tUNKNOWN\tTRUE\tcell_wall\texplicit\n"
        )
        content_lig = (
            "gene_id\tsymbol\tin_lignin\tpanel_categories\tmatched_by\n"
            "ENSG00000171862\tPTEN\tTRUE\tcell_wall;lignin\tannotation_regex;explicit\n"
        )
        _write_text(pdir / "cell_wall_genes.tsv", content_cw)
        _write_text(pdir / "lignin_genes.tsv", content_lig)
        manifest_panels = {
            "step": "gene_panels",
            "schema_version": 1,
            "status": "ok",
            "status_detail": "ok",
            "organism": {"code": ANNOTATION_CODE},
            "builtin_panels_version": 1,
            "thresholds": {"padj_threshold": 0.05, "lfc_threshold": 1.0},
            "panels": {
                "cell_wall": {"id": "cell_wall", "label": "Cell wall biogenesis", "n_genes": 2},
                "lignin": {"id": "lignin", "label": "Lignin biosynthesis", "n_genes": 1},
            },
            "files": [
                "cell_wall_genes.tsv", "lignin_genes.tsv",
                "gene_panels.manifest.json", "README.txt",
            ],
            "file_sizes": {
                "cell_wall_genes.tsv": len(content_cw.encode("utf-8")),
                "lignin_genes.tsv": len(content_lig.encode("utf-8")),
            },
            "warnings": [],
        }
        _write_text(
            pdir / "gene_panels.manifest.json",
            json.dumps(manifest_panels, indent=2) + "\n",
        )
    return fx


def _generate(fx, *, out_dir=None, split_files=False, locale="en", **kwargs):
    out = Path(out_dir) if out_dir else Path(fx["root"]) / "results" / "gene_lookup"
    manifest, data = gl.generate_gene_lookup(
        root=fx["root"],
        results_dir=fx["results"],
        out_dir=out,
        config={"models": fx["models"]},
        organism=fx["organism"],
        models=fx["models"],
        max_static_table_rows=50,
        split_files=split_files,
        locale=locale,
        **kwargs,
    )
    return manifest, data, out


def _decode_inline_main(html_doc):
    m = re.search(
        r'<script type="application/octet-stream" id="gene-lookup-data" '
        r'data-encoding="gzip\+base64">(.*?)</script>',
        html_doc, re.S,
    )
    if not m:
        raise AssertionError("embedded main payload not found")
    return json.loads(gzip.decompress(base64.b64decode(m.group(1))).decode("utf-8"))


def _decode_inline_chunks(html_doc):
    chunks = []
    for m in re.finditer(
        r'<script type="application/octet-stream" class="gene-lookup-chunk" '
        r'id="gene-lookup-chunk-(\d+)" data-gene-chunk="\d+" '
        r'data-encoding="gzip\+base64">(.*?)</script>',
        html_doc, re.S,
    ):
        chunks.append(json.loads(
            gzip.decompress(base64.b64decode(m.group(2))).decode("utf-8")
        ))
    return chunks


class GeneLookupEvidenceTests(unittest.TestCase):
    def test_multimethod_evidence_ci_manifest_and_chunks(self):
        with tempfile.TemporaryDirectory() as td:
            fx = _enrich_fixture(td)
            manifest, data, out = _generate(fx)
            self.assertEqual(manifest["status"], "ok")
            header, _ = read_tsv(out / "gene_de.tsv")
            self.assertEqual(header, gl.GENE_DE_COLUMNS)
            for col in (
                "pvalue", "statistic", "statistic_label", "logcpm", "lfc_se",
                "lfc_ci_low", "lfc_ci_high", "ci_method", "ci_status",
            ):
                self.assertIn(col, header)
            _, rows = read_tsv(out / "gene_de.tsv")
            pten = {
                r["method_key"]: r for r in rows
                if r["gene_id"] == "ENSG00000171862" and r["model_slug"] == "inferential_a"
            }
            self.assertEqual(set(pten), {
                "deseq2_apeglm", "limma_voom", "limma_trend", "edger_ql",
            })
            deseq = pten["deseq2_apeglm"]
            self.assertEqual(deseq["pvalue"], "0.001")
            self.assertEqual(deseq["statistic"], "5")
            self.assertEqual(deseq["statistic_label"], "stat")
            self.assertEqual(deseq["lfc_se"], "0.2")
            self.assertAlmostEqual(float(deseq["lfc_ci_low"]), 1.2 - 1.959963984540054 * 0.2, places=6)
            self.assertAlmostEqual(float(deseq["lfc_ci_high"]), 1.2 + 1.959963984540054 * 0.2, places=6)
            self.assertEqual(deseq["ci_method"], "wald_normal_approx")
            limma = pten["limma_voom"]
            self.assertEqual(limma["statistic_label"], "t")
            # residual df = n_samples_used(3) - length(design_columns)(2) = 1
            self.assertAlmostEqual(float(limma["lfc_ci_low"]), -0.8 - 12.706 * abs(-0.8 / -2), places=5)
            self.assertAlmostEqual(float(limma["lfc_ci_high"]), -0.8 + 12.706 * abs(-0.8 / -2), places=5)
            self.assertEqual(limma["ci_method"], "limma_moderated_t")
            edger = pten["edger_ql"]
            self.assertEqual(edger["log2fc"], "1.1")
            self.assertEqual(edger["logcpm"], "5.2")
            self.assertEqual(edger["statistic"], "7.5")
            self.assertEqual(edger["statistic_label"], "F")
            self.assertEqual(edger["pvalue"], "0.006")
            self.assertEqual(edger["padj"], "0.02")
            self.assertEqual(edger["lfc_ci_low"], "NA")
            self.assertEqual(edger["lfc_ci_high"], "NA")
            self.assertIn("de_edger_ql.tsv", edger["ci_status"])
            self.assertIn("no ci is invented", edger["ci_status"].lower())

            # JSON records carry the same additive fields and descriptive has no p-values.
            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            genes = {g["gene_id"]: g for g in data_json["genes"]}
            pten_json = genes["ENSG00000171862"]
            de_by = {
                r["method_key"]: r for r in pten_json["model_data"]["inferential_a"]["de"]
            }
            self.assertEqual(de_by["deseq2_apeglm"]["pvalue"], 0.001)
            self.assertEqual(de_by["deseq2_apeglm"]["statistic_label"], "stat")
            self.assertIsNotNone(de_by["deseq2_apeglm"]["lfc_ci_low"])
            self.assertEqual(de_by["edger_ql"]["logcpm"], 5.2)
            self.assertEqual(de_by["edger_ql"]["statistic_label"], "F")
            self.assertIsNone(de_by["edger_ql"]["lfc_ci_low"])
            self.assertIn("de_edger_ql.tsv", de_by["edger_ql"]["ci_status"])
            desc = pten_json["model_data"]["descriptive_b"]["de"][0]
            self.assertEqual(desc["model_class"], "descriptive")
            self.assertIsNone(desc["pvalue"])
            self.assertIsNone(desc["statistic"])
            self.assertEqual(desc["ci_method"], "not_applicable")
            self.assertIn("descriptive", desc["ci_status"])
            # descriptive TSV row never exposes input pvalue as inferential
            desc_rows = [
                r for r in rows
                if r["gene_id"] == "ENSG00000171862" and r["model_slug"] == "descriptive_b"
            ]
            self.assertTrue(desc_rows)
            self.assertIn("not applicable", desc_rows[0]["pvalue"])
            self.assertNotEqual(desc_rows[0]["pvalue"], "0.001")
            # de_method_status exposes column/stat/CI metadata and skipped reasons
            mheader, mrows = read_tsv(out / "de_method_status.tsv")
            for col in ("pvalue_column", "stat_column", "stat_label", "logcpm_column",
                        "ci_method", "ci_supported"):
                self.assertIn(col, mheader)
            ms = {(r["model_slug"], r["method_key"]): r for r in mrows}
            self.assertEqual(ms[("inferential_a", "edger_ql")]["status"], "ok")
            self.assertEqual(ms[("inferential_a", "edger_ql")]["stat_label"], "F")
            self.assertEqual(ms[("inferential_a", "edger_ql")]["logcpm_column"], "logCPM")
            self.assertEqual(ms[("inferential_a", "deseq2_apeglm")]["pvalue_column"], "pvalue")
            self.assertEqual(ms[("inferential_a", "limma_voom")]["stat_column"], "t")
            self.assertEqual(ms[("inferential_a", "deseq2_mle")]["status"], "not_active")
            self.assertEqual(ms[("descriptive_b", "edger_ql")]["status"], "not_applicable")
            self.assertIn("descriptive two-sample", ms[("descriptive_b", "edger_ql")]["reason"])
            self.assertEqual(ms[("missing_de", "edger_ql")]["status"], "not_declared")
            self.assertIn("not requested/declared", ms[("missing_de", "edger_ql")]["reason"])

            # provenance metadata + CI definitions
            prov = data_json["provenance"]
            self.assertEqual(prov["schema"], "gene_lookup_provenance_v1")
            self.assertEqual(prov["ci_definitions"]["edger_ql"]["ci_supported"], False)
            self.assertEqual(prov["ci_definitions"]["deseq2_apeglm"]["se_column"], "lfcSE")
            model_prov = {m["slug"]: m for m in prov["models"]}
            m_a = model_prov["inferential_a"]
            self.assertEqual(m_a["software_versions"]["edgeR"]["version"], "4.0.0")
            self.assertEqual(m_a["edger_ql"]["package_version"], "4.0.0")
            self.assertEqual(m_a["residual_df"], 1)
            self.assertEqual(m_a["deseq2_shrinkage"]["actual"], "apeglm")
            self.assertTrue(m_a["manifest_path"].endswith("modern_de.manifest.json"))
            method_sources = {m["method_key"]: m for m in m_a["methods"]}
            self.assertEqual(method_sources["edger_ql"]["source_file"], "de_edger_ql.tsv")
            self.assertIn("ci_definitions", manifest["provenance"])
            self.assertIn("models", manifest["provenance"])

            # compact chunk carries new fields (p/s/m/cl/ch) and decodes
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            embedded = _decode_inline_main(html_doc)
            self.assertEqual(embedded["_embedded_model_data_format"], "chunked-compact-v1")
            chunks = _decode_inline_chunks(html_doc)
            self.assertTrue(chunks)
            chunk_d = chunks[0]["m"]["inferential_a"]["d"]
            self.assertIn("p", chunk_d["edger_ql"])
            self.assertIn("s", chunk_d["edger_ql"])
            self.assertIn("m", chunk_d["edger_ql"])
            self.assertIn("cl", chunk_d["deseq2_apeglm"])
            self.assertIn("ch", chunk_d["deseq2_apeglm"])
            self.assertIn("statistic_label", chunk_d["deseq2_apeglm"]["c"])
            self.assertIn("ci_status", chunk_d["edger_ql"]["c"])
            # HTML UI includes evidence table/heatmap/forest SVG strings and labels
            for needle in (
                "evidence-heatmap", "forest-svg", "renderForestSvg",
                "renderEvidenceHeatmap", "Multi-method DE evidence",
                "CI not available", "95% CI definitions", "software_versions",
                "gene_panel_membership.tsv", "de_edger_ql.tsv",
                "gene-lookup-labels", "statistic_label", "lfc_ci_low",
            ):
                self.assertIn(needle, html_doc)
            # no CDN/external scripts
            self.assertIsNone(re.search(r"<script[^>]+\bsrc\s*=\s*[\"']https?:", html_doc, re.I))
            self.assertNotIn("cdn.", html_doc.lower())
            # inline JS syntax check with node when available
            node = __import__("shutil").which("node")
            if node:
                js_match = re.search(r"<script>\s*(.*?)</script>\s*</body>", html_doc, re.S)
                self.assertIsNotNone(js_match)
                with tempfile.TemporaryDirectory() as jtd:
                    js_path = Path(jtd) / "gene_lookup_inline.js"
                    js_path.write_text(js_match.group(1), encoding="utf-8")
                    jr = subprocess.run([node, "--check", str(js_path)],
                                        capture_output=True, text=True)
                    self.assertEqual(jr.returncode, 0, jr.stderr)

    def test_ci_not_invented_when_inputs_missing(self):
        with tempfile.TemporaryDirectory() as td:
            fx = _enrich_fixture(td, metadata=False, panels=False)
            # remove n_samples_used/design_columns to test explicit limma CI absence
            manifest_path = fx["results"] / "models" / "inferential_a" / "modern" / "modern_de.manifest.json"
            m = json.loads(manifest_path.read_text(encoding="utf-8"))
            for k in ("n_samples_used", "design_columns"):
                m.pop(k, None)
            _write_text(manifest_path, json.dumps(m, indent=2) + "\n")
            manifest, data, out = _generate(fx, out_dir=Path(td) / "out")
            _, rows = read_tsv(out / "gene_de.tsv")
            limma = [
                r for r in rows
                if r["gene_id"] == "ENSG00000171862" and r["method_key"] == "limma_voom"
            ][0]
            self.assertEqual(limma["lfc_ci_low"], "NA")
            self.assertEqual(limma["lfc_ci_high"], "NA")
            self.assertIn("residual df cannot be derived", limma["ci_status"])
            self.assertEqual(limma["statistic"], "-2")
            edger = [
                r for r in rows
                if r["gene_id"] == "ENSG00000171862" and r["method_key"] == "edger_ql"
            ][0]
            self.assertEqual(edger["lfc_ci_low"], "NA")
            self.assertIn("no ci is invented", edger["ci_status"].lower())
            deseq = [
                r for r in rows
                if r["gene_id"] == "ENSG00000171862" and r["method_key"] == "deseq2_apeglm"
            ][0]
            self.assertNotEqual(deseq["lfc_ci_low"], "NA")
            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            model_a = {x["slug"]: x for x in data_json["provenance"]["models"]}["inferential_a"]
            self.assertIsNone(model_a["residual_df"])
            self.assertIn("n_samples_used", model_a["residual_df_reason"])

    def test_gene_panels_membership_strict_outputs_and_html(self):
        with tempfile.TemporaryDirectory() as td:
            fx = _enrich_fixture(td)
            manifest, data, out = _generate(fx)
            header, rows = read_tsv(out / "gene_panel_membership.tsv")
            self.assertEqual(header, gl.GENE_PANEL_MEMBERSHIP_COLUMNS)
            self.assertEqual(len(rows), 3)
            pten_rows = [r for r in rows if r["gene_id"] == "ENSG00000171862"]
            self.assertEqual([r["panel_id"] for r in pten_rows], ["cell_wall", "lignin"])
            self.assertEqual(
                [r["panel_label"] for r in pten_rows],
                ["Cell wall biogenesis", "Lignin biosynthesis"],
            )
            self.assertEqual(manifest["panels"]["status"], "ok")
            self.assertEqual(manifest["panels"]["n_genes"], 2)
            self.assertEqual(manifest["panels"]["n_memberships"], 3)
            self.assertEqual(manifest["panels"]["n_panels"], 2)
            self.assertEqual(manifest["n_genes_with_panels"], 2)
            self.assertEqual(manifest["n_panel_membership_rows"], 3)
            self.assertEqual(manifest["counts"]["n_panel_membership_rows"], 3)
            self.assertIn("gene_panel_membership.tsv", manifest["files"])
            codes = {w["code"] for w in manifest["warnings"]}
            self.assertIn("gene_panels_unmapped_memberships", codes)
            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            self.assertEqual(data_json["panels"]["status"], "ok")
            self.assertEqual(data_json["panels"]["n_memberships"], 3)
            genes = {g["gene_id"]: g for g in data_json["genes"]}
            self.assertNotIn("ENSG_UNKNOWN_PANEL", genes)
            self.assertEqual(
                [p["panel_id"] for p in genes["ENSG00000171862"]["panels"]],
                ["cell_wall", "lignin"],
            )
            self.assertEqual(genes["ENSG00000171862"]["panels"][0]["matched_by"], "annotation_regex")
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn("Gene panel memberships: 3", html_doc)
            self.assertIn("Cell wall biogenesis", html_doc)
            self.assertIn("renderPanels", html_doc)
            self.assertIn("gene_panel_membership.tsv", html_doc)
            # embedded main catalogue carries panels (not only chunks)
            embedded = _decode_inline_main(html_doc)
            emb_genes = {g["gene_id"]: g for g in embedded["genes"]}
            self.assertEqual(len(emb_genes["ENSG00000171862"]["panels"]), 2)
            # all manifest files exist and match sizes
            for rel in manifest["files"]:
                fp = out / rel
                self.assertTrue(fp.exists(), rel)
                self.assertEqual(fp.stat().st_size, manifest["file_sizes"][rel], rel)

        # missing manifest -> explicit status, no scan
        with tempfile.TemporaryDirectory() as td:
            fx = _enrich_fixture(td, panels=False)
            manifest, data, out = _generate(fx)
            self.assertIn("not available", manifest["panels"]["status"])
            self.assertIn("not run or disabled", manifest["panels"]["status"])
            header, rows = read_tsv(out / "gene_panel_membership.tsv")
            self.assertEqual(header, gl.GENE_PANEL_MEMBERSHIP_COLUMNS)
            self.assertEqual(rows, [])
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn("Gene panel memberships (not available)", html_doc)
            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            for gene in data_json["genes"]:
                self.assertEqual(gene["panels"], [])

        # undeclared panel file is never read even if present on disk
        with tempfile.TemporaryDirectory() as td:
            fx = _enrich_fixture(td)
            pdir = fx["results"] / "gene_panels"
            pmanifest_path = pdir / "gene_panels.manifest.json"
            pm = json.loads(pmanifest_path.read_text(encoding="utf-8"))
            pm["files"] = [f for f in pm["files"] if f != "cell_wall_genes.tsv"]
            pm["file_sizes"].pop("cell_wall_genes.tsv", None)
            _write_text(pmanifest_path, json.dumps(pm, indent=2) + "\n")
            manifest, _data, _out = _generate(fx, out_dir=Path(td) / "out2")
            self.assertIn("partial", manifest["panels"]["status"])
            self.assertIn("not declared", manifest["panels"]["status"])
            self.assertEqual(manifest["panels"]["n_memberships"], 1)  # only lignin
            codes = {w["code"] for w in manifest["warnings"]}
            self.assertIn("gene_panels_file_invalid", codes)

        # unsafe traversal path is ignored (never read outside gene_panels)
        with tempfile.TemporaryDirectory() as td:
            fx = _enrich_fixture(td)
            results = fx["results"]
            pdir = results / "gene_panels"
            _write_text(
                results / "escaped_genes.tsv",
                "gene_id\tpanel_categories\tmatched_by\n"
                "ENSG00000171862\tescaped\texplicit\n",
            )
            pm = {
                "step": "gene_panels", "schema_version": 1, "status": "ok",
                "panels": {"cell_wall": {"label": "Cell wall"}},
                "files": ["../escaped_genes.tsv"],
                "file_sizes": {},
            }
            _write_text(pdir / "gene_panels.manifest.json", json.dumps(pm, indent=2) + "\n")
            manifest, _data, _out = _generate(fx, out_dir=Path(td) / "out3")
            self.assertIn("not available", manifest["panels"]["status"])
            self.assertEqual(manifest["panels"]["n_memberships"], 0)
            codes = {w["code"] for w in manifest["warnings"]}
            self.assertIn("gene_panels_unsafe_path", codes)
            self.assertIn("gene_panels_file_invalid", codes)

        # invalid manifest is explicit error
        with tempfile.TemporaryDirectory() as td:
            fx = _enrich_fixture(td)
            _write_text(
                fx["results"] / "gene_panels" / "gene_panels.manifest.json",
                "{not valid json",
            )
            manifest, _data, _out = _generate(fx, out_dir=Path(td) / "out4")
            self.assertIn("error", manifest["panels"]["status"])
            self.assertIn("cannot parse", manifest["panels"]["status"])
            codes = {w["code"] for w in manifest["warnings"]}
            self.assertIn("gene_panels_file_invalid", codes)

    def test_descriptive_and_missing_methods_are_explicit(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(Path(td))
            manifest, data, out = _generate(fx)
            _, mrows = read_tsv(out / "de_method_status.tsv")
            ms = {(r["model_slug"], r["method_key"]): r for r in mrows}
            self.assertEqual(ms[("descriptive_b", "two_sample_log2fc_only")]["status"], "ok")
            for key in ("deseq2_apeglm", "limma_voom", "limma_trend", "edger_ql"):
                self.assertEqual(ms[("descriptive_b", key)]["status"], "not_applicable")
                self.assertIn("no p-values", ms[("descriptive_b", key)]["reason"])
            self.assertEqual(ms[("inferential_a", "edger_ql")]["status"], "not_declared")
            self.assertIn("not requested/declared", ms[("inferential_a", "edger_ql")]["reason"])
            self.assertEqual(ms[("missing_de", "deseq2_apeglm")]["status"], "missing")
            self.assertIn("missing on disk", ms[("missing_de", "deseq2_apeglm")]["reason"])
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            for needle in (
                "not applicable (descriptive two-sample; no p-values)",
                "ms.status + \": \" + (ms.reason || ms.status)",
                "gene not present in this method table",
            ):
                self.assertIn(needle, html_doc)
            # descriptive row never renders inferential p-value as p-value
            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            pten = {g["gene_id"]: g for g in data_json["genes"]}["ENSG00000171862"]
            desc = pten["model_data"]["descriptive_b"]["de"][0]
            self.assertIsNone(desc["pvalue"])
            self.assertIsNone(desc["statistic"])
            self.assertEqual(desc["ci_method"], "not_applicable")
            # descriptive model metadata lists skipped inferential methods
            models_json = {m["slug"]: m for m in data_json["models"]}
            desc_methods = {
                m["method_key"]: m for m in models_json["descriptive_b"]["de_methods"]
            }
            self.assertEqual(desc_methods["edger_ql"]["status"], "not_applicable")
            self.assertIn("descriptive two-sample model", desc_methods["edger_ql"]["reason"])
            self.assertIn("no p-values", desc_methods["edger_ql"]["reason"])

    def test_chunk_roundtrip_split_budget_and_performance(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fx = _enrich_fixture(tmp)
            with mock.patch.object(gl, "_EMBEDDED_CHUNK_GENES", 2):
                inline_dir = fx["results"] / "gene_lookup_inline"
                split_dir = fx["results"] / "gene_lookup_split"
                m_inline, _d_inline, _ = _generate(
                    fx, out_dir=inline_dir, split_files=False
                )
                m_split, _d_split, _ = _generate(
                    fx, out_dir=split_dir, split_files=True
                )
            self.assertEqual(m_inline["payload"]["chunk_count"] > 1, True)
            self.assertEqual(m_split["payload"]["mode"], "split_files")
            self.assertEqual(m_split["payload"]["chunk_count"], m_inline["payload"]["chunk_count"])
            for rel in m_split["files"]:
                self.assertEqual(
                    (split_dir / rel).stat().st_size, m_split["file_sizes"][rel], rel
                )
            inline_html = (inline_dir / "gene_lookup.html").read_text(encoding="utf-8")
            split_html = (split_dir / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn('<script src="gene_lookup_embedded.js"></script>', split_html)
            self.assertIn('src="gene_lookup_chunks/gene_chunk_00001.js"', split_html)
            # chunk count matches files and each chunk decodes with additive fields
            inline_chunks = _decode_inline_chunks(inline_html)
            self.assertEqual(len(inline_chunks), m_inline["payload"]["chunk_count"])
            self.assertGreater(len(inline_chunks), 1)
            all_d_payload = False
            for chunk in inline_chunks:
                self.assertEqual(chunk["format"], "gene-detail-chunk-v1")
                for slug_data in chunk["m"].values():
                    if "d" in slug_data:
                        for mk, rec in slug_data["d"].items():
                            if mk == "edger_ql":
                                self.assertIn("m", rec)
                                self.assertIn("s", rec)
                                self.assertIn("p", rec)
                            if mk == "deseq2_apeglm":
                                self.assertIn("cl", rec)
                                self.assertIn("ch", rec)
                                all_d_payload = True
            self.assertTrue(all_d_payload)
            # split chunks equal inline chunks (deterministic format)
            split_chunk_files = m_split["payload"]["external_chunk_files"]
            split_chunks = []
            for idx, rel in enumerate(split_chunk_files):
                text = (split_dir / rel).read_text(encoding="utf-8")
                mm = re.search(
                    r"window\.__RTRANS_GENE_LOOKUP_CHUNKS__\[" + str(idx) +
                    r"\]\s*=\s*(\"(?:[^\"\\]|\\.)*\")\s*;",
                    text,
                )
                self.assertIsNotNone(mm, rel)
                split_chunks.append(json.loads(
                    gzip.decompress(base64.b64decode(json.loads(mm.group(1)))).decode("utf-8")
                ))
            self.assertEqual(split_chunks, inline_chunks)
            # visible truncation metadata and reasonable HTML budget
            self.assertEqual(m_inline["limits"]["embedded_chunk_genes"], 2)
            self.assertIn("payload-limits", inline_html)
            self.assertLess((inline_dir / "gene_lookup.html").stat().st_size, 2_000_000)
            self.assertLess((split_dir / "gene_lookup.html").stat().st_size, 2_000_000)
            self.assertTrue(m_inline["truncation"]["numeric_rounding"]["truncated"] is False)

    def test_locale_parity_labels_and_redaction_interplay(self):
        en = i18n.catalog_messages("en")
        ru = i18n.catalog_messages("ru")
        self.assertEqual(set(en), set(ru))
        for key in (
            "gl.de_evidence_heading", "gl.de_heatmap_caption",
            "gl.de_forest_caption", "gl.de_ci_unavailable", "gl.panels",
            "gl.provenance", "gl.provenance_ci",
        ):
            self.assertIn(key, en)
            self.assertTrue(en[key].strip())
            self.assertTrue(ru[key].strip())
        with tempfile.TemporaryDirectory() as td:
            fx = _enrich_fixture(td)
            outputs = {}
            for loc in ("en", "ru"):
                out = Path(fx["root"]) / "results" / f"gene_lookup_{loc}"
                manifest, data = gl.generate_gene_lookup(
                    root=fx["root"], results_dir=fx["results"], out_dir=out,
                    config={"models": fx["models"], "ui": {"locale": loc}},
                    organism=fx["organism"], models=fx["models"],
                    max_static_table_rows=50, locale=loc,
                )
                outputs[loc] = (manifest, data, out)
            en_html = (outputs["en"][2] / "gene_lookup.html").read_text(encoding="utf-8")
            ru_html = (outputs["ru"][2] / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn("Multi-method DE evidence", en_html)
            self.assertIn("DE-доказательства по нескольким методам", ru_html)
            self.assertIn("95% CI definitions", en_html)
            self.assertIn("Определения 95% ДИ", ru_html)
            self.assertNotIn("DE-доказательства", en_html)
            self.assertNotIn("__T_", ru_html)
            for html in (en_html, ru_html):
                lm = re.search(
                    r'<script type="application/json" id="gene-lookup-labels">(.*?)</script>',
                    html, re.S,
                )
                self.assertIsNotNone(lm)
                labels = json.loads(lm.group(1))
                self.assertIn("de_evidence_heading", labels)
                self.assertIn("provenance_ci", labels)
            # New card fields carry only non-sample metadata; sample-level
            # redaction is covered by tests/test_report_redaction.py (share mode).


if __name__ == "__main__":
    unittest.main()
