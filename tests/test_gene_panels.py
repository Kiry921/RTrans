import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml
from openpyxl import load_workbook

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import gene_panels as gp  # noqa: E402

CLI = ROOT / "bin" / "rtrans-gene-panel"


def _write(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def _tsv(header, rows):
    lines = ["\t".join(str(c) for c in header)]
    for row in rows:
        lines.append("\t".join("NA" if v is None else str(v) for v in row))
    return "\n".join(lines) + "\n"


def _write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return path


def _make_fixture(root):
    root = Path(root)
    cache = root / "resources" / "annotation_cache" / "torg"
    _write(
        cache / "annotation.tsv",
        _tsv(
            ["gene_id", "symbol", "description", "biotype", "entrez"],
            [
                ["G1", "G1", "Cellulose synthase A", "protein_coding", "NA"],
                ["G2", "G2", "Pectinesterase inhibitor 1", "protein_coding", "NA"],
                ["G3", "G3", "Laccase 1", "protein_coding", "NA"],
                ["G4", "G4", "Cinnamyl alcohol dehydrogenase-like", "protein_coding", "NA"],
                ["G5", "G5", "Chalcone synthase 1", "protein_coding", "NA"],
                ["G6", "G6", "Unrelated protein kinase", "protein_coding", "NA"],
                ["G7", "G7", "Dirigent protein", "protein_coding", "NA"],
                ["G8", "G8", "Phenylalanine ammonia-lyase", "protein_coding", "NA"],
            ],
        ),
    )
    inputs = root / "inputs"
    _write(
        inputs / "go.tsv",
        _tsv(
            ["gene_id", "term_id", "term_name", "namespace"],
            [
                ["G5", "GO:0009813", "flavonoid biosynthetic process", "BP"],
                ["G1", "GO:0042545", "cell wall modification", "BP"],
                ["G6", "GO:0000001", "unrelated process", "BP"],
            ],
        ),
    )
    _write(
        inputs / "interpro.tsv",
        _tsv(
            ["gene_id", "term_id", "term_name", "namespace"],
            [
                ["G3", "IPR017761", "Laccase", "interpro"],
                ["G5", "IPR018088", "Chalcone/stilbene synthase, active site", "interpro"],
                ["G6", "IPR999999", "Unrelated domain", "interpro"],
            ],
        ),
    )
    cfg = {
        "species": "custom",
        "organism": {
            "profile": "custom",
            "code": "torg",
            "name": "Test organism",
            "legacy": False,
            "annotation_tsv": str(cache / "annotation.tsv"),
            "custom_gene_sets": [
                {
                    "id": "tgo",
                    "path": str(inputs / "go.tsv"),
                    "namespace": "BP",
                    "gene_id_column": "gene_id",
                    "term_id_column": "term_id",
                    "term_name_column": "term_name",
                    "namespace_column": "namespace",
                },
                {
                    "id": "tipr",
                    "path": str(inputs / "interpro.tsv"),
                    "namespace": "interpro",
                    "gene_id_column": "gene_id",
                    "term_id_column": "term_id",
                    "term_name_column": "term_name",
                    "namespace_column": "namespace",
                },
            ],
        },
        "results_dir": str(root / "results"),
        "models": [
            {"name": "org_A_vs_control", "slug": "org_a_vs_control"},
            {"name": "org_B_vs_control", "slug": "org_b_vs_control"},
        ],
        "gene_panels": {
            "enabled": True,
            "padj_threshold": 0.05,
            "lfc_threshold": 1.0,
            "builtin_panels": ["cell_wall", "lignin", "phenylpropanoid"],
            "include_self_clusters": True,
            "include_full_matrix": True,
        },
    }
    config_path = _write(root / "config.yaml", yaml.safe_dump(cfg, sort_keys=False))
    results = root / "results"
    genes = ["G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8"]

    def de_rows(method, model_idx):
        rows = []
        for g in genes:
            lfc, padj = 0.1, 0.9
            if g == "G1":
                lfc, padj = (2.0, 0.001) if model_idx == 0 else (-1.5, 0.04)
            elif g == "G2":
                lfc, padj = 1.8, 0.002
                if method == "limma_trend":
                    lfc, padj = 1.2, 0.2
                if model_idx == 1:
                    padj = 0.2
            elif g == "G3":
                lfc, padj = 3.0, 0.001
                if method != "deseq2_apeglm":
                    lfc, padj = 0.2, 0.5
            elif g == "G4":
                lfc, padj = -2.2, 0.001
                if model_idx == 1:
                    padj = 0.2
            elif g == "G5":
                lfc, padj = -2.5, 0.001
            rows.append([g, lfc, padj, g])
        return rows

    for idx, (slug, name) in enumerate(
        [("org_a_vs_control", "org_A_vs_control"), ("org_b_vs_control", "org_B_vs_control")]
    ):
        mdir = results / "models" / slug / "modern"
        _write(mdir / "de_deseq2_apeglm.tsv", _tsv(["gene_id", "log2FoldChange", "padj", "symbol"], de_rows("deseq2_apeglm", idx)))
        _write(mdir / "de_limma_voom.tsv", _tsv(["gene_id", "logFC", "padj", "symbol"], de_rows("limma_voom", idx)))
        _write(mdir / "de_limma_trend.tsv", _tsv(["gene_id", "logFC", "padj", "symbol"], de_rows("limma_trend", idx)))
        _write(
            mdir / "fgsea_tgo.tsv",
            _tsv(
                ["pathway", "pathway_name", "pval", "padj", "log2err", "ES", "NES", "size", "leadingEdge"],
                [
                    ["GO:0042545", "cell wall modification", 0.0001, 0.001, 0.2, 0.7, 2.1, 2, "G1;G2"],
                    ["GO:0000001", "unrelated process", 0.5, 0.7, 0.1, 0.1, 0.5, 1, "G6"],
                ],
            ),
        )
        _write(
            mdir / "fgsea_tipr.tsv",
            _tsv(
                ["pathway", "pathway_name", "pval", "padj", "log2err", "ES", "NES", "size", "leadingEdge"],
                [["IPR017761", "Laccase", 0.01, 0.04, 0.1, 0.6, 1.8, 2, "G3;G7"]],
            ),
        )
        _write_json(
            mdir / "modern_de.manifest.json",
            {
                "step": "modern_de",
                "model": name,
                "slug": slug,
                "organism": "torg",
                "method": "deseq2/limma",
                "contrast": {"factor": "Condition", "numerator": "A", "denominator": "control"},
                "effect_description": "Condition: A vs control",
                "design_formula_used": "~Condition",
                "deseq2_output_file": "de_deseq2_apeglm.tsv",
                "files": [
                    "de_deseq2_apeglm.tsv", "de_limma_voom.tsv",
                    "de_limma_trend.tsv", "fgsea_tgo.tsv", "fgsea_tipr.tsv",
                ],
                "status": "ok",
            },
        )
        edir = results / "models" / slug / "enrichplot"
        _write(
            edir / "ora_tgo.tsv",
            _tsv(
                ["ID", "Description", "GeneRatio", "BgRatio", "RichFactor", "FoldEnrichment", "zScore", "pvalue", "p.adjust", "qvalue", "geneID", "Count"],
                [["GO:0042545", "cell wall modification", "2/4", "2/8", 1.0, 2.0, 2.5, 0.001, 0.005, 0.004, "G1/G2", 2]],
            ),
        )
        _write_json(
            edir / "enrichplot.manifest.json",
            {"step": "enrichplot_viz", "slug": slug, "files": ["ora_tgo.tsv"], "status": "ok"},
        )
    gf_dir = results / "gene_families"
    _write(
        gf_dir / "gene_families.tsv",
        _tsv(
            ["family_id", "family_name", "family_source", "family_source_version", "gene_id", "gene_symbol"],
            [
                ["OG1", "OG1", "shared_orthofinder_db_diamond", "v1", "G3", "G3"],
                ["OG1", "OG1", "shared_orthofinder_db_diamond", "v1", "G7", "G7"],
                ["SC1", "SC1", "diamond_self_clusters", "v1", "G1", "G1"],
                ["SC1", "SC1", "diamond_self_clusters", "v1", "G2", "G2"],
            ],
        ),
    )
    _write(
        gf_dir / "family_index.tsv",
        _tsv(
            ["family_source", "family_id", "family_name", "family_source_version", "n_genes"],
            [
                ["shared_orthofinder_db_diamond", "OG1", "OG1", "v1", 2],
                ["diamond_self_clusters", "SC1", "SC1", "v1", 2],
            ],
        ),
    )
    _write_json(
        gf_dir / "gene_families.manifest.json",
        {
            "step": "gene_families", "status": "ok",
            "files": ["gene_families.tsv", "family_index.tsv"],
            "file_sizes": {},
        },
    )
    return root, config_path, results


class GenePanelGenerationTests(unittest.TestCase):
    def test_generation_workbook_tsv_manifest_and_consensus(self):
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _make_fixture(td)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            manifest, out_dir = gp.generate_gene_panels(
                root, results, config=cfg, config_path=config_path,
                panel_ids=["cell_wall", "lignin", "phenylpropanoid"],
            )
            self.assertEqual(manifest["step"], "gene_panels")
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["n_panels"], 3)
            self.assertEqual(set(manifest["panels"]), {"cell_wall", "lignin", "phenylpropanoid"})
            self.assertEqual(manifest["panels"]["cell_wall"]["n_genes"], 2)
            self.assertEqual(manifest["panels"]["lignin"]["n_genes"], 4)
            self.assertEqual(manifest["panels"]["phenylpropanoid"]["n_genes"], 5)
            # overlap: lignin is a subset of phenylpropanoid; cell wall separate
            for rel in manifest["files"]:
                fp = out_dir / rel
                self.assertTrue(fp.is_file(), rel)
                if rel in manifest["file_sizes"]:
                    self.assertEqual(fp.stat().st_size, manifest["file_sizes"][rel], rel)
            # DE_full TSV has genes x models rows
            with gzip.open(out_dir / "cell_wall_de_full.tsv.gz", "rt", encoding="utf-8") as fh:
                lines = fh.read().splitlines()
            self.assertEqual(len(lines) - 1, 2 * 2)
            # DE_significant and consensus
            with open(out_dir / "cell_wall_de_significant.tsv", encoding="utf-8") as fh:
                sig_lines = fh.read().splitlines()
            header = sig_lines[0].split("\t")
            self.assertEqual(len(sig_lines) - 1, 3)  # G1/G2 model1, G1 model2, G2 model1
            records = [dict(zip(header, line.split("\t"))) for line in sig_lines[1:]]
            g1m1 = [r for r in records if r["gene_id"] == "G1" and r["model_slug"] == "org_a_vs_control"][0]
            self.assertEqual(g1m1["consensus"], "all3")
            self.assertEqual(g1m1["direction"], "up")
            g2m1 = [r for r in records if r["gene_id"] == "G2" and r["model_slug"] == "org_a_vs_control"][0]
            self.assertEqual(g2m1["consensus"], "majority2")
            self.assertEqual(g2m1["direction"], "up")
            # Workbook sheet names and row counts
            wb = load_workbook(out_dir / "cell_wall.xlsx", read_only=True, data_only=True)
            self.assertIn("README", wb.sheetnames)
            for s in ("Genes", "DE_significant", "DE_full", "Model_summary", "Enrichment",
                      "Cross_model_top", "Gene_families", "Sources"):
                self.assertIn(s, wb.sheetnames, s)
            ws = wb["DE_full"]
            self.assertEqual(ws.max_row, 1 + 2 * 2)
            ws = wb["DE_significant"]
            self.assertEqual(ws.max_row, 1 + 3)
            ws = wb["Enrichment"]
            # FGSEA cell wall modification + ORA in both models; unrelated term excluded
            self.assertEqual(ws.max_row, 1 + 4)
            # Family sheet: cell wall G1/G2 self cluster other members
            wf = wb["Gene_families"]
            fam_rows = list(wf.iter_rows(min_row=2, values_only=True))
            g1_rows = [r for r in fam_rows if r[0] == "G1"]
            self.assertTrue(g1_rows)
            self.assertIn("G2", g1_rows[0][9] or "")
            # Sources has provenance rows with SHA-256
            ws_src = wb["Sources"]
            src_rows = list(ws_src.iter_rows(min_row=2, values_only=True))
            self.assertTrue(any(r[0] == "source" and r[4] for r in src_rows))
            self.assertTrue(any(r[0] == "count" for r in src_rows))
            wb.close()
            # Lignin workbook includes enrichment and other family member G7 for G3
            wb2 = load_workbook(out_dir / "lignin.xlsx", read_only=True, data_only=True)
            ws = wb2["Gene_families"]
            rows = list(ws.iter_rows(min_row=2, values_only=True))
            g3 = [r for r in rows if r[0] == "G3" and r[3] == "shared_orthofinder_db_diamond"]
            self.assertTrue(g3)
            self.assertIn("G7", g3[0][9] or "")
            self.assertIn("G7", [r[0] for r in rows])
            wb2.close()

    def test_edger_ql_columns_general_consensus_and_policy(self):
        def add_edger_tables(results, *, model0_g1_opposite=False):
            for idx, slug in enumerate(("org_a_vs_control", "org_b_vs_control")):
                mdir = results / "models" / slug / "modern"
                rows = [
                    ["G1", (2.0, 0.001)],
                    ["G2", (1.8, 0.002 if idx == 0 else 0.2)],
                    ["G3", (0.2, 0.5)],
                    ["G4", (-2.2, 0.001 if idx == 0 else 0.2)],
                    ["G5", (-2.5, 0.001)],
                    ["G6", (0.1, 0.9)],
                    ["G7", (0.1, 0.9)],
                    ["G8", (0.1, 0.9)],
                ]
                if idx == 0 and model0_g1_opposite:
                    rows[0] = ["G1", (-2.0, 0.001)]
                elif idx == 1:
                    rows[0] = ["G1", (-1.5, 0.04)]
                header = ["gene_id", "logFC", "padj", "symbol"]
                _write(
                    mdir / "de_edger_ql.tsv",
                    _tsv(header, [[g, v[0], v[1], g] for g, v in rows]),
                )
                mp = mdir / "modern_de.manifest.json"
                manifest = json.loads(mp.read_text(encoding="utf-8"))
                if "de_edger_ql.tsv" not in manifest["files"]:
                    manifest["files"].append("de_edger_ql.tsv")
                mp.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _make_fixture(td)
            add_edger_tables(results)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            cfg["de_comparison"] = {
                "consensus": {"min_methods": 3, "padj_cutoff": 0.01},
            }
            manifest, out_dir = gp.generate_gene_panels(
                root, results, config=cfg, config_path=config_path,
                panel_ids=["cell_wall"],
            )
            self.assertEqual(
                list(gp.METHOD_KEYS),
                ["deseq2_apeglm", "limma_voom", "limma_trend", "edger_ql"],
            )
            self.assertIn("edgeR QL F-test", [m[1] for m in gp.METHODS])
            # threshold override warning is explicit/info (panel thresholds win)
            self.assertTrue(any(
                w.get("code") == "consensus_thresholds_ignored"
                for w in manifest["warnings"]
            ))
            self.assertEqual(manifest["consensus"]["min_methods"], 3)
            self.assertEqual(
                manifest["consensus"]["thresholds_source"],
                "gene_panels.padj_threshold/lfc_threshold",
            )
            header, records = None, []
            with open(out_dir / "cell_wall_de_significant.tsv", encoding="utf-8") as fh:
                lines = fh.read().splitlines()
            header = lines[0].split("\t")
            records = [dict(zip(header, line.split("\t"))) for line in lines[1:]]
            for col in (
                "log2FC_edger_ql", "padj_edger_ql", "sig_edger_ql",
                "consensus_status", "consensus_direction",
                "consensus_min_methods", "n_methods_agreeing",
                "is_robust_consensus", "is_all_available",
            ):
                self.assertIn(col, header)
            g1m0 = [
                r for r in records
                if r["gene_id"] == "G1" and r["model_slug"] == "org_a_vs_control"
            ][0]
            self.assertIn("edger_ql", g1m0["methods_available"])
            self.assertEqual(g1m0["n_methods_available"], "4")
            self.assertEqual(g1m0["n_methods_sig"], "4")
            self.assertEqual(g1m0["consensus"], "all_available")
            self.assertEqual(g1m0["consensus_status"], "robust_consensus")
            self.assertEqual(g1m0["consensus_direction"], "up")
            self.assertEqual(g1m0["consensus_min_methods"], "3")
            self.assertEqual(g1m0["n_methods_agreeing"], "4")
            self.assertEqual(g1m0["is_robust_consensus"], "TRUE")
            self.assertEqual(g1m0["is_all_available"], "TRUE")
            # G2 model0: 3 of 4 significant -> robust with k=3; legacy all3 label
            g2m0 = [
                r for r in records
                if r["gene_id"] == "G2" and r["model_slug"] == "org_a_vs_control"
            ][0]
            self.assertEqual(g2m0["n_methods_sig"], "3")
            self.assertEqual(g2m0["consensus"], "all3")
            self.assertEqual(g2m0["consensus_status"], "robust_consensus")
            # README/TSV documentation mentions edgeR QL and general consensus
            readme = (out_dir / "README.txt").read_text(encoding="utf-8")
            self.assertIn("edgeR QL F-test", readme)
            self.assertIn("robust_consensus", readme)
            self.assertIn("not independent validation", readme)
            # Model summary/cross-model general consensus counts
            _, model_summary = gp._read_tsv_rows(out_dir / "cell_wall_model_summary.tsv")
            m0 = [
                r for r in model_summary if r["model_slug"] == "org_a_vs_control"
            ][0]
            self.assertEqual(m0["n_methods_available"], "4")
            self.assertGreaterEqual(int(m0["n_robust_consensus"]), 2)
            self.assertEqual(m0["n_direction_conflict"], "0")

        # direction_conflict when one method is significant in opposite direction
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _make_fixture(td)
            add_edger_tables(results, model0_g1_opposite=True)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            cfg["de_comparison"] = {"consensus": {"min_methods": 2}}
            manifest, out_dir = gp.generate_gene_panels(
                root, results, config=cfg, config_path=config_path,
                panel_ids=["cell_wall"],
            )
            with open(out_dir / "cell_wall_de_significant.tsv", encoding="utf-8") as fh:
                lines = fh.read().splitlines()
            header = lines[0].split("\t")
            records = [dict(zip(header, line.split("\t"))) for line in lines[1:]]
            g1m0 = [
                r for r in records
                if r["gene_id"] == "G1" and r["model_slug"] == "org_a_vs_control"
            ][0]
            self.assertEqual(g1m0["consensus_status"], "direction_conflict")
            self.assertEqual(g1m0["consensus_direction"], "mixed")
            self.assertEqual(g1m0["n_methods_sig"], "4")
            self.assertFalse(g1m0["is_robust_consensus"] == "TRUE")

        # explicit disable disables general consensus_status without removing columns
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _make_fixture(td)
            add_edger_tables(results)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            cfg["de_comparison"] = {"consensus": {"enabled": False}}
            manifest, out_dir = gp.generate_gene_panels(
                root, results, config=cfg, config_path=config_path,
                panel_ids=["cell_wall"],
            )
            _, rows = gp._read_tsv_rows(out_dir / "cell_wall_de_significant.tsv")
            self.assertTrue(rows)
            self.assertTrue(all(r["consensus_status"] == "disabled" for r in rows))
            self.assertFalse(manifest["consensus"]["enabled"])

        # descriptive two-sample model never produces inferential consensus
        desc_row = gp._build_de_row(
            {"gene_id": "G1", "symbol": "G1", "description": ""},
            {"slug": "desc", "name": "Desc", "model_class": "descriptive",
             "status": "descriptive_no_pvalues", "de": {}, "methods_available": []},
            0.05, 1.0, {"enabled": True, "min_methods": 2},
        )
        self.assertEqual(desc_row["consensus_status"], "not_applicable")
        self.assertEqual(desc_row["consensus_direction"], "none")
        self.assertFalse(desc_row["is_robust_consensus"])

    def test_row_limit_fallback_and_self_clusters_option(self):
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _make_fixture(td)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            cfg["gene_panels"]["max_excel_rows"] = 2
            cfg["gene_panels"]["include_self_clusters"] = False
            manifest, out_dir = gp.generate_gene_panels(
                root, results, config=cfg, panel_ids=["cell_wall"]
            )
            info = manifest["panels"]["cell_wall"]
            self.assertFalse(info["de_full_sheet_included"])
            self.assertTrue(any(w["code"] == "de_full_sheet_skipped_row_limit" for w in manifest["warnings"]))
            self.assertTrue((out_dir / "cell_wall_de_full.tsv.gz").is_file())
            wb = load_workbook(out_dir / "cell_wall.xlsx", read_only=True)
            self.assertNotIn("DE_full", wb.sheetnames)
            wb.close()
            # self clusters excluded -> G1 has no family in selected sources
            wf = load_workbook(out_dir / "cell_wall.xlsx", read_only=True, data_only=True)["Gene_families"]
            rows = list(wf.iter_rows(min_row=2, values_only=True))
            g1 = [r for r in rows if r[0] == "G1"][0]
            self.assertEqual(g1[-1], "no_family_in_selected_sources")
            wf.parent.close()

    def test_custom_panel_definition_and_validate_config(self):
        opts = gp.normalize_gene_panels_config({
            "enabled": True,
            "padj_threshold": 0.1,
            "lfc_threshold": 0.5,
            "builtin_panels": ["lignin"],
            "panels": {
                "my_genes": {
                    "label": "My genes",
                    "annotation_regex": "laccase|expansin",
                    "explicit_genes": ["g1"],
                    "go_terms": ["GO:0009664"],
                }
            },
        })
        self.assertEqual(list(opts["panels"]), ["lignin", "my_genes"])
        self.assertEqual(opts["padj_threshold"], 0.1)
        self.assertEqual(opts["panels"]["my_genes"]["explicit_genes"], ["g1"])
        for bad in (
            {"unknown": 1},
            {"padj_threshold": 2},
            {"lfc_threshold": -1},
            {"builtin_panels": ["nope"]},
            {"include_self_clusters": "yes"},
            {"max_excel_rows": 0},
            {"panels": {"x": {"annotation_regex": "["}}},
            {"panels": {"x": {"go_terms": [""]}}},
        ):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    gp.normalize_gene_panels_config(bad)
        self.assertTrue(gp.BUILTIN_PANELS["cell_wall"]["go_terms"])
        self.assertTrue(gp.BUILTIN_PANELS["lignin"]["interpro_terms"])
        self.assertTrue(gp.BUILTIN_PANELS["phenylpropanoid"]["annotation_regex"])

    def test_cli_list_builtin_and_custom_panel(self):
        r = subprocess.run(
            [sys.executable, str(CLI), "--list-builtin"],
            cwd=ROOT, capture_output=True, text=True,
        )
        self.assertEqual(r.returncode, 0, r.stderr)
        data = json.loads(r.stdout)
        self.assertEqual([x["id"] for x in data], ["cell_wall", "lignin", "phenylpropanoid"])
        with tempfile.TemporaryDirectory() as td:
            root, config_path, results = _make_fixture(td)
            out = Path(td) / "cli_out"
            r = subprocess.run(
                [
                    sys.executable, str(CLI), "--root", str(root),
                    "--config", str(config_path), "--results", str(results),
                    "--out", str(out), "--panel", "lignin",
                ],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertTrue((out / "lignin.xlsx").is_file())
            manifest = json.loads((out / "gene_panels.manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(list(manifest["panels"]), ["lignin"])
            # Ad-hoc custom panel from CLI options only.
            out2 = Path(td) / "adhoc"
            r = subprocess.run(
                [
                    sys.executable, str(CLI), "--root", str(root),
                    "--config", str(config_path), "--results", str(results),
                    "--out", str(out2), "--panel", "only_g5",
                    "--genes", "G5",
                ],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            manifest2 = json.loads((out2 / "gene_panels.manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest2["panels"]["only_g5"]["n_genes"], 1)
            self.assertTrue((out2 / "only_g5.xlsx").is_file())


if __name__ == "__main__":
    unittest.main()
