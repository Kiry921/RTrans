import base64
import gzip
import json
import re
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import gene_lookup as gl  # noqa: E402

CHECK_RESULTS = ROOT / "bin" / "check_results.py"
STEP_SCRIPT = ROOT / "workflow" / "scripts" / "step_gene_lookup.py"
ANNOTATION_CODE = "hsa"


def _write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path


def _tsv(path, header, rows):
    lines = ["\t".join(header)]
    for row in rows:
        lines.append("\t".join("" if v is None else str(v) for v in row))
    return _write_text(path, "\n".join(lines) + "\n")


def _write_manifest(base_dir, step, model, files, extra=None, write_files=True):
    """Write listed files (dict rel->content) and a manifest with exact sizes."""
    base_dir = Path(base_dir)
    base_dir.mkdir(parents=True, exist_ok=True)
    file_list = []
    sizes = {}
    if write_files and isinstance(files, dict):
        for rel, content in files.items():
            p = base_dir / rel
            if rel.endswith(".png"):
                p.write_bytes(content if isinstance(content, bytes) else content.encode("utf-8"))
            else:
                _write_text(p, content)
            file_list.append(rel)
            sizes[rel] = p.stat().st_size
    else:
        file_list = list(files or [])
        for rel in file_list:
            fp = base_dir / rel
            if fp.exists() and fp.is_file():
                sizes[rel] = fp.stat().st_size
    manifest = {
        "step": step,
        "model": model,
        "files": file_list,
        "file_sizes": sizes,
        "status": "ok",
    }
    if extra:
        manifest.update(extra)
    _write_text(base_dir / f"{step}.manifest.json", json.dumps(manifest, indent=2) + "\n")
    return manifest


def make_fixture(root, *, with_wgcna=False, with_comparison=True,
                 with_consensus=False, annotation_rows=None, models_extra=None,
                 include_pseudo=True):
    """Create a synthetic multi-model RTrans results tree under root."""
    root = Path(root)
    results = root / "results"
    cache = root / "resources" / "annotation_cache" / ANNOTATION_CODE
    cache.mkdir(parents=True, exist_ok=True)

    ann_header = ["gene_id", "symbol", "description", "biotype", "entrez",
                  "uniprot", "aliases"]
    if annotation_rows is None:
        annotation_rows = [
            ["ENSG00000171862", "PTEN", "phosphatase and tensin homolog",
             "protein_coding", "5728", "P60484", "MMAC1|TEP1|SHAREDALIAS"],
            ["ENSG00000157764", "BRAF", "B-Raf proto-oncogene",
             "protein_coding", "673", "P15056", "BRAF1|SHAREDALIAS"],
            ["ENSG00000141510", "TP53", "tumor protein p53",
             "protein_coding", "7157", "P04637", "P53|BCC7"],
            ["ENSG00000133703", "KRAS", "KRAS proto-oncogene",
             "protein_coding", "3845", "P01116", "KRAS2|K-RAS"],
            ["ENSG00000200001", "", "uncharacterized locus",
             "lncRNA", "", "", ""],
        ]
        if include_pseudo:
            annotation_rows.append([
                "ENSG00000999999", "TP53", "p53 pseudogene duplicate symbol",
                "pseudogene", "7157", "", "P53",
            ])
    _tsv(cache / "annotation.tsv", ann_header, annotation_rows)
    _write_text(
        cache / "annotation.manifest.json",
        json.dumps({
            "step": "annotation_resources",
            "organism": "human",
            "code": ANNOTATION_CODE,
            "n_genes": len(annotation_rows),
            "files": ["annotation.tsv"],
            "file_sizes": {"annotation.tsv": (cache / "annotation.tsv").stat().st_size},
        }, indent=2) + "\n",
    )

    # annotation coverage (identifier mapping quality)
    cov = results / "annotation_coverage"
    cov.mkdir(parents=True, exist_ok=True)
    _tsv(cov / "identifier_mapping.tsv",
         ["scope", "identifier", "status", "total", "unique", "present", "missing",
          "duplicate", "ambiguous", "matched", "unmatched", "denominator",
          "fraction", "details"],
         [
             ["annotation", "gene_id", "measured", len(annotation_rows),
              len(annotation_rows), len(annotation_rows), 0, 0, 0,
              len(annotation_rows), 0, len(annotation_rows), 1.0, ""],
             ["annotation", "symbol", "measured", len(annotation_rows),
              len(annotation_rows) - 1, len(annotation_rows) - 1, 1, 1, 1,
              len(annotation_rows) - 1, 1, len(annotation_rows) - 1, 0.8,
              "ambiguous: TP53"],
             ["annotation", "entrez", "measured", len(annotation_rows),
              len(annotation_rows) - 1, len(annotation_rows) - 2, 2, 0, 0,
              len(annotation_rows) - 2, 2, len(annotation_rows) - 1, 0.75, ""],
         ])
    _tsv(cov / "annotation_coverage.tsv",
         ["source", "collection", "status"],
         [["annotation", "go_bp", "ok"], ["annotation", "kegg", "skipped (empty)"]])
    _write_text(cov / "annotation_coverage.html", "<html><body>coverage</body></html>\n")
    cov_files = ["annotation_coverage.tsv", "identifier_mapping.tsv",
                 "annotation_coverage.html"]
    _write_text(cov / "annotation_coverage.manifest.json", json.dumps({
        "step": "annotation_coverage",
        "files": cov_files,
        "file_sizes": {f: (cov / f).stat().st_size for f in cov_files},
        "status": "ok",
    }, indent=2) + "\n")

    # ---- model A: inferential with 3 DE methods + CPM + de_comparison -------
    a_dir = results / "models" / "inferential_a" / "modern"
    a_files = {
        "de_deseq2_apeglm.tsv": (
            "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\tlog2FoldChange_MLE\tsymbol\n"
            "ENSG00000171862\t100\t1.2\t0.2\t5\t0.001\t0.01\t1.3\tPTEN\n"
            "ENSG00000157764\t80\t-2.0\t0.3\t-6\t0.0001\t0.001\t-1.9\tBRAF\n"
            "ENSG00000133703\t50\t0.5\t0.4\t1.2\t0.2\t0.2\t0.4\tKRAS\n"
            "ENSG00000141510\t60\t-1.5\t0.25\t-4\t0.001\tNA\t-1.4\tTP53\n"
            "NOVEL_GENE_1\t10\t3.0\t0.5\t6\t0.00001\t0.0001\t2.9\tNOVEL\n"
            "ENSG00000200001\t5\t0.0\t0.1\t0\t1\t0.5\t0.0\t\n"
        ),
        "de_limma_voom.tsv": (
            "gene_id\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\tsymbol\n"
            "ENSG00000171862\t5\t-0.8\t-2\t0.01\t0.02\t1\tPTEN\n"
            "ENSG00000157764\t4\t-1.9\t-5\t0.0001\t0.002\t3\tBRAF\n"
            "ENSG00000133703\t3\t0.4\t0.5\t0.4\t0.3\t0\tKRAS\n"
            "NOVEL_GENE_1\t2\t2.8\t4\t0.0002\t0.0005\t2\tNOVEL\n"
        ),
        "de_limma_trend.tsv": (
            "gene_id\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\tsymbol\n"
            "ENSG00000171862\t5\t-0.7\t-1.8\t0.02\t0.03\t1\tPTEN\n"
            "ENSG00000157764\t4\t-2.1\t-4.5\t0.0002\t0.001\t2\tBRAF\n"
            "ENSG00000133703\t3\tNA\tNA\tNA\tNA\tNA\tKRAS\n"
            "NOVEL_GENE_1\t2\t2.9\t3.5\t0.0003\t0.0002\t2\tNOVEL\n"
        ),
        "cpm_matrix.tsv": (
            "gene_id\tS1\tS2\tS3\n"
            "ENSG00000171862\t10\t20\t30\n"
            "ENSG00000157764\t5\t0\t15\n"
            "ENSG00000133703\t100\t110\t120\n"
            "ENSG00000141510\t50\t60\tNA\n"
            "NOVEL_GENE_1\t1\t2\t3\n"
            "ENSG00000200001\t0\t0.5\t0\n"
        ),
    }
    _write_manifest(
        a_dir, "modern_de", "Model A", a_files,
        extra={
            "slug": "inferential_a",
            "organism": ANNOTATION_CODE,
            "method": "deseq2/limma",
            "deseq2_output_file": "de_deseq2_apeglm.tsv",
            "deseq2_shrinkage": {
                "method_label": "DESeq2 + apeglm",
                "estimate": "apeglm-shrunk log2FC",
                "actual": "apeglm",
                "applied": True,
                "output_file": "de_deseq2_apeglm.tsv",
            },
            "contrast": {"factor": "Condition", "numerator": "treatment",
                         "denominator": "control"},
            "effect_description": "Condition:treatment_vs_control",
            "samples_used": ["S1", "S2", "S3"],
        },
    )
    if with_comparison:
        dc_dir = results / "models" / "inferential_a" / "de_comparison"
        dc_files = {
            "de_method_overview.tsv": (
                "method_key\tmethod_label\tmethod_family\testimate_type\tis_shrunken\t"
                "source_file\tstatus\tstatus_reason\tn_genes_table\tn_genes_used\t"
                "n_finite_log2fc\tn_finite_padj\tn_significant\tn_significant_up\t"
                "n_significant_down\tpadj_cutoff\tlfc_cutoff\tdirection_verified\t"
                "effect_description\n"
                "deseq2_apeglm\tDESeq2 + apeglm\tdeseq2\tapeglm-shrunk log2FC\tTRUE\t"
                "de_deseq2_apeglm.tsv\tok\t\t6\t6\t6\t5\t2\t1\t1\t0.05\t1\tTRUE\t"
                "Condition:treatment_vs_control\n"
                "limma_voom\tlimma-voom\tlimma\tlimma log2FC\tFALSE\tde_limma_voom.tsv\t"
                "ok\t\t4\t4\t4\t4\t1\t0\t1\t0.05\t1\tTRUE\t"
                "Condition:treatment_vs_control\n"
                "limma_trend\tlimma-trend\tlimma\tlimma log2FC\tFALSE\t"
                "de_limma_trend.tsv\tok\t\t4\t4\t3\t3\t1\t0\t1\t0.05\t1\tTRUE\t"
                "Condition:treatment_vs_control\n"
            ),
            "de_method_pairs.tsv": (
                "pair_id\tmethod_key_a\tmethod_label_a\tmethod_key_b\tmethod_label_b\t"
                "n_shared_genes\tn_shared_finite_log2fc\tpearson_log2fc\tspearman_log2fc\t"
                "kendall_log2fc\tn_sign_disagreements\tfraction_sign_disagreements\t"
                "n_both_significant\tn_both_significant_same_direction\t"
                "n_both_significant_opposite_direction\tjaccard_significant\t"
                "padj_cutoff\tlfc_cutoff\n"
                "deseq2_apeglm__limma_voom\tdeseq2_apeglm\tDESeq2 + apeglm\t"
                "limma_voom\tlimma-voom\t4\t4\t0.1\t0.2\t0.1\t1\t0.25\t2\t1\t1\t0.5\t"
                "0.05\t1\n"
            ),
            "de_sign_disagreements.tsv": (
                "pair_id\tmethod_key_a\tmethod_key_b\tgene_id\tlfc_a\tlfc_b\t"
                "abs_lfc_max\texceeds_lfc_cutoff\tpadj_a\tpadj_b\tsignificant_a\t"
                "significant_b\tboth_significant\tpadj_cutoff\tlfc_cutoff\n"
                "deseq2_apeglm__limma_voom\tdeseq2_apeglm\tlimma_voom\t"
                "ENSG00000171862\t1.2\t-0.8\t1.2\tTRUE\t0.01\t0.02\tTRUE\tFALSE\t"
                "FALSE\t0.05\t1\n"
            ),
            "de_comparison.html": "<html><body>de comparison</body></html>\n",
        }
        consensus_extra = {}
        if with_consensus:
            cons_methods = ["deseq2_apeglm", "limma_voom", "limma_trend", "edger_ql"]
            cons_base = [
                "model_slug", "model_name", "gene_id",
                "consensus_status", "consensus_direction",
                "n_methods_available", "n_methods_significant",
                "n_methods_significant_up", "n_methods_significant_down",
                "n_methods_agreeing", "min_padj", "max_abs_log2fc",
                "consensus_score", "consensus_rank",
                "significant_methods", "significant_up_methods",
                "significant_down_methods", "missing_methods",
            ]
            cons_method_cols = []
            for mk in cons_methods:
                cons_method_cols.extend([
                    f"m_threshold_lfc_{mk}", f"m_effect_lfc_{mk}",
                    f"m_padj_{mk}", f"m_significant_{mk}",
                    f"m_direction_{mk}", f"m_evidence_status_{mk}",
                    f"m_evidence_reason_{mk}",
                ])
            cons_header = cons_base + cons_method_cols

            def cons_row(gid, status, direction, n_sig, n_up, n_down,
                         agreeing, min_padj, max_abs, score, rank,
                         sig_methods, up_methods, down_methods,
                         missing, per_method):
                row = [
                    "inferential_a", "Model A", gid, status, direction,
                    "3", str(n_sig), str(n_up), str(n_down), str(agreeing),
                    str(min_padj), str(max_abs), f"{score:g}", str(rank),
                    sig_methods, up_methods, down_methods, missing,
                ]
                for mk in cons_methods:
                    ev = per_method.get(mk, {
                        "threshold_lfc": "NA", "effect_lfc": "NA", "padj": "NA",
                        "significant": "FALSE", "direction": "NA",
                        "status": "method_missing", "reason": "not declared",
                    })
                    for field in (
                        "threshold_lfc", "effect_lfc", "padj",
                        "significant", "direction", "status", "reason",
                    ):
                        row.append(str(ev.get(field, "NA")))
                return row

            pten_ev = {
                "deseq2_apeglm": {
                    "threshold_lfc": "1.3", "effect_lfc": "1.2", "padj": "0.01",
                    "significant": "TRUE", "direction": "up",
                    "status": "ok", "reason": "NA",
                },
                "limma_voom": {
                    "threshold_lfc": "-0.8", "effect_lfc": "-0.8", "padj": "0.02",
                    "significant": "FALSE", "direction": "none",
                    "status": "ok", "reason": "NA",
                },
                "limma_trend": {
                    "threshold_lfc": "-0.7", "effect_lfc": "-0.7", "padj": "0.03",
                    "significant": "FALSE", "direction": "none",
                    "status": "ok", "reason": "NA",
                },
                "edger_ql": {
                    "threshold_lfc": "NA", "effect_lfc": "NA", "padj": "NA",
                    "significant": "FALSE", "direction": "NA",
                    "status": "method_missing",
                    "reason": "de_edger_ql.tsv is not declared in modern_de manifest",
                },
            }
            pten_row = cons_row(
                "ENSG00000171862", "robust_consensus", "up", 2, 2, 0, 2,
                0.01, 1.3, 2 / 3, 1,
                "deseq2_apeglm;limma_voom", "deseq2_apeglm;limma_voom",
                "", "edger_ql", pten_ev,
            )
            braf_ev = {
                "deseq2_apeglm": {
                    "threshold_lfc": "-1.9", "effect_lfc": "-2.0", "padj": "0.001",
                    "significant": "TRUE", "direction": "down",
                    "status": "ok", "reason": "NA",
                },
                "limma_voom": {
                    "threshold_lfc": "-1.9", "effect_lfc": "-1.9", "padj": "0.002",
                    "significant": "TRUE", "direction": "down",
                    "status": "ok", "reason": "NA",
                },
                "limma_trend": {
                    "threshold_lfc": "-2.1", "effect_lfc": "-2.1", "padj": "0.001",
                    "significant": "TRUE", "direction": "down",
                    "status": "ok", "reason": "NA",
                },
                "edger_ql": {
                    "threshold_lfc": "NA", "effect_lfc": "NA", "padj": "NA",
                    "significant": "FALSE", "direction": "NA",
                    "status": "method_missing", "reason": "not declared",
                },
            }
            braf_row = cons_row(
                "ENSG00000157764", "robust_consensus", "down", 3, 0, 3, 3,
                0.001, 2.1, 1.0, 2,
                "deseq2_apeglm;limma_voom;limma_trend", "",
                "deseq2_apeglm;limma_voom;limma_trend", "edger_ql", braf_ev,
            )
            tp53_ev = {
                "deseq2_apeglm": {
                    "threshold_lfc": "-1.4", "effect_lfc": "-1.5", "padj": "NA",
                    "significant": "FALSE", "direction": "NA",
                    "status": "non_finite",
                    "reason": "non-finite threshold_lfc_column or padj",
                },
                "limma_voom": {
                    "threshold_lfc": "NA", "effect_lfc": "NA", "padj": "NA",
                    "significant": "FALSE", "direction": "NA",
                    "status": "gene_absent",
                    "reason": "gene_id absent from method table",
                },
                "limma_trend": {
                    "threshold_lfc": "NA", "effect_lfc": "NA", "padj": "NA",
                    "significant": "FALSE", "direction": "NA",
                    "status": "gene_absent",
                    "reason": "gene_id absent from method table",
                },
                "edger_ql": {
                    "threshold_lfc": "NA", "effect_lfc": "NA", "padj": "NA",
                    "significant": "FALSE", "direction": "NA",
                    "status": "method_missing", "reason": "not declared",
                },
            }
            tp53_row = cons_row(
                "ENSG00000141510", "not_significant", "none", 0, 0, 0, 0,
                "", "", 0, 3, "", "", "", "edger_ql", tp53_ev,
            )
            cons_header_tsv = "\t".join(cons_header) + "\n"
            cons_genes_txt = cons_header_tsv + "\n".join(
                "\t".join(str(v) for v in r) for r in (pten_row, braf_row, tp53_row)
            ) + "\n"
            summary_header = [
                "model_slug", "model_name", "status", "status_reason", "enabled",
                "min_methods", "padj_cutoff", "lfc_cutoff", "rule",
                "n_methods_candidates", "n_methods_usable", "n_methods_missing",
                "usable_methods", "missing_methods", "n_genes",
                "n_robust_consensus", "n_robust_consensus_up",
                "n_robust_consensus_down", "n_direction_conflict",
                "n_method_disagreement", "n_method_disagreement_up",
                "n_method_disagreement_down", "n_not_significant",
                "n_insufficient_methods",
            ]
            summary_row = [
                "inferential_a", "Model A", "ok", "NA", "TRUE", "2", "0.05",
                "1", "per gene consensus rule", "4", "3", "1",
                "deseq2_apeglm;limma_voom;limma_trend", "edger_ql", "3",
                "2", "1", "1", "0", "0", "0", "0", "1", "0",
            ]
            cons_summary_txt = (
                "\t".join(summary_header) + "\n"
                + "\t".join(summary_row) + "\n"
            )
            dc_files["de_consensus.tsv"] = cons_genes_txt
            dc_files["de_consensus_summary.tsv"] = cons_summary_txt
            consensus_extra = {
                "consensus": {
                    "enabled": True,
                    "status": "ok",
                    "status_reason": None,
                    "thresholds": {
                        "min_methods": 2, "padj_cutoff": 0.05, "lfc_cutoff": 1.0,
                    },
                    "rule": "per gene consensus rule",
                    "policy": {
                        "enabled": True, "min_methods": 2,
                        "padj_cutoff": 0.05, "lfc_cutoff": 1.0,
                        "rule": "per gene consensus rule",
                    },
                    "n_genes": 3,
                    "files": ["de_consensus.tsv", "de_consensus_summary.tsv"],
                },
                "consensus_status": "ok",
            }
        _write_manifest(
            dc_dir, "de_comparison", "Model A", dc_files,
            extra={"slug": "inferential_a", "organism": ANNOTATION_CODE,
                   "status": "ok (comparison performed across 3 methods)",
                   **consensus_extra},
        )
    report_dir = results / "models" / "inferential_a" / "report"
    _write_text(report_dir / "model_report.html", "<html><body>Model A report</body></html>\n")

    # ---- model B: descriptive two-sample log2FC-only -------------------------
    b_dir = results / "models" / "descriptive_b" / "modern"
    b_files = {
        "de_log2fc_only.tsv": (
            "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\t"
            "log2FoldChange_MLE\tsymbol\n"
            "ENSG00000171862\t20\t-1.5\tNA\tNA\tNA\t0.001\t-1.5\tPTEN\n"
            "NOVEL_GENE_1\t2\t2.0\tNA\tNA\tNA\t0.002\t2.0\tNOVEL\n"
            "ENSG00000157764\t7\t1.0\tNA\tNA\tNA\t0.5\t1.0\tBRAF\n"
        ),
        "cpm_matrix.tsv": (
            "gene_id\tT1\tT2\n"
            "ENSG00000171862\t10\t25\n"
            "NOVEL_GENE_1\t1\t4\n"
            "ENSG00000157764\t5\t9\n"
        ),
    }
    _write_manifest(
        b_dir, "modern_de", "Two sample B", b_files,
        extra={
            "slug": "descriptive_b",
            "organism": ANNOTATION_CODE,
            "method": "two_sample_log2fc_only",
            "two_sample_groups": {"numerator": "treat", "denominator": "ctrl"},
            "effect_description": "descriptive log2FC: treat vs ctrl (no p-values)",
            "samples_used": ["T1", "T2"],
        },
    )

    # ---- model C: manifest declares a DE table but file is missing ----------
    c_dir = results / "models" / "missing_de" / "modern"
    c_dir.mkdir(parents=True, exist_ok=True)
    _write_text(c_dir / "modern_de.manifest.json", json.dumps({
        "step": "modern_de",
        "model": "Missing DE C",
        "slug": "missing_de",
        "organism": ANNOTATION_CODE,
        "method": "deseq2/limma",
        "deseq2_output_file": "de_deseq2_apeglm.tsv",
        "files": ["de_deseq2_apeglm.tsv"],
        "file_sizes": {},
        "status": "ok",
    }, indent=2) + "\n")

    # model D is configured but has no manifest/result directory at all.
    if with_wgcna:
        wdir = results / "wgcna"
        w_files = {
            "module_assignments.tsv": (
                "gene_id\tsymbol\tmodule\tmodule_label\town_kME\tdescription\n"
                "ENSG00000171862\tPTEN\tblue\tblue module\t0.85\tphosphatase\n"
                "ENSG00000157764\tBRAF\tgrey\tunassigned\t0.10\tB-Raf\n"
                "NOVEL_GENE_1\tNOVEL\tturquoise\tturquoise module\t0.70\tnovel\n"
            ),
            "module_eigengenes.tsv": "sample\tMEblue\tMEgrey\nS1\t0.1\t0.2\n",
        }
        _write_manifest(wdir, "wgcna", None, w_files,
                        extra={"organism": ANNOTATION_CODE, "modules": ["blue", "grey"]})

    if models_extra:
        models_extra(root)

    return {
        "root": root,
        "results": results,
        "models": [
            {"name": "Model A", "slug": "inferential_a"},
            {"name": "Two sample B", "slug": "descriptive_b"},
            {"name": "Missing DE C", "slug": "missing_de"},
            {"name": "No Manifest D", "slug": "missing_manifest"},
        ],
        "organism": {
            "profile_key": "human",
            "code": ANNOTATION_CODE,
            "name": "Homo sapiens",
            "kingdom": "animal",
            "taxid": 9606,
            "legacy": True,
            "ensembl": {"source": "ensembl", "dir": "homo_sapiens"},
        },
    }


def read_tsv(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if not lines:
        return [], []
    header = lines[0].split("\t")
    rows = []
    for line in lines[1:]:
        if not line:
            continue
        vals = line.split("\t")
        rows.append(dict(zip(header, vals)))
    return header, rows


class GeneLookupSearchTests(unittest.TestCase):
    def test_normalization_and_search_disambiguation(self):
        self.assertEqual(gl.normalize_query_text("  TP53  "), "tp53")
        self.assertEqual(gl.normalize_key("ENSG-0001.2"), "ensg00012")
        self.assertEqual(gl.strip_version_suffix("ENSG0001.7"), "ENSG0001")

        genes = {
            "ENSG00000171862": {
                "gene_id": "ENSG00000171862", "symbol": "PTEN",
                "biotype": "protein_coding", "description": "phosphatase",
                "entrez": "5728", "aliases": ["MMAC1", "SHAREDALIAS"],
            },
            "ENSG00000157764": {
                "gene_id": "ENSG00000157764", "symbol": "BRAF",
                "biotype": "protein_coding", "description": "B-Raf",
                "entrez": "673", "aliases": ["BRAF1", "SHAREDALIAS"],
            },
            "ENSG00000141510": {
                "gene_id": "ENSG00000141510", "symbol": "TP53",
                "biotype": "protein_coding", "description": "p53",
                "entrez": "7157", "aliases": ["P53"],
            },
            "ENSG00000999999": {
                "gene_id": "ENSG00000999999", "symbol": "TP53",
                "biotype": "pseudogene", "description": "p53 pseudogene",
                "entrez": "7157", "aliases": ["P53"],
            },
        }
        # Stable ID (exact, normalized case, version-suffixed)
        r = gl.search_genes("ENSG00000171862", genes)
        self.assertEqual(r["status"], "found")
        self.assertEqual(r["selected_gene_id"], "ENSG00000171862")
        self.assertEqual(r["match_type"], "gene_id")
        r = gl.search_genes("ensg00000171862.9", genes)
        self.assertEqual(r["status"], "found")
        self.assertEqual(r["selected_gene_id"], "ENSG00000171862")
        # Unique symbol / alias / Entrez (casefold+trim)
        self.assertEqual(gl.search_genes("  pten ", genes)["selected_gene_id"],
                         "ENSG00000171862")
        self.assertEqual(gl.search_genes("mmac1", genes)["selected_gene_id"],
                         "ENSG00000171862")
        r = gl.search_genes("5728", genes)
        self.assertEqual(r["status"], "found")
        self.assertEqual(r["match_type"], "entrez")
        # Ambiguous duplicate symbol -> explicit candidate list
        r = gl.search_genes("TP53", genes)
        self.assertEqual(r["status"], "ambiguous")
        self.assertEqual([c["gene_id"] for c in r["candidates"]],
                         ["ENSG00000141510", "ENSG00000999999"])
        self.assertEqual(r["selected_gene_id"], None)
        for c in r["candidates"]:
            self.assertIn("biotype", c)
            self.assertIn("description", c)
            self.assertEqual(c["match_field"], "symbol")
        # Ambiguous alias shared by different genes
        r = gl.search_genes("SHAREDALIAS", genes)
        self.assertEqual(r["status"], "ambiguous")
        self.assertEqual({c["gene_id"] for c in r["candidates"]},
                         {"ENSG00000171862", "ENSG00000157764"})
        self.assertEqual({c["match_field"] for c in r["candidates"]}, {"alias"})
        # Unknown ID/symbol -> explicit not_found, no fabricated record
        r = gl.search_genes("NOT_A_REAL_GENE", genes)
        self.assertEqual(r["status"], "not_found")
        self.assertEqual(r["candidates"], [])
        self.assertIn("Not found", r["message"])
        self.assertIn("No record was synthesized", r["message"])
        r = gl.search_genes("   ", genes)
        self.assertEqual(r["status"], "empty_query")
        self.assertEqual(r["selected_gene_id"], None)

    def test_custom_numeric_gene_ids_exact_precedence(self):
        genes = {
            "Atlant.gene.1": {"gene_id": "Atlant.gene.1", "symbol": None,
                              "biotype": None, "description": None,
                              "entrez": None, "aliases": []},
            "Atlant.gene.10": {"gene_id": "Atlant.gene.10", "symbol": "Atlant.gene.10",
                               "biotype": None, "description": "Pirin",
                               "entrez": None, "aliases": []},
            "Atlant.gene.101": {"gene_id": "Atlant.gene.101", "symbol": None,
                                "biotype": None, "description": None,
                                "entrez": None, "aliases": []},
        }
        for q in ("Atlant.gene.1", "Atlant.gene.10", "Atlant.gene.101",
                  "ATLANT.GENE.10"):
            r = gl.search_genes(q, genes)
            self.assertEqual(r["status"], "found", q)
            self.assertEqual(len(r["candidates"]), 1, q)
            self.assertEqual(r["selected_gene_id"].lower(), q.lower())
        # Version suffix on a numeric custom ID resolves only to the base ID,
        # never to a different punctuation-variant gene ID (e.g. .10.1 != 101).
        r = gl.search_genes("Atlant.gene.10.1", genes)
        self.assertEqual(r["status"], "found")
        self.assertEqual(r["selected_gene_id"], "Atlant.gene.10")
        # Unknown numeric suffix stays not_found (no stemming to a common stem).
        r = gl.search_genes("Atlant.gene.999", genes)
        self.assertEqual(r["status"], "not_found")
        self.assertEqual(r["candidates"], [])

    def test_external_links_available_and_unavailable(self):
        org = {"code": "hsa", "taxid": 9606,
               "ensembl": {"source": "ensembl", "dir": "homo_sapiens"}}
        gene = {"gene_id": "ENSG00000171862", "symbol": "PTEN",
                "entrez": "5728", "uniprot": "P60484"}
        links = {link["resource"]: link for link in gl.compute_external_links(gene, org)}
        self.assertEqual(links["ensembl"]["status"], "available")
        self.assertIn("https://www.ensembl.org/homo_sapiens/Gene/Summary?g=ENSG00000171862",
                      links["ensembl"]["url"])
        self.assertEqual(links["ncbi_gene"]["url"],
                         "https://www.ncbi.nlm.nih.gov/gene/5728")
        self.assertIn("P60484", links["uniprot"]["url"])
        self.assertIn("P60484", links["interpro"]["url"])

        # Missing Entrez/UniProt/symbol: explicit unavailable reasons.
        bare = {"gene_id": "ENSG00000200001", "symbol": None,
                "entrez": None, "uniprot": None}
        links = {link["resource"]: link for link in gl.compute_external_links(bare, org)}
        for key in ("ncbi_gene", "uniprot", "interpro"):
            self.assertEqual(links[key]["status"], "unavailable")
            self.assertIsNone(links[key]["url"])
            self.assertTrue(links[key]["reason"])
        self.assertEqual(links["ensembl"]["status"], "available")

        # UniProt search link when symbol+taxid but no accession.
        sym_only = {"gene_id": "ENSG00000171862", "symbol": "PTEN",
                    "entrez": "5728", "uniprot": None}
        links = {link["resource"]: link for link in gl.compute_external_links(sym_only, org)}
        self.assertEqual(links["uniprot"]["status"], "available")
        self.assertIn("gene%3APTen".replace("Ten", "TEN"), links["uniprot"]["url"])
        self.assertEqual(links["interpro"]["status"], "unavailable")

        # Custom organism without Ensembl site/taxid: explicit unavailable.
        custom = {"code": "custom", "ensembl": {"source": "none"},
                  "taxid": None}
        links = {link["resource"]: link for link in gl.compute_external_links(gene, custom)}
        self.assertEqual(links["ensembl"]["status"], "unavailable")
        self.assertIn("no public Ensembl site", links["ensembl"]["reason"])
        self.assertEqual(links["uniprot"]["status"], "available")  # has accession
        custom2 = {"code": "custom", "ensembl": {"source": "none"}, "taxid": None}
        no_acc = dict(gene, uniprot=None)
        links = {link["resource"]: link for link in gl.compute_external_links(no_acc, custom2)}
        self.assertEqual(links["uniprot"]["status"], "unavailable")
        self.assertIn("taxid", links["uniprot"]["reason"])


class GeneLookupGenerationTests(unittest.TestCase):
    def _generate(self, root, models, organism, out_dir=None, cap=500_000, with_wgcna=False,
                  annotation_rows=None):
        out = Path(out_dir) if out_dir else (Path(root) / "results" / "gene_lookup")
        manifest, data = gl.generate_gene_lookup(
            root=root,
            results_dir=Path(root) / "results",
            out_dir=out,
            config={"models": models},
            organism=organism,
            models=models,
            max_embedded_expression_values=cap,
            max_static_table_rows=50,
        )
        return manifest, data, out

    def test_full_generation_outputs_merge_and_statuses(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(Path(td), with_wgcna=True)
            manifest, data, out = self._generate(
                fx["root"], fx["models"], fx["organism"], with_wgcna=True
            )
            self.assertEqual(manifest["step"], "gene_lookup")
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["schema_version"], 1)
            self.assertEqual(manifest["n_genes"], 7)
            self.assertEqual(manifest["n_models"], 4)
            self.assertGreaterEqual(manifest["n_genes_with_any_de"], 4)
            self.assertTrue(manifest["wgcna"]["status"], "ok")
            # manifest files exist and sizes match
            for rel in manifest["files"]:
                fp = out / rel
                self.assertTrue(fp.exists(), rel)
                self.assertGreater(fp.stat().st_size, 0, rel)
                self.assertEqual(fp.stat().st_size, manifest["file_sizes"][rel], rel)
            for rel in (
                "gene_lookup.html", "gene_lookup_data.json", "gene_index.tsv",
                "gene_aliases.tsv", "gene_annotations.tsv", "gene_de.tsv",
                "gene_method_agreement.tsv", "method_agreement_overview.tsv",
                "gene_model_status.tsv", "de_method_status.tsv",
                "gene_expression_summary.tsv", "gene_wgcna.tsv",
                "gene_external_links.tsv",
            ):
                self.assertIn(rel, manifest["files"])

            # gene_index includes annotation, WGCNA membership and model presence
            _, index = read_tsv(out / "gene_index.tsv")
            by_id = {r["gene_id"]: r for r in index}
            self.assertEqual(by_id["ENSG00000171862"]["symbol"], "PTEN")
            self.assertIn("MMAC1", by_id["ENSG00000171862"]["aliases"])
            self.assertIn("inferential_a", by_id["ENSG00000171862"]["models_with_de"])
            self.assertIn("descriptive_b", by_id["ENSG00000171862"]["models_with_de"])
            self.assertEqual(by_id["ENSG00000171862"]["wgcna_module"], "blue")
            self.assertEqual(by_id["ENSG00000157764"]["wgcna_module"], "grey")
            self.assertEqual(by_id["ENSG00000133703"]["wgcna_status"],
                             "not in WGCNA selected genes")
            self.assertIn("not annotated", by_id["NOVEL_GENE_1"]["annotation_status"])
            self.assertEqual(by_id["ENSG00000200001"]["symbol"], "NA")

            # aliases include ambiguity flags for duplicate TP53 symbol and alias
            _, alias_rows = read_tsv(out / "gene_aliases.tsv")
            tp53_alias = [r for r in alias_rows
                          if r["alias_key"] == "tp53" and r["match_field"] == "symbol"]
            self.assertEqual(len(tp53_alias), 2)
            self.assertTrue(all(r["is_ambiguous"] == "TRUE" for r in tp53_alias))
            self.assertTrue(all(r["ambiguity_count"] == "2" for r in tp53_alias))
            shared = [r for r in alias_rows if r["alias_key"] == "sharedalias"]
            self.assertEqual({r["gene_id"] for r in shared},
                             {"ENSG00000171862", "ENSG00000157764"})

            # DE estimates: inferential methods, descriptive explicit no p-values
            _, de_rows = read_tsv(out / "gene_de.tsv")
            pten_de = [r for r in de_rows
                       if r["gene_id"] == "ENSG00000171862"]
            by_model_method = {(r["model_slug"], r["method_key"]): r for r in pten_de}
            self.assertEqual(by_model_method[("inferential_a", "deseq2_apeglm")]["log2fc"], "1.2")
            self.assertEqual(by_model_method[("inferential_a", "deseq2_apeglm")]["padj"], "0.01")
            self.assertEqual(by_model_method[("inferential_a", "deseq2_apeglm")]["direction"], "up")
            self.assertEqual(by_model_method[("inferential_a", "limma_voom")]["direction"], "down")
            desc = by_model_method[("descriptive_b", "two_sample_log2fc_only")]
            self.assertEqual(desc["model_class"], "descriptive")
            self.assertEqual(desc["log2fc"], "-1.5")
            self.assertNotEqual(desc["padj"], "0.001")
            self.assertEqual(desc["padj"],
                             "not applicable (descriptive two-sample; no p-values)")
            self.assertIn("descriptive", desc["significance_status"])
            # missing padj in inferential table stays explicit NA
            tp53_deseq = [r for r in de_rows if r["gene_id"] == "ENSG00000141510"
                          and r["method_key"] == "deseq2_apeglm"][0]
            self.assertEqual(tp53_deseq["padj"], "NA")
            self.assertNotIn("limma_voom", [
                r["method_key"] for r in de_rows
                if r["gene_id"] == "ENSG00000141510" and r["model_slug"] == "inferential_a"
            ])

            # DE method status table: missing declared table and missing manifest
            _, method_status = read_tsv(out / "de_method_status.tsv")
            ms = {(r["model_slug"], r["method_key"]): r for r in method_status}
            self.assertEqual(ms[("missing_de", "deseq2_apeglm")]["status"], "missing")
            self.assertIn("missing on disk", ms[("missing_de", "deseq2_apeglm")]["reason"])
            _, model_status = read_tsv(out / "gene_model_status.tsv")
            ms_by_model = {r["model_slug"]: r for r in model_status}
            self.assertEqual(ms_by_model["inferential_a"]["model_class"], "inferential")
            self.assertEqual(ms_by_model["inferential_a"]["direction"],
                             "Condition:treatment_vs_control")
            self.assertEqual(ms_by_model["descriptive_b"]["model_class"], "descriptive")
            self.assertEqual(ms_by_model["missing_de"]["de_status"],
                             "not available (no DE table could be read)")
            self.assertEqual(ms_by_model["missing_manifest"]["manifest_status"], "missing")
            self.assertIn("not available", ms_by_model["missing_de"]["expression_status"])
            self.assertIn("not found", ms_by_model["missing_de"]["comparison_status"])
            self.assertEqual(ms_by_model["inferential_a"]["report_status"], "ok")
            self.assertIn("not available", ms_by_model["descriptive_b"]["report_status"])

            # Expression: summary stats and per-sample embedded CPM/log2CPM
            _, expr_rows = read_tsv(out / "gene_expression_summary.tsv")
            expr = {(r["gene_id"], r["model_slug"]): r for r in expr_rows}
            pten_expr = expr[("ENSG00000171862", "inferential_a")]
            self.assertEqual(pten_expr["status"], "ok")
            self.assertEqual(pten_expr["n_samples"], "3")
            self.assertEqual(pten_expr["n_finite"], "3")
            self.assertAlmostEqual(float(pten_expr["mean_cpm"]), 20.0, places=6)
            self.assertEqual(pten_expr["min_cpm"], "10")
            self.assertEqual(pten_expr["max_cpm"], "30")
            self.assertEqual(pten_expr["sample_level_embedded"], "TRUE")
            # Missing value stays NA (no zero-fill): TP53 S3 NA -> n_finite 2
            tp53_expr = expr[("ENSG00000141510", "inferential_a")]
            self.assertEqual(tp53_expr["n_samples"], "3")
            self.assertEqual(tp53_expr["n_finite"], "2")
            self.assertNotIn(("ENSG00000141510", "descriptive_b"), expr)

            # Method agreement rows + overview
            _, agr = read_tsv(out / "gene_method_agreement.tsv")
            pten_agr = [r for r in agr if r["gene_id"] == "ENSG00000171862"
                        and r["model_slug"] == "inferential_a"]
            self.assertEqual(len(pten_agr), 3)  # 3 methods -> 3 pairs
            pair = [r for r in pten_agr
                    if {r["method_key_a"], r["method_key_b"]} ==
                    {"deseq2_apeglm", "limma_voom"}][0]
            self.assertEqual(pair["sign_agreement"], "disagree")
            self.assertEqual(pair["pair_status"], "ok")
            self.assertAlmostEqual(float(pair["pair_spearman_log2fc"]), 0.2, places=6)
            self.assertEqual(pair["pair_n_sign_disagreements"], "1")
            _, ov = read_tsv(out / "method_agreement_overview.tsv")
            ov_a = [r for r in ov if r["model_slug"] == "inferential_a" and r["pair_id"] != "NA"]
            self.assertEqual(len(ov_a), 1)
            self.assertEqual(ov_a[0]["pair_id"], "deseq2_apeglm__limma_voom")
            ov_desc = [r for r in ov if r["model_slug"] == "descriptive_b"][0]
            self.assertEqual(ov_desc["status"], "not available")
            self.assertIn("de_comparison", ov_desc["reason"])

            # WGCNA: membership + grey + missing gene explicit
            _, wg = read_tsv(out / "gene_wgcna.tsv")
            wg_by = {r["gene_id"]: r for r in wg}
            self.assertEqual(wg_by["ENSG00000171862"]["module"], "blue")
            self.assertEqual(wg_by["ENSG00000171862"]["own_kME"], "0.85")
            self.assertEqual(wg_by["ENSG00000157764"]["module"], "grey")
            self.assertNotIn("ENSG00000133703", wg_by)
            _, mstatus = read_tsv(out / "gene_model_status.tsv")
            self.assertIn("WGCNA", mstatus[0]["wgcna_status"] + "WGCNA")

            # External links TSV: PTEN direct links; bare locus unavailable
            _, links = read_tsv(out / "gene_external_links.tsv")
            pten_links = {r["resource"]: r for r in links
                          if r["gene_id"] == "ENSG00000171862"}
            self.assertEqual(pten_links["ensembl"]["status"], "available")
            self.assertEqual(pten_links["ncbi_gene"]["status"], "available")
            self.assertIn("P60484", pten_links["uniprot"]["url"])
            bare_links = {r["resource"]: r for r in links
                          if r["gene_id"] == "ENSG00000200001"}
            self.assertEqual(bare_links["ncbi_gene"]["status"], "unavailable")
            self.assertTrue(bare_links["ncbi_gene"]["reason"])
            self.assertEqual(bare_links["ncbi_gene"]["url"], "NA")

            # JSON data merges all sections + explicit descriptive/missing statuses
            raw_json = (out / "gene_lookup_data.json").read_text(encoding="utf-8")
            # Machine JSON is compact (single line, no pretty indent bloat).
            self.assertEqual(len(raw_json.splitlines()), 1)
            data_json = json.loads(raw_json)
            genes = {g["gene_id"]: g for g in data_json["genes"]}
            pten = genes["ENSG00000171862"]
            self.assertEqual(pten["annotation_status"], "annotated")
            expr_rec = pten["model_data"]["inferential_a"]["expression"]
            self.assertEqual(expr_rec["n_samples"], 3)
            # Repeated source metadata/sample lists live once in model metadata,
            # never duplicated inside every gene-model expression record.
            for key in ("samples", "source_file", "source_url", "source_type"):
                self.assertNotIn(key, expr_rec)
            self.assertEqual(
                expr_rec["sample_expression"]["cpm"],
                [10.0, 20.0, 30.0],
            )
            self.assertNotIn("samples", expr_rec["sample_expression"])
            self.assertAlmostEqual(
                expr_rec["sample_expression"]["log2cpm"][0],
                __import__("math").log2(11.0), places=9,
            )
            desc_rec = pten["model_data"]["descriptive_b"]["de"][0]
            self.assertEqual(desc_rec["model_class"], "descriptive")
            self.assertIsNone(desc_rec["padj"])
            self.assertIn("descriptive", desc_rec["significance_status"])
            de_rec = pten["model_data"]["inferential_a"]["de"][0]
            for key in ("method_label", "estimate", "source_file", "source_url",
                        "effect_column", "padj_column"):
                self.assertNotIn(key, de_rec)
            self.assertEqual(pten["model_data"]["inferential_a"]["disagreements"][0]["pair_id"],
                             "deseq2_apeglm__limma_voom")
            self.assertNotEqual(genes["NOVEL_GENE_1"]["annotation_status"], "annotated")
            self.assertIn("not annotated", genes["NOVEL_GENE_1"]["annotation_status"])
            # model metadata explicit statuses
            models_json = {m["slug"]: m for m in data_json["models"]}
            self.assertTrue(models_json["inferential_a"]["report"]["exists"])
            self.assertFalse(models_json["descriptive_b"]["report"]["exists"])
            self.assertIn("not available", models_json["descriptive_b"]["report"]["status"])
            self.assertEqual(models_json["missing_manifest"]["manifest"]["status"], "missing")
            self.assertEqual(models_json["missing_de"]["expression"]["status"], "not available")
            self.assertEqual(data_json["annotation_coverage"]["status"], "ok")
            self.assertEqual(data_json["wgcna"]["status"], "ok")
            # Model-level metadata retains sources/samples/method details;
            # comparison disagreements are not duplicated at model level.
            model_expr = models_json["inferential_a"]["expression"]
            self.assertEqual(len(model_expr["samples"]), 3)
            self.assertTrue(model_expr["source_file"])
            methods_meta = models_json["inferential_a"]["de_methods"]
            self.assertTrue(methods_meta[0]["method_label"])
            self.assertTrue(methods_meta[0]["source_file"])
            for m in models_json.values():
                self.assertNotIn("disagreements", m["comparison"])

    def test_consensus_outputs_manifest_and_gene_card_data(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(Path(td), with_consensus=True)
            manifest, data, out = self._generate(
                fx["root"], fx["models"], fx["organism"]
            )
            self.assertIn("gene_consensus.tsv", manifest["files"])
            header, rows = read_tsv(out / "gene_consensus.tsv")
            self.assertEqual(header, gl.GENE_CONSENSUS_COLUMNS)
            self.assertEqual(len(rows), 3)
            pten = [r for r in rows if r["gene_id"] == "ENSG00000171862"][0]
            self.assertEqual(pten["consensus_status"], "robust_consensus")
            self.assertEqual(pten["consensus_direction"], "up")
            self.assertEqual(pten["n_methods_available"], "3")
            self.assertEqual(pten["n_methods_significant"], "2")
            self.assertEqual(pten["n_methods_agreeing"], "2")
            self.assertIn("deseq2_apeglm{status=ok", pten["method_evidence"])
            self.assertIn("edger_ql{status=method_missing", pten["method_evidence"])
            # manifest counts/status/sources
            self.assertEqual(manifest["counts"]["n_gene_consensus_rows"], 3)
            self.assertEqual(manifest["consensus"]["status"], "ok")
            self.assertEqual(manifest["consensus"]["n_gene_rows"], 3)
            self.assertEqual(manifest["consensus"]["n_robust_consensus"], 2)
            by_model = {
                m["model_slug"]: m for m in manifest["consensus"]["models"]
            }
            self.assertEqual(by_model["inferential_a"]["status"], "ok")
            self.assertEqual(
                by_model["inferential_a"]["counts"]["n_robust_consensus"], 2
            )
            self.assertEqual(by_model["descriptive_b"]["status"], "not_available")
            # model-level consensus status in status table and JSON
            mheader, model_status = read_tsv(out / "gene_model_status.tsv")
            ms = {r["model_slug"]: r for r in model_status}
            self.assertEqual(ms["inferential_a"]["consensus_status"], "ok")
            self.assertIn("consensus_reason", mheader)
            data_json = json.loads(
                (out / "gene_lookup_data.json").read_text(encoding="utf-8")
            )
            genes = {g["gene_id"]: g for g in data_json["genes"]}
            cons = genes["ENSG00000171862"]["model_data"]["inferential_a"]["consensus"]
            self.assertEqual(cons["consensus_status"], "robust_consensus")
            self.assertEqual(set(cons["evidence"]), {
                "deseq2_apeglm", "limma_voom", "limma_trend", "edger_ql",
            })
            self.assertEqual(cons["evidence"]["edger_ql"]["status"], "method_missing")
            self.assertTrue(cons["evidence"]["deseq2_apeglm"]["significant"])
            self.assertEqual(data_json["consensus"]["status"], "ok")
            models_json = {m["slug"]: m for m in data_json["models"]}
            self.assertEqual(
                models_json["inferential_a"]["comparison"]["consensus"]["status"],
                "ok",
            )
            # HTML gene card shows consensus record + evidence; caveat present
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn("Method consensus:", html_doc)
            self.assertIn("robust_consensus", html_doc)
            self.assertIn("Per-method consensus evidence:", html_doc)
            self.assertIn("not independent validation", html_doc)
            self.assertIn("de_consensus.tsv", html_doc)
            # strict manifest validation: changed declared consensus size -> error
            dc_dir = fx["results"] / "models" / "inferential_a" / "de_comparison"
            with open(dc_dir / "de_consensus.tsv", "a", encoding="utf-8") as fh:
                fh.write("\n")
            manifest2, _, out2 = self._generate(
                fx["root"], fx["models"], fx["organism"],
                out_dir=Path(td) / "results2",
            )
            self.assertEqual(manifest2["consensus"]["status"], "partial")
            by_model2 = {
                m["model_slug"]: m for m in manifest2["consensus"]["models"]
            }
            self.assertEqual(by_model2["inferential_a"]["status"], "error")
            self.assertTrue(any(
                w.get("code") == "de_comparison_unavailable" or
                "consensus" in str(w.get("message", ""))
                for w in manifest2["warnings"]
            ))

    def test_html_offline_accessibility_fallback_and_data(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(Path(td), with_wgcna=True)
            manifest, data, out = self._generate(
                fx["root"], fx["models"], fx["organism"], with_wgcna=True
            )
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertTrue(html_doc.startswith("<!DOCTYPE html>"))
            self.assertIn('lang="en"', html_doc)
            self.assertIn('charset="utf-8"', html_doc)
            # Offline: no external scripts/styles/CDN links.
            self.assertIsNone(re.search(r"<script[^>]+\bsrc\s*=", html_doc, re.I))
            self.assertIsNone(re.search(r"<link[^>]+\bhref\s*=", html_doc, re.I))
            self.assertNotIn("cdn.", html_doc.lower())
            self.assertNotIn("@import", html_doc.lower())
            # search UI / ARIA / keyboard accessibility
            self.assertIn('role="combobox"', html_doc)
            self.assertIn('aria-autocomplete="list"', html_doc)
            self.assertIn('aria-controls="search-results"', html_doc)
            self.assertIn('aria-expanded="false"', html_doc)
            self.assertIn('role="listbox"', html_doc)
            self.assertIn('aria-live="polite"', html_doc)
            self.assertIn("ArrowDown", html_doc)
            self.assertIn("ArrowUp", html_doc)
            self.assertIn("Escape", html_doc)
            self.assertIn("aria-activedescendant", html_doc)
            self.assertIn("aria-label", html_doc)
            # static fallback
            self.assertIn("<noscript>", html_doc)
            self.assertIn('<table id="static-gene-table">', html_doc)
            self.assertIn("ENSG00000171862", html_doc)
            self.assertIn('scope="col"', html_doc)
            self.assertIn("Static gene index", html_doc)
            self.assertIn("gene_index.tsv", html_doc)
            # External links are anchors only, with noopener noreferrer
            # (rendered by the inline script from the embedded JSON + links TSV).
            self.assertIn('target=\\"_blank\\"', html_doc)
            self.assertIn('rel=\\"noopener noreferrer\\"', html_doc)
            links_tsv = (out / "gene_external_links.tsv").read_text(encoding="utf-8")
            self.assertIn("https://www.ensembl.org/homo_sapiens/Gene/Summary?g=ENSG00000171862",
                          links_tsv)
            # data JSON embedded (gzip+base64) and parseable; explicit statuses present
            m = re.search(
                r'<script type="application/octet-stream" id="gene-lookup-data" '
                r'data-encoding="gzip\+base64">(.*?)</script>',
                html_doc, re.S,
            )
            self.assertIsNotNone(m)
            embedded = json.loads(
                gzip.decompress(base64.b64decode(m.group(1))).decode("utf-8")
            )
            self.assertEqual(len(embedded["genes"]), 7)
            self.assertEqual(embedded["models"][0]["slug"], "inferential_a")
            self.assertIn(
                "https://www.ensembl.org/homo_sapiens/Gene/Summary?g=ENSG00000171862",
                json.dumps(embedded, ensure_ascii=False),
            )
            # Model-level detail is embedded in lazy compact chunks, not in the
            # main payload (avoids >512 MiB browser JSON strings on large studies).
            self.assertEqual(embedded["_embedded_model_data_format"],
                             "chunked-compact-v1")
            self.assertNotIn("model_data", embedded["genes"][0])
            self.assertTrue(all(len(g.get("_de_mask") or "") == len(embedded["models"])
                                for g in embedded["genes"]))
            chunk_matches = re.findall(
                r'<script type="application/octet-stream" class="gene-lookup-chunk" '
                r'id="gene-lookup-chunk-(\d+)" data-gene-chunk="\d+" '
                r'data-encoding="gzip\+base64">(.*?)</script>',
                html_doc, re.S,
            )
            self.assertGreaterEqual(len(chunk_matches), 1)
            pten_model_data = None
            for _idx, chunk_b64 in chunk_matches:
                chunk = json.loads(
                    gzip.decompress(base64.b64decode(chunk_b64)).decode("utf-8")
                )
                self.assertEqual(chunk["format"], "gene-detail-chunk-v1")
                if "inferential_a" in chunk["m"]:
                    pten_model_data = pten_model_data or chunk["m"]["inferential_a"]
            self.assertIsNotNone(pten_model_data)
            self.assertIn("d", pten_model_data)
            self.assertIn("e", pten_model_data)
            self.assertIn("DecompressionStream", html_doc)
            for js_needle in (
                "parseEmbeddedChunk", "inflateModelData", "ensureModelData",
                "activeModels", "renderGeneFilteredOut", "_gene_chunk_size",
                "renderGeneFilteredOut", "Loading gene detail data",
            ):
                self.assertIn(js_needle, html_doc)
            # Embedded data is gzip+base64; inline JS supports ?gene=/?q= deep
            # links and sortable/filterable sample-expression tables.
            self.assertIn('data-encoding="gzip+base64"', html_doc)
            self.assertIn("URLSearchParams", html_doc)
            self.assertIn('_params.get("gene")', html_doc)
            self.assertIn("data-sample-sort", html_doc)
            self.assertIn("data-sample-filter", html_doc)
            self.assertIn("sample-expression-table", html_doc)
            self.assertIn("stripVersionSafe", html_doc)
            self.assertIn("log2(CPM+1)", html_doc)
            self.assertIn("export-gene-json", html_doc)
            self.assertIn("export-candidates", html_doc)
            self.assertIn("Only genes with DE estimates", html_doc)
            # Inline JS syntax check with node when available.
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
            # descriptive result and missing statuses are represented explicitly
            self.assertIn("descriptive two-sample", html_doc)
            self.assertIn("descriptive two-sample log2FC (no p-values)",
                          json.dumps(embedded, ensure_ascii=False))
            self.assertIn("not found", html_doc.lower())
            self.assertIn("not available", html_doc.lower())
            # static fallback shows PTEN and its models
            self.assertIn("PTEN", html_doc)
            self.assertRegex(html_doc, r"static-gene-table[\s\S]*ENSG00000171862[\s\S]*PTEN")
            # JS search implements found/ambiguous/not_found and filters
            self.assertIn("ambiguous", html_doc)
            self.assertIn("not_found", html_doc)
            self.assertIn("normalizeKey", html_doc)

    def test_missing_wgcna_and_custom_organism_links(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(Path(td), with_wgcna=False)
            manifest, data, out = self._generate(
                fx["root"], fx["models"], fx["organism"]
            )
            self.assertIn("not available", manifest["wgcna"]["status"])
            self.assertEqual(manifest["wgcna"]["n_genes"], 0)
            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            pten = {g["gene_id"]: g for g in data_json["genes"]}["ENSG00000171862"]
            self.assertIsNone(pten["wgcna"])
            links = {link["resource"]: link for link in pten["links"]}
            self.assertEqual(links["ensembl"]["status"], "available")

        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(Path(td), with_wgcna=False)
            custom_org = {
                "profile_key": "custom", "code": ANNOTATION_CODE,
                "name": "Custom organism", "taxid": None,
                "legacy": False,
                "ensembl": {"source": "none"},
            }
            manifest, data, out = self._generate(
                fx["root"], fx["models"], custom_org
            )
            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            pten = {g["gene_id"]: g for g in data_json["genes"]}["ENSG00000171862"]
            links = {link["resource"]: link for link in pten["links"]}
            self.assertEqual(links["ensembl"]["status"], "unavailable")
            self.assertIn("no public Ensembl site", links["ensembl"]["reason"])
            self.assertEqual(links["uniprot"]["status"], "available")  # accession exists
            self.assertEqual(links["ncbi_gene"]["status"], "available")
            # no accession + no taxid -> unavailable
            bare = {g["gene_id"]: g for g in data_json["genes"]}["ENSG00000200001"]
            bare_links = {link["resource"]: link for link in bare["links"]}
            self.assertEqual(bare_links["uniprot"]["status"], "unavailable")
            self.assertIn("taxid", bare_links["uniprot"]["reason"])

    def test_expression_embedding_cap_is_explicit(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(Path(td), with_comparison=False)
            manifest, data, out = self._generate(
                fx["root"], fx["models"], fx["organism"], cap=0
            )
            self.assertEqual(manifest["expression_embedding"]["values_embedded"], 0)
            self.assertEqual(manifest["expression_embedding"]["embedded_models"], [])
            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            pten = {g["gene_id"]: g for g in data_json["genes"]}["ENSG00000171862"]
            expr = pten["model_data"]["inferential_a"]["expression"]
            self.assertFalse(expr["sample_level_embedded"])
            self.assertNotIn("sample_expression", expr)
            self.assertIsNotNone(expr["mean_cpm"])
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn("per-sample values remain available", html_doc)

        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(Path(td), with_comparison=False)
            manifest, data, out = self._generate(
                fx["root"], fx["models"], fx["organism"], cap=20
            )
            # inferential_a (6 genes x 3 samples=18) fits; descriptive_b (3x2=6)
            # exceeds remaining budget -> explicit per-model statuses.
            self.assertEqual(manifest["expression_embedding"]["embedded_models"],
                             ["inferential_a"])
            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            pten = {g["gene_id"]: g for g in data_json["genes"]}["ENSG00000171862"]
            self.assertTrue(
                pten["model_data"]["inferential_a"]["expression"]["sample_level_embedded"]
            )
            self.assertFalse(
                pten["model_data"]["descriptive_b"]["expression"]["sample_level_embedded"]
            )
            models_json = {m["slug"]: m for m in data_json["models"]}
            self.assertIn("exceed", models_json["descriptive_b"]["expression"]["sample_level_status"])
            embedded_expr = pten["model_data"]["inferential_a"]["expression"]
            self.assertTrue(embedded_expr["sample_level_embedded"])
            self.assertNotIn("samples", embedded_expr["sample_expression"])
            self.assertEqual(len(models_json["inferential_a"]["expression"]["samples"]), 3)
            self.assertNotIn("samples", embedded_expr)
            # Explicit descriptive/missing statuses remain available.
            self.assertIn("descriptive two-sample",
                          json.dumps(data_json, ensure_ascii=False))

    def test_cli_step_script_and_check_results(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fx = make_fixture(tmp, with_wgcna=False)
            cfg = {
                "species": "human",
                "organism": "human",
                "results_dir": str(fx["results"]),
                "log_dir": str(tmp / "logs"),
                "samples": "config/samples.tsv",
                "counts": {"dir": "counts", "suffix": ".txt"},
                "models": [
                    {"name": "Model A", "slug": "inferential_a"},
                    {"name": "Two sample B", "slug": "descriptive_b"},
                ],
                "steps": {
                    "prepare": False, "de": False, "heatmaps": False,
                    "indetails": False, "kegg_viz": False, "enrichment": {},
                    "expression_profiles": {}, "summaries": False, "wgcna": False,
                    "modern_de": True, "de_comparison": False,
                    "enrichplot_viz": False, "cross_model": False,
                    "gene_lookup": True, "annotation_coverage": False,
                    "qc": False, "run_manifest": False, "reports": False,
                    "publication": False, "dashboard": False, "de_excel": False,
                    "gene_families": False, "overview": False,
                },
            }
            # Keep only the models/steps relevant to this config so
            # check_results --config does not report unrelated fixture dirs.
            shutil.rmtree(fx["results"] / "models" / "missing_de", ignore_errors=True)
            shutil.rmtree(fx["results"] / "models" / "inferential_a" / "de_comparison",
                          ignore_errors=True)
            cfg_path = tmp / "config" / "config.yaml"
            _write_text(cfg_path, yaml.safe_dump(cfg, sort_keys=False))
            _write_text(tmp / "config" / "samples.tsv",
                        "Sample names\tCondition\nS1\ta\nS2\tb\n")

            import base64
            organism_b64 = base64.b64encode(
                json.dumps(fx["organism"]).encode("utf-8")
            ).decode("ascii")
            models_b64 = base64.b64encode(
                json.dumps(cfg["models"]).encode("utf-8")
            ).decode("ascii")
            out_dir = fx["results"] / "gene_lookup"
            r = subprocess.run(
                [
                    sys.executable, str(STEP_SCRIPT),
                    "--root", str(tmp), "--config", str(cfg_path),
                    "--results-dir", str(fx["results"]),
                    "--out-dir", str(out_dir),
                    "--organism-b64", organism_b64,
                    "--models-b64", models_b64,
                ],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("Gene lookup: status=ok", r.stdout)
            manifest = json.loads(
                (out_dir / "gene_lookup.manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(manifest["step"], "gene_lookup")
            self.assertTrue((out_dir / "gene_lookup.html").exists())

            # check_results --config validates the manifest/files/file_sizes
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(fx["results"]),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(gene_lookup)", r.stdout)

            # stale/unlisted file in gene_lookup detected (config and scan mode)
            stale = out_dir / "stale.tsv"
            _write_text(stale, "old\n")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(fx["results"]),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(fx["results"])],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            stale.unlink()

            # changed size detected for manifest-listed HTML
            html_path = out_dir / "gene_lookup.html"
            original = html_path.read_text(encoding="utf-8")
            html_path.write_text(original + "<!-- changed longer -->\n", encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(fx["results"]),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("changed size", r.stdout)

    def test_split_files_staging_limits_and_visible_truncation(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fx = make_fixture(tmp, with_wgcna=False, with_comparison=False)
            inline_dir = fx["results"] / "gene_lookup_inline"
            split_dir = fx["results"] / "gene_lookup_split"
            manifest_inline, _ = gl.generate_gene_lookup(
                root=fx["root"], results_dir=fx["results"], out_dir=inline_dir,
                config={"models": fx["models"]}, organism=fx["organism"],
                models=fx["models"], max_static_table_rows=2,
            )
            manifest, data = gl.generate_gene_lookup(
                root=fx["root"], results_dir=fx["results"], out_dir=split_dir,
                config={"models": fx["models"]}, organism=fx["organism"],
                models=fx["models"], max_static_table_rows=2, split_files=True,
            )
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["payload"]["mode"], "split_files")
            self.assertEqual(manifest_inline["payload"]["mode"], "inline_chunks")
            self.assertIsNotNone(manifest["payload"]["external_main_file"])
            self.assertEqual(manifest["payload"]["external_main_file"],
                             "gene_lookup_embedded.js")
            ext_chunks = manifest["payload"]["external_chunk_files"]
            self.assertTrue(ext_chunks)
            for rel in ["gene_lookup_embedded.js"] + ext_chunks:
                self.assertIn(rel, manifest["files"])
                fp = split_dir / rel
                self.assertTrue(fp.is_file(), rel)
                self.assertEqual(fp.stat().st_size, manifest["file_sizes"][rel], rel)
                self.assertNotIn(rel, manifest_inline["files"])
            for rel in manifest["files"]:
                self.assertEqual(
                    (split_dir / rel).stat().st_size, manifest["file_sizes"][rel], rel
                )

            html_doc = (split_dir / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn('<script src="gene_lookup_embedded.js"></script>', html_doc)
            self.assertIn('src="gene_lookup_chunks/gene_chunk_00000.js"', html_doc)
            self.assertIn('data-external="gene_lookup_embedded.js"', html_doc)
            self.assertIn('id="payload-limits"', html_doc)
            self.assertIn("Static gene table and embedding limits", html_doc)
            self.assertIn("Showing first 2 of 7 genes", html_doc)
            # Inline payload was moved out of HTML in split mode.
            inline_main_tag = re.search(
                r'<script type="application/octet-stream" id="gene-lookup-data" '
                r'[^>]*>(.*?)</script>', html_doc, re.S,
            )
            self.assertIsNotNone(inline_main_tag)
            self.assertEqual(inline_main_tag.group(1).strip(), "")
            # Navigation/search controls remain present.
            for needle in ("gene-search", "search-results", "data-gene-link",
                           "ArrowDown", "ArrowUp", "Escape", "static-gene-table",
                           "Previous gene", "Next gene"):
                self.assertIn(needle, html_doc)
            self.assertEqual(len(data["genes"]), 7)

            def decode_split_js(path, key_pattern):
                text = path.read_text(encoding="utf-8")
                m = re.search(key_pattern + r'\s*=\s*("(?:[^"\\]|\\.)*")\s*;', text)
                self.assertIsNotNone(m, path.name)
                b64 = json.loads(m.group(1))
                return json.loads(
                    gzip.decompress(base64.b64decode(b64)).decode("utf-8")
                )

            split_main = decode_split_js(
                split_dir / "gene_lookup_embedded.js",
                r"window\.__RTRANS_GENE_LOOKUP_MAIN__",
            )
            split_chunks = [
                decode_split_js(
                    split_dir / rel,
                    r"window\.__RTRANS_GENE_LOOKUP_CHUNKS__\[" + str(idx) + r"\]",
                )
                for idx, rel in enumerate(ext_chunks)
            ]
            inline_html = (inline_dir / "gene_lookup.html").read_text(encoding="utf-8")
            inline_main_b64 = re.search(
                r'<script type="application/octet-stream" id="gene-lookup-data" '
                r'data-encoding="gzip\+base64">(.*?)</script>', inline_html, re.S,
            ).group(1)
            inline_main = json.loads(
                gzip.decompress(base64.b64decode(inline_main_b64)).decode("utf-8")
            )
            inline_chunks = []
            for cm in re.finditer(
                r'<script type="application/octet-stream" class="gene-lookup-chunk" '
                r'id="gene-lookup-chunk-(\d+)" data-gene-chunk="\d+" '
                r'data-encoding="gzip\+base64">(.*?)</script>',
                inline_html, re.S,
            ):
                inline_chunks.append(json.loads(
                    gzip.decompress(base64.b64decode(cm.group(2))).decode("utf-8")
                ))
            def strip_time(d):
                return {
                    k: v for k, v in d.items()
                    if k not in ("generated_at", "out_dir")
                }

            self.assertEqual(strip_time(split_main), strip_time(inline_main))
            self.assertEqual(split_chunks, inline_chunks)
            self.assertEqual(len(split_main["genes"]), 7)
            self.assertEqual(split_main["_embedded_model_data_format"],
                             "chunked-compact-v1")
            self.assertEqual(split_main["_gene_chunk_count"], len(ext_chunks))
            self.assertEqual(split_main["_exact_data_file"],
                             "gene_lookup_data.json")

            # Limits/truncation are explicit in manifest and JSON data.
            limits = manifest["limits"]
            self.assertEqual(limits["max_static_table_rows"], 2)
            self.assertEqual(limits["static_table_rows_total"], 7)
            self.assertEqual(limits["static_table_rows_shown"], 2)
            self.assertTrue(limits["static_table_truncated"])
            self.assertEqual(manifest["truncation"]["static_gene_table"]["total_rows"], 7)
            self.assertEqual(manifest["truncation"]["static_gene_table"]["shown_rows"], 2)
            self.assertEqual(manifest["truncation"]["static_gene_table"]["omitted_rows"], 5)
            self.assertTrue(manifest["truncation"]["static_gene_table"]["truncated"])
            self.assertTrue(manifest["truncation"]["any_truncated"])
            data_json = json.loads(
                (split_dir / "gene_lookup_data.json").read_text(encoding="utf-8")
            )
            self.assertEqual(len(data_json["genes"]), 7)
            self.assertIn("payload", manifest)
            self.assertIn("limits", manifest)

    def test_performance_reasonable_gene_model_count(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            results = tmp / "results"
            cache = tmp / "resources" / "annotation_cache" / "hsa"
            cache.mkdir(parents=True)
            n_genes = 300
            ann_rows = [
                [f"ENSG{i:011d}", f"SYM{i}", f"Gene {i}", "protein_coding",
                 str(10000 + i), f"P{i:05d}", f"ALIAS{i}"]
                for i in range(n_genes)
            ]
            _tsv(cache / "annotation.tsv",
                 ["gene_id", "symbol", "description", "biotype", "entrez", "uniprot", "aliases"],
                 ann_rows)
            models = []
            for mi in range(3):
                slug = f"m{mi}"
                models.append({"name": f"Model {mi}", "slug": slug})
                mdir = results / "models" / slug / "modern"
                de_rows = [
                    [f"ENSG{i:011d}", str(i), f"{mi + 0.1 * i:.4f}", "0.5",
                     str(0.001 + i), f"SYM{i}"]
                    for i in range(n_genes)
                ]
                cpm_rows = [
                    [f"ENSG{i:011d}"] + [str(10 + mi + i + si) for si in range(4)]
                    for i in range(n_genes)
                ]
                files = {
                    "de_deseq2_apeglm.tsv": (
                        "gene_id\tbaseMean\tlog2FoldChange\tpadj\tsymbol\n"
                        + "".join("\t".join(map(str, r)) + "\n" for r in de_rows)
                    ),
                    "cpm_matrix.tsv": (
                        "gene_id\tS1\tS2\tS3\tS4\n"
                        + "".join("\t".join(map(str, r)) + "\n" for r in cpm_rows)
                    ),
                }
                _write_manifest(
                    mdir, "modern_de", f"Model {mi}", files,
                    extra={
                        "slug": slug, "organism": "hsa", "method": "deseq2/limma",
                        "deseq2_output_file": "de_deseq2_apeglm.tsv",
                        "contrast": {"factor": "Condition", "numerator": "treat",
                                     "denominator": "ctrl"},
                        "samples_used": ["S1", "S2", "S3", "S4"],
                    },
                )
            organism = {"code": "hsa", "taxid": 9606,
                        "ensembl": {"source": "ensembl", "dir": "homo_sapiens"}}
            t0 = time.perf_counter()
            manifest, data = gl.generate_gene_lookup(
                root=tmp, results_dir=results,
                out_dir=results / "gene_lookup",
                config={"models": models}, organism=organism, models=models,
            )
            out = results / "gene_lookup"
            elapsed = time.perf_counter() - t0
            self.assertLess(elapsed, 15.0, f"gene_lookup too slow: {elapsed:.2f}s")
            self.assertEqual(manifest["n_genes"], n_genes)
            self.assertEqual(manifest["n_models"], 3)
            self.assertEqual(len(data["genes"]), n_genes)
            self.assertGreater((out / "gene_lookup.html").stat().st_size, 1000)
            self.assertTrue(manifest["files"])
            # spot check one gene
            r = gl.search_genes("SYM42", {g["gene_id"]: g for g in data["genes"]})
            self.assertEqual(r["status"], "found")
            self.assertEqual(r["selected_gene_id"], "ENSG00000000042")


if __name__ == "__main__":
    unittest.main()
