import base64
import csv
import hashlib
import json
import re
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import gene_families as gf_mod  # noqa: E402
import gene_lookup as gl_mod  # noqa: E402
import overview as ov_mod  # noqa: E402


def _write_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path


def _tsv(path, header, rows):
    lines = ["\t".join(str(h) for h in header)]
    for row in rows:
        if isinstance(row, dict):
            vals = [row.get(h) for h in header]
        else:
            vals = list(row)
        lines.append("\t".join("" if v is None else str(v) for v in vals))
    return _write_text(path, "\n".join(lines) + "\n")


def _write_manifest(base_dir, step, files, extra=None):
    base_dir = Path(base_dir)
    base_dir.mkdir(parents=True, exist_ok=True)
    listed, sizes = [], {}
    for rel, content in (files or {}).items():
        p = base_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(content, bytes):
            p.write_bytes(content)
        else:
            _write_text(p, content)
        listed.append(rel)
        sizes[rel] = p.stat().st_size
    manifest = {
        "step": step,
        "created": "2026-01-01T00:00:00Z",
        "status": "ok",
        "files": listed,
        "file_sizes": sizes,
    }
    if extra:
        manifest.update(extra)
    _write_text(base_dir / f"{step}.manifest.json", json.dumps(manifest, indent=2) + "\n")
    return manifest


GENE_DE_HEADER = [
    "gene_id",
    "symbol",
    "model_slug",
    "model_name",
    "model_class",
    "method_key",
    "method_label",
    "estimate",
    "source_file",
    "effect_column",
    "log2fc",
    "padj",
    "direction",
    "significance_status",
    "status",
    "reason",
]
GENE_INDEX_HEADER = [
    "gene_id",
    "symbol",
    "biotype",
    "description",
    "entrez",
    "aliases",
    "annotation_status",
    "wgcna_module",
    "wgcna_module_label",
    "own_kME",
    "wgcna_status",
    "models_with_de",
    "models_missing_de",
    "expression_models",
    "external_links_available",
]
GENE_ANN_HEADER = [
    "gene_id",
    "symbol",
    "description",
    "biotype",
    "entrez",
    "aliases",
    "uniprot",
    "annotation_status",
    "missing_fields",
    "source_file",
]
AGREEMENT_HEADER = [
    "gene_id",
    "model_slug",
    "method_key_a",
    "method_label_a",
    "method_key_b",
    "method_label_b",
    "log2fc_a",
    "log2fc_b",
    "sign_agreement",
    "padj_a",
    "padj_b",
    "pair_spearman_log2fc",
    "pair_pearson_log2fc",
    "pair_kendall_log2fc",
    "pair_n_shared_genes",
    "pair_n_sign_disagreements",
    "pair_fraction_sign_disagreements",
    "pair_n_both_significant_opposite_direction",
    "pair_status",
    "source_files",
]
FAMILIES_HEADER = [
    "family_id",
    "family_name",
    "family_source",
    "family_source_version",
    "gene_id",
    "gene_symbol",
]
FAMILY_INDEX_HEADER = [
    "family_source",
    "family_id",
    "family_name",
    "family_source_version",
    "n_genes",
]
QC_HEADER = [
    "warning_code",
    "severity",
    "category",
    "target",
    "metric",
    "value",
    "threshold",
    "message",
    "explanation",
    "action",
]


def _de_row(
    gid,
    symbol,
    slug,
    name,
    cls,
    method,
    label,
    lfc,
    padj,
    direction,
    sig_status,
    status="ok",
    effect_col="log2FoldChange",
):
    return [
        gid,
        symbol,
        slug,
        name,
        cls,
        method,
        label,
        "estimate",
        "de_table.tsv",
        effect_col,
        lfc,
        padj,
        direction,
        sig_status,
        status,
        "NA",
    ]


def make_fixture(
    root,
    *,
    write_plan=True,
    reverse_gene_de=False,
    gene_lookup_step_enabled=True,
    with_gene_lookup_manifest=True,
    with_families_manifest=True,
    families_step_enabled=True,
    with_qc_manifest=True,
    with_cross_manifest=True,
    with_ann_manifest=True,
    include_missing_model=False,
    reports=True,
    with_consensus=False,
):
    root = Path(root)
    res = root / "results"
    res.mkdir(parents=True, exist_ok=True)
    models = [
        {"name": "Model 1", "slug": "m1"},
        {"name": "Model 2", "slug": "m2"},
        {"name": "Descriptive model", "slug": "m_desc"},
    ]
    if include_missing_model:
        models.append({"name": "Missing model", "slug": "m_missing"})
    steps = {
        "prepare": {
            "id": "prepare",
            "enabled": True,
            "applicable": True,
            "kind": "legacy",
            "scope": "global",
            "skip_reason": None,
        },
        "modern_de": {
            "id": "modern_de",
            "enabled": True,
            "applicable": True,
            "kind": "modern",
            "scope": "per_model",
            "skip_reason": None,
        },
        "gene_lookup": {
            "id": "gene_lookup",
            "enabled": bool(gene_lookup_step_enabled),
            "applicable": True,
            "kind": "modern",
            "scope": "global",
            "skip_reason": None
            if gene_lookup_step_enabled
            else {
                "code": "disabled_by_config",
                "detail": "steps.gene_lookup=false (config)",
            },
        },
        "gene_families": {
            "id": "gene_families",
            "enabled": bool(families_step_enabled),
            "applicable": True,
            "kind": "modern",
            "scope": "global",
            "skip_reason": None
            if families_step_enabled
            else {
                "code": "disabled_by_config",
                "detail": "steps.gene_families=false (config)",
            },
        },
        "qc": {
            "id": "qc",
            "enabled": True,
            "applicable": True,
            "kind": "modern",
            "scope": "global",
            "skip_reason": None,
        },
        "cross_model": {
            "id": "cross_model",
            "enabled": True,
            "applicable": True,
            "kind": "modern",
            "scope": "global",
            "skip_reason": None,
        },
        "annotation_coverage": {
            "id": "annotation_coverage",
            "enabled": True,
            "applicable": True,
            "kind": "modern",
            "scope": "global",
            "skip_reason": None,
        },
        "dashboard": {
            "id": "dashboard",
            "enabled": True,
            "applicable": True,
            "kind": "modern",
            "scope": "global",
            "skip_reason": None,
        },
        "reports": {
            "id": "reports",
            "enabled": True,
            "applicable": True,
            "kind": "legacy",
            "scope": "global",
            "skip_reason": None,
        },
        "de_comparison": {
            "id": "de_comparison",
            "enabled": True,
            "applicable": True,
            "kind": "modern",
            "scope": "per_model",
            "skip_reason": None,
        },
        "de_excel": {
            "id": "de_excel",
            "enabled": False,
            "applicable": True,
            "kind": "modern",
            "scope": "global",
            "skip_reason": {
                "code": "disabled_by_config",
                "detail": "steps.de_excel=false (config)",
            },
        },
        "survival": {
            "id": "survival",
            "enabled": False,
            "applicable": True,
            "kind": "modern",
            "scope": "global",
            "skip_reason": {
                "code": "not_configured",
                "detail": "no `survival:` configuration block",
            },
        },
        "wgcna": {
            "id": "wgcna",
            "enabled": False,
            "applicable": True,
            "kind": "modern",
            "scope": "global",
            "skip_reason": {"code": "disabled_by_config", "detail": "wgcna=false (config)"},
        },
    }
    plan = {
        "schema_version": 1,
        "species": "human",
        "results_dir": "results",
        "organism": {
            "code": "hsa",
            "name": "Homo sapiens",
            "profile_key": "human",
            "kingdom": "animal",
            "taxid": 9606,
            "legacy": True,
        },
        "models": models,
        "model_slugs": [m["slug"] for m in models],
        "steps": steps,
        "inputs": {},
        "expected_outputs": {
            "model_manifests": {
                m["slug"]: {"modern": f"models/{m['slug']}/modern/modern_de.manifest.json"}
                for m in models
            },
        },
    }
    if write_plan:
        _write_text(res / "analysis_plan.json", json.dumps(plan, indent=2) + "\n")

    # Modern manifest files for configured models (m_missing intentionally absent)
    for m in models:
        slug = m["slug"]
        if slug == "m_missing":
            continue
        modern_dir = res / "models" / slug / "modern"
        modern_dir.mkdir(parents=True, exist_ok=True)
        if slug == "m_desc":
            manifest = {
                "step": "modern_de",
                "model": m["name"],
                "slug": slug,
                "status": "ok (two-sample log2FC-only)",
                "method": "two_sample_log2fc_only",
                "effect_description": "two_sample: treatment_vs_control",
                "n_samples_used": 2,
                "n_genes_tested": 2,
                "files": [],
                "file_sizes": {},
            }
        else:
            manifest = {
                "step": "modern_de",
                "model": m["name"],
                "slug": slug,
                "status": "ok",
                "method": "deseq2/limma",
                "design_formula": "~ Condition",
                "effect_description": "Condition: treatment vs control",
                "n_samples_used": 4,
                "n_genes_tested": 8,
                "files": [],
                "file_sizes": {},
            }
        _write_text(modern_dir / "modern_de.manifest.json", json.dumps(manifest, indent=2) + "\n")

    # ---- gene_lookup -------------------------------------------------------
    if with_gene_lookup_manifest:
        gl_dir = res / "gene_lookup"
        gl_files = {}
        de_rows = [
            # G1 PTEN: robust shared up; methods disagree within m1
            _de_row(
                "G1",
                "PTEN",
                "m1",
                "Model 1",
                "inferential",
                "deseq2_apeglm",
                "DESeq2 (apeglm)",
                "2.0",
                "0.001",
                "up",
                "inferential (DESeq2 padj)",
            ),
            _de_row(
                "G1",
                "PTEN",
                "m1",
                "Model 1",
                "inferential",
                "deseq2_mle",
                "DESeq2 (MLE)",
                "1.9",
                "0.002",
                "up",
                "inferential (DESeq2 padj)",
            ),
            _de_row(
                "G1",
                "PTEN",
                "m1",
                "Model 1",
                "inferential",
                "limma_voom",
                "limma-voom",
                "-0.5",
                "0.5",
                "down",
                "inferential (limma padj)",
                effect_col="logFC",
            ),
            _de_row(
                "G1",
                "PTEN",
                "m2",
                "Model 2",
                "inferential",
                "deseq2_apeglm",
                "DESeq2 (apeglm)",
                "1.8",
                "0.002",
                "up",
                "inferential (DESeq2 padj)",
            ),
            # G2 TP53: robust but opposite direction
            _de_row(
                "G2",
                "TP53",
                "m1",
                "Model 1",
                "inferential",
                "deseq2_apeglm",
                "DESeq2 (apeglm)",
                "2.2",
                "0.003",
                "up",
                "inferential (DESeq2 padj)",
            ),
            _de_row(
                "G2",
                "TP53",
                "m2",
                "Model 2",
                "inferential",
                "deseq2_apeglm",
                "DESeq2 (apeglm)",
                "-2.1",
                "0.004",
                "down",
                "inferential (DESeq2 padj)",
            ),
            # G3 KRAS: significant only in m1; threshold disagreement m1
            _de_row(
                "G3",
                "KRAS",
                "m1",
                "Model 1",
                "inferential",
                "deseq2_apeglm",
                "DESeq2 (apeglm)",
                "1.5",
                "0.01",
                "up",
                "inferential (DESeq2 padj)",
            ),
            _de_row(
                "G3",
                "KRAS",
                "m1",
                "Model 1",
                "inferential",
                "limma_voom",
                "limma-voom",
                "0.1",
                "0.9",
                "up",
                "inferential (limma padj)",
                effect_col="logFC",
            ),
            _de_row(
                "G3",
                "KRAS",
                "m2",
                "Model 2",
                "inferential",
                "deseq2_apeglm",
                "DESeq2 (apeglm)",
                "0.2",
                "0.6",
                "up",
                "inferential (DESeq2 padj)",
            ),
            # G4 descriptive only
            _de_row(
                "G4",
                "DESC1",
                "m_desc",
                "Descriptive model",
                "descriptive",
                "two_sample_log2fc_only",
                "descriptive two-sample log2FC (no p-values)",
                "3.0",
                "not applicable (descriptive two-sample; no p-values)",
                "up",
                "not applicable (descriptive two-sample; no p-values)",
            ),
            # G5 adversarial descriptive row claiming inferential class with tiny padj
            _de_row(
                "G5",
                "DESC2",
                "m_desc",
                "Descriptive model",
                "inferential",
                "two_sample_log2fc_only",
                "descriptive two-sample log2FC (no p-values)",
                "5.0",
                "0.00001",
                "up",
                "inferential (fake)",
            ),
            # G6 non-significant due to NA padj (never zero-filled)
            _de_row(
                "G6",
                "NOPADJ",
                "m1",
                "Model 1",
                "inferential",
                "deseq2_apeglm",
                "DESeq2 (apeglm)",
                "3.0",
                "NA",
                "up",
                "inferential (DESeq2 padj)",
            ),
            # G7 both methods significant opposite direction
            _de_row(
                "G7",
                "GENE7",
                "m1",
                "Model 1",
                "inferential",
                "deseq2_apeglm",
                "DESeq2 (apeglm)",
                "1.5",
                "0.01",
                "up",
                "inferential (DESeq2 padj)",
            ),
            _de_row(
                "G7",
                "GENE7",
                "m1",
                "Model 1",
                "inferential",
                "limma_voom",
                "limma-voom",
                "-1.6",
                "0.02",
                "down",
                "inferential (limma padj)",
                effect_col="logFC",
            ),
        ]
        if reverse_gene_de:
            de_rows = list(reversed(de_rows))
        gl_files["gene_de.tsv"] = (
            "\n".join(
                ["\t".join(GENE_DE_HEADER)]
                + ["\t".join("" if v is None else str(v) for v in row) for row in de_rows]
            )
            + "\n"
        )
        gl_index_symbols = {
            1: "PTEN",
            2: "TP53",
            3: "KRAS",
            4: "DESC1",
            5: "DESC2",
            6: "NOPADJ",
            7: "GENE7",
            8: "GENE8",
        }
        gl_files["gene_index.tsv"] = (
            "\n".join(
                ["\t".join(GENE_INDEX_HEADER)]
                + [
                    "\t".join(
                        [
                            f"G{i}",
                            gl_index_symbols[i],
                            "protein_coding",
                            f"Gene {i}",
                            str(i),
                            "",
                            "annotated",
                            "",
                            "",
                            "",
                            "",
                            "",
                            "",
                            "",
                            "0",
                        ]
                    )
                    for i in range(1, 9)
                ]
            )
            + "\n"
        )
        gl_files["gene_annotations.tsv"] = (
            "\n".join(
                ["\t".join(GENE_ANN_HEADER)]
                + [
                    "\t".join(
                        [
                            f"G{i}",
                            s,
                            f"Gene {i}",
                            "protein_coding",
                            str(i),
                            "",
                            "",
                            "annotated",
                            "",
                            "annotation.tsv",
                        ]
                    )
                    for i, s in (
                        (1, "PTEN"),
                        (2, "TP53"),
                        (3, "KRAS"),
                        (4, "DESC1"),
                        (5, "DESC2"),
                        (6, "NOPADJ"),
                        (7, "GENE7"),
                        (8, "GENE8"),
                    )
                ]
            )
            + "\n"
        )
        agr_rows = [
            [
                "G1",
                "m1",
                "deseq2_apeglm",
                "DESeq2 (apeglm)",
                "limma_voom",
                "limma-voom",
                "2.0",
                "-0.5",
                "disagree",
                "0.001",
                "0.5",
                "0.2",
                "0.1",
                "0.0",
                "8",
                "1",
                "0.125",
                "0",
                "ok",
                "de_deseq2_apeglm.tsv;de_limma_voom.tsv",
            ],
            [
                "G3",
                "m1",
                "deseq2_apeglm",
                "DESeq2 (apeglm)",
                "limma_voom",
                "limma-voom",
                "1.5",
                "0.1",
                "agree",
                "0.01",
                "0.9",
                "0.5",
                "0.4",
                "0.3",
                "8",
                "0",
                "0.0",
                "0",
                "ok",
                "de_deseq2_apeglm.tsv;de_limma_voom.tsv",
            ],
            [
                "G7",
                "m1",
                "deseq2_apeglm",
                "DESeq2 (apeglm)",
                "limma_voom",
                "limma-voom",
                "1.5",
                "-1.6",
                "disagree",
                "0.01",
                "0.02",
                "0.3",
                "0.2",
                "0.1",
                "8",
                "1",
                "0.125",
                "1",
                "ok",
                "de_deseq2_apeglm.tsv;de_limma_voom.tsv",
            ],
        ]
        gl_files["gene_method_agreement.tsv"] = (
            "\n".join(["\t".join(AGREEMENT_HEADER)] + ["\t".join(row) for row in agr_rows]) + "\n"
        )
        consensus_extra = {}
        if with_consensus:
            cons_header = [
                "model_slug",
                "model_name",
                "gene_id",
                "consensus_status",
                "consensus_direction",
                "n_methods_available",
                "n_methods_significant",
                "n_methods_significant_up",
                "n_methods_significant_down",
                "n_methods_agreeing",
                "min_padj",
                "max_abs_log2fc",
                "consensus_score",
                "consensus_rank",
                "significant_methods",
                "significant_up_methods",
                "significant_down_methods",
                "missing_methods",
            ]

            def c_row(
                slug,
                gid,
                status,
                direction,
                nsig,
                nup,
                ndown,
                nagree,
                minp,
                maxabs,
                score,
                rank,
                sigm,
                upm,
                downm,
            ):
                return [
                    slug,
                    f"Model {slug[-1]}",
                    gid,
                    status,
                    direction,
                    "3",
                    str(nsig),
                    str(nup),
                    str(ndown),
                    str(nagree),
                    str(minp),
                    str(maxabs),
                    f"{score:g}",
                    str(rank),
                    sigm,
                    upm,
                    downm,
                    "",
                ]

            cons_rows = [
                c_row(
                    "m1",
                    "G1",
                    "robust_consensus",
                    "up",
                    2,
                    2,
                    0,
                    2,
                    0.001,
                    2.0,
                    2 / 3,
                    1,
                    "deseq2_apeglm;limma_voom",
                    "deseq2_apeglm;limma_voom",
                    "",
                ),
                c_row(
                    "m2",
                    "G1",
                    "robust_consensus",
                    "up",
                    2,
                    2,
                    0,
                    2,
                    0.002,
                    1.8,
                    2 / 3,
                    1,
                    "deseq2_apeglm;limma_voom",
                    "deseq2_apeglm;limma_voom",
                    "",
                ),
                c_row(
                    "m1",
                    "G2",
                    "direction_conflict",
                    "mixed",
                    2,
                    1,
                    1,
                    1,
                    0.001,
                    2.0,
                    1 / 3,
                    2,
                    "deseq2_apeglm;limma_voom",
                    "deseq2_apeglm",
                    "limma_voom",
                ),
                c_row(
                    "m2",
                    "G2",
                    "robust_consensus",
                    "down",
                    2,
                    0,
                    2,
                    2,
                    0.002,
                    1.8,
                    2 / 3,
                    1,
                    "deseq2_apeglm;limma_voom",
                    "",
                    "deseq2_apeglm;limma_voom",
                ),
                c_row(
                    "m1",
                    "G3",
                    "method_disagreement",
                    "none",
                    1,
                    1,
                    0,
                    1,
                    0.01,
                    1.5,
                    1 / 3,
                    3,
                    "deseq2_apeglm",
                    "deseq2_apeglm",
                    "",
                ),
                c_row(
                    "m1",
                    "G7",
                    "direction_conflict",
                    "mixed",
                    2,
                    1,
                    1,
                    1,
                    0.01,
                    1.5,
                    1 / 3,
                    2,
                    "deseq2_apeglm;limma_voom",
                    "deseq2_apeglm",
                    "limma_voom",
                ),
            ]
            gl_files["gene_consensus.tsv"] = (
                "\n".join(
                    ["\t".join(cons_header)] + ["\t".join(str(v) for v in row) for row in cons_rows]
                )
                + "\n"
            )
            consensus_extra = {
                "consensus": {
                    "status": "ok",
                    "models": [
                        {
                            "model_slug": "m1",
                            "model_name": "Model 1",
                            "model_class": "inferential",
                            "status": "ok",
                            "reason": None,
                            "counts": {
                                "n_genes": 4,
                                "n_robust_consensus": 1,
                                "n_direction_conflict": 2,
                                "n_method_disagreement": 1,
                            },
                            "thresholds": {"min_methods": 2},
                        },
                        {
                            "model_slug": "m2",
                            "model_name": "Model 2",
                            "model_class": "inferential",
                            "status": "ok",
                            "reason": None,
                            "counts": {
                                "n_genes": 2,
                                "n_robust_consensus": 2,
                                "n_direction_conflict": 0,
                                "n_method_disagreement": 0,
                            },
                            "thresholds": {"min_methods": 2},
                        },
                    ],
                },
                "status": "ok",
                "n_genes": 8,
                "n_models": 3,
                "warnings": [],
                "source_files": [],
                "counts": {"n_gene_consensus_rows": 6},
            }
        else:
            consensus_extra = {
                "status": "ok",
                "n_genes": 8,
                "n_models": 3,
                "warnings": [],
                "source_files": [],
            }
        _write_manifest(
            gl_dir,
            "gene_lookup",
            gl_files,
            extra=consensus_extra,
        )
        # report HTML files are not part of the table contract for overview
        _write_text(gl_dir / "gene_lookup.html", "<html><body>gene lookup</body></html>\n")

    # ---- gene_families -----------------------------------------------------
    if with_families_manifest:
        fam_dir = res / "gene_families"
        fam_rows = [
            ["FAM1", "Family One", "testdb", "2026.1", "G1", "PTEN"],
            ["FAM1", "Family One", "testdb", "2026.1", "G2", "TP53"],
            ["FAM1", "Family One", "testdb", "2026.1", "G3", "KRAS"],
            ["FAM1", "Family One", "testdb", "2026.1", "G7", "GENE7"],
            ["FAM2", "Family Two <script>alert(1)</script>", "testdb", "2026.1", "G1", "PTEN"],
            ["FAM2", "Family Two <script>alert(1)</script>", "testdb", "2026.1", "G4", "DESC1"],
            ["FAM3", "Family Three", "testdb", "2026.1", "G6", "NOPADJ"],
            ["FAM3", "Family Three", "testdb", "2026.1", "G8", "GENE8"],
            ["FAM_OTHER", "Other Family", "otherdb", "v2", "G2", "TP53"],
        ]
        index_rows = [
            ["testdb", "FAM1", "Family One", "2026.1", "4"],
            ["testdb", "FAM2", "Family Two <script>alert(1)</script>", "2026.1", "2"],
            ["testdb", "FAM3", "Family Three", "2026.1", "2"],
            ["otherdb", "FAM_OTHER", "Other Family", "v2", "1"],
        ]
        fam_txt = "\n".join(["\t".join(FAMILIES_HEADER)] + ["\t".join(r) for r in fam_rows]) + "\n"
        idx_txt = (
            "\n".join(["\t".join(FAMILY_INDEX_HEADER)] + ["\t".join(r) for r in index_rows]) + "\n"
        )
        _write_manifest(
            fam_dir,
            "gene_families",
            {"gene_families.tsv": fam_txt, "family_index.tsv": idx_txt},
            extra={
                "schema_version": 1,
                "status": "ok",
                "sources": [
                    {
                        "source": "testdb",
                        "status": "ok",
                        "status_detail": "ok",
                        "source_version": "2026.1",
                        "source_url": None,
                        "fetched_at": "2026-01-01T00:00:00Z",
                        "sha256": "a" * 64,
                        "n_families": 3,
                        "n_memberships": 8,
                        "n_genes": 7,
                        "n_unmapped_members": 0,
                        "warnings": [],
                    },
                    {
                        "source": "otherdb",
                        "status": "ok",
                        "status_detail": "ok",
                        "source_version": "v2",
                        "source_url": None,
                        "fetched_at": "2026-01-01T00:00:00Z",
                        "sha256": "b" * 64,
                        "n_families": 1,
                        "n_memberships": 1,
                        "n_genes": 1,
                        "n_unmapped_members": 0,
                        "warnings": [],
                    },
                ],
                "default_source": "testdb",
                "n_families": 4,
                "n_memberships": 9,
                "n_genes": 7,
                "warnings": [],
            },
        )

    # ---- qc ----------------------------------------------------------------
    if with_qc_manifest:
        qc_dir = res / "qc"
        qc_rows = [
            [
                "low_library_size",
                "warning",
                "sample",
                "S1",
                "library_size",
                "100",
                "> 0.3*median",
                "Sample S1 has low library size <script>alert(1)</script>",
                "Library size below threshold",
                "review S1",
            ],
            [
                "design_rank_deficient",
                "warning",
                "design",
                "m1",
                "rank",
                "3<4",
                "full rank",
                "Design matrix rank deficient for m1",
                "Rank deficient",
                "review model design",
            ],
            [
                "metadata_info",
                "info",
                "metadata",
                "s1",
                "batch",
                "B1",
                "",
                "Metadata note",
                "Informational note",
                "no action",
            ],
            [
                "confounding_warning",
                "error",
                "confounding",
                "Condition~Batch",
                "eta2",
                "0.9",
                "0.8",
                "Strong confounding between Condition and Batch",
                "Strong association",
                "review adjustment set",
            ],
        ]
        qc_txt = "\n".join(["\t".join(QC_HEADER)] + ["\t".join(r) for r in qc_rows]) + "\n"
        _write_manifest(
            qc_dir,
            "qc",
            {"warning_summary.tsv": qc_txt},
            extra={"status": "ok", "files_note": "test"},
        )
        _write_text(qc_dir / "qc_report.html", "<html><body>qc</body></html>\n")

    # ---- cross_model -------------------------------------------------------
    if with_cross_manifest:
        cm_dir = res / "cross_model"
        warnings_txt = (
            "\n".join(
                [
                    "\t".join(["warning_code", "severity", "target", "message"]),
                    "\t".join(
                        [
                            "samples_differ",
                            "warning",
                            "m1;m2",
                            "models m1 and m2 use different sample sets",
                        ]
                    ),
                    "\t".join(
                        [
                            "descriptive_models_separated",
                            "info",
                            "m_desc",
                            "descriptive models are kept separate",
                        ]
                    ),
                ]
            )
            + "\n"
        )
        summary_txt = (
            "\n".join(
                [
                    "\t".join(
                        [
                            "model",
                            "slug",
                            "model_class",
                            "manifest_status",
                            "method",
                            "direction",
                            "comparability_status",
                            "reason",
                        ]
                    ),
                    "\t".join(
                        [
                            "Model 1",
                            "m1",
                            "inferential",
                            "ok",
                            "deseq2/limma",
                            "Condition:treatment_vs_control",
                            "included (inferential)",
                            "",
                        ]
                    ),
                    "\t".join(
                        [
                            "Model 2",
                            "m2",
                            "inferential",
                            "ok",
                            "deseq2/limma",
                            "Condition:treatment_vs_control",
                            "included (inferential)",
                            "",
                        ]
                    ),
                    "\t".join(
                        [
                            "Descriptive model",
                            "m_desc",
                            "descriptive",
                            "ok",
                            "two_sample_log2fc_only",
                            "two_sample:treatment_vs_control",
                            "descriptive_only_separate",
                            "",
                        ]
                    ),
                ]
            )
            + "\n"
        )
        sig_txt = (
            "\n".join(
                [
                    "\t".join(
                        [
                            "model_slug",
                            "model_name",
                            "model_class",
                            "gene_id",
                            "symbol",
                            "effect_log2fc",
                            "padj",
                            "direction",
                        ]
                    ),
                    "\t".join(["m1", "Model 1", "inferential", "G1", "PTEN", "2.0", "0.001", "up"]),
                    "\t".join(["m2", "Model 2", "inferential", "G1", "PTEN", "1.8", "0.002", "up"]),
                    "\t".join(["m1", "Model 1", "inferential", "G2", "TP53", "2.2", "0.003", "up"]),
                    "\t".join(
                        ["m2", "Model 2", "inferential", "G2", "TP53", "-2.1", "0.004", "down"]
                    ),
                ]
            )
            + "\n"
        )
        pairwise_txt = (
            "\n".join(
                [
                    "\t".join(
                        [
                            "model_a_slug",
                            "model_b_slug",
                            "n_sig_a",
                            "n_sig_b",
                            "overlap",
                            "union",
                            "jaccard",
                            "comparable",
                            "comparability_status",
                            "comparability_details",
                            "samples_match",
                            "design_match",
                            "covariates_match",
                            "universe_match",
                        ]
                    ),
                    "\t".join(
                        [
                            "m1",
                            "m2",
                            "4",
                            "3",
                            "2",
                            "5",
                            "0.4",
                            "FALSE",
                            "incomparable",
                            "samples differ",
                            "FALSE",
                            "TRUE",
                            "TRUE",
                            "TRUE",
                        ]
                    ),
                ]
            )
            + "\n"
        )
        _write_manifest(
            cm_dir,
            "cross_model",
            {
                "warnings.tsv": warnings_txt,
                "model_summary.tsv": summary_txt,
                "significant_genes.tsv": sig_txt,
                "pairwise_overlap.tsv": pairwise_txt,
            },
            extra={
                "status": "ok",
                "model_classes": {
                    "inferential": ["m1", "m2"],
                    "descriptive": ["m_desc"],
                    "unavailable": [],
                },
                "comparability": {"counts": {"models_fingerprint_ok": 2}},
            },
        )
        _write_text(cm_dir / "cross_model.html", "<html><body>cross</body></html>\n")

    # ---- annotation_coverage ----------------------------------------------
    if with_ann_manifest:
        cov_dir = res / "annotation_coverage"
        cov_txt = (
            "\n".join(
                [
                    "\t".join(
                        [
                            "source",
                            "collection",
                            "status",
                            "status_reason",
                            "annotation_universe_genes",
                            "genes_in_collection_missing_annotation",
                            "collection_mapping_fraction",
                            "coverage_annotation_universe",
                        ]
                    ),
                    "\t".join(["testdb", "go_bp", "ok", "", "8", "0", "1.0", "1.0"]),
                    "\t".join(
                        [
                            "testdb",
                            "kegg",
                            "empty collection (0 pairs)",
                            "empty",
                            "8",
                            "0",
                            "NA",
                            "NA",
                        ]
                    ),
                    "\t".join(
                        [
                            "testdb",
                            "reactome",
                            "ok (partial mapping)",
                            "partial mapping: 2 of 8",
                            "8",
                            "2",
                            "0.75",
                            "0.75",
                        ]
                    ),
                ]
            )
            + "\n"
        )
        ids_txt = (
            "\n".join(
                [
                    "\t".join(
                        [
                            "scope",
                            "identifier",
                            "status",
                            "total",
                            "unique",
                            "present",
                            "missing",
                            "duplicate",
                            "ambiguous",
                            "matched",
                            "unmatched",
                            "denominator",
                            "fraction",
                            "details",
                        ]
                    ),
                    "\t".join(
                        [
                            "annotation",
                            "symbol",
                            "measured",
                            "8",
                            "7",
                            "7",
                            "1",
                            "1",
                            "1",
                            "7",
                            "1",
                            "8",
                            "0.875",
                            "ambiguous: TP53",
                        ]
                    ),
                    "\t".join(
                        [
                            "input_universe",
                            "gene_id",
                            "ok (counts.table)",
                            "8",
                            "8",
                            "8",
                            "0",
                            "0",
                            "0",
                            "8",
                            "0",
                            "8",
                            "1.0",
                            "",
                        ]
                    ),
                ]
            )
            + "\n"
        )
        _write_manifest(
            cov_dir,
            "annotation_coverage",
            {"annotation_coverage.tsv": cov_txt, "identifier_mapping.tsv": ids_txt},
            extra={
                "status": "ok",
                "input_universe_status": "ok (counts.table)",
                "n_annotation_genes": 8,
                "unavailable_sources": ["go_bp"],
            },
        )
        _write_text(
            cov_dir / "annotation_coverage.html", "<html><body>annotation coverage</body></html>\n"
        )

    # ---- reports / navigation files ---------------------------------------
    if reports:
        _write_text(res / "dashboard" / "dashboard.html", "<html>dashboard</html>\n")
        _write_text(res / "reports" / "summary_report.html", "<html>summary</html>\n")
        _write_text(
            res / "models" / "m1" / "report" / "model_report.html", "<html>m1 report</html>\n"
        )
        _write_text(
            res / "models" / "m1" / "de_comparison" / "de_comparison.html",
            "<html>m1 comparison</html>\n",
        )
        _write_text(res / "publication" / "methods.md", "# Methods\n")
        # stale disabled-step report must NOT be linked
        _write_text(res / "survival" / "survival.html", "<html>stale survival</html>\n")
        _write_text(res / "de_excel" / "de_excel.xlsx", "not really xlsx\n")
    return {"root": root, "results": res, "plan": plan, "models": models}


def _read_tsv(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


class OverviewTests(unittest.TestCase):
    def _generate(self, root, **kwargs):
        kwargs.setdefault("created", "2026-01-01T00:00:00Z")
        return ov_mod.generate_overview(Path(root), **kwargs)

    def test_biology_findings_and_descriptive_exclusion(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            manifest, payload = self._generate(fx["root"])
            findings = payload["findings"]
            by_key = {}
            for f in findings:
                by_key.setdefault((f["type"], f["subject_id"]), []).append(f)

            # robust shared hits: G1 concordant, G2 opposite
            g1 = by_key[("robust_hit", "G1")][0]
            self.assertEqual(g1["severity"], "notable")
            self.assertEqual(g1["models"], ["m1", "m2"])
            self.assertFalse(g1["evidence"]["opposite_direction"])
            self.assertEqual(g1["evidence"]["direction_concordance"], "concordant")
            m1_ev = g1["evidence"]["models"]["m1"]
            self.assertEqual(m1_ev["method_key"], "deseq2_apeglm")
            self.assertEqual(
                [m["method_key"] for m in m1_ev["methods"]],
                ["deseq2_apeglm", "deseq2_mle", "limma_voom"],
            )
            self.assertAlmostEqual(m1_ev["log2fc"], 2.0)
            g2 = by_key[("robust_hit", "G2")][0]
            self.assertEqual(g2["severity"], "warning")
            self.assertTrue(g2["evidence"]["opposite_direction"])
            self.assertEqual(g2["evidence"]["direction_concordance"], "opposite")

            # G3 significant only in one of two inferential models
            self.assertNotIn(("shared_hit", "G3"), by_key)
            self.assertNotIn(("robust_hit", "G3"), by_key)
            # G6 has NA padj: never significant/top
            self.assertNotIn(("shared_hit", "G6"), by_key)
            self.assertNotIn(("robust_hit", "G6"), by_key)
            self.assertFalse(
                any(f["subject_id"] == "G6" and f["type"] == "top_effect" for f in findings)
            )

            # top_effect per inferential model, deterministic rank
            top_m1 = sorted(
                [
                    f
                    for f in findings
                    if f["type"] == "top_effect" and f["evidence"]["model_slug"] == "m1"
                ],
                key=lambda f: f["evidence"]["rank"],
            )
            self.assertEqual([f["subject_id"] for f in top_m1], ["G1", "G2", "G3", "G7"])
            self.assertEqual(top_m1[0]["evidence"]["method_key"], "deseq2_apeglm")
            top_m2 = sorted(
                [
                    f
                    for f in findings
                    if f["type"] == "top_effect" and f["evidence"]["model_slug"] == "m2"
                ],
                key=lambda f: f["evidence"]["rank"],
            )
            self.assertEqual([f["subject_id"] for f in top_m2], ["G1", "G2"])

            # method disagreement
            dis = {
                (f["evidence"]["model_slug"], f["subject_id"]): f
                for f in findings
                if f["type"] == "method_disagreement"
            }
            self.assertIn(("m1", "G1"), dis)
            self.assertTrue(dis[("m1", "G1")]["evidence"]["sign_disagreement"])
            self.assertTrue(dis[("m1", "G1")]["evidence"]["threshold_disagreement"])
            self.assertEqual(dis[("m1", "G1")]["severity"], "warning")
            self.assertIn(("m1", "G3"), dis)
            self.assertTrue(dis[("m1", "G3")]["evidence"]["threshold_disagreement"])
            self.assertFalse(dis[("m1", "G3")]["evidence"]["sign_disagreement"])
            self.assertEqual(dis[("m1", "G3")]["severity"], "notable")
            self.assertIn(("m1", "G7"), dis)
            self.assertTrue(dis[("m1", "G7")]["evidence"]["both_significant_opposite_direction"])
            self.assertEqual(dis[("m1", "G7")]["severity"], "warning")

            # descriptive two-sample never yields significance/top findings
            for f in findings:
                if f["type"] in (
                    "shared_hit",
                    "robust_hit",
                    "top_effect",
                    "method_disagreement",
                    "family_candidate",
                ):
                    self.assertNotIn("m_desc", f.get("models") or [])
                if f["subject_type"] == "gene":
                    self.assertNotIn(f["subject_id"], ("G4", "G5"))

            # family candidates: FAM1 (3 sig) before FAM2 (1 sig), no FAM3
            fam_findings = [f for f in findings if f["type"] == "family_candidate"]
            fam_subj = [f["subject_id"] for f in fam_findings]
            self.assertIn("testdb:FAM1", fam_subj)
            self.assertIn("testdb:FAM2", fam_subj)
            self.assertIn("otherdb:FAM_OTHER", fam_subj)
            self.assertNotIn("testdb:FAM3", fam_subj)
            fam1 = [f for f in fam_findings if f["subject_id"] == "testdb:FAM1"][0]
            self.assertEqual(fam1["evidence"]["n_significant_genes"], 4)
            self.assertEqual(fam1["evidence"]["n_genes_total"], 4)
            self.assertIn("annotation", fam1["caveat"])
            self.assertIn("statistical", fam1["caveat"])
            self.assertEqual(fam_findings[0]["subject_id"], "testdb:FAM1")

            # findings.tsv / findings.json / manifest counters consistent
            header, tsv_rows = _read_tsv(fx["results"] / "overview" / "findings.tsv")
            self.assertEqual(header, ov_mod.FINDINGS_TSV_COLUMNS)
            self.assertEqual(len(tsv_rows), len(findings))
            g1_row = [
                r for r in tsv_rows if r["finding_type"] == "robust_hit" and r["subject_id"] == "G1"
            ][0]
            self.assertEqual(g1_row["models"], "m1;m2")
            self.assertEqual(json.loads(g1_row["evidence_json"])["gene_id"], "G1")
            self.assertEqual(g1_row["source_kind"], "gene_lookup")
            self.assertTrue(g1_row["source_file"].endswith("gene_lookup/gene_de.tsv"))
            fj = json.loads(
                (fx["results"] / "overview" / "findings.json").read_text(encoding="utf-8")
            )
            self.assertEqual(fj["summary"]["total"], len(findings))
            self.assertEqual(fj["summary"]["by_type"], manifest["findings"]["by_type"])
            self.assertEqual(fj["summary"]["by_severity"], manifest["findings"]["by_severity"])
            self.assertEqual(len(fj["findings"]), len(findings))

    def test_consensus_annotates_robust_hit_and_adds_disagreement(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td, with_consensus=True)
            manifest, payload = self._generate(fx["root"])
            self.assertEqual(manifest["consensus"]["status"], "ok")
            self.assertEqual(manifest["consensus"]["source_kind"], "gene_lookup")
            self.assertTrue(
                manifest["consensus"]["source_file"].endswith("gene_lookup/gene_consensus.tsv")
            )
            self.assertEqual(manifest["consensus"]["n_rows"], 6)
            self.assertTrue(
                any(
                    "estimator sensitivity" in c or "not independent validation" in c
                    for c in payload["caveats"]
                )
            )
            findings = payload["findings"]
            by_key = {}
            for f in findings:
                by_key.setdefault((f["type"], f["subject_id"]), []).append(f)
            g1 = by_key[("robust_hit", "G1")][0]
            self.assertTrue(g1["evidence"]["consensus_qualified"])
            self.assertIn("m1", g1["evidence"]["consensus_by_model"])
            self.assertEqual(
                g1["evidence"]["consensus_by_model"]["m1"]["consensus_status"],
                "robust_consensus",
            )
            self.assertEqual(
                g1["caveat"].count("estimator sensitivity") >= 1
                or "not independent validation" in g1["caveat"],
                True,
            )
            g2 = by_key[("robust_hit", "G2")][0]
            self.assertFalse(g2["evidence"]["consensus_qualified"])
            self.assertIn("m1", g2["evidence"]["consensus_mismatch_models"])
            # model-level consensus disagreement yields method_disagreement once,
            # deduplicated against existing per-pair disagreement rows
            dis_findings = [
                f
                for f in findings
                if f["type"] == "method_disagreement" and f["evidence"].get("model_slug") == "m1"
            ]
            consensus_dis = [f for f in dis_findings if f["evidence"].get("source") == "consensus"]
            self.assertEqual(len(consensus_dis), 1)
            g2dis = consensus_dis[0]
            self.assertEqual(g2dis["subject_id"], "G2")
            self.assertEqual(g2dis["evidence"]["consensus_status"], "direction_conflict")
            self.assertEqual(g2dis["severity"], "warning")
            self.assertTrue(g2dis["source_file"].endswith("gene_consensus.tsv"))
            self.assertTrue(g2dis["deep_link"])
            # G3 and G7 already have per-pair findings -> no duplicate consensus rows
            for gid in ("G1", "G3", "G7"):
                hits = [f for f in dis_findings if f["subject_id"] == gid]
                self.assertEqual(len(hits), 1, gid)
                self.assertNotEqual(hits[0]["evidence"].get("source"), "consensus")
            # consensus is carried into overview JSON and model metadata
            self.assertEqual(payload["consensus"]["status"], "ok")
            models = {m["slug"]: m for m in payload["models"]}
            self.assertEqual(models["m1"]["consensus_status"], "ok")
            self.assertEqual(models["m1"]["consensus_min_methods"], 2)

    def test_qc_design_comparability_annotation_and_skips(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            manifest, payload = self._generate(fx["root"])
            findings = payload["findings"]
            self.assertEqual(manifest["status"], "ok")

            qc = [f for f in findings if f["type"] == "qc_warning"]
            by_subj = {f["subject_id"]: f for f in qc}
            self.assertEqual(by_subj["S1"]["severity"], "warning")
            self.assertEqual(by_subj["S1"]["subject_type"], "sample")
            self.assertIn("low_library_size", by_subj["S1"]["evidence"]["warning_code"])
            self.assertEqual(by_subj["s1"]["severity"], "info")

            design = [f for f in findings if f["type"] == "design_warning"]
            d_by = {f["subject_id"]: f for f in design}
            self.assertEqual(d_by["m1"]["severity"], "warning")
            self.assertEqual(d_by["m1"]["models"], ["m1"])
            self.assertEqual(d_by["m1"]["subject_type"], "step")
            self.assertEqual(d_by["Condition~Batch"]["severity"], "error")
            self.assertIn("confounding", d_by["Condition~Batch"]["evidence"]["category"])
            self.assertIn("action", d_by["Condition~Batch"]["evidence"])

            comp = [f for f in findings if f["type"] == "comparability_issue"]
            self.assertTrue(
                any(
                    f["subject_id"] == "m1;m2"
                    and f["subject_type"] == "pair"
                    and f["severity"] == "warning"
                    for f in comp
                )
            )
            self.assertTrue(
                any(
                    f["severity"] == "info"
                    and "descriptive_models_separated" == f["evidence"].get("warning_code")
                    for f in comp
                )
            )
            pair_rows = [f for f in comp if f["evidence"].get("kind") == "pairwise_overlap"]
            self.assertEqual(len(pair_rows), 1)
            self.assertEqual(pair_rows[0]["evidence"]["comparability_status"], "incomparable")
            self.assertEqual(pair_rows[0]["models"], ["m1", "m2"])

            gaps = [f for f in findings if f["type"] == "annotation_gap"]
            gaps_by = {
                (
                    f["evidence"].get("collection")
                    or f["evidence"].get("source")
                    or f["subject_id"]
                ): f
                for f in gaps
            }
            self.assertIn("kegg", gaps_by)
            self.assertEqual(gaps_by["kegg"]["severity"], "warning")
            self.assertIn("reactome", gaps_by)
            self.assertEqual(gaps_by["reactome"]["severity"], "notable")
            self.assertIn("go_bp", gaps_by)  # manifest unavailable_sources
            self.assertTrue(
                any(
                    f["subject_id"] == "annotation:symbol" and f["severity"] == "notable"
                    for f in gaps
                )
            )

            missing = [f for f in findings if f["type"] == "missing_or_skipped_source"]
            step_ids = {f["subject_id"] for f in missing if f["subject_type"] == "step"}
            self.assertEqual(step_ids, {"de_excel", "survival", "wgcna"})
            for f in missing:
                if f["subject_type"] == "step":
                    self.assertEqual(f["severity"], "info")
                    self.assertTrue(f["evidence"]["skip_code"])
            # disabled steps didn't produce missing source type duplicates
            self.assertFalse(
                any(
                    f["subject_type"] == "source" and f["subject_id"] in ("qc", "cross_model")
                    for f in missing
                )
            )

            # all findings have required keys and valid severity/subject types
            for f in findings:
                for key in (
                    "finding_id",
                    "type",
                    "severity",
                    "subject_type",
                    "subject_id",
                    "label",
                    "models",
                    "evidence",
                    "caveat",
                    "source",
                    "deep_link",
                ):
                    self.assertIn(key, f)
                self.assertIn(f["severity"], ("info", "notable", "warning", "error"))
                self.assertIn(
                    f["subject_type"], ("gene", "family", "sample", "step", "pair", "source")
                )
                self.assertRegex(f["finding_id"], r"^[0-9a-f]{16}$")

    def test_family_summary_multimembership_sources_and_anchor(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            manifest, payload = self._generate(fx["root"])
            header, rows = _read_tsv(fx["results"] / "overview" / "family_summary.tsv")
            self.assertEqual(header, ov_mod.FAMILY_SUMMARY_COLUMNS)
            by_fid = {r["family_id"]: r for r in rows}
            fam1 = by_fid["FAM1"]
            self.assertEqual(fam1["family_source"], "testdb")
            self.assertEqual(fam1["n_genes_total"], "4")
            self.assertEqual(fam1["n_genes_measured"], "4")
            self.assertEqual(fam1["n_genes_with_de"], "4")
            self.assertEqual(fam1["n_significant_genes"], "4")
            self.assertEqual(fam1["n_models_with_significant"], "2")
            self.assertEqual(fam1["models_significant"], "m1:4;m2:2")
            self.assertTrue(fam1["top_genes"].startswith("G1|PTEN;G2|TP53;G3|KRAS;G7|"))
            fam2 = by_fid["FAM2"]
            self.assertEqual(fam2["n_genes_total"], "2")
            self.assertEqual(fam2["n_significant_genes"], "1")
            self.assertEqual(fam2["models_significant"], "m1:1;m2:1")
            self.assertEqual(fam2["top_genes"], "G1|PTEN")
            fam3 = by_fid["FAM3"]
            self.assertEqual(fam3["n_genes_total"], "2")
            self.assertEqual(fam3["n_genes_measured"], "2")
            self.assertEqual(fam3["n_genes_with_de"], "1")
            self.assertEqual(fam3["n_significant_genes"], "0")
            self.assertEqual(fam3["models_significant"], "")
            self.assertEqual(fam3["top_genes"], "")
            self.assertIn("FAM_OTHER", by_fid)

            families = payload["families"]
            self.assertEqual(families["status"], "ok")
            self.assertEqual(families["default_source"], "testdb")
            sources = [s["source"] for s in families["available_sources"]]
            self.assertEqual(sources, ["testdb", "otherdb"])
            self.assertEqual(
                {s["source"]: s["n_families_embedded"] for s in families["available_sources"]},
                {"testdb": 3, "otherdb": 1},
            )
            self.assertEqual(len(families["items"]), 4)
            items = {(i["family_source"], i["family_id"]): i for i in families["items"]}
            self.assertIn(("otherdb", "FAM_OTHER"), items)
            # multi-membership: G1 in FAM1 and FAM2
            fam1_item = items[("testdb", "FAM1")]
            fam2_item = items[("testdb", "FAM2")]
            self.assertIn("G1", [m["gene_id"] for m in fam1_item["members"]])
            self.assertIn("G1", [m["gene_id"] for m in fam2_item["members"]])
            for src, fid, item in (
                ("testdb", "FAM1", fam1_item),
                ("testdb", "FAM2", fam2_item),
                ("otherdb", "FAM_OTHER", items[("otherdb", "FAM_OTHER")]),
            ):
                expected_anchor = hashlib.sha1(f"{src}\x1f{fid}".encode("utf-8")).hexdigest()[:12]
                self.assertEqual(item["anchor"], expected_anchor)
                self.assertEqual(ov_mod.family_anchor(src, fid), expected_anchor)
            # member details
            m_g1 = [m for m in fam1_item["members"] if m["gene_id"] == "G1"][0]
            self.assertTrue(m_g1["in_universe"])
            self.assertTrue(m_g1["has_de"])
            self.assertEqual(m_g1["significant_models"], ["m1", "m2"])
            self.assertEqual(m_g1["per_model"]["m1"]["method_key"], "deseq2_apeglm")
            self.assertTrue(m_g1["per_model"]["m1"]["significant"])
            m_g4 = [m for m in fam2_item["members"] if m["gene_id"] == "G4"][0]
            self.assertEqual(m_g4["per_model"], {})
            self.assertTrue(m_g4["in_universe"])
            self.assertTrue(m_g4["has_de"])
            fam3_item = items[("testdb", "FAM3")]
            m_g8 = [m for m in fam3_item["members"] if m["gene_id"] == "G8"][0]
            self.assertTrue(m_g8["in_universe"])
            self.assertFalse(m_g8["has_de"])

            html = (fx["results"] / "index.html").read_text(encoding="utf-8")
            for item in families["items"]:
                self.assertIn(f'id="family-{item["anchor"]}"', html)
            self.assertIn("family-source-select", html)
            self.assertIn("gene_lookup/gene_lookup.html", html)

    def test_family_index_optional_and_validated(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            fam_dir = fx["results"] / "gene_families"
            manifest_path = fam_dir / "gene_families.manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["files"] = [f for f in manifest["files"] if f != "family_index.tsv"]
            manifest["file_sizes"].pop("family_index.tsv", None)
            manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
            (fam_dir / "family_index.tsv").unlink()
            _, p1 = self._generate(fx["root"])
            self.assertEqual(p1["families"]["status"], "ok")
            self.assertFalse(p1["families"]["index_used"])
            _, rows1 = _read_tsv(fx["results"] / "overview" / "family_summary.tsv")
            by1 = {r["family_id"]: r for r in rows1}
            self.assertEqual(by1["FAM1"]["n_genes_total"], "4")
            # declared index with mismatched n_genes is validated and warns
            idx_txt = (
                "\n".join(
                    [
                        "\t".join(
                            [
                                "family_source",
                                "family_id",
                                "family_name",
                                "family_source_version",
                                "n_genes",
                            ]
                        ),
                        "\t".join(["testdb", "FAM1", "Family One", "2026.1", "99"]),
                    ]
                )
                + "\n"
            )
            _write_text(fam_dir / "family_index.tsv", idx_txt)
            manifest["files"] = ["gene_families.tsv", "family_index.tsv"]
            manifest["file_sizes"]["family_index.tsv"] = (
                (fam_dir / "family_index.tsv").stat().st_size
            )
            manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
            m2, p2 = self._generate(fx["root"])
            self.assertTrue(any(w["code"] == "family_index_size_mismatch" for w in m2["warnings"]))
            self.assertEqual(p2["families"]["status"], "ok")
            self.assertTrue(p2["families"]["index_used"])

    def test_truncation_caps_and_invalid_options(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            opts = {
                "max_gene_findings": 2,
                "max_family_findings": 1,
                "max_qc_findings": 2,
                "max_families_embedded": 1,
                "max_family_members_embedded": 2,
            }
            manifest, payload = self._generate(fx["root"], options=opts)
            for k, v in opts.items():
                self.assertEqual(manifest["limits"][k], v)
                self.assertEqual(payload["limits"][k], v)
            trunc = manifest["truncation"]
            self.assertTrue(trunc["any_truncated"])
            self.assertTrue(trunc["top_effect"]["truncated"])
            self.assertEqual(trunc["top_effect"]["cap_per_model"], 2)
            self.assertEqual(trunc["top_effect"]["total"], 6)
            self.assertEqual(trunc["top_effect"]["shown"], 4)
            self.assertEqual(trunc["top_effect"]["omitted"], 2)
            self.assertEqual(trunc["top_effect"]["per_model"]["m1"]["shown"], 2)
            self.assertTrue(trunc["top_effect"]["per_model"]["m1"]["truncated"])
            self.assertFalse(trunc["top_effect"]["per_model"]["m2"]["truncated"])
            self.assertEqual(trunc["method_disagreement"]["cap"], 2)
            self.assertEqual(trunc["method_disagreement"]["total"], 3)
            self.assertEqual(trunc["method_disagreement"]["shown"], 2)
            self.assertTrue(trunc["method_disagreement"]["truncated"])
            self.assertEqual(trunc["family_candidates"]["cap"], 1)
            self.assertEqual(trunc["family_candidates"]["total"], 3)
            self.assertEqual(trunc["family_candidates"]["shown"], 1)
            self.assertTrue(trunc["family_candidates"]["truncated"])
            self.assertEqual(trunc["qc_warnings"]["cap"], 2)
            self.assertEqual(trunc["qc_warnings"]["total"], 4)
            self.assertEqual(trunc["qc_warnings"]["shown"], 2)
            self.assertTrue(trunc["qc_warnings"]["truncated"])
            self.assertTrue(trunc["comparability_issues"]["truncated"])
            self.assertTrue(trunc["annotation_gaps"]["truncated"])
            self.assertEqual(trunc["families_embedded"]["cap"], 1)
            self.assertEqual(trunc["families_embedded"]["total"], 4)
            self.assertEqual(trunc["families_embedded"]["shown"], 1)
            self.assertEqual(trunc["families_embedded"]["omitted"], 3)
            self.assertTrue(trunc["families_embedded"]["truncated"])
            self.assertEqual(trunc["family_members_embedded"]["cap"], 2)
            self.assertEqual(trunc["family_members_embedded"]["total"], 9)
            self.assertEqual(trunc["family_members_embedded"]["shown"], 2)
            self.assertTrue(trunc["family_members_embedded"]["truncated"])

            findings = payload["findings"]
            counts = manifest["findings"]["by_type"]
            self.assertEqual(counts.get("top_effect"), 4)
            self.assertEqual(counts.get("method_disagreement"), 2)
            self.assertEqual(counts.get("family_candidate"), 1)
            self.assertEqual(counts.get("qc_warning", 0) + counts.get("design_warning", 0), 2)
            self.assertEqual(counts.get("truncation_note", 0), 8)
            notes = [f for f in findings if f["type"] == "truncation_note"]
            cats = {f["evidence"]["category"] for f in notes}
            self.assertIn("top_effect", cats)
            self.assertIn("method_disagreement", cats)
            self.assertIn("family_candidates", cats)
            self.assertIn("qc_warnings", cats)
            self.assertIn("comparability_issues", cats)
            self.assertIn("annotation_gaps", cats)
            self.assertIn("families_embedded", cats)
            self.assertIn("family_members_embedded", cats)

            families = payload["families"]
            self.assertEqual(len(families["items"]), 1)
            self.assertEqual(families["families_embedded"], 1)
            self.assertEqual(families["families_omitted"], 3)
            item = families["items"][0]
            self.assertEqual(item["family_id"], "FAM1")
            self.assertEqual(item["members_total"], 4)
            self.assertEqual(item["members_embedded"], 2)
            self.assertTrue(item["members_truncated"])
            self.assertEqual([m["gene_id"] for m in item["members"]], ["G1", "G2"])
            # TSV still contains all families
            _, fam_rows = _read_tsv(fx["results"] / "overview" / "family_summary.tsv")
            self.assertEqual(len(fam_rows), 4)

            # invalid options -> defaults + explicit warnings
            bad = {
                "padj_threshold": -1,
                "lfc_threshold": "bad",
                "min_models": 0,
                "max_gene_findings": True,
                "max_family_findings": 1.5,
                "max_qc_findings": -3,
                "unknown_option": 7,
            }
            manifest2, payload2 = self._generate(fx["root"], options=bad)
            self.assertEqual(payload2["options"], ov_mod.DEFAULT_OVERVIEW_OPTIONS)
            invalid = [w for w in manifest2["warnings"] if w["code"] == "invalid_overview_option"]
            self.assertEqual(len(invalid), 6)
            self.assertTrue(
                any(w["code"] == "unknown_overview_option" for w in manifest2["warnings"])
            )
            targets = {w["target"] for w in invalid}
            self.assertIn("overview.padj_threshold", targets)
            self.assertIn("overview.min_models", targets)

    def test_stable_ids_determinism_and_manifest(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            manifest1, payload1 = self._generate(fx["root"])
            out = fx["results"] / "overview"
            html_path = fx["results"] / "index.html"
            snap = {
                p.name: p.read_bytes()
                for p in (
                    out / "findings.tsv",
                    out / "findings.json",
                    out / "overview_data.json",
                    out / "family_summary.tsv",
                    html_path,
                )
            }
            manifest2, payload2 = self._generate(fx["root"])
            for p in (
                out / "findings.tsv",
                out / "findings.json",
                out / "overview_data.json",
                out / "family_summary.tsv",
                html_path,
            ):
                self.assertEqual(p.read_bytes(), snap[p.name], p.name)
            self.assertEqual(manifest1, manifest2)

            # manifest contract
            self.assertEqual(manifest1["step"], "overview")
            self.assertEqual(manifest1["schema_version"], 1)
            self.assertEqual(manifest1["status"], "ok")
            self.assertEqual(manifest1["created"], "2026-01-01T00:00:00Z")
            self.assertEqual(manifest1["organism"], "hsa")
            self.assertIn("total", manifest1["findings"])
            self.assertIn("by_type", manifest1["findings"])
            self.assertIn("by_severity", manifest1["findings"])
            self.assertEqual(manifest1["findings"]["total"], len(payload1["findings"]))
            self.assertEqual(manifest1["families"]["status"], "ok")
            self.assertEqual(manifest1["source_files"], manifest1["sources"])
            self.assertTrue(manifest1["source_files"])
            self.assertIsInstance(manifest1["warnings"], list)
            self.assertIn("overview_data.json", manifest1["files"])
            self.assertIn("findings.tsv", manifest1["files"])
            self.assertIn("findings.json", manifest1["files"])
            self.assertIn("family_summary.tsv", manifest1["files"])
            self.assertIn("../index.html", manifest1["files"])
            for rel in manifest1["files"]:
                fp = (out / rel).resolve()
                self.assertTrue(fp.is_file(), rel)
                self.assertEqual(fp.stat().st_size, manifest1["file_sizes"][rel], rel)
            self.assertTrue((out / "overview.manifest.json").is_file())
            self.assertTrue(html_path.is_file())
            inputs = manifest1["inputs_read"]
            self.assertIn("results/analysis_plan.json", inputs)
            self.assertIn("results/gene_lookup/gene_lookup.manifest.json", inputs)
            self.assertIn("results/gene_lookup/gene_de.tsv", inputs)
            self.assertIn("results/gene_families/gene_families.manifest.json", inputs)
            self.assertIn("results/qc/warning_summary.tsv", inputs)
            self.assertIn("results/cross_model/warnings.tsv", inputs)
            for key in (
                "padj_threshold",
                "lfc_threshold",
                "min_models",
                "max_gene_findings",
                "max_family_findings",
                "max_qc_findings",
                "max_families_embedded",
                "max_family_members_embedded",
            ):
                self.assertIn(key, manifest1["limits"])
            self.assertIn("truncation", manifest1)
            data = json.loads((out / "overview_data.json").read_text(encoding="utf-8"))
            for key in (
                "overview",
                "findings",
                "families",
                "models",
                "links",
                "limits",
                "truncation",
            ):
                self.assertIn(key, data)
            self.assertEqual(data["findings"], payload1["findings"])
            # unique, stable ids; anchors stable
            ids = [f["finding_id"] for f in payload1["findings"]]
            self.assertEqual(len(ids), len(set(ids)))
            for f in payload1["findings"]:
                self.assertRegex(f["finding_id"], r"^[0-9a-f]{16}$")

        # row ordering independence: reversed gene_de.tsv produces same finding ids
        with tempfile.TemporaryDirectory() as td1, tempfile.TemporaryDirectory() as td2:
            fx1 = make_fixture(td1, reverse_gene_de=False)
            fx2 = make_fixture(td2, reverse_gene_de=True)
            _, p1 = self._generate(fx1["root"])
            _, p2 = self._generate(fx2["root"])
            self.assertEqual(
                sorted(f["finding_id"] for f in p1["findings"]),
                sorted(f["finding_id"] for f in p2["findings"]),
            )
            self.assertEqual(p1["findings_summary"], p2["findings_summary"])

    def test_html_self_contained_and_escaped(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            manifest, payload = self._generate(fx["root"])
            html = (fx["results"] / "index.html").read_text(encoding="utf-8")
            self.assertNotRegex(html, r"<script[^>]+\bsrc\s*=")
            self.assertNotRegex(html, r"<link[^>]+\bhref\s*=")
            self.assertNotRegex(html, r"(?:src|href)\s*=\s*[\"']\s*https?://")
            self.assertNotIn("http://", html)
            self.assertNotIn("https://", html)
            self.assertIn("<noscript>", html)
            self.assertIn("static-findings", html)
            self.assertIn("<table", html)
            for sec in ("overview", "findings", "families", "models", "reports", "quality"):
                self.assertIn(f'id="{sec}"', html)
            # family anchors inside static noscript table and JS data
            for item in payload["families"]["items"]:
                self.assertIn(f'id="family-{item["anchor"]}"', html)
            # links in HTML are relative and only existing files
            hrefs = re.findall(r'href="([^"]+)"', html)
            self.assertIn("gene_lookup/gene_lookup.html", hrefs)
            self.assertTrue(any(h.startswith("gene_lookup/gene_lookup.html") for h in hrefs))
            self.assertFalse(any(h.startswith(("http:", "https:")) for h in hrefs))
            # malicious data cannot inject raw script tags
            self.assertNotIn("<script>alert(1)</script>", html)
            self.assertIn("&lt;script&gt;alert(1)&lt;/script&gt;", html)
            # only the data JSON script and the inline app script remain
            self.assertEqual(html.count("<script"), 2)
            # embedded JSON is valid and preserves original data
            m = re.search(
                r'<script type="application/json" id="overview-data">(.*?)</script>',
                html,
                re.S,
            )
            self.assertIsNotNone(m)
            data = json.loads(m.group(1))
            fam2 = [f for f in data["families"]["items"] if f["family_id"] == "FAM2"][0]
            self.assertIn("<script>alert(1)</script>", fam2["family_name"])
            qc = [
                f for f in data["findings"] if f["type"] == "qc_warning" and f["subject_id"] == "S1"
            ][0]
            self.assertIn("<script>alert(1)</script>", qc["label"])
            # link contract: gene_lookup query and family anchor script
            self.assertIn("?gene=", html)
            self.assertIn("family-source-select", html)
            self.assertIn("findings-export-tsv", html)

    def test_gene_and_family_deep_links_use_filtered_gene_lookup(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            manifest, payload = self._generate(fx["root"])
            html = (fx["results"] / "index.html").read_text(encoding="utf-8")
            gene_findings = [
                f for f in payload["findings"]
                if f["subject_type"] == "gene" and f.get("deep_link")
            ]
            self.assertTrue(gene_findings)
            model_specific = [
                f for f in gene_findings
                if len(f.get("models") or []) == 1
            ]
            self.assertTrue(model_specific)
            for f in model_specific:
                self.assertIn("gene_lookup/gene_lookup.html?gene=", f["deep_link"])
                self.assertIn("&model=" + f["models"][0], f["deep_link"])
            top = [f for f in gene_findings if f["type"] == "top_effect"]
            self.assertTrue(top)
            for f in top:
                self.assertIn("&model=", f["deep_link"])
            # model filter links from findings are present in static/JSON HTML
            self.assertIn("&model=", html)
            # family browser adds a filtered gene_lookup link and keeps anchors
            self.assertIn("familyLookupLink", html)
            self.assertIn("family_source:", html)
            self.assertIn("?query=", html)
            self.assertIn("Open these family genes in gene lookup", html)
            for item in payload["families"]["items"]:
                self.assertIn(f'id="family-{item["anchor"]}"', html)
            self.assertIn("#family-", html)

    def test_missing_manifests_and_family_unavailable(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(
                td,
                with_gene_lookup_manifest=False,
                with_families_manifest=False,
                with_qc_manifest=False,
                with_cross_manifest=False,
                with_ann_manifest=False,
            )
            manifest, payload = self._generate(fx["root"])
            self.assertIn(manifest["status"], ("partial", "empty"))
            self.assertEqual(manifest["status"], "partial")
            self.assertEqual(payload["families"]["status"], "unavailable")
            self.assertEqual(payload["families"]["items"], [])
            self.assertEqual(payload["gene_lookup"]["status"], "unavailable")
            self.assertFalse(payload["gene_lookup"]["fallback"]["used"])
            findings = payload["findings"]
            self.assertTrue(
                any(
                    f["type"] == "family_source_unavailable" and f["subject_id"] == "gene_families"
                    for f in findings
                )
            )
            missing_sources = {
                f["subject_id"]
                for f in findings
                if f["type"] == "missing_or_skipped_source" and f["subject_type"] == "source"
            }
            self.assertTrue(
                {
                    "gene_lookup",
                    "gene_families",
                    "qc",
                    "cross_model",
                    "annotation_coverage",
                }.issubset(missing_sources)
            )
            self.assertFalse(
                any(
                    f["type"]
                    in (
                        "shared_hit",
                        "robust_hit",
                        "top_effect",
                        "method_disagreement",
                        "family_candidate",
                    )
                    for f in findings
                )
            )
            html = (fx["results"] / "index.html").read_text(encoding="utf-8")
            self.assertIn("Gene families unavailable", html)

    def test_analysis_plan_missing_explicit_status(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            (fx["results"] / "analysis_plan.json").unlink()
            manifest, payload = self._generate(fx["root"])
            self.assertEqual(payload["plan"]["status"], "unavailable")
            self.assertEqual(manifest["plan"]["status"], "unavailable")
            self.assertIn("analysis_plan.json", payload["plan"]["status_detail"])
            self.assertEqual(manifest["status"], "partial")
            self.assertTrue(
                any(
                    f["type"] == "missing_or_skipped_source" and f["subject_id"] == "analysis_plan"
                    for f in payload["findings"]
                )
            )
            self.assertIn("analysis_plan.json", manifest["status_detail"])
            html = (fx["results"] / "index.html").read_text(encoding="utf-8")
            self.assertIn("<noscript>", html)
            self.assertTrue((fx["results"] / "index.html").is_file())

    def test_gene_lookup_disabled_uses_cross_model_fallback(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td, gene_lookup_step_enabled=False)
            manifest, payload = self._generate(fx["root"])
            gl = payload["gene_lookup"]
            self.assertEqual(gl["status"], "not_available")
            self.assertTrue(gl["fallback"]["used"])
            self.assertTrue(
                gl["fallback"]["source"].endswith("results/cross_model/significant_genes.tsv")
            )
            self.assertTrue(
                any(w["code"] == "gene_lookup_fallback_cross_model" for w in manifest["warnings"])
            )
            findings = payload["findings"]
            g1 = [f for f in findings if f["type"] == "robust_hit" and f["subject_id"] == "G1"]
            self.assertEqual(len(g1), 1)
            g2 = [f for f in findings if f["type"] == "robust_hit" and f["subject_id"] == "G2"]
            self.assertEqual(len(g2), 1)
            self.assertTrue(g2[0]["evidence"]["opposite_direction"])
            self.assertFalse(any(f["type"] == "method_disagreement" for f in findings))
            self.assertTrue(
                any(
                    f["type"] == "missing_or_skipped_source"
                    and f["subject_id"] == "gene_lookup"
                    and f["subject_type"] == "step"
                    for f in findings
                )
            )
            self.assertTrue(
                any(
                    f["type"] == "robust_hit" and f["source_kind"] == "cross_model"
                    for f in findings
                )
            )

    def test_model_unavailable_and_changed_declared_file(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td, include_missing_model=True)
            manifest, payload = self._generate(fx["root"])
            model_findings = [f for f in payload["findings"] if f["type"] == "model_unavailable"]
            self.assertEqual([f["subject_id"] for f in model_findings], ["m_missing"])
            self.assertEqual(model_findings[0]["evidence"]["manifest_status"], "missing")
            self.assertIn(manifest["status"], ("partial",))
            # changed declared file -> explicit status/warning, no crash
            tsv = fx["results"] / "gene_families" / "gene_families.tsv"
            tsv.write_text(tsv.read_text(encoding="utf-8") + "\n", encoding="utf-8")
            manifest2, payload2 = self._generate(fx["root"])
            self.assertEqual(payload2["families"]["status"], "error")
            self.assertTrue(
                any(w["code"] == "declared_file_changed" for w in manifest2["warnings"])
            )
            self.assertTrue(
                any(
                    f["type"] == "family_source_unavailable" and f["subject_id"] == "gene_families"
                    for f in payload2["findings"]
                )
            )
            self.assertEqual(payload2["families"]["items"], [])

    def test_cli_config_b64(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            cfg = {"results_dir": "results", "overview": {"max_gene_findings": 1}}
            b64 = base64.b64encode(json.dumps(cfg).encode("utf-8")).decode("ascii")
            rc = ov_mod.main(
                [
                    "--root",
                    str(fx["root"]),
                    "--config-b64",
                    b64,
                    "--created",
                    "2026-01-01T00:00:00Z",
                ]
            )
            self.assertEqual(rc, 0)
            manifest = json.loads(
                (fx["results"] / "overview" / "overview.manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(manifest["step"], "overview")
            self.assertEqual(manifest["options"]["max_gene_findings"], 1)
            self.assertEqual(manifest["created"], "2026-01-01T00:00:00Z")
            self.assertTrue((fx["results"] / "index.html").is_file())
            top = [
                f
                for f in json.loads(
                    (fx["results"] / "overview" / "overview_data.json").read_text(encoding="utf-8")
                )["findings"]
                if f["type"] == "top_effect"
            ]
            self.assertTrue(all(f["evidence"]["rank"] <= 1 for f in top))

    def test_real_gene_families_generator_contract_with_overview_and_gene_lookup(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            root = Path(td)
            # Annotation cache matching the fixture genes, then real generator output.
            ann_dir = root / "resources" / "annotation_cache" / "hsa"
            ann_dir.mkdir(parents=True, exist_ok=True)
            ann_lines = ["gene_id\tsymbol\tentrez"]
            for gid, sym in (
                ("G1", "PTEN"),
                ("G2", "TP53"),
                ("G3", "KRAS"),
                ("G4", "DESC1"),
                ("G5", "GENE5"),
                ("G6", "NOPADJ"),
                ("G7", "GENE7"),
                ("G8", "GENE8"),
            ):
                ann_lines.append(f"{gid}\t{sym}\t")
            (ann_dir / "annotation.tsv").write_text("\n".join(ann_lines) + "\n", encoding="utf-8")
            (root / "families.tsv").write_text(
                "family_id\tfamily_name\tgene_id\n"
                "REAL_FAM\tReal generated family\tG1\n"
                "REAL_FAM\tReal generated family\tG2\n"
                "REAL_FAM\tReal generated family\tG3\n",
                encoding="utf-8",
                newline="\n",
            )
            gf_manifest, gf_payload = gf_mod.generate_gene_families(
                root,
                results_dir="results",
                organism=fx["plan"]["organism"],
                config={
                    "gene_families": {
                        "sources": ["custom_table"],
                        "custom_table": "families.tsv",
                    }
                },
                created="2026-01-01T00:00:00Z",
            )
            self.assertEqual(gf_manifest["status"], "ok")
            self.assertEqual(gf_payload["manifest"]["default_source"], "custom_table")
            manifest, payload = self._generate(root)
            self.assertEqual(manifest["families"]["status"], "ok")
            self.assertGreaterEqual(payload["families"]["n_families_total"], 1)
            items = {it["family_id"]: it for it in payload["families"]["items"]}
            self.assertIn("REAL_FAM", items)
            real_anchor = gl_mod._family_anchor("custom_table", "REAL_FAM")
            real_hash = real_anchor.removeprefix("family-")
            self.assertEqual(items["REAL_FAM"]["anchor"], real_hash)
            self.assertEqual(items["REAL_FAM"]["family_source"], "custom_table")
            # Every generated membership gene is present in the family item.
            members = {m["gene_id"] for m in items["REAL_FAM"]["members"]}
            self.assertTrue({"G1", "G2", "G3"}.issubset(members))
            # gene_lookup can consume the same generator output and yields the
            # identical anchor used by overview and gene-card links.
            genes = {g: {"gene_id": g, "symbol": None, "families": []} for g in members}
            warnings = []
            fam_info = gl_mod.load_gene_families(root, root / "results", genes, warnings)
            self.assertTrue(fam_info["status"].startswith("ok"), fam_info)
            anchors = {
                rec["anchor"]
                for recs in fam_info["entries"].values()
                for rec in recs
                if rec["family_id"] == "REAL_FAM"
            }
            self.assertEqual(anchors, {real_anchor})


if __name__ == "__main__":
    unittest.main()
