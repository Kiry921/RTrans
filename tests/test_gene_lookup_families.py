import base64
import gzip
import hashlib
import json
import re
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import gene_lookup as gl  # noqa: E402

ANNOTATION_CODE = "hsa"
FAMILY_DATA_HEADER = [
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
ANN_HEADER = [
    "gene_id",
    "symbol",
    "description",
    "biotype",
    "entrez",
    "uniprot",
    "aliases",
]
ANN_ROWS = [
    [
        "ENSG00000171862",
        "PTEN",
        "phosphatase and tensin homolog",
        "protein_coding",
        "5728",
        "P60484",
        "MMAC1|TEP1",
    ],
    ["ENSG00000157764", "BRAF", "B-Raf proto-oncogene", "protein_coding", "673", "P15056", "BRAF1"],
    ["ENSG00000141510", "TP53", "tumor protein p53", "protein_coding", "7157", "P04637", "P53"],
]
MODELS = [{"name": "Model 1", "slug": "m1"}]
DESCRIPTIVE_MODELS = MODELS + [{"name": "Descriptive 2", "slug": "m_desc"}]
ORGANISM = {
    "profile_key": "human",
    "code": ANNOTATION_CODE,
    "name": "Homo sapiens",
    "kingdom": "animal",
    "taxid": 9606,
    "legacy": True,
    "ensembl": {"source": "ensembl", "dir": "homo_sapiens"},
}


def _write_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path


def _tsv_text(header, rows):
    lines = ["\t".join(str(c) for c in header)]
    for row in rows:
        lines.append("\t".join("" if v is None else str(v) for v in row))
    return "\n".join(lines) + "\n"


def _write_json(path, payload):
    return _write_text(path, json.dumps(payload, indent=2) + "\n")


def _anchor(family_source, family_id):
    raw = f"{family_source}\x1f{family_id}".encode("utf-8")
    return "family-" + hashlib.sha1(raw).hexdigest()[:12]


def _make_fixture(root, *, descriptive=False):
    root = Path(root)
    results = root / "results"
    cache = root / "resources" / "annotation_cache" / ANNOTATION_CODE
    _write_text(cache / "annotation.tsv", _tsv_text(ANN_HEADER, ANN_ROWS))

    de_dir = results / "models" / "m1" / "modern"
    de_content = _tsv_text(
        ["gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "symbol"],
        [
            ["ENSG00000171862", "100", "1.2", "0.2", "5", "0.001", "0.01", "PTEN"],
            ["ENSG00000157764", "80", "-2.0", "0.3", "-6", "0.0001", "0.001", "BRAF"],
            ["ENSG00000141510", "60", "-1.5", "0.25", "-4", "0.001", "NA", "TP53"],
            ["NOVEL_GENE_1", "10", "3.0", "0.5", "6", "0.00001", "0.0001", "NOVEL"],
        ],
    )
    _write_text(de_dir / "de_deseq2_apeglm.tsv", de_content)
    _write_json(
        de_dir / "modern_de.manifest.json",
        {
            "step": "modern_de",
            "model": "Model 1",
            "slug": "m1",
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
            "contrast": {"factor": "Condition", "numerator": "treat", "denominator": "ctrl"},
            "files": ["de_deseq2_apeglm.tsv"],
            "file_sizes": {
                "de_deseq2_apeglm.tsv": len(de_content.encode("utf-8")),
            },
            "status": "ok",
        },
    )

    models = list(MODELS)
    if descriptive:
        desc_dir = results / "models" / "m_desc" / "modern"
        desc_content = _tsv_text(
            ["gene_id", "baseMean", "log2FoldChange", "symbol"],
            [
                ["ENSG00000171862", "20", "-1.5", "PTEN"],
                ["NOVEL_GENE_1", "2", "2.0", "NOVEL"],
            ],
        )
        _write_text(desc_dir / "de_log2fc_only.tsv", desc_content)
        _write_json(
            desc_dir / "modern_de.manifest.json",
            {
                "step": "modern_de",
                "model": "Descriptive 2",
                "slug": "m_desc",
                "organism": ANNOTATION_CODE,
                "method": "two_sample_log2fc_only",
                "two_sample_groups": {"numerator": "treat", "denominator": "ctrl"},
                "files": ["de_log2fc_only.tsv"],
                "file_sizes": {
                    "de_log2fc_only.tsv": len(desc_content.encode("utf-8")),
                },
                "status": "ok",
            },
        )
        models = list(DESCRIPTIVE_MODELS)

    return {
        "root": root,
        "results": results,
        "models": models,
        "organism": dict(ORGANISM),
    }


def _write_families_payload(
    root,
    *,
    data_rows=None,
    data_header=None,
    data_content=None,
    index_rows=None,
    index_header=None,
    index_content=None,
    write_data=True,
    write_index=True,
    manifest_status="ok",
    status_detail=None,
    sources=None,
    default_source="hgnc_gene_groups",
    declared_files=None,
    include_sizes=True,
    file_sizes=None,
    manifest_extra=None,
    manifest_text=None,
    step="gene_families",
    schema_version=1,
):
    fdir = Path(root) / "results" / "gene_families"
    fdir.mkdir(parents=True, exist_ok=True)
    sizes = {}
    if write_data:
        content = data_content
        if content is None:
            content = _tsv_text(data_header or FAMILY_DATA_HEADER, data_rows or [])
        _write_text(fdir / "gene_families.tsv", content)
        sizes["gene_families.tsv"] = len(content.encode("utf-8"))
    if write_index:
        content = index_content
        if content is None:
            content = _tsv_text(index_header or FAMILY_INDEX_HEADER, index_rows or [])
        _write_text(fdir / "family_index.tsv", content)
        sizes["family_index.tsv"] = len(content.encode("utf-8"))
    if manifest_text is not None:
        _write_text(fdir / "gene_families.manifest.json", manifest_text)
        return fdir
    if declared_files is not None:
        files = list(declared_files)
    else:
        files = []
        if write_data:
            files.append("gene_families.tsv")
        if write_index:
            files.append("family_index.tsv")
    if sources is None:
        sources = [
            {
                "source": "hgnc_gene_groups",
                "status": "ok",
                "status_detail": None,
                "source_version": "2026-01",
                "source_url": "https://example.invalid/hgnc",
                "fetched_at": "2026-12-20T00:00:00+00:00",
                "sha256": "abc",
                "n_families": 1,
                "n_memberships": 1,
                "n_genes": 1,
                "n_unmapped_members": 0,
                "warnings": [],
            }
        ]
    if file_sizes is None:
        file_sizes = {f: sizes[f] for f in files if f in sizes} if include_sizes else {}
    payload = {
        "step": step,
        "schema_version": schema_version,
        "status": manifest_status,
        "status_detail": status_detail,
        "created": "2026-12-21T00:00:00+00:00",
        "sources": sources,
        "default_source": default_source,
        "n_families": 1,
        "n_memberships": 1,
        "n_genes": 1,
        "warnings": [],
        "files": files,
        "file_sizes": file_sizes,
    }
    if manifest_extra:
        payload.update(manifest_extra)
    _write_json(fdir / "gene_families.manifest.json", payload)
    return fdir


def _generate(fx, *, out_dir=None, split_files=False, max_static=50):
    out = Path(out_dir) if out_dir else (Path(fx["root"]) / "results" / "gene_lookup")
    manifest, data = gl.generate_gene_lookup(
        root=fx["root"],
        results_dir=fx["results"],
        out_dir=out,
        config={"models": fx["models"]},
        organism=fx["organism"],
        models=fx["models"],
        max_static_table_rows=max_static,
        split_files=split_files,
    )
    return manifest, data, out


def _decode_inline_main(html_doc):
    m = re.search(
        r'<script type="application/octet-stream" id="gene-lookup-data" '
        r'data-encoding="gzip\+base64">(.*?)</script>',
        html_doc,
        re.S,
    )
    if not m:
        raise AssertionError("embedded main payload not found")
    return json.loads(gzip.decompress(base64.b64decode(m.group(1))).decode("utf-8"))


def _decode_split_main(out):
    text = (Path(out) / "gene_lookup_embedded.js").read_text(encoding="utf-8")
    m = re.search(
        r'window\.__RTRANS_GENE_LOOKUP_MAIN__\s*=\s*("(?:[^"\\]|\\.)*")\s*;',
        text,
    )
    if not m:
        raise AssertionError("split main payload not found")
    b64 = json.loads(m.group(1))
    return json.loads(gzip.decompress(base64.b64decode(b64)).decode("utf-8"))


def _read_tsv(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t") if lines else []
    rows = []
    for line in lines[1:]:
        if line:
            rows.append(dict(zip(header, line.split("\t"))))
    return header, rows


class GeneLookupFamiliesTests(unittest.TestCase):
    def test_multi_source_families_outputs_manifest_data_and_html(self):
        with tempfile.TemporaryDirectory() as td:
            fx = _make_fixture(Path(td))
            _write_families_payload(
                fx["root"],
                data_rows=[
                    [
                        "F001",
                        "Phosphatases",
                        "hgnc_gene_groups",
                        "2026-01",
                        "ENSG00000171862",
                        "PTEN",
                    ],
                    [
                        "F001",
                        "Phosphatases",
                        "hgnc_gene_groups",
                        "2026-01",
                        "ENSG00000157764",
                        "BRAF",
                    ],
                    [
                        "F001",
                        "Phosphatases",
                        "hgnc_gene_groups",
                        "2026-01",
                        "ENSG00000171862",
                        "PTEN",
                    ],
                    ["F002", "Kinases", "orthodb", "v2", "ENSG00000171862", "PTEN"],
                    ["F002", "Kinases", "orthodb", "v2", "ENSG00000157764", "BRAF"],
                    [
                        "F003",
                        "Tumor suppressors",
                        "hgnc_gene_groups",
                        "2026-01",
                        "ENSG00000141510",
                        "TP53",
                    ],
                    ["", "Empty id", "hgnc_gene_groups", "2026-01", "ENSG00000171862", "PTEN"],
                    ["F004", "No gene", "orthodb", "v2", "", "NA"],
                    ["F999", "Unknown gene family", "orthodb", "v2", "ENSG_UNKNOWN_1", "UNK"],
                ],
                index_rows=[
                    ["hgnc_gene_groups", "F001", "Phosphatases", "2026-01", "2"],
                    ["orthodb", "F002", "Kinases", "v2", "2"],
                    ["hgnc_gene_groups", "F003", "Tumor suppressors", "2026-01", "1"],
                ],
                sources=[
                    {
                        "source": "hgnc_gene_groups",
                        "status": "ok",
                        "source_version": "2026-01",
                        "source_url": "https://example.invalid/hgnc",
                        "n_families": 2,
                        "n_memberships": 3,
                        "n_genes": 3,
                    },
                    {
                        "source": "orthodb",
                        "status": "ok",
                        "source_version": "v2",
                        "source_url": "https://example.invalid/orthodb",
                        "n_families": 1,
                        "n_memberships": 2,
                        "n_genes": 2,
                    },
                ],
            )
            manifest, _data, out = _generate(fx)
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["families"]["status"], "ok")
            self.assertEqual(
                manifest["families"]["source_file"],
                "results/gene_families/gene_families.manifest.json",
            )
            self.assertEqual(manifest["families"]["n_genes"], 3)
            self.assertEqual(manifest["families"]["n_memberships"], 5)
            self.assertEqual(manifest["families"]["n_families"], 3)
            self.assertEqual(manifest["families"]["default_source"], "hgnc_gene_groups")
            self.assertEqual(
                [s["source"] for s in manifest["families"]["sources"]],
                ["hgnc_gene_groups", "orthodb"],
            )
            self.assertEqual(manifest["n_genes_with_families"], 3)
            self.assertEqual(manifest["n_family_membership_rows"], 5)
            source_roles = {s["role"]: s for s in manifest["source_files"]}
            self.assertEqual(source_roles["gene_families"]["status"], "ok")
            self.assertEqual(source_roles["gene_families:gene_families.tsv"]["status"], "ok")
            self.assertEqual(source_roles["gene_families:family_index.tsv"]["status"], "ok")

            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            fam_data = data_json["families"]
            self.assertEqual(fam_data["status"], "ok")
            self.assertEqual(fam_data["n_genes_mapped"], 3)
            self.assertEqual(fam_data["n_memberships"], 5)
            self.assertEqual(fam_data["n_families"], 3)
            self.assertEqual(fam_data["n_unmapped_memberships"], 1)
            self.assertEqual(fam_data["default_source"], "hgnc_gene_groups")
            self.assertEqual(
                fam_data["manifest_file"],
                "results/gene_families/gene_families.manifest.json",
            )
            self.assertEqual(
                {s["source"] for s in fam_data["sources"]},
                {"hgnc_gene_groups", "orthodb"},
            )

            genes = {g["gene_id"]: g for g in data_json["genes"]}
            self.assertNotIn("ENSG_UNKNOWN_1", genes)
            pten = genes["ENSG00000171862"]
            self.assertEqual(
                [f["family_source"] for f in pten["families"]],
                ["hgnc_gene_groups", "orthodb"],
            )
            self.assertEqual(
                pten["families"][0],
                {
                    "family_source": "hgnc_gene_groups",
                    "family_id": "F001",
                    "family_name": "Phosphatases",
                    "family_source_version": "2026-01",
                    "anchor": _anchor("hgnc_gene_groups", "F001"),
                },
            )
            self.assertEqual(pten["families"][1]["anchor"], _anchor("orthodb", "F002"))
            self.assertEqual(len(genes["ENSG00000157764"]["families"]), 2)
            self.assertEqual(len(genes["ENSG00000141510"]["families"]), 1)
            self.assertEqual(genes["NOVEL_GENE_1"]["families"], [])

            warning_codes = {w["code"] for w in manifest["warnings"]}
            self.assertIn("gene_families_duplicate_rows", warning_codes)
            self.assertIn("gene_families_invalid_rows", warning_codes)
            self.assertIn("gene_families_unmapped_memberships", warning_codes)

            fam_header, fam_rows = _read_tsv(out / "gene_families.tsv")
            self.assertEqual(fam_header, gl.GENE_FAMILY_COLUMNS)
            self.assertEqual(len(fam_rows), 5)
            pten_rows = [r for r in fam_rows if r["gene_id"] == "ENSG00000171862"]
            self.assertEqual([r["family_id"] for r in pten_rows], ["F001", "F002"])
            self.assertEqual(pten_rows[0]["anchor"], _anchor("hgnc_gene_groups", "F001"))
            self.assertIn("gene_families.tsv", manifest["files"])
            for rel in manifest["files"]:
                fp = out / rel
                self.assertTrue(fp.exists(), rel)
                self.assertEqual(fp.stat().st_size, manifest["file_sizes"][rel], rel)

            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn("Gene families", html_doc)
            self.assertIn("renderFamilies", html_doc)
            self.assertIn("Phosphatases", html_doc)
            self.assertIn(
                "../index.html#" + _anchor("hgnc_gene_groups", "F001"),
                html_doc,
            )
            self.assertIsNone(re.search(r"<script[^>]+\bsrc\s*=", html_doc, re.I))
            self.assertIsNone(re.search(r"<link[^>]+\bhref\s*=", html_doc, re.I))
            embedded = _decode_inline_main(html_doc)
            emb_genes = {g["gene_id"]: g for g in embedded["genes"]}
            self.assertEqual(len(emb_genes["ENSG00000171862"]["families"]), 2)
            self.assertEqual(emb_genes["NOVEL_GENE_1"]["families"], [])

    def test_missing_manifest_is_explicit_unavailable(self):
        with tempfile.TemporaryDirectory() as td:
            fx = _make_fixture(Path(td))
            manifest, _data, out = _generate(fx)
            fam = manifest["families"]
            self.assertIn("not available", fam["status"])
            self.assertIn("not run or disabled", fam["status"])
            self.assertEqual(fam["n_genes"], 0)
            self.assertEqual(fam["n_memberships"], 0)
            source_roles = {s["role"]: s for s in manifest["source_files"]}
            self.assertIn("not available", source_roles["gene_families"]["status"])
            self.assertFalse(
                [w for w in manifest["warnings"] if w["code"] == "gene_families_unavailable"]
            )
            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            data_fam = data_json["families"]
            self.assertIn("not available", data_fam["status"])
            self.assertIn("not run or disabled", data_fam["status"])
            self.assertEqual(data_fam["n_genes_mapped"], 0)
            self.assertEqual(data_fam["n_memberships"], 0)
            for gene in data_json["genes"]:
                self.assertEqual(gene["families"], [])
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn("Gene family memberships (not available)", html_doc)
            self.assertIn("gene_families step not run or disabled", html_doc)
            self.assertIn("renderFamilies", html_doc)
            fam_header, fam_rows = _read_tsv(out / "gene_families.tsv")
            self.assertEqual(fam_header, gl.GENE_FAMILY_COLUMNS)
            self.assertEqual(fam_rows, [])

    def test_undeclared_family_data_file_is_not_read(self):
        with tempfile.TemporaryDirectory() as td:
            fx = _make_fixture(Path(td))
            _write_families_payload(
                fx["root"],
                data_rows=[
                    [
                        "F001",
                        "Phosphatases",
                        "hgnc_gene_groups",
                        "2026-01",
                        "ENSG00000171862",
                        "PTEN",
                    ],
                ],
                index_rows=[
                    ["hgnc_gene_groups", "F001", "Phosphatases", "2026-01", "1"],
                ],
                declared_files=["family_index.tsv"],
            )
            manifest, _data, out = _generate(fx)
            self.assertIn("not available", manifest["families"]["status"])
            self.assertIn("not declared", manifest["families"]["status"])
            self.assertEqual(manifest["families"]["n_genes"], 0)
            self.assertEqual(manifest["families"]["n_memberships"], 0)
            codes = {w["code"] for w in manifest["warnings"]}
            self.assertIn("gene_families_file_invalid", codes)
            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            self.assertIn("not declared", data_json["families"]["status"])
            for gene in data_json["genes"]:
                self.assertEqual(gene["families"], [])
            fam_header, fam_rows = _read_tsv(out / "gene_families.tsv")
            self.assertEqual(fam_header, gl.GENE_FAMILY_COLUMNS)
            self.assertEqual(fam_rows, [])
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn("not declared in gene_families.manifest.json", html_doc)

    def test_invalid_missing_mismatched_and_unsafe_manifests_are_explicit(self):
        def run_case(case_name, prepare, expect_status_fragment, expect_code, expect_memberships=0):
            with self.subTest(case=case_name):
                with tempfile.TemporaryDirectory() as td:
                    fx = _make_fixture(Path(td))
                    prepare(fx)
                    manifest, _data, out = _generate(fx)
                    fam = manifest["families"]
                    self.assertIn(expect_status_fragment, fam["status"])
                    codes = {w["code"] for w in manifest["warnings"]}
                    self.assertIn(expect_code, codes)
                    data_json = json.loads(
                        (out / "gene_lookup_data.json").read_text(encoding="utf-8")
                    )
                    self.assertIn(expect_status_fragment, data_json["families"]["status"])
                    self.assertEqual(data_json["families"]["n_memberships"], expect_memberships)
                    self.assertEqual(manifest["families"]["n_memberships"], expect_memberships)

        run_case(
            "invalid_json",
            lambda fx: _write_families_payload(fx["root"], manifest_text="{not valid json"),
            "error",
            "gene_families_file_invalid",
        )
        run_case(
            "wrong_step",
            lambda fx: _write_families_payload(
                fx["root"],
                step="other_step",
                data_rows=[["F1", "Fam", "src", "v1", "ENSG00000171862", "PTEN"]],
                write_index=False,
            ),
            "error",
            "gene_families_file_invalid",
        )
        run_case(
            "manifest_error_status",
            lambda fx: _write_families_payload(
                fx["root"],
                manifest_status="error",
                status_detail="upstream failure",
                data_rows=[["F1", "Fam", "src", "v1", "ENSG00000171862", "PTEN"]],
                write_index=False,
            ),
            "error",
            "gene_families_unavailable",
        )
        run_case(
            "manifest_unavailable_status",
            lambda fx: _write_families_payload(
                fx["root"],
                manifest_status="unavailable",
                status_detail="source missing",
                data_rows=[["F1", "Fam", "src", "v1", "ENSG00000171862", "PTEN"]],
                write_index=False,
            ),
            "not available",
            "gene_families_unavailable",
        )
        run_case(
            "declared_file_missing",
            lambda fx: _write_families_payload(
                fx["root"],
                write_data=False,
                write_index=False,
                declared_files=["gene_families.tsv"],
                file_sizes={"gene_families.tsv": 10},
            ),
            "missing on disk",
            "gene_families_file_invalid",
        )
        run_case(
            "declared_file_size_mismatch",
            lambda fx: _write_families_payload(
                fx["root"],
                write_index=False,
                data_rows=[["F1", "Fam", "src", "v1", "ENSG00000171862", "PTEN"]],
                file_sizes={"gene_families.tsv": 9999},
            ),
            "changed size",
            "gene_families_file_invalid",
        )
        run_case(
            "missing_required_tsv_column",
            lambda fx: _write_families_payload(
                fx["root"],
                write_index=False,
                data_header=[
                    "family_id",
                    "family_name",
                    "family_source_version",
                    "gene_id",
                    "gene_symbol",
                ],
                data_rows=[["F1", "Fam", "v1", "ENSG00000171862", "PTEN"]],
            ),
            "missing required column",
            "gene_families_file_invalid",
        )

        with self.subTest(case="unsafe_traversal_declared_path"):
            with tempfile.TemporaryDirectory() as td:
                fx = _make_fixture(Path(td))
                # File exists outside results/gene_families/ but must not be read.
                _write_text(
                    fx["results"] / "gene_families.tsv",
                    _tsv_text(
                        FAMILY_DATA_HEADER,
                        [
                            [
                                "F001",
                                "Phosphatases",
                                "hgnc_gene_groups",
                                "2026-01",
                                "ENSG00000171862",
                                "PTEN",
                            ]
                        ],
                    ),
                )
                _write_families_payload(
                    fx["root"],
                    write_data=False,
                    write_index=False,
                    declared_files=["../gene_families.tsv"],
                    include_sizes=False,
                )
                manifest, _data, out = _generate(fx)
                self.assertIn("not available", manifest["families"]["status"])
                self.assertIn("not declared", manifest["families"]["status"])
                codes = {w["code"] for w in manifest["warnings"]}
                self.assertIn("gene_families_unsafe_path", codes)
                self.assertIn("gene_families_file_invalid", codes)
                data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
                for gene in data_json["genes"]:
                    self.assertEqual(gene["families"], [])

        with self.subTest(case="declared_family_index_invalid_is_partial"):
            with tempfile.TemporaryDirectory() as td:
                fx = _make_fixture(Path(td))
                _write_families_payload(
                    fx["root"],
                    data_rows=[
                        [
                            "F001",
                            "Phosphatases",
                            "hgnc_gene_groups",
                            "2026-01",
                            "ENSG00000171862",
                            "PTEN",
                        ]
                    ],
                    declared_files=["gene_families.tsv", "family_index.tsv"],
                    file_sizes={
                        "gene_families.tsv": len(
                            _tsv_text(
                                FAMILY_DATA_HEADER,
                                [
                                    [
                                        "F001",
                                        "Phosphatases",
                                        "hgnc_gene_groups",
                                        "2026-01",
                                        "ENSG00000171862",
                                        "PTEN",
                                    ]
                                ],
                            ).encode("utf-8")
                        ),
                    },
                    # family_index.tsv was written but intentionally left out of
                    # file_sizes; validate missing-on-disk separately instead.
                )
                (fx["results"] / "gene_families" / "family_index.tsv").unlink()
                manifest, _data, out = _generate(fx)
                self.assertIn("partial", manifest["families"]["status"])
                self.assertIn("missing on disk", manifest["families"]["status"])
                self.assertEqual(manifest["families"]["n_memberships"], 1)
                self.assertIn(
                    "gene_families_file_invalid", {w["code"] for w in manifest["warnings"]}
                )
                data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
                genes = {g["gene_id"]: g for g in data_json["genes"]}
                self.assertEqual(len(genes["ENSG00000171862"]["families"]), 1)

    def test_unknown_gene_ignored_and_split_files_descriptive_contracts(self):
        with tempfile.TemporaryDirectory() as td:
            fx = _make_fixture(Path(td), descriptive=True)
            _write_families_payload(
                fx["root"],
                data_rows=[
                    [
                        "F001",
                        "Phosphatases",
                        "hgnc_gene_groups",
                        "2026-01",
                        "ENSG00000171862",
                        "PTEN",
                    ],
                    [
                        "F999",
                        "Unknown family",
                        "hgnc_gene_groups",
                        "2026-01",
                        "ENSG_UNKNOWN_2",
                        "UNKNOWN",
                    ],
                ],
                write_index=False,
            )
            out = Path(fx["root"]) / "results" / "gene_lookup_split"
            manifest, _data, out = _generate(fx, out_dir=out, split_files=True)
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["payload"]["mode"], "split_files")
            self.assertEqual(manifest["families"]["n_genes"], 1)
            self.assertEqual(manifest["families"]["n_memberships"], 1)
            self.assertEqual(manifest["families"]["n_unmapped_memberships"], 1)
            self.assertIn("gene_families.tsv", manifest["files"])
            for rel in manifest["files"]:
                fp = out / rel
                self.assertTrue(fp.exists(), rel)
                self.assertEqual(fp.stat().st_size, manifest["file_sizes"][rel], rel)

            data_json = json.loads((out / "gene_lookup_data.json").read_text(encoding="utf-8"))
            genes = {g["gene_id"]: g for g in data_json["genes"]}
            self.assertNotIn("ENSG_UNKNOWN_2", genes)
            self.assertEqual(len(genes["ENSG00000171862"]["families"]), 1)
            self.assertEqual(genes["ENSG00000141510"]["families"], [])
            self.assertEqual(genes["NOVEL_GENE_1"]["families"], [])
            # Existing column contracts are unchanged; families live in the
            # dedicated gene_families.tsv + gene JSON field.
            ann_header, _ann_rows = _read_tsv(out / "gene_annotations.tsv")
            self.assertEqual(ann_header, gl.GENE_ANNOTATION_COLUMNS)
            idx_header, _idx_rows = _read_tsv(out / "gene_index.tsv")
            self.assertEqual(idx_header, gl.GENE_INDEX_COLUMNS)
            self.assertNotIn("families", idx_header)
            # Descriptive model contract remains intact.
            desc_de = [
                r for r in genes["ENSG00000171862"]["model_data"].get("m_desc", {}).get("de", [])
            ]
            self.assertEqual(len(desc_de), 1)
            self.assertEqual(desc_de[0]["model_class"], "descriptive")
            self.assertIsNone(desc_de[0]["padj"])
            # Embedded split main payload preserves families without chunks
            # needing to carry them.
            embedded = _decode_split_main(out)
            emb_genes = {g["gene_id"]: g for g in embedded["genes"]}
            self.assertEqual(len(emb_genes["ENSG00000171862"]["families"]), 1)
            self.assertEqual(emb_genes["ENSG00000141510"]["families"], [])
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertIn("Gene families", html_doc)
            self.assertIn("renderFamilies", html_doc)
            self.assertIsNone(re.search(r"<script[^>]+\bsrc\s*=\s*[\"']https?:", html_doc, re.I))

    def test_html_escapes_family_fields_and_stays_offline(self):
        with tempfile.TemporaryDirectory() as td:
            fx = _make_fixture(Path(td))
            evil_name = "<script>alert(1)</script>"
            evil_source = 'evil<img src=x onerror="alert(1)">'
            evil_version = "<b>v1</b>"
            _write_families_payload(
                fx["root"],
                data_rows=[
                    [
                        "F<1>",
                        evil_name,
                        evil_source,
                        evil_version,
                        "ENSG00000171862",
                        "PTEN",
                    ]
                ],
                index_rows=[
                    [
                        evil_source,
                        "F<1>",
                        evil_name,
                        evil_version,
                        "1",
                    ]
                ],
                sources=[
                    {
                        "source": evil_source,
                        "status": "ok",
                        "source_version": evil_version,
                        "source_url": "https://example.invalid/evil",
                        "n_families": 1,
                        "n_memberships": 1,
                        "n_genes": 1,
                    }
                ],
                default_source=evil_source,
            )
            manifest, _data, out = _generate(fx)
            self.assertEqual(manifest["families"]["status"], "ok")
            html_doc = (out / "gene_lookup.html").read_text(encoding="utf-8")
            self.assertNotIn("<script>alert(1)</script>", html_doc)
            self.assertNotIn("<img src=x", html_doc)
            self.assertIn("&lt;script&gt;alert(1)&lt;/script&gt;", html_doc)
            self.assertIn("&lt;b&gt;v1&lt;/b&gt;", html_doc)
            self.assertIn("&lt;img", html_doc)
            anchor = _anchor(evil_source, "F<1>")
            self.assertIn("../index.html#" + anchor, html_doc)
            self.assertIn("renderFamilies", html_doc)
            # Offline contract: no external script/link/CDN resources.
            self.assertIsNone(re.search(r"<script[^>]+\bsrc\s*=", html_doc, re.I))
            self.assertIsNone(re.search(r"<link[^>]+\bhref\s*=", html_doc, re.I))
            self.assertNotIn("http://", html_doc)
            self.assertNotIn("https://", html_doc)
            self.assertNotIn("cdn.", html_doc.lower())
            self.assertNotIn("@import", html_doc.lower())


if __name__ == "__main__":
    unittest.main()
