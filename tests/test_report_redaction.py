"""Tests for sensitive-metadata redaction mode (issue #52)."""

import base64
import gzip
import json
import re
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from config_validation import _validate_reporting_config  # noqa: E402
from dashboard import write_dashboard  # noqa: E402
from gene_lookup import generate_gene_lookup  # noqa: E402
from overview import generate_overview  # noqa: E402
from report_params import (  # noqa: E402
    load_report_params,
    write_model_report_params,
    write_summary_report_params,
)
from report_redaction import (  # noqa: E402
    MASK_VALUE,
    RedactionContext,
    normalize_redaction_config,
)

SENTINEL_SAMPLES = [
    "SENSITIVE_SAMPLE_001",
    "SENSITIVE_SAMPLE_002",
    "SENSITIVE_SAMPLE_003",
]
SENTINEL_PATIENT = "SENSITIVE_PATIENT_XYZ"
SENTINEL_CLINICAL = "CLINICAL_SECRET_123"
ALL_SENTINELS = SENTINEL_SAMPLES + [SENTINEL_PATIENT, SENTINEL_CLINICAL]


def write_sentinel_samples(root: Path, sample_names=None):
    names = list(sample_names or ["s1", "s2", "s3", "s4"])
    path = root / "config" / "samples.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["Sample names\tCondition\tPatientID\tClinicalStatus\tBatch"]
    for i, name in enumerate(names):
        lines.append(
            f"{name}\t{'control' if i % 2 == 0 else 'treatment'}\t"
            f"{SENTINEL_PATIENT if i == 0 else f'PATIENT_{i}'}\t"
            f"{SENTINEL_CLINICAL if i == 0 else f'CLINIC_{i}'}\tB{i + 1}"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return path


def decode_gzip_b64_chunks(html: str):
    chunks = []
    for m in re.finditer(r'<script[^>]*data-encoding="gzip\+base64"[^>]*>([^<]+)</script>', html):
        blob = m.group(1).strip()
        if not blob:
            continue
        try:
            raw = gzip.decompress(base64.b64decode(blob))
            chunks.append(raw.decode("utf-8"))
        except Exception:
            continue
    # dashboard/gene_lookup split-file JS chunks: window.__...__[i] = "base64";
    for m in re.finditer(r'window\.__[A-Z_]+__\s*(?:\[[0-9]+\])?\s*=\s*"([A-Za-z0-9+/=]+)"', html):
        try:
            raw = gzip.decompress(base64.b64decode(m.group(1)))
            chunks.append(raw.decode("utf-8"))
        except Exception:
            continue
    return chunks


def rename_fixture_tokens(root: Path, mapping: dict):
    """Replace sample ID tokens in fixture files and refresh manifest sizes."""
    pattern = re.compile(
        r"(?<![A-Za-z0-9_])(" + "|".join(re.escape(k) for k in mapping) + r")(?![A-Za-z0-9_])"
    )
    for p in sorted(root.rglob("*")):
        if not p.is_file() or p.suffix.lower() not in (".tsv", ".json", ".txt", ".md"):
            continue
        text = p.read_text(encoding="utf-8")
        new = pattern.sub(lambda m: mapping[m.group(1)], text)
        if new != text:
            p.write_text(new, encoding="utf-8", newline="\n")
    for mp in sorted(root.rglob("*.manifest.json")):
        try:
            manifest = json.loads(mp.read_text(encoding="utf-8"))
        except Exception:
            continue
        files = manifest.get("files")
        if isinstance(files, list):
            base = mp.parent
            sizes = {}
            for rel in files:
                if not isinstance(rel, str):
                    continue
                fp = base / rel
                if fp.exists() and fp.is_file():
                    sizes[rel] = fp.stat().st_size
            manifest["file_sizes"] = sizes
            mp.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n")


class RedactionUnitTests(unittest.TestCase):
    def test_config_normalization_and_validation(self):
        policy = normalize_redaction_config(
            {
                "reporting": {
                    "share_mode": True,
                    "sensitive_columns": ["ClinicalStatus"],
                    "mask_columns": ["Ethnicity"],
                    "identifier_columns": ["PatientID"],
                }
            }
        )
        self.assertTrue(policy["enabled"])
        self.assertEqual(policy["mode"], "share")
        self.assertEqual(policy["sensitive_columns"], ["ClinicalStatus", "Ethnicity"])
        self.assertEqual(policy["identifier_columns"], ["PatientID"])

        disabled = normalize_redaction_config({"species": "human", "models": []})
        self.assertFalse(disabled["enabled"])
        self.assertEqual(disabled["mode"], "local")

        nested = normalize_redaction_config(
            {"reporting": {"redaction": {"mode": "share", "auto_identifiers": False}}}
        )
        self.assertTrue(nested["enabled"])
        self.assertFalse(nested["auto_identifiers"])

        self.assertEqual(
            _validate_reporting_config({"reporting": {"redaction": {"mode": "share"}}}), []
        )
        for bad in (
            {"reporting": {"redaction": {"mode": "public"}}},
            {"reporting": {"redaction": {"enabled": False, "mode": "share"}}},
            {"reporting": {"redaction": {"sensitive_columns": "Patient"}}},
            {"reporting": {"redaction": {"sensetive_columns": ["Patient"]}}},
            {"reporting": {"unknown_key": True}},
            {"reporting": "share"},
        ):
            with self.subTest(bad=bad):
                self.assertTrue(_validate_reporting_config(bad))

    def test_context_redacts_tables_json_and_html(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_sentinel_samples(root, ["SENSITIVE_SAMPLE_001", "SENSITIVE_SAMPLE_002"])
            cfg = {
                "samples": "config/samples.tsv",
                "reporting": {
                    "redaction": {
                        "mode": "share",
                        "sensitive_columns": ["ClinicalStatus"],
                    }
                },
            }
            ctx = RedactionContext.from_config(root, cfg)
            self.assertTrue(ctx.enabled)
            meta = ctx.metadata()
            self.assertEqual(meta["status"], "redacted")
            self.assertIn("ClinicalStatus", meta["configured_sensitive_columns"])

            table = {
                "columns": ["Sample names", "Condition", "PatientID", "ClinicalStatus", "gene_id"],
                "rows": [
                    [
                        "SENSITIVE_SAMPLE_001",
                        "control",
                        SENTINEL_PATIENT,
                        SENTINEL_CLINICAL,
                        "ENSG00000141510",
                    ],
                ],
            }
            red = ctx.redact_obj(table)
            row = red["rows"][0]
            self.assertEqual(row[0], "REDACTED_SAMPLE_001")
            self.assertEqual(row[1], "control")
            self.assertEqual(row[2], MASK_VALUE)
            self.assertEqual(row[3], MASK_VALUE)
            self.assertEqual(row[4], "ENSG00000141510")
            self.assertIn("Sample names", ctx.metadata()["identifier_columns"])
            self.assertIn("ClinicalStatus", ctx.metadata()["masked_columns"])

            payload = {
                "model": {"samples": ["SENSITIVE_SAMPLE_001", "SENSITIVE_SAMPLE_002"]},
                "warning": f"Sample SENSITIVE_SAMPLE_001 patient {SENTINEL_PATIENT}",
                "nested": {"rows": {"SENSITIVE_SAMPLE_001": {"PatientID": SENTINEL_PATIENT}}},
            }
            red_payload = ctx.redact_obj(payload)
            self.assertEqual(
                red_payload["model"]["samples"],
                ["REDACTED_SAMPLE_001", "REDACTED_SAMPLE_002"],
            )
            dumped = json.dumps(red_payload)
            for s in ALL_SENTINELS:
                self.assertNotIn(s, dumped)

            html = (
                "<html><body><p>Sample SENSITIVE_SAMPLE_001 patient "
                f"{SENTINEL_PATIENT}</p>"
                "<table><thead><tr><th>Sample names</th><th>PatientID</th>"
                "<th>ClinicalStatus</th><th>gene_id</th></tr></thead>"
                "<tbody><tr><td>SENSITIVE_SAMPLE_001</td><td>SENSITIVE_PATIENT_XYZ</td>"
                "<td>CLINICAL_SECRET_123</td><td>G1</td></tr></tbody></table>"
                '<a href="?sample=SENSITIVE_SAMPLE_001&patient=SENSITIVE_PATIENT_XYZ">link</a>'
                "</body></html>"
            )
            red_html = ctx.redact_html(html)
            for s in ALL_SENTINELS:
                self.assertNotIn(s, red_html)
            self.assertIn("REDACTED_SAMPLE_001", red_html)
            self.assertIn(MASK_VALUE, red_html)
            self.assertIn("G1", red_html)

    def test_disabled_default_preserves_and_warns(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_sentinel_samples(root)
            ctx = RedactionContext.from_config(root, {"samples": "config/samples.tsv"})
            self.assertFalse(ctx.enabled)
            meta = ctx.metadata()
            self.assertEqual(meta["status"], "disabled")
            self.assertFalse(meta["enabled"])
            self.assertTrue(meta["contains_sensitive_metadata"])
            self.assertTrue(any("unredacted" in w for w in meta["warnings"]))
            html = "<table><tr><td>SENSITIVE_SAMPLE_001</td></tr></table>"
            self.assertEqual(ctx.redact_html(html), html)
            table = {"columns": ["ClinicalStatus"], "rows": [[SENTINEL_CLINICAL]]}
            self.assertEqual(ctx.redact_obj(table)["rows"][0][0], SENTINEL_CLINICAL)

    def test_report_params_record_redaction(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            out = tmp / "model_params.json"
            write_model_report_params(
                out,
                root=str(tmp),
                results_dir="results",
                slug="m1",
                model="M1",
                organism="human (hsa)",
                manifests={"modern": "results/models/m1/modern/modern_de.manifest.json"},
                redaction={
                    "reporting": {
                        "redaction": {"mode": "share", "sensitive_columns": ["ClinicalStatus"]}
                    },
                    "samples": "config/samples.tsv",
                },
            )
            payload = load_report_params(out, kind="model")
            self.assertEqual(payload["redaction"]["status"], "enabled")
            self.assertEqual(payload["redaction"]["mode"], "share")
            self.assertIn("ClinicalStatus", payload["redaction"]["sensitive_columns"])

            summary = tmp / "summary_params.json"
            write_summary_report_params(
                summary,
                root=str(tmp),
                results_dir="results",
                models=[{"name": "M1", "slug": "m1"}],
                manifests={"m1": {"modern": "results/models/m1/modern/modern_de.manifest.json"}},
                redaction={"reporting": {"redaction": {"enabled": False}}},
            )
            spayload = load_report_params(summary, kind="summary")
            self.assertEqual(spayload["redaction"]["status"], "disabled")
            self.assertFalse(spayload["redaction"]["enabled"])


class ReportGeneratorRedactionTests(unittest.TestCase):
    def test_dashboard_share_mode_redacts_html_data_and_chunks(self):
        from test_dashboard import rich_fixture

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fixture_tmp, cfg, plan = rich_fixture(tmp)
            # Rename sample IDs in fixture to distinctive sentinels and update
            # declared manifest sizes (simulates real clinical sample labels).
            mapping = {
                "s1": "SENSITIVE_SAMPLE_001",
                "s2": "SENSITIVE_SAMPLE_002",
                "s3": "SENSITIVE_SAMPLE_003",
                "s4": "SENSITIVE_SAMPLE_004",
            }
            rename_fixture_tokens(fixture_tmp / "results", mapping)
            write_sentinel_samples(
                fixture_tmp,
                [
                    "SENSITIVE_SAMPLE_001",
                    "SENSITIVE_SAMPLE_002",
                    "SENSITIVE_SAMPLE_003",
                    "SENSITIVE_SAMPLE_004",
                ],
            )
            raw_samples_before = (fixture_tmp / "config" / "samples.tsv").read_text(
                encoding="utf-8"
            )
            redaction_cfg = {
                "samples": "config/samples.tsv",
                "reporting": {
                    "redaction": {"mode": "share", "sensitive_columns": ["ClinicalStatus"]}
                },
            }
            out_dir = fixture_tmp / "results" / "dashboard_share"
            res = write_dashboard(
                out_dir / "dashboard.manifest.json",
                root=fixture_tmp,
                results_dir="results",
                plan=plan,
                options=cfg["dashboard"],
                created="2026-01-01T00:00:00Z",
                redaction=redaction_cfg,
                chunk_min_chars=0,
            )
            html = Path(res["html_path"]).read_text(encoding="utf-8")
            data_text = Path(res["data_path"]).read_text(encoding="utf-8")
            decoded_chunks = decode_gzip_b64_chunks(html)
            self.assertTrue(decoded_chunks, "gzip+base64 chunks must remain decodable")
            combined = html + "\n" + data_text + "\n" + "\n".join(decoded_chunks)
            for sentinel in ALL_SENTINELS:
                self.assertNotIn(sentinel, combined)
            self.assertIn("REDACTED_SAMPLE_", combined)
            red = res["manifest"]["redaction"]
            self.assertEqual(red["status"], "redacted")
            self.assertTrue(red["enabled"])
            self.assertEqual(red["mode"], "share")
            self.assertIn("ClinicalStatus", red["masked_columns"])
            self.assertIn("Sample names", red["identifier_columns"])
            self.assertGreater(red["n_values_redacted"], 0)
            # Local raw sample table is untouched.
            self.assertEqual(
                (fixture_tmp / "config" / "samples.tsv").read_text(encoding="utf-8"),
                raw_samples_before,
            )

            # Default local mode preserves content and records a warning.
            local_dir = fixture_tmp / "results" / "dashboard_local"
            local = write_dashboard(
                local_dir / "dashboard.manifest.json",
                root=fixture_tmp,
                results_dir="results",
                plan=plan,
                options=cfg["dashboard"],
                created="2026-01-01T00:00:00Z",
                redaction={"samples": "config/samples.tsv"},
            )
            local_html = Path(local["html_path"]).read_text(encoding="utf-8")
            local_data = Path(local["data_path"]).read_text(encoding="utf-8")
            self.assertIn(SENTINEL_PATIENT, local_html + local_data)
            lred = local["manifest"]["redaction"]
            self.assertEqual(lred["status"], "disabled")
            self.assertFalse(lred["enabled"])
            self.assertTrue(lred["contains_sensitive_metadata"])
            self.assertTrue(any("unredacted" in w for w in lred["warnings"]))

    def test_overview_share_mode_redacts_findings_and_payload(self):
        from test_overview import make_fixture

        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(Path(td))
            root = fx["root"]
            write_sentinel_samples(root, ["S1", "S2", "S3", "S4"])
            raw_qc = (root / "results" / "qc" / "warning_summary.tsv").read_text(encoding="utf-8")
            cfg = {
                "samples": "config/samples.tsv",
                "reporting": {
                    "redaction": {"mode": "share", "sensitive_columns": ["ClinicalStatus"]}
                },
                "ui": {"locale": "en"},
            }
            out_dir = root / "results" / "overview_share"
            html_path = root / "results" / "index_share.html"
            manifest, payload = generate_overview(
                root,
                results_dir="results",
                out_dir=out_dir,
                html_path=html_path,
                config=cfg,
                created="2026-01-01T00:00:00Z",
            )
            html = Path(html_path).read_text(encoding="utf-8")
            payload_text = (out_dir / "overview_data.json").read_text(encoding="utf-8")
            findings_json = (out_dir / "findings.json").read_text(encoding="utf-8")
            findings_tsv = (out_dir / "findings.tsv").read_text(encoding="utf-8")
            combined = "\n".join([html, payload_text, findings_json, findings_tsv])
            for sentinel in ALL_SENTINELS:
                self.assertNotIn(sentinel, combined)
            red = manifest["redaction"]
            self.assertEqual(red["status"], "redacted")
            self.assertIn("ClinicalStatus", red["configured_sensitive_columns"])
            self.assertTrue(
                any(c in red["identifier_columns"] for c in ("Sample names", "sample_id", "sample"))
            )
            self.assertIn("REDACTED_SAMPLE_", combined)
            # Local raw QC warning table is untouched.
            self.assertEqual(
                (root / "results" / "qc" / "warning_summary.tsv").read_text(encoding="utf-8"),
                raw_qc,
            )

    def test_gene_lookup_share_mode_redacts_samples_chunks_and_tsv(self):
        from test_gene_lookup import make_fixture

        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(Path(td))
            root = fx["root"]
            mapping = {
                "S1": "SENSITIVE_SAMPLE_001",
                "S2": "SENSITIVE_SAMPLE_002",
                "S3": "SENSITIVE_SAMPLE_003",
                "T1": "SENSITIVE_SAMPLE_004",
                "T2": "SENSITIVE_SAMPLE_005",
            }
            rename_fixture_tokens(root / "results", mapping)
            write_sentinel_samples(
                root,
                [
                    "SENSITIVE_SAMPLE_001",
                    "SENSITIVE_SAMPLE_002",
                    "SENSITIVE_SAMPLE_003",
                    "SENSITIVE_SAMPLE_004",
                    "SENSITIVE_SAMPLE_005",
                ],
            )
            raw_cpm = (
                root / "results" / "models" / "inferential_a" / "modern" / "cpm_matrix.tsv"
            ).read_text(encoding="utf-8")
            cfg = {
                "models": fx["models"],
                "samples": "config/samples.tsv",
                "reporting": {
                    "redaction": {"mode": "share", "sensitive_columns": ["ClinicalStatus"]}
                },
                "ui": {"locale": "en"},
            }
            out = root / "results" / "gene_lookup_share"
            manifest, data = generate_gene_lookup(
                root=root,
                results_dir=root / "results",
                out_dir=out,
                config=cfg,
                organism=fx["organism"],
                models=fx["models"],
                max_static_table_rows=50,
                locale="en",
            )
            html = (out / "gene_lookup.html").read_text(encoding="utf-8")
            data_text = (out / "gene_lookup_data.json").read_text(encoding="utf-8")
            tsv_text = "\n".join(
                (out / rel).read_text(encoding="utf-8")
                for rel in manifest["files"]
                if rel.endswith(".tsv")
            )
            decoded_chunks = decode_gzip_b64_chunks(html)
            self.assertTrue(decoded_chunks, "gzip+base64 chunks must remain decodable")
            combined = "\n".join([html, data_text, tsv_text] + decoded_chunks)
            for sentinel in ALL_SENTINELS:
                self.assertNotIn(sentinel, combined)
            # Model expression samples and embedded gene sample lists are pseudonymized.
            for model in data.get("models") or []:
                samples = (model.get("expression") or {}).get("samples") or []
                for s in samples:
                    self.assertTrue(str(s).startswith("REDACTED_SAMPLE_"), s)
            self.assertIn("REDACTED_SAMPLE_", combined)
            red = manifest["redaction"]
            self.assertEqual(red["status"], "redacted")
            self.assertIn("ClinicalStatus", red["configured_sensitive_columns"])
            self.assertGreater(red["n_values_redacted"], 0)
            # Local raw CPM matrix remains unmodified.
            self.assertEqual(
                (
                    root / "results" / "models" / "inferential_a" / "modern" / "cpm_matrix.tsv"
                ).read_text(encoding="utf-8"),
                raw_cpm,
            )

    def test_publication_share_mode_redacts_sample_supplement(self):
        from test_publication import (
            FULL_STEPS,
            base_config,
            make_project,
            write_config,
            write_full_stack_manifests,
        )
        from publication import write_publication_outputs
        from publication_docx import read_docx_text

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, res = make_project(tmp)
            write_sentinel_samples(root, ["s1", "s2", "s3", "s4"])
            cfg = base_config(root, FULL_STEPS)
            cfg["reporting"] = {
                "redaction": {"mode": "share", "sensitive_columns": ["ClinicalStatus"]}
            }
            write_config(root, cfg)
            write_full_stack_manifests(root, res, cfg)
            raw_samples = (root / "config" / "samples.tsv").read_text(encoding="utf-8")
            manifest = write_publication_outputs(root, config=cfg, results_dir="results")
            pub = res / "publication"
            texts = []
            for p in sorted(pub.rglob("*")):
                if not p.is_file() or p.name == "publication.manifest.json":
                    continue
                if p.suffix.lower() == ".docx":
                    texts.append(read_docx_text(p))
                else:
                    texts.append(p.read_text(encoding="utf-8", errors="replace"))
            combined = "\n".join(texts)
            for sentinel in ALL_SENTINELS:
                self.assertNotIn(sentinel, combined)
            red = manifest["redaction"]
            self.assertEqual(red["status"], "redacted")
            self.assertIn("ClinicalStatus", red["masked_columns"])
            self.assertEqual(
                (root / "config" / "samples.tsv").read_text(encoding="utf-8"),
                raw_samples,
            )

    def test_compare_runs_share_mode_redacts_sample_diff(self):
        from test_compare_runs import build_snapshot
        import compare_runs as cr

        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap_a = build_snapshot(
                base,
                name="a",
                samples_text=(
                    "Sample names\tCondition\tPatientID\tClinicalStatus\n"
                    f"s1\tcontrol\t{SENTINEL_PATIENT}\t{SENTINEL_CLINICAL}\n"
                    "s2\ttreat\tPATIENT_2\tCLINIC_2\n"
                ),
            )
            snap_b = build_snapshot(
                base,
                name="b",
                samples_text=(
                    "Sample names\tCondition\tPatientID\tClinicalStatus\n"
                    "s1\ttreat\tPA2\tCL2\n"
                    "s2\ttreat\tPATIENT_2\tCLINIC_2\n"
                ),
            )
            result = cr.run_comparison(
                str(snap_a["archive_dir"]),
                str(snap_b["archive_dir"]),
                project_root_a=str(snap_a["root"]),
                project_root_b=str(snap_b["root"]),
            )
            out = base / "out_redacted"
            exported = cr.write_comparison_outputs(
                result, out, overwrite=True, redaction={}, share=True
            )
            texts = [(out / p).read_text(encoding="utf-8") for p in exported["manifest"]["files"]]
            combined = "\n".join(texts)
            for sentinel in (SENTINEL_PATIENT, SENTINEL_CLINICAL):
                self.assertNotIn(sentinel, combined)
            red = exported["manifest"]["redaction"]
            self.assertEqual(red["status"], "redacted")
            self.assertTrue(red["enabled"])
            # Raw source sample tables remain unmodified.
            self.assertIn(
                SENTINEL_PATIENT,
                (snap_a["root"] / "config" / "samples.tsv").read_text(encoding="utf-8"),
            )


if __name__ == "__main__":
    unittest.main()
