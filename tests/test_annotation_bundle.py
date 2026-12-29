"""Tests for checksummed annotation bundle export/import (issue #37)."""

from __future__ import annotations

import gzip
import hashlib
import json
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from rtrans_core import annotation_bundle as ab  # noqa: E402


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write(path: Path, data: bytes | str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(data, str):
        path.write_text(data, encoding="utf-8")
    else:
        path.write_bytes(data)
    return path


def make_annotation_root(tmp: Path, code: str = "tst") -> Path:
    """Create a synthetic annotation cache with provenance/checksums."""
    root = tmp
    cache = root / "resources" / "annotation_cache" / code
    raw = root / "resources" / "annotation_cache" / "_raw"
    sets = cache / "sets"
    maps = cache / "id_mappings"
    wp = root / "resources" / "wikipathways"
    sets.mkdir(parents=True, exist_ok=True)
    maps.mkdir(parents=True, exist_ok=True)
    raw.mkdir(parents=True, exist_ok=True)
    wp.mkdir(parents=True, exist_ok=True)

    gtf = _write(raw / "toy.gtf", 'chr1\ttoy\tgene\t1\t10\t.\t+\t.\tgene_id "G1";\n')
    _write(
        raw / "toy.gtf.meta.json",
        json.dumps(
            {
                "url": "https://example.org/pins/release-115/toy.gtf",
                "fetched_utc": "2026-01-02T03:04:05Z",
                "sha256": _sha(gtf),
                "bytes": gtf.stat().st_size,
            }
        ),
    )
    map_src = _write(raw / "map.tsv", "from_id\tto_id\nS1\tG1\n")
    gmt = _write(wp / "wikipathways-current.gmt", "Pathway_A%WP1%desc\tP1\tG1\n")
    _write(
        wp / "wikipathways-current.gmt.meta.json",
        json.dumps(
            {
                "source_url": "https://data.wikipathways.org/current/gmt/file.gmt",
                "release_date": "20260102",
                "downloaded_utc": "2026-01-02T03:04:05Z",
            }
        ),
    )
    ann_tsv = _write(
        cache / "annotation.tsv",
        "gene_id\tsymbol\tdescription\tbiotype\tentrez\nG1\tsym1\tdesc\tprotein_coding\t1\n",
    )
    go_file = cache / "sets" / "go_bp.tsv.gz"
    go_file.write_bytes(
        gzip.compress(b"term_id\tterm_name\tnamespace\tgene_id\nGO:1\tone\tBP\tG1\n", mtime=0)
    )
    tbl_file = _write(maps / "tbl.tsv", "from_id\tto_id\nS1\tG1\n")
    wp_set = cache / "sets" / "wikipathways.tsv.gz"
    wp_set.write_bytes(
        gzip.compress(
            b"term_id\tterm_name\tnamespace\tgene_id\nWP1\tPathway\twikipathways\tG1\n", mtime=0
        )
    )
    _write(cache / "organism_profile.json", json.dumps({"code": code, "profile_key": "custom"}))

    manifest = {
        "step": "annotation_resources",
        "organism": "custom",
        "code": code,
        "name": "Toy organism",
        "created": "2026-01-02T03:04:05Z",
        "pins": {
            "configured": {"ensembl_release": "115"},
            "ensembl_release": "115",
            "ensembl_url": "https://example.org/pins/release-115/toy.gtf",
        },
        "annotation": {
            "table": "annotation.tsv",
            "sha256": _sha(ann_tsv),
            "bytes": ann_tsv.stat().st_size,
            "sources": [
                {
                    "role": "custom_gtf",
                    "source_url": "https://example.org/pins/release-115/toy.gtf",
                    "release": "115",
                    "release_source": "pinned",
                    "fetched_utc": "2026-01-02T03:04:05Z",
                    "sha256": _sha(gtf),
                    "source_file": "resources/annotation_cache/_raw/toy.gtf",
                }
            ],
            "tool": "RTrans annotation_resources; R 4.5.0",
        },
        "collections": {
            "go_bp": {
                "status": "ok",
                "n_terms": 1,
                "n_genes": 1,
                "provenance": {
                    "source_url": "https://example.org/pins/release-115/toy.gtf",
                    "release": "115",
                    "fetched_utc": "2026-01-02T03:04:05Z",
                    "collection_file": "sets/go_bp.tsv.gz",
                    "collection_sha256": _sha(go_file),
                    "sources": [
                        {
                            "role": "custom_gtf",
                            "source_file": "resources/annotation_cache/_raw/toy.gtf",
                            "sha256": _sha(gtf),
                            "fetched_utc": "2026-01-02T03:04:05Z",
                            "release": "115",
                        }
                    ],
                },
            },
            "wikipathways": {
                "status": "ok",
                "provenance": {
                    "source_url": "https://data.wikipathways.org/current/gmt/file.gmt",
                    "release": "20260102",
                    "collection_file": "sets/wikipathways.tsv.gz",
                    "collection_sha256": _sha(wp_set),
                    "sources": [
                        {
                            "role": "wikipathways_gmt",
                            "source_file": "resources/wikipathways/wikipathways-current.gmt",
                            "meta_file": "resources/wikipathways/wikipathways-current.gmt.meta.json",
                            "sha256": _sha(gmt),
                        }
                    ],
                },
            },
        },
        "id_mappings": {
            "tbl": {
                "status": "ok (table mapping; 1 pairs)",
                "provenance": {
                    "collection_file": "id_mappings/tbl.tsv",
                    "collection_sha256": _sha(tbl_file),
                    "sources": [
                        {
                            "role": "id_mapping_source",
                            "source_file": "resources/annotation_cache/_raw/map.tsv",
                            "sha256": _sha(map_src),
                        }
                    ],
                },
            }
        },
    }
    _write(cache / "annotation.manifest.json", json.dumps(manifest, indent=2))
    return root


class AnnotationBundleTests(unittest.TestCase):
    def test_export_import_recreates_clean_cache_offline(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root = make_annotation_root(tmp / "source")
            bundle = tmp / "bundle.tar.gz"
            result = ab.export_bundle(root, "tst", bundle)
            self.assertTrue(result["ok"])
            self.assertGreater(result["file_count"], 5)
            self.assertTrue(bundle.is_file())

            # Bundle inventory contains cache + raw + wikipathways metadata.
            info = ab.verify_bundle(bundle)
            meta = info["meta"]
            paths = {e["path"] for e in meta["files"]}
            self.assertIn("resources/annotation_cache/tst/annotation.manifest.json", paths)
            self.assertIn("resources/annotation_cache/tst/annotation.tsv", paths)
            self.assertIn("resources/annotation_cache/tst/sets/go_bp.tsv.gz", paths)
            self.assertIn("resources/annotation_cache/_raw/toy.gtf", paths)
            self.assertIn("resources/annotation_cache/_raw/toy.gtf.meta.json", paths)
            self.assertIn("resources/wikipathways/wikipathways-current.gmt", paths)
            self.assertEqual(meta["organism"]["code"], "tst")
            self.assertEqual(meta["pins"]["ensembl_release"], "115")
            self.assertEqual(meta["content_sha256"], info["content_sha256"])

            # Clean-cache recreation: remove the whole cache, import offline,
            # verify byte-identical files and manifest collection checksums.
            before = {e["path"]: e["sha256"] for e in meta["files"]}
            fresh = tmp / "fresh"
            ab.import_bundle(fresh, bundle)
            self.assertEqual(ab.verify_bundle(bundle)["content_sha256"], meta["content_sha256"])
            for rel, expected_sha in before.items():
                restored = fresh / rel
                self.assertTrue(restored.is_file(), rel)
                self.assertEqual(ab.sha256_file(restored), expected_sha, rel)
            manifest = json.loads(
                (fresh / "resources/annotation_cache/tst/annotation.manifest.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(
                manifest["collections"]["go_bp"]["provenance"]["collection_sha256"],
                ab.sha256_file(fresh / "resources/annotation_cache/tst/sets/go_bp.tsv.gz"),
            )
            # Re-importing the same bundle into the same root is idempotent.
            again = ab.import_bundle(fresh, bundle)
            self.assertEqual(again["imported"], 0)
            self.assertEqual(again["skipped_identical"], meta["file_count"])

    def test_export_detects_cache_tamper_against_manifest_checksums(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root = make_annotation_root(tmp / "source")
            tsv = root / "resources" / "annotation_cache" / "tst" / "annotation.tsv"
            tsv.write_text(
                tsv.read_text(encoding="utf-8") + "G2\tsym2\tdesc\tprotein_coding\t2\n",
                encoding="utf-8",
            )
            with self.assertRaises(ab.AnnotationBundleError) as ctx:
                ab.export_bundle(root, "tst", tmp / "bundle.tar.gz")
            self.assertIn("checksum mismatch", str(ctx.exception))

    def test_export_requires_referenced_raw_source(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root = make_annotation_root(tmp / "source")
            (root / "resources" / "annotation_cache" / "_raw" / "toy.gtf").unlink()
            with self.assertRaises(ab.AnnotationBundleError) as ctx:
                ab.export_bundle(root, "tst", tmp / "bundle.tar.gz")
            self.assertIn("missing raw source", str(ctx.exception))

    def test_bundle_tamper_is_detected_on_import(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root = make_annotation_root(tmp / "source")
            bundle = tmp / "bundle.tar.gz"
            ab.export_bundle(root, "tst", bundle)
            # Re-pack the archive with a modified payload file but original manifest.
            extracted = tmp / "extracted"
            extracted.mkdir()
            with tarfile.open(bundle, "r:gz") as tar:
                tar.extractall(extracted, filter="data")
            target = (
                extracted / "files" / "resources" / "annotation_cache" / "tst" / "annotation.tsv"
            )
            original = target.read_bytes()
            target.write_bytes(b"X" * len(original))
            tampered = tmp / "tampered.tar.gz"
            with open(tampered, "wb") as fh:
                with gzip.GzipFile(filename="", mode="wb", fileobj=fh, mtime=0) as gz:
                    with tarfile.open(fileobj=gz, mode="w") as tar:
                        for path in sorted(extracted.rglob("*")):
                            if path.is_file():
                                arc = path.relative_to(extracted).as_posix()
                                tar.add(path, arcname=arc)
            with self.assertRaises(ab.AnnotationBundleError) as ctx:
                ab.verify_bundle(tampered)
            self.assertIn("sha256 mismatch", str(ctx.exception))
            with self.assertRaises(ab.AnnotationBundleError):
                ab.import_bundle(tmp / "fresh", tampered)

    def test_import_refuses_overwrite_without_force(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root = make_annotation_root(tmp / "source")
            bundle = tmp / "bundle.tar.gz"
            ab.export_bundle(root, "tst", bundle)
            dest = tmp / "dest"
            ab.import_bundle(dest, bundle)
            changed = dest / "resources" / "annotation_cache" / "tst" / "annotation.tsv"
            changed.write_text("different\n", encoding="utf-8")
            with self.assertRaises(ab.AnnotationBundleError) as ctx:
                ab.import_bundle(dest, bundle)
            self.assertIn("use --force", str(ctx.exception))
            forced = ab.import_bundle(dest, bundle, force=True)
            self.assertGreaterEqual(forced["imported"], 1)
            self.assertEqual(
                changed.read_text(encoding="utf-8"),
                (root / "resources" / "annotation_cache" / "tst" / "annotation.tsv").read_text(
                    encoding="utf-8"
                ),
            )

    def test_cli_export_verify_import_json(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root = make_annotation_root(tmp / "source")
            bundle = tmp / "cli-bundle.tar.gz"
            cli = ROOT / "bin" / "rtrans-annotation-bundle.py"

            def run(*args, expect=0):
                proc = subprocess.run(
                    [sys.executable, str(cli), "--root", str(root), "--json", *args],
                    capture_output=True,
                    text=True,
                    encoding="utf-8",
                )
                self.assertEqual(proc.returncode, expect, proc.stdout + proc.stderr)
                return json.loads(proc.stdout)

            exp = run("export", "--organism", "tst", "--out", str(bundle))
            self.assertTrue(exp["ok"])
            self.assertEqual(exp["organism"], "tst")
            ver = run("verify", "--bundle", str(bundle))
            self.assertTrue(ver["ok"])
            self.assertEqual(ver["content_sha256"], exp["content_sha256"])
            fresh_root = tmp / "fresh_root"
            imp_proc = subprocess.run(
                [
                    sys.executable,
                    str(cli),
                    "--root",
                    str(fresh_root),
                    "--json",
                    "import",
                    "--bundle",
                    str(bundle),
                ],
                capture_output=True,
                text=True,
                encoding="utf-8",
            )
            self.assertEqual(imp_proc.returncode, 0, imp_proc.stdout + imp_proc.stderr)
            imp = json.loads(imp_proc.stdout)
            self.assertTrue(imp["ok"])
            self.assertTrue(
                (fresh_root / "resources/annotation_cache/tst/annotation.manifest.json").is_file()
            )


if __name__ == "__main__":
    unittest.main()
