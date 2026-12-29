"""Regression tests for P1 findings from the 821f972 architecture audit."""

import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import gene_families as gf
from test_gene_families import make_org, write_annotation


class AuditP1RegressionTests(unittest.TestCase):
    def test_import_orthogroups_accepts_eggnog_query_header_and_single_species_wide(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_annotation(root, "bench", [("G1", "S1", ""), ("G2", "S2", ""), ("G3", "S3", "")])
            org = make_org("custom", "bench")
            egg = root / "eggnog.tsv"
            egg.write_text(
                "#query\tseed_ortholog\teggNOG_OGs\n"
                "G1\tS1\tOG1@1|root,OG2@2759|Bacteria\n"
                "G2\tS2\tOG3@1|root\n",
                encoding="utf-8", newline="\n",
            )
            manifest, payload = gf.generate_gene_families(
                root, organism=org,
                config={"gene_families": {"sources": ["import_orthogroups"], "import_orthogroups": "eggnog.tsv"}},
            )
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["sources"][0]["format"], "eggnog")
            self.assertEqual({(r["family_id"], r["gene_id"]) for r in payload["rows"]}, {("OG2", "G1"), ("OG3", "G2")})

            single = root / "orthogroups_single_species.tsv"
            single.write_text("Orthogroup\tsp1\nOG1\tG1, G2\n", encoding="utf-8", newline="\n")
            manifest2, payload2 = gf.generate_gene_families(
                root, organism=org,
                config={"gene_families": {"sources": ["import_orthogroups"], "import_orthogroups": "orthogroups_single_species.tsv"}},
            )
            self.assertEqual(manifest2["status"], "ok")
            self.assertEqual(manifest2["sources"][0]["format"], "orthofinder_wide")
            self.assertEqual({(r["family_id"], r["gene_id"]) for r in payload2["rows"]}, {("OG1", "G1"), ("OG1", "G2")})

            # Leading comment lines before the detected header must not be
            # parsed as data rows (no spurious unmapped counter).
            comment_single = root / "orthogroups_comment.tsv"
            comment_single.write_text(
                "# exported table\n\nOrthogroup\tsp1\nOG1\tG1, G2\n",
                encoding="utf-8", newline="\n",
            )
            manifest3, payload3 = gf.generate_gene_families(
                root, organism=org,
                config={"gene_families": {"sources": ["import_orthogroups"], "import_orthogroups": "orthogroups_comment.tsv"}},
            )
            self.assertEqual(manifest3["status"], "ok")
            self.assertEqual(manifest3["sources"][0]["format"], "orthofinder_wide")
            self.assertEqual(manifest3["sources"][0]["n_unmapped_members"], 0)
            self.assertEqual({(r["family_id"], r["gene_id"]) for r in payload3["rows"]}, {("OG1", "G1"), ("OG1", "G2")})

            # Generic single-'#' comments before the real eggNOG #query header.
            egg_comment = root / "eggnog_comment.tsv"
            egg_comment.write_text(
                "# tool comment\n#query\tseed_ortholog\teggNOG_OGs\n"
                "G1\tS1\tOG1@1|root,OG2@2759|Bacteria\n",
                encoding="utf-8", newline="\n",
            )
            manifest4, payload4 = gf.generate_gene_families(
                root, organism=org,
                config={"gene_families": {"sources": ["import_orthogroups"], "import_orthogroups": "eggnog_comment.tsv"}},
            )
            self.assertEqual(manifest4["status"], "ok")
            self.assertEqual(manifest4["sources"][0]["format"], "eggnog")
            self.assertEqual({(r["family_id"], r["gene_id"]) for r in payload4["rows"]}, {("OG2", "G1")})

    def test_shared_db_import_normalizes_suffixes_and_rejects_empty(self):
        import json
        import gene_family_db as gfdb
        from test_gene_family_shared_db import write_fasta

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            proteomes = root / "proteomes"
            proteomes.mkdir()
            write_fasta(proteomes / "alpha.faa", [("AT1G01010.1", "M" + "A" * 20), ("AT1G01020.1", "M" + "C" * 20)])
            species_table = root / "species.tsv"
            species_table.write_text(
                "profile_key\tcode\tname\ttaxid\tassembly\tannotation_release\t"
                "fasta_path\tgene_id_regex\tstrip_version\torthofinder_column\n"
                f"alpha\talp\tAlpha test\t1\tasm1\trel1\t{proteomes / 'alpha.faa'}\t\tfalse\talpha\n",
                encoding="utf-8",
            )
            orthogroups = root / "Orthogroups.tsv"
            orthogroups.write_text("Orthogroup\talpha\nOG0000001\tAT1G01010.1, AT1G01020.1\n", encoding="utf-8", newline="\n")
            species, errors = gfdb._read_species_table(species_table)
            self.assertFalse(errors)
            db_dir = root / "db_suffix"
            manifest = gfdb.build_shared_family_db(
                species, out_dir=db_dir, release="suffix_release", orthogroups_tsv=orthogroups,
                created="2026-01-01T00:00:00+00:00",
            )
            self.assertEqual(manifest["n_memberships"], 2)
            self.assertEqual(manifest["parse_stats"]["n_unmapped"], 0)
            self.assertTrue(gfdb.validate_shared_family_db(db_dir)["ok"])
            members = (db_dir / "members.tsv").read_text(encoding="utf-8")
            self.assertIn("\tAT1G01010\t", members)
            self.assertNotIn("\tAT1G01010.1\t", members)

            # Partial unmapped references are kept explicit as a warning.
            partial = root / "Orthogroups_partial.tsv"
            partial.write_text(
                "Orthogroup\talpha\nOG0000001\tAT1G01010.1\nOG0000002\tMISSING.1\n",
                encoding="utf-8", newline="\n",
            )
            partial_manifest = gfdb.build_shared_family_db(
                species, out_dir=root / "db_partial", release="partial_release",
                orthogroups_tsv=partial, created="2026-01-01T00:00:00+00:00",
            )
            self.assertEqual(partial_manifest["n_memberships"], 1)
            self.assertEqual(partial_manifest["parse_stats"]["n_unmapped"], 1)
            self.assertTrue(any("did not match collapsed proteomes" in w
                                for w in partial_manifest["warnings"]),
                            partial_manifest["warnings"])

            # An explicit FASTA-header regex (e.g. Ensembl gene: tag) must not
            # prevent normalization of bare protein IDs in Orthogroups cells.
            tag_fasta = proteomes / "alpha_tag.faa"
            write_fasta(tag_fasta, [
                ("AT1G01010.1 gene:AT1G01010", "M" + "A" * 20),
                ("AT1G01020.1 gene:AT1G01020", "M" + "C" * 20),
            ])
            tag_species_table = root / "species_tag.tsv"
            tag_species_table.write_text(
                "profile_key\tcode\tname\ttaxid\tassembly\tannotation_release\t"
                "fasta_path\tgene_id_regex\tstrip_version\torthofinder_column\n"
                f"alpha\talp\tAlpha test\t1\tasm1\trel1\t{tag_fasta}\tgene:(\\S+)\tfalse\talpha\n",
                encoding="utf-8",
            )
            tag_species, tag_errors = gfdb._read_species_table(tag_species_table)
            self.assertFalse(tag_errors)
            tag_db = root / "db_tag"
            tag_manifest = gfdb.build_shared_family_db(
                tag_species, out_dir=tag_db, release="tag_release",
                orthogroups_tsv=orthogroups, created="2026-01-01T00:00:00+00:00",
            )
            self.assertEqual(tag_manifest["n_memberships"], 2)
            tag_members = (tag_db / "members.tsv").read_text(encoding="utf-8")
            self.assertIn("\tAT1G01010\t", tag_members)
            self.assertNotIn("AT1G01010.1\t", tag_members)

            bad = root / "Orthogroups_bad.tsv"
            bad.write_text("Orthogroup\talpha\nOG0000001\tNOT_IN_PROTEOME.1\n", encoding="utf-8", newline="\n")
            with self.assertRaisesRegex(ValueError, "no usable memberships"):
                gfdb.build_shared_family_db(
                    species, out_dir=root / "db_empty", release="empty_release", orthogroups_tsv=bad,
                    created="2026-01-01T00:00:00+00:00",
                )

            member_path = db_dir / "members.tsv"
            header = member_path.read_text(encoding="utf-8").splitlines()[0] + "\n"
            member_path.write_text(header, encoding="utf-8", newline="\n")
            manifest_path = db_dir / "manifest.json"
            manifest_obj = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest_obj["n_memberships"] = 0
            manifest_obj["file_sizes"]["members.tsv"] = member_path.stat().st_size
            manifest_obj["file_sha256"]["members.tsv"] = gfdb._sha256_file(member_path)
            manifest_path.write_text(json.dumps(manifest_obj), encoding="utf-8")
            invalid = gfdb.validate_shared_family_db(db_dir)
            self.assertFalse(invalid["ok"])
            self.assertIn("no memberships", " ".join(invalid["errors"]))

    def test_auto_shared_db_direct_failure_triggers_diamond_fallback(self):
        from test_gene_family_shared_db import make_shared_db, write_fasta

        expected_reasons = {
            "sha_mismatch": "proteome_sha256_mismatch",
            "zero_mapped": "zero_mapped_memberships",
        }
        for case in ("sha_mismatch", "zero_mapped"):
            with self.subTest(case=case), tempfile.TemporaryDirectory() as td:
                root = Path(td)
                db_dir, _ = make_shared_db(root)
                alpha_fasta = root / "proteomes" / "alpha.faa"
                if case == "sha_mismatch":
                    write_annotation(root, "alp", ["g1", "g2", "g3"])
                    query = root / "query_mismatch.faa"
                    write_fasta(query, [("g1.t1", "M" + "W" * 20), ("g2.t1", "M" + "C" * 20), ("g3.t1", "M" + "D" * 20)])
                    proteins_fasta = str(query)
                else:
                    write_annotation(root, "alp", ["x1", "x2"])
                    proteins_fasta = str(alpha_fasta)
                org = {"profile_key": "alpha", "code": "alp", "name": "Alpha test", "kingdom": "plant", "legacy": False, "proteins_fasta": proteins_fasta}
                cfg = {"gene_families": {"sources": "auto", "shared_db": {"path": str(db_dir), "diamond": {"executable": "rtrans-no-such-diamond"}, "fallback_de_novo": {"enabled": False}}}}
                manifest, _payload = gf.generate_gene_families(root, organism=org, config=cfg, created="2026-01-02T00:00:00+00:00")
                self.assertEqual(manifest["resolved_sources"][:2], [gf.SHARED_DB_SOURCE, gf.SHARED_DB_DIAMOND_SOURCE])
                self.assertEqual(manifest["sources"][0]["source"], gf.SHARED_DB_SOURCE)
                self.assertIn(manifest["sources"][0]["status"], {"unavailable", "empty"})
                self.assertEqual(manifest["sources"][0]["fallback_reason"], expected_reasons[case])
                self.assertEqual(manifest["sources"][1]["source"], gf.SHARED_DB_DIAMOND_SOURCE)
                self.assertEqual(manifest["sources"][1]["fallback_from"], gf.SHARED_DB_SOURCE)
                self.assertEqual(manifest["sources"][1]["fallback_reason"], expected_reasons[case])
                self.assertEqual(
                    manifest["fallbacks"],
                    [{"from": gf.SHARED_DB_SOURCE, "to": gf.SHARED_DB_DIAMOND_SOURCE,
                      "reason": expected_reasons[case]}],
                )
                self.assertTrue(any("falling back to" in w for w in manifest["warnings"]), manifest["warnings"])
                self.assertEqual(manifest["status"], "unavailable")

    def test_explicit_sources_and_unrelated_errors_do_not_trigger_fallback(self):
        from test_gene_family_shared_db import make_shared_db, write_fasta

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db_dir, _ = make_shared_db(root)
            write_annotation(root, "alp", ["g1", "g2"])
            query = root / "query_mismatch.faa"
            write_fasta(query, [("g1.t1", "M" + "W" * 20), ("g2.t1", "M" + "C" * 20)])
            org = {"profile_key": "alpha", "code": "alp", "name": "Alpha test",
                   "kingdom": "plant", "legacy": False, "proteins_fasta": str(query)}
            # Explicit direct-only sources remain authoritative: no fallback.
            explicit_cfg = {
                "gene_families": {
                    "sources": [gf.SHARED_DB_SOURCE],
                    "shared_db": {"path": str(db_dir), "fallback_de_novo": {"enabled": True}},
                }
            }
            manifest, _ = gf.generate_gene_families(
                root, organism=org, config=explicit_cfg,
                created="2026-01-02T00:00:00+00:00",
            )
            self.assertEqual(manifest["resolved_sources"], [gf.SHARED_DB_SOURCE])
            self.assertEqual([s["source"] for s in manifest["sources"]], [gf.SHARED_DB_SOURCE])
            self.assertEqual(manifest["fallbacks"], [])
            self.assertFalse(any("falling back" in w for w in manifest["warnings"]), manifest["warnings"])

            # Unrelated provider error (unreadable members.tsv) must not be
            # masked as a DIAMOND fallback in auto mode.
            (db_dir / "members.tsv").unlink()
            auto_cfg = {
                "gene_families": {
                    "sources": "auto",
                    "shared_db": {"path": str(db_dir), "fallback_de_novo": {"enabled": True}},
                }
            }
            # Matching proteome SHA so the provider reaches the unreadable
            # members.tsv path instead of the SHA-mismatch fallback path.
            org_flags = dict(org, proteins_fasta=str(root / "proteomes" / "alpha.faa"))
            manifest_err, _ = gf.generate_gene_families(
                root, organism=org_flags, config=auto_cfg,
                created="2026-01-02T00:00:00+00:00",
            )
            self.assertEqual(manifest_err["resolved_sources"], [gf.SHARED_DB_SOURCE])
            self.assertEqual(manifest_err["sources"][0]["status"], "error")
            self.assertEqual(manifest_err["fallbacks"], [])
            self.assertFalse(any("falling back" in w for w in manifest_err["warnings"]), manifest_err["warnings"])


if __name__ == "__main__":
    unittest.main()
