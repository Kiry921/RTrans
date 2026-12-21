import json
import os
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import gene_families as gf  # noqa: E402
import gene_family_db as gfdb  # noqa: E402
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import _validate_gene_families_config  # noqa: E402


def write_annotation(root, code, genes):
    cache = Path(root) / "resources" / "annotation_cache" / code
    cache.mkdir(parents=True, exist_ok=True)
    with open(cache / "annotation.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("gene_id\tsymbol\tentrez\n")
        for g in genes:
            fh.write(f"{g}\t{g}\tNA\n")
    (cache / "annotation.manifest.json").write_text(
        json.dumps({"step": "annotation_resources", "code": code, "collections": {}}),
        encoding="utf-8",
    )


def write_fasta(path, records):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for header, seq in records:
            fh.write(f">{header}\n{seq}\n")


def make_shared_db(root, *, with_beta=True):
    root = Path(root)
    proteomes = root / "proteomes"
    proteomes.mkdir(parents=True, exist_ok=True)
    write_fasta(
        proteomes / "alpha.faa",
        [
            ("g1.t1", "M" + "A" * 20),
            ("g1.t2", "M" + "A" * 5),  # shorter isoform must be ignored
            ("g2.t1", "M" + "C" * 20),
            ("g3.t1", "M" + "D" * 20),
            ("g4.t1", "M" + "H" * 20),
        ],
    )
    write_fasta(
        proteomes / "beta.faa",
        [
            ("geneA", "M" + "E" * 20),
            ("geneB", "M" + "F" * 20),
            ("geneC", "M" + "G" * 20),
        ],
    )
    species_table = root / "species.tsv"
    lines = [
        "profile_key\tcode\tname\ttaxid\tassembly\tannotation_release\tfasta_path\tgene_id_regex\tstrip_version\torthofinder_column",
        f"alpha\talp\tAlpha test\t1\tasm1\trel1\t{proteomes / 'alpha.faa'}\t^(g\\d+)\\.t\\d+$\tfalse\talpha",
    ]
    if with_beta:
        lines.append(
            f"beta\tbet\tBeta test\t2\tasm2\trel2\t{proteomes / 'beta.faa'}\t\tfalse\tbeta"
        )
    species_table.write_text("\n".join(lines) + "\n", encoding="utf-8")
    orthogroups = root / "Orthogroups.tsv"
    og_lines = ["Orthogroup\talpha\tbeta" if with_beta else "Orthogroup\talpha"]
    og_lines.append("OG0000001\tg1, g2\tgeneA, geneC" if with_beta else "OG0000001\tg1, g2")
    og_lines.append("OG0000002\tg3\tgeneB" if with_beta else "OG0000002\tg3")
    orthogroups.write_text("\n".join(og_lines) + "\n", encoding="utf-8")
    db_dir = root / "shared_db"
    species, errors = gfdb._read_species_table(species_table)
    assert not errors, errors
    manifest = gfdb.build_shared_family_db(
        species,
        out_dir=db_dir,
        release="test_release",
        orthogroups_tsv=orthogroups,
        created="2026-01-01T00:00:00+00:00",
    )
    return db_dir, manifest


def write_mock_diamond(root, hits):
    """Create an executable mock diamond script controlled by a JSON hit map."""
    if os.name == "nt":
        return None
    root = Path(root)
    hits_file = root / "mock_diamond_hits.json"
    hits_file.write_text(json.dumps(hits), encoding="utf-8")
    script = root / "mock_diamond.py"
    script.write_text(
        """#!/usr/bin/env python3
import json
import sys
from pathlib import Path

args = sys.argv[1:]
hits_file = Path(__file__).with_name("mock_diamond_hits.json")
if not args:
    sys.exit(1)
if args[0] in ("--version", "-v", "-h"):
    print("diamond version 2.1.11-mock")
    sys.exit(0)
if args[0] == "makedb":
    db = args[args.index("-d") + 1]
    Path(db + ".dmnd").write_text("mock dmnd\\n", encoding="utf-8")
    sys.exit(0)
if args[0] == "blastp":
    query = args[args.index("--query") + 1]
    out = args[args.index("--out") + 1]
    data = json.loads(hits_file.read_text(encoding="utf-8"))
    qids = set()
    for line in Path(query).read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            qids.add(line[1:].split()[0])
    rows = []
    for q in sorted(qids):
        for h in data.get(q, []):
            rows.append("\\t".join(str(x) for x in [
                q, h["subject"], h.get("pident", 90.0), h.get("length", 100),
                0, 0, 1, 100, 1, 100, h.get("evalue", 1e-10),
                h.get("bitscore", 100.0), h.get("qlen", 100), h.get("slen", 100),
            ]))
    Path(out).write_text("\\n".join(rows) + ("\\n" if rows else ""), encoding="utf-8")
    sys.exit(0)
sys.exit(2)
""",
        encoding="utf-8",
    )
    script.chmod(script.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return script


class SharedGeneFamilyDbTests(unittest.TestCase):
    def test_build_validate_and_cli(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db_dir, manifest = make_shared_db(root)
            self.assertEqual(manifest["release"], "test_release")
            self.assertEqual(manifest["n_species"], 2)
            self.assertEqual(manifest["n_families"], 2)
            self.assertEqual(manifest["n_genes"], 7)
            self.assertEqual(manifest["n_memberships"], 6)
            self.assertEqual(manifest["n_unassigned_genes"], 1)
            # Longest isoform is kept; primary FASTA uses gene IDs.
            primary = (db_dir / "primary_proteomes" / "alpha.faa").read_text(encoding="utf-8")
            self.assertIn(">g1\n", primary)
            seqs = {}
            current = None
            for line in primary.splitlines():
                if line.startswith(">"):
                    current = line[1:]
                    seqs[current] = ""
                elif current:
                    seqs[current] += line
            self.assertEqual(seqs["g1"], "M" + "A" * 20)
            self.assertEqual(seqs["g4"], "M" + "H" * 20)
            ref_headers = [
                line[1:].strip()
                for line in (db_dir / "reference_proteins.faa").read_text(encoding="utf-8").splitlines()
                if line.startswith(">")
            ]
            self.assertIn("alpha|g1", ref_headers)
            self.assertIn("beta|geneA", ref_headers)
            res = gfdb.validate_shared_family_db(db_dir)
            self.assertTrue(res["ok"], res["errors"])
            self.assertEqual(res["counts"]["n_families"], 2)
            self.assertEqual(res["counts"]["n_memberships"], 6)
            # CLI wrapper
            cli = ROOT / "bin" / "rtrans-gene-family-db"
            proc = subprocess.run(
                [sys.executable, str(cli), "validate", "--db", str(db_dir)],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"])
            # CLI build from an imported Orthogroups.tsv
            cli_db = root / "cli_db"
            built = subprocess.run(
                [
                    sys.executable, str(cli), "build",
                    "--species-table", str(root / "species.tsv"),
                    "--orthogroups-tsv", str(root / "Orthogroups.tsv"),
                    "--out-dir", str(cli_db),
                    "--release", "cli_release",
                ],
                capture_output=True, text=True,
            )
            self.assertEqual(built.returncode, 0, built.stdout + built.stderr)
            cli_manifest = json.loads((cli_db / "manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(cli_manifest["release"], "cli_release")
            self.assertTrue(gfdb.validate_shared_family_db(cli_db)["ok"])
            # Corrupting a file makes validation fail.
            (db_dir / "members.tsv").write_text("bad\n", encoding="utf-8")
            bad = gfdb.validate_shared_family_db(db_dir)
            self.assertFalse(bad["ok"])

    def test_direct_lookup_provider(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db_dir, _ = make_shared_db(root)
            write_annotation(root, "alp", ["g1", "g2", "g3"])
            org = {
                "profile_key": "alpha", "code": "alp", "name": "Alpha test",
                "kingdom": "plant", "legacy": False,
            }
            cfg = {"gene_families": {"shared_db": str(db_dir), "sources": "auto"}}
            manifest, payload = gf.generate_gene_families(
                root, organism=org, config=cfg, created="2026-01-02T00:00:00+00:00"
            )
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["resolved_sources"], [gf.SHARED_DB_SOURCE])
            self.assertEqual(manifest["default_source"], gf.SHARED_DB_SOURCE)
            rows = payload["rows"]
            self.assertEqual(
                [(r["family_id"], r["gene_id"]) for r in rows],
                [("OG0000001", "g1"), ("OG0000001", "g2"), ("OG0000002", "g3")],
            )
            src = manifest["sources"][0]
            self.assertEqual(src["source"], gf.SHARED_DB_SOURCE)
            self.assertEqual(src["status"], "ok")
            self.assertEqual(src["source_version"], "test_release")
            self.assertTrue(src["direct_lookup"])
            self.assertEqual(src["registry_id"], "alpha")
            self.assertEqual(manifest["options"]["shared_db"]["path"], str(db_dir))

    @unittest.skipIf(os.name == "nt", "mock executable uses POSIX shebang")
    def test_diamond_projection_ambiguous_and_unmapped(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db_dir, _ = make_shared_db(root)
            write_annotation(root, "kuban_h1", ["g1", "g2", "g3", "g4"])
            query = root / "query.faa"
            write_fasta(
                query,
                [
                    ("g1.t1", "M" + "Q" * 20),
                    ("g2.t1", "M" + "R" * 20),
                    ("g3.t1", "M" + "S" * 20),
                    ("g4.t1", "M" + "T" * 20),
                ],
            )
            diamond = write_mock_diamond(
                root,
                {
                    "g1.t1": [{"subject": "alpha|g1", "bitscore": 200}],
                    "g2.t1": [{"subject": "beta|geneA", "bitscore": 180}],
                    "g3.t1": [
                        {"subject": "alpha|g1", "bitscore": 150},
                        {"subject": "alpha|g3", "bitscore": 145},
                    ],
                    # g4.t1 has no hits -> unmapped
                },
            )
            org = {
                "profile_key": "custom", "code": "kuban_h1", "name": "Custom test",
                "kingdom": "plant", "legacy": False, "proteins_fasta": str(query),
            }
            cfg = {
                "gene_families": {
                    "sources": "auto",
                    "shared_db": {
                        "path": str(db_dir),
                        "diamond": {"executable": str(diamond), "threads": 2, "bitscore_ratio": 0.8},
                        "fallback_de_novo": {"enabled": False},
                    },
                }
            }
            manifest, payload = gf.generate_gene_families(
                root, organism=org, config=cfg, created="2026-01-02T00:00:00+00:00"
            )
            self.assertEqual(manifest["resolved_sources"], [gf.SHARED_DB_DIAMOND_SOURCE])
            self.assertEqual(manifest["status"], "ok")
            src = manifest["sources"][0]
            self.assertEqual(src["source"], gf.SHARED_DB_DIAMOND_SOURCE)
            self.assertEqual(src["n_genes"], 2)
            self.assertEqual(src["n_unmapped_members"], 1)
            self.assertEqual(src["n_ambiguous_members"], 1)
            self.assertEqual(src["n_mapped_genes"], 2)
            self.assertEqual(src["n_ambiguous_genes"], 1)
            self.assertEqual(src["n_unmapped_genes"], 1)
            self.assertEqual(
                [(r["family_id"], r["gene_id"]) for r in payload["rows"]],
                [("OG0000001", "g1"), ("OG0000001", "g2")],
            )
            # Second run reuses cached DB and BLAST hits.
            manifest2, payload2 = gf.generate_gene_families(
                root, organism=org, config=cfg, created="2026-01-03T00:00:00+00:00"
            )
            src2 = manifest2["sources"][0]
            self.assertTrue(src2["db_cache_hit"])
            self.assertTrue(src2["hits_cache_hit"])
            self.assertEqual(payload2["rows"], payload["rows"])

    @unittest.skipIf(os.name == "nt", "mock executable uses POSIX shebang")
    def test_hybrid_de_novo_fallback_connected_components(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db_dir, _ = make_shared_db(root)
            write_annotation(root, "kuban_h1", ["g1", "g2", "g3"])
            query = root / "query.faa"
            write_fasta(
                query,
                [
                    ("g1.t1", "M" + "Q" * 20),
                    ("g2.t1", "M" + "R" * 20),
                    ("g3.t1", "M" + "S" * 20),
                ],
            )
            # No hits to shared DB; de novo fallback sees gene-level query IDs
            # (g1, g2, g3) and finds one g1-g2 edge; mcl is intentionally
            # unavailable so connected components are used with a warning.
            diamond = write_mock_diamond(
                root,
                {"g1": [{"subject": "g2", "bitscore": 120}]},
            )
            org = {
                "profile_key": "custom", "code": "kuban_h1", "name": "Custom test",
                "kingdom": "plant", "legacy": False, "proteins_fasta": str(query),
            }
            cfg = {
                "gene_families": {
                    "sources": "auto",
                    "shared_db": {
                        "path": str(db_dir),
                        "diamond": {"executable": str(diamond), "threads": 2},
                        "fallback_de_novo": {
                            "enabled": True,
                            "executable": str(diamond),
                            "mcl_executable": str(root / "missing_mcl"),
                            "min_cluster_size": 2,
                        },
                    },
                }
            }
            manifest, payload = gf.generate_gene_families(
                root, organism=org, config=cfg, created="2026-01-02T00:00:00+00:00"
            )
            self.assertEqual(
                manifest["resolved_sources"],
                [gf.SHARED_DB_DIAMOND_SOURCE, gf.DIAMOND_SELF_SOURCE],
            )
            by_source = {s["source"]: s for s in manifest["sources"]}
            self.assertEqual(by_source[gf.SHARED_DB_DIAMOND_SOURCE]["n_genes"], 0)
            self.assertEqual(by_source[gf.DIAMOND_SELF_SOURCE]["n_genes"], 2)
            self.assertEqual(by_source[gf.DIAMOND_SELF_SOURCE]["clustering_method"], "connected_components")
            self.assertTrue(any("MCL executable not found" in w for w in by_source[gf.DIAMOND_SELF_SOURCE]["warnings"]))
            self_genes = sorted(r["gene_id"] for r in payload["rows"] if r["family_source"] == gf.DIAMOND_SELF_SOURCE)
            self.assertEqual(self_genes, ["g1", "g2"])
            self.assertTrue(all(r["family_id"].startswith("self_cluster_") for r in payload["rows"]))

    def test_config_validation_and_plan_inputs(self):
        good = {
            "gene_families": {
                "shared_db": {
                    "path": "resources/gene_family_db/test",
                    "diamond": {"threads": 8, "evalue": 1e-5, "mode": "sensitive"},
                    "fallback_de_novo": {"enabled": True, "min_cluster_size": 2},
                },
                "query_fasta": "proteins.faa",
            }
        }
        self.assertEqual(_validate_gene_families_config(good), [])
        bad = {
            "gene_families": {
                "shared_db": {
                    "path": "db",
                    "bogus": 1,
                    "diamond": {"threads": 0, "mode": "bad", "pident": 101},
                }
            }
        }
        errs = _validate_gene_families_config(bad)
        self.assertTrue(any("unknown `gene_families.shared_db` key" in e for e in errs))
        self.assertTrue(any("threads" in e for e in errs))
        self.assertTrue(any("mode" in e for e in errs))
        self.assertTrue(any("pident" in e for e in errs))

        cfg = {
            "species": "other",
            "results_dir": "results",
            "samples": "config/samples.tsv",
            "counts": {"dir": "counts_data", "suffix": ".tsv"},
            "models": [{"name": "M1", "slug": "m1"}],
            "gene_families": {
                "shared_db": {"path": "resources/gene_family_db/test"},
                "query_fasta": "proteins.faa",
            },
        }
        plan = build_analysis_plan(cfg, ROOT)
        gf_inputs = plan["steps"]["gene_families"]["inputs"]
        self.assertIn("resources/gene_family_db/test/manifest.json", gf_inputs)
        self.assertIn("resources/gene_family_db/test/reference_proteins.faa", gf_inputs)
        self.assertIn("proteins.faa", gf_inputs)


if __name__ == "__main__":
    unittest.main()
