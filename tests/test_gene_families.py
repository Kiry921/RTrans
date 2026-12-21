import gzip
import io
import json
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import gene_families as gf  # noqa: E402
import gene_lookup as gl  # noqa: E402
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import (  # noqa: E402
    _validate_gene_families_config,
    _validate_overview_config,
)


def write_annotation(root, code, rows, *, collections=None):
    cache = Path(root) / "resources" / "annotation_cache" / code
    cache.mkdir(parents=True, exist_ok=True)
    with open(cache / "annotation.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("gene_id\tsymbol\tentrez\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")
    manifest = {
        "step": "annotation_resources",
        "code": code,
        "collections": collections or {},
    }
    (cache / "annotation.manifest.json").write_text(json.dumps(manifest), encoding="utf-8")


def make_org(profile_key, code, **extra):
    org = {
        "profile_key": profile_key,
        "code": code,
        "name": profile_key,
        "kingdom": "plant",
        "legacy": False,
    }
    org.update(extra)
    return org


def fake_download(mapping):
    calls = []

    def _fake(url, dest, timeout=gf.DEFAULT_TIMEOUT):
        calls.append(url)
        for needle, content in mapping.items():
            if needle in url:
                dest = Path(dest)
                dest.parent.mkdir(parents=True, exist_ok=True)
                if isinstance(content, bytes):
                    dest.write_bytes(content)
                else:
                    dest.write_text(content, encoding="utf-8", newline="\n")
                return {
                    "http_status": 200,
                    "final_url": url,
                    "last_modified": "Mon, 01 Jan 2026 00:00:00 GMT",
                }
        raise RuntimeError(f"unexpected URL in test: {url}")

    return _fake, calls


class GeneFamiliesProviderTests(unittest.TestCase):
    def test_hgnc_gene_groups_multi_membership_cache_and_provenance(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_annotation(
                root,
                "hsa",
                [
                    ("G1", "TP53", "7157"),
                    ("G2", "MDM2", "4193"),
                    ("G3", "CDK2", "1017"),
                ],
            )
            hgnc = (
                "symbol\tgene_group\tgene_group_id\tensembl_gene_id\tentrez_id\n"
                "TP53\tp53 family|Tumor protein p53\tHGNC:1|HGNC:2\tENSG1\t7157\n"
                "MDM2\tp53 family\tHGNC:1\tENSG2\t4193\n"
                "CDK2\tCDK family\tHGNC:3\tENSG3\t1017\n"
                "UNKNOWN\tOrphan family\tHGNC:9\tENSG999\t0\n"
            )
            fake, calls = fake_download({"hgnc_complete_set": hgnc})
            org = make_org("human", "hsa", ensembl={"source": "ensembl", "dir": "homo_sapiens"})
            with mock.patch.object(gf, "_http_download", side_effect=fake):
                manifest, payload = gf.generate_gene_families(
                    root,
                    organism=org,
                    config={"gene_families": {"sources": ["hgnc_gene_groups"]}},
                    created="2026-01-01T00:00:00+00:00",
                )
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["default_source"], "hgnc_gene_groups")
            src = manifest["sources"][0]
            self.assertEqual(src["status"], "ok")
            self.assertEqual(src["n_families"], 3)
            self.assertEqual(src["n_genes"], 3)
            self.assertEqual(src["n_memberships"], 4)
            self.assertEqual(src["n_unmapped_members"], 1)
            self.assertEqual(src["source_url"], gf.HGNC_URL)
            self.assertEqual(len(src["sha256"]), 64)
            rows = payload["rows"]
            self.assertEqual(
                [(r["family_id"], r["gene_id"]) for r in rows],
                [("HGNC:1", "G1"), ("HGNC:1", "G2"), ("HGNC:2", "G1"), ("HGNC:3", "G3")],
            )
            self.assertTrue(all(r["gene_symbol"] for r in rows))
            self.assertEqual(len(calls), 1)
            # Results are manifest-declared with matching sizes.
            out = root / "results" / "gene_families"
            for rel in manifest["files"]:
                self.assertTrue((out / rel).is_file())
                self.assertEqual(manifest["file_sizes"][rel], (out / rel).stat().st_size)
            self.assertEqual(manifest["created"], "2026-01-01T00:00:00+00:00")
            # Second run reuses the cached raw file offline.
            with mock.patch.object(
                gf, "_http_download", side_effect=RuntimeError("network disabled")
            ):
                manifest2, payload2 = gf.generate_gene_families(
                    root,
                    organism=org,
                    config={"gene_families": {"sources": ["hgnc_gene_groups"]}},
                    created="2026-01-02T00:00:00+00:00",
                )
            self.assertEqual(manifest2["status"], "ok")
            self.assertEqual(payload2["rows"], rows)
            self.assertTrue(manifest2["sources"][0]["cache_hit"])

    def test_ensembl_paralogues_connected_components_and_release(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_annotation(
                root,
                "ath",
                [
                    ("AT1G01010", "A1", ""),
                    ("AT2G18060", "A2", ""),
                    ("AT4G36160", "A3", ""),
                    ("AT1G71930", "B1", ""),
                    ("AT5G66300", "B2", ""),
                ],
            )
            registry = (
                '<MartRegistry><MartURLLocation database="plants_mart_63" '
                'displayName="Ensembl Plants Genes 63" host="plants.ensembl.org" '
                'name="plants_mart" visible="1" /></MartRegistry>'
            )
            bm = (
                "Gene stable ID\tParalogue gene stable ID\tParalogue homology type\n"
                "AT1G01010\tAT2G18060\tother_paralog\n"
                "AT2G18060\tAT4G36160\tother_paralog\n"
                "AT1G71930\tAT5G66300\tother_paralog\n"
                "AT4G36160\tAT2G18060\tother_paralog\n"
            )
            fake, calls = fake_download({"type=registry": registry, "query=": bm})
            org = make_org(
                "arabidopsis", "ath", ensembl={"source": "plants", "dir": "arabidopsis_thaliana"}
            )
            with mock.patch.object(gf, "_http_download", side_effect=fake):
                manifest, payload = gf.generate_gene_families(
                    root,
                    organism=org,
                    config={
                        "gene_families": {"sources": ["ensembl_paralogues"], "ensembl_release": 63}
                    },
                    created="2026-01-01T00:00:00+00:00",
                )
            self.assertEqual(manifest["status"], "ok")
            src = manifest["sources"][0]
            self.assertEqual(src["release"], 63)
            self.assertEqual(src["dataset"], "athaliana_eg_gene")
            self.assertEqual(src["status"], "ok")
            self.assertEqual(src["n_families"], 2)
            families = {r["family_id"]: set() for r in payload["rows"]}
            for row in payload["rows"]:
                families[row["family_id"]].add(row["gene_id"])
            self.assertEqual(set(families["AT1G01010"]), {"AT1G01010", "AT2G18060", "AT4G36160"})
            self.assertEqual(set(families["AT1G71930"]), {"AT1G71930", "AT5G66300"})
            query_urls = [u for u in calls if "query=" in u]
            self.assertEqual(len(query_urls), 1)
            from urllib.parse import unquote

            decoded = unquote(query_urls[0])
            self.assertIn("athaliana_eg_gene", decoded)
            self.assertIn("athaliana_eg_paralog_ensembl_gene", decoded)
            self.assertIn("plants_mart", decoded)
            # Cache reuse avoids both registry and query downloads.
            with mock.patch.object(
                gf, "_http_download", side_effect=RuntimeError("network disabled")
            ):
                manifest2, _ = gf.generate_gene_families(
                    root,
                    organism=org,
                    config={
                        "gene_families": {"sources": ["ensembl_paralogues"], "ensembl_release": 63}
                    },
                )
            self.assertEqual(manifest2["status"], "ok")

    def test_ensembl_release_mismatch_is_explicit_error(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_annotation(root, "ath", [("AT1G01010", "A1", "")])
            registry = (
                '<MartRegistry><MartURLLocation database="plants_mart_63" '
                'displayName="Ensembl Plants Genes 63" host="plants.ensembl.org" '
                'name="plants_mart" visible="1" /></MartRegistry>'
            )
            fake, _ = fake_download({"type=registry": registry})
            org = make_org(
                "arabidopsis", "ath", ensembl={"source": "plants", "dir": "arabidopsis_thaliana"}
            )
            with mock.patch.object(gf, "_http_download", side_effect=fake):
                manifest, _ = gf.generate_gene_families(
                    root,
                    organism=org,
                    config={
                        "gene_families": {"sources": ["ensembl_paralogues"], "ensembl_release": 999}
                    },
                )
            self.assertEqual(manifest["status"], "unavailable")
            self.assertEqual(manifest["sources"][0]["status"], "error")
            self.assertIn("does not match", manifest["sources"][0]["status_detail"])

    def test_amaranth_eggnog_and_pfam_from_archive(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_annotation(
                root,
                "amahy",
                [
                    ("gene1", "AH1", ""),
                    ("gene2", "AH2", ""),
                ],
            )
            raw_dir = root / "resources" / "annotation_cache" / "_raw"
            raw_dir.mkdir(parents=True)
            member = "Ahypo_v3/functional_annotation/eggnog_mapper/ann.tsv"
            text = (
                "## eggNOG-mapper comments\n"
                "#query\ttaxid\teggNOG_OGs\tPFAMs\n"
                "gene1.1\t28502\tCOG0001@1|root,COG0001@2759|Eukaryota\tPF00001,PF00002\n"
                "gene2.1\t28502\tCOG0002@1|root,COG0002@2759|Eukaryota\tPF00001\n"
                "geneX\t28502\tCOG9999@1|root\t-\n"
            )
            archive = raw_dir / "Ahypo.tar.gz"
            with tarfile.open(archive, "w:gz") as tf:
                data = text.encode("utf-8")
                info = tarfile.TarInfo(member)
                info.size = len(data)
                tf.addfile(info, io.BytesIO(data))
            org = make_org(
                "amaranthus",
                "amahy",
                ensembl={
                    "source": "custom",
                    "filename": "Ahypo.tar.gz",
                    "url": "https://example.org/Ahypo.tar.gz",
                },
                functional_source={"type": "amaranth_gdb_v3", "eggnog_tsv": member},
            )
            manifest, payload = gf.generate_gene_families(
                root,
                organism=org,
                config={"gene_families": {"sources": ["eggnog_og", "pfam"]}},
            )
            self.assertEqual(manifest["status"], "ok")
            srcs = {s["source"]: s for s in manifest["sources"]}
            self.assertEqual(srcs["eggnog_og"]["status"], "ok")
            self.assertEqual(srcs["pfam"]["status"], "ok")
            self.assertEqual(srcs["eggnog_og"]["n_unmapped_members"], 1)
            rows = {(r["family_source"], r["family_id"], r["gene_id"]) for r in payload["rows"]}
            self.assertIn(("eggnog_og", "COG0001", "gene1"), rows)
            self.assertIn(("eggnog_og", "COG0002", "gene2"), rows)
            self.assertIn(("pfam", "PF00001", "gene1"), rows)
            self.assertIn(("pfam", "PF00001", "gene2"), rows)
            self.assertIn(("pfam", "PF00002", "gene1"), rows)
            self.assertEqual(srcs["eggnog_og"]["source_url"], "https://example.org/Ahypo.tar.gz")

    def test_mapman_bins_from_annotation_cache(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_annotation(
                root,
                "bench",
                [("G1", "S1", ""), ("G2", "S2", "")],
                collections={"mapman": {"status": "ok (test)", "source_url": "MapMan test"}},
            )
            sets = root / "resources" / "annotation_cache" / "bench" / "sets"
            sets.mkdir(parents=True)
            with gzip.open(sets / "mapman.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
                fh.write("term_id\tterm_name\tnamespace\tgene_id\n")
                fh.write("MapMan:1\tPhotosynthesis\tmapman\tG1\n")
                fh.write("MapMan:1\tPhotosynthesis\tmapman\tG2\n")
            org = make_org("custom", "bench", gene_sets=["mapman"])
            manifest, payload = gf.generate_gene_families(
                root,
                organism=org,
                config={"gene_families": {"sources": "auto"}},
            )
            self.assertEqual(manifest["resolved_sources"], ["mapman_bin"])
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["n_families"], 1)
            self.assertEqual({r["gene_id"] for r in payload["rows"]}, {"G1", "G2"})
            self.assertEqual(manifest["sources"][0]["source"], "mapman_bin")

    def test_custom_table_tsv_and_gmt_cached_offline(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_annotation(root, "bench", [("G1", "S1", ""), ("G2", "S2", ""), ("G3", "S3", "")])
            custom = root / "families.tsv"
            custom.write_text(
                "family_id\tfamily_name\tgene_id\n"
                "F1\tKinase family\tG1.2\n"
                "F1\tKinase family\ts2\n"
                "F2\tOther\tG3;G9\n",
                encoding="utf-8",
                newline="\n",
            )
            org = make_org("custom", "bench")
            manifest, payload = gf.generate_gene_families(
                root,
                organism=org,
                config={
                    "gene_families": {"sources": ["custom_table"], "custom_table": "families.tsv"}
                },
            )
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["sources"][0]["status"], "ok")
            got = {(r["family_id"], r["gene_id"]) for r in payload["rows"]}
            self.assertEqual(got, {("F1", "G1"), ("F1", "G2"), ("F2", "G3")})
            self.assertEqual(manifest["sources"][0]["n_unmapped_members"], 1)
            # Removing the local input still reuses the cached copy with a warning.
            custom.unlink()
            manifest2, payload2 = gf.generate_gene_families(
                root,
                organism=org,
                config={
                    "gene_families": {"sources": ["custom_table"], "custom_table": "families.tsv"}
                },
            )
            self.assertEqual(manifest2["status"], "ok")
            self.assertEqual(payload2["rows"], payload["rows"])
            self.assertTrue(any("using cached copy" in w for w in manifest2["warnings"]))
            # GMT input
            gmt = root / "families.gmt"
            gmt.write_text("GMT_FAM\tdescription\tG1\tG2\n", encoding="utf-8", newline="\n")
            manifest3, payload3 = gf.generate_gene_families(
                root,
                organism=org,
                config={
                    "gene_families": {"sources": ["custom_table"], "custom_table": "families.gmt"}
                },
            )
            self.assertEqual(manifest3["status"], "ok")
            self.assertEqual(
                {(r["family_id"], r["family_name"]) for r in payload3["rows"]},
                {("GMT_FAM", "description")},
            )

    def test_import_orthogroups_wide_and_long(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_annotation(root, "bench", [("G1", "S1", ""), ("G2", "S2", ""), ("G3", "S3", "")])
            wide = root / "Orthogroups.tsv"
            wide.write_text(
                "Orthogroup\tsp1\tsp2\nOG1\tG1, G2\tG3\nOG2\tG9\tG9\n",
                encoding="utf-8",
                newline="\n",
            )
            org = make_org("custom", "bench")
            manifest, payload = gf.generate_gene_families(
                root,
                organism=org,
                config={
                    "gene_families": {
                        "sources": ["import_orthogroups"],
                        "import_orthogroups": "Orthogroups.tsv",
                    }
                },
            )
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["sources"][0]["format"], "orthofinder_wide")
            self.assertEqual(
                {(r["family_id"], r["gene_id"]) for r in payload["rows"]},
                {("OG1", "G1"), ("OG1", "G2"), ("OG1", "G3")},
            )
            self.assertEqual(manifest["sources"][0]["n_unmapped_members"], 2)
            long_file = root / "orthogroups_long.tsv"
            long_file.write_text(
                "family_id\tgene_id\nFAM_A\tG1\nFAM_A\tG2\n", encoding="utf-8", newline="\n"
            )
            manifest2, payload2 = gf.generate_gene_families(
                root,
                organism=org,
                config={
                    "gene_families": {
                        "sources": ["import_orthogroups"],
                        "import_orthogroups": "orthogroups_long.tsv",
                    }
                },
            )
            self.assertEqual(manifest2["sources"][0]["format"], "long")
            self.assertEqual(
                {(r["family_id"], r["gene_id"]) for r in payload2["rows"]},
                {("FAM_A", "G1"), ("FAM_A", "G2")},
            )

    def test_auto_sources_by_organism(self):
        options = {
            "sources_mode": "auto",
            "sources": None,
            "custom_table": None,
            "import_orthogroups": None,
        }
        self.assertEqual(
            gf.auto_sources(make_org("human", "hsa", ensembl={"dir": "homo_sapiens"}), options),
            ["hgnc_gene_groups"],
        )
        self.assertEqual(
            gf.auto_sources(
                make_org(
                    "arabidopsis",
                    "ath",
                    ensembl={"dir": "arabidopsis_thaliana"},
                    gene_sets=["go_bp", "mapman"],
                ),
                options,
            ),
            ["ensembl_paralogues", "mapman_bin"],
        )
        self.assertEqual(
            gf.auto_sources(
                make_org(
                    "amaranthus",
                    "amahy",
                    functional_source={"type": "amaranth_gdb_v3"},
                ),
                options,
            ),
            ["eggnog_og", "pfam", "mapman_bin"],
        )
        self.assertEqual(gf.auto_sources(make_org("custom", "bench"), options), [])
        self.assertEqual(
            gf.auto_sources(
                make_org("linum", "lus"),
                {
                    "sources_mode": "auto",
                    "sources": None,
                    "custom_table": "f.tsv",
                    "import_orthogroups": "o.tsv",
                },
            ),
            ["custom_table", "import_orthogroups"],
        )

    def test_unavailable_sources_and_config_errors(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_annotation(root, "bench", [("G1", "S1", "")])
            org = make_org("custom", "bench")
            manifest, payload = gf.generate_gene_families(
                root,
                organism=org,
                config={"gene_families": {"sources": "auto"}},
            )
            self.assertEqual(manifest["status"], "unavailable")
            self.assertEqual(payload["rows"], [])
            self.assertEqual(manifest["resolved_sources"], [])
            out = root / "results" / "gene_families"
            self.assertEqual(
                (out / "gene_families.tsv").read_text(encoding="utf-8").strip(),
                "\t".join(gf.FAMILY_COLUMNS),
            )
            self.assertTrue(
                any("no external gene-family source resolved" in w for w in manifest["warnings"])
            )
            # Missing annotation cache yields explicit unavailable entries.
            org_missing = make_org("human", "hsa", ensembl={"dir": "homo_sapiens"})
            manifest_missing, _ = gf.generate_gene_families(
                root,
                organism=org_missing,
                config={"gene_families": {"sources": ["hgnc_gene_groups"]}},
            )
            self.assertEqual(manifest_missing["status"], "unavailable")
            self.assertIn(
                "annotation cache unavailable", manifest_missing["sources"][0]["status_detail"]
            )
            # Unknown source names are rejected by option validation.
            with self.assertRaises(ValueError):
                gf.normalize_options({"gene_families": {"sources": ["does_not_exist"]}})
            # min_family_size filters small families deterministically.
            gmt = root / "f.gmt"
            gmt.write_text("SMALL\tdesc\tG1\nBIG\tdesc\tG1\tG2\n", encoding="utf-8", newline="\n")
            manifest_small, payload_small = gf.generate_gene_families(
                root,
                organism=org,
                config={
                    "gene_families": {
                        "sources": ["custom_table"],
                        "custom_table": "f.gmt",
                        "min_family_size": 2,
                    }
                },
            )
            self.assertEqual(manifest_small["n_families"], 0)
            self.assertEqual(manifest_small["status"], "empty")
            self.assertEqual(manifest_small["filtered_small_families"], 2)

    def test_gene_lookup_reads_generated_family_outputs(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            write_annotation(root, "bench", [("G1", "S1", ""), ("G2", "S2", "")])
            (root / "families.tsv").write_text(
                "family_id\tfamily_name\tgene_id\nF1\tKinases\tG1\nF1\tKinases\tG2\n",
                encoding="utf-8",
                newline="\n",
            )
            org = make_org("custom", "bench")
            manifest, payload = gf.generate_gene_families(
                root,
                organism=org,
                config={
                    "gene_families": {"sources": ["custom_table"], "custom_table": "families.tsv"}
                },
            )
            self.assertEqual(manifest["status"], "ok")
            genes = {
                "G1": {"gene_id": "G1", "symbol": "S1", "families": []},
                "G2": {"gene_id": "G2", "symbol": "S2", "families": []},
            }
            warnings = []
            info = gl.load_gene_families(root, root / "results", genes, warnings)
            self.assertTrue(info["status"].startswith("ok"), info)
            self.assertEqual(info["n_genes_mapped"], 2)
            self.assertEqual(info["n_memberships"], 2)
            memberships = info["entries"]["G1"]
            self.assertEqual(len(memberships), 1)
            rec = memberships[0]
            self.assertEqual(rec["family_source"], "custom_table")
            self.assertEqual(rec["family_id"], "F1")
            self.assertEqual(rec["family_name"], "Kinases")
            self.assertEqual(rec["anchor"], gl._family_anchor("custom_table", "F1"))
            self.assertEqual(warnings, [])

    def test_plan_and_config_validation_for_new_steps(self):
        cfg = {
            "species": "human",
            "organism": "human",
            "results_dir": "results",
            "models": [{"name": "M1", "slug": "m1"}],
        }
        plan = build_analysis_plan(cfg, ROOT)
        self.assertTrue(plan["steps"]["gene_families"]["enabled"])
        self.assertTrue(plan["steps"]["overview"]["enabled"])
        self.assertIn("gene_families", plan["dependencies"]["gene_lookup"])
        self.assertIn("overview", plan["enabled_steps"])
        outputs = plan["steps"]["overview"]["results_outputs"]
        for rel in (
            "index.html",
            "overview/overview.manifest.json",
            "overview/overview_data.json",
            "overview/findings.tsv",
            "overview/findings.json",
            "overview/family_summary.tsv",
        ):
            self.assertIn(rel, outputs)
        self.assertIn("results/index.html", plan["steps"]["overview"]["outputs"])
        top = [x["step"] for x in plan["expected_outputs"]["top_manifests"]]
        self.assertIn("gene_families", top)
        self.assertIn("overview", top)
        self.assertIn("gene_families.smk", (ROOT / "Snakefile").read_text(encoding="utf-8"))
        off_plan = build_analysis_plan(
            {**cfg, "steps": {"gene_families": False, "overview": False}}, ROOT
        )
        self.assertFalse(off_plan["steps"]["gene_families"]["enabled"])
        self.assertFalse(off_plan["steps"]["overview"]["enabled"])
        self.assertEqual(off_plan["skip_reasons"]["gene_families"]["code"], "disabled_by_config")
        self.assertEqual(off_plan["skip_reasons"]["overview"]["code"], "disabled_by_config")
        custom_plan = build_analysis_plan(
            {
                **cfg,
                "gene_families": {
                    "sources": ["custom_table"],
                    "custom_table": "config/families.tsv",
                },
            },
            ROOT,
        )
        gf_step = custom_plan["steps"]["gene_families"]
        self.assertIn("config/families.tsv", gf_step["inputs"])
        self.assertEqual(
            custom_plan["inputs"]["gene_families"]["custom_table"], "config/families.tsv"
        )
        # Validation blocks
        self.assertEqual(_validate_gene_families_config({"gene_families": {"sources": "auto"}}), [])
        self.assertEqual(
            _validate_gene_families_config(
                {
                    "gene_families": {
                        "sources": ["hgnc_gene_groups"],
                        "ensembl_release": 116,
                        "refresh": False,
                    }
                }
            ),
            [],
        )
        self.assertTrue(
            any(
                "unknown source" in e
                for e in _validate_gene_families_config({"gene_families": {"sources": ["nope"]}})
            )
        )
        self.assertTrue(
            any(
                "must be" in e
                for e in _validate_gene_families_config(
                    {"gene_families": {"timeout": 0, "min_family_size": 0, "bogus": 1}}
                )
            )
        )
        self.assertTrue(
            any(
                "steps.gene_families" in e
                for e in _validate_gene_families_config({"steps": {"gene_families": "yes"}})
            )
        )
        self.assertEqual(
            _validate_overview_config({"overview": {"padj_threshold": 0.05, "lfc_threshold": 1.0}}),
            [],
        )
        self.assertTrue(
            any(
                "padj_threshold" in e
                for e in _validate_overview_config({"overview": {"padj_threshold": 1.5}})
            )
        )
        self.assertTrue(
            any(
                "lfc_threshold" in e
                for e in _validate_overview_config({"overview": {"lfc_threshold": -1}})
            )
        )
        self.assertTrue(
            any(
                "max_gene_findings" in e
                for e in _validate_overview_config({"overview": {"max_gene_findings": 0}})
            )
        )
        self.assertTrue(
            any("unknown" in e for e in _validate_overview_config({"overview": {"oops": 1}}))
        )
        self.assertTrue(
            any(
                "steps.overview" in e for e in _validate_overview_config({"steps": {"overview": 1}})
            )
        )

    def test_check_results_scan_mode_validates_new_step_directories(self):
        with tempfile.TemporaryDirectory() as td:
            res = Path(td) / "results"
            (res / "models").mkdir(parents=True)
            gf_dir = res / "gene_families"
            gf_dir.mkdir(parents=True)
            (gf_dir / "gene_families.tsv").write_text("family_id\tgene_id\n", encoding="utf-8")
            (gf_dir / "family_index.tsv").write_text("family_id\tn_genes\n", encoding="utf-8")
            gf_files = {
                "gene_families.tsv": (gf_dir / "gene_families.tsv").stat().st_size,
                "family_index.tsv": (gf_dir / "family_index.tsv").stat().st_size,
            }
            (gf_dir / "gene_families.manifest.json").write_text(
                json.dumps(
                    {
                        "step": "gene_families",
                        "status": "ok",
                        "files": list(gf_files),
                        "file_sizes": gf_files,
                    }
                ),
                encoding="utf-8",
            )
            ov_dir = res / "overview"
            ov_dir.mkdir(parents=True)
            (ov_dir / "overview_data.json").write_text("{}\n", encoding="utf-8")
            ov_sizes = {"overview_data.json": (ov_dir / "overview_data.json").stat().st_size}
            (ov_dir / "overview.manifest.json").write_text(
                json.dumps(
                    {
                        "step": "overview",
                        "status": "ok",
                        "files": ["overview_data.json"],
                        "file_sizes": ov_sizes,
                    }
                ),
                encoding="utf-8",
            )
            (res / "index.html").write_text("<html>overview</html>", encoding="utf-8")
            script = ROOT / "bin" / "check_results.py"
            r = subprocess.run(
                [sys.executable, str(script), "--results", str(res)],
                capture_output=True,
                text=True,
                cwd=ROOT,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(gene_families)", r.stdout)
            self.assertIn("(overview)", r.stdout)
            # Stale file in overview dir is detected.
            (ov_dir / "stale.tsv").write_text("x\n", encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(script), "--results", str(res)],
                capture_output=True,
                text=True,
                cwd=ROOT,
            )
            self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
            self.assertIn("not listed in manifest", r.stdout)


if __name__ == "__main__":
    unittest.main()
