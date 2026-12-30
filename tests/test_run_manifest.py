import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import run_manifest as run_manifest_module  # noqa: E402
from run_manifest import (  # noqa: E402
    RUN_MANIFEST_FILENAME,
    RUN_MANIFEST_KIND,
    RUN_MANIFEST_SCHEMA_VERSION,
    canonical_json,
    collect_git_info,
    export_rocrate,
    load_run_manifest,
    sha256_file,
    sha256_text,
    validate_run_manifest,
    verify_manifest_integrity,
    write_run_manifest,
)

CHECK_RUN = ROOT / "bin" / "check_run.py"
CHECK_RESULTS = ROOT / "bin" / "check_results.py"


def make_project(tmp: Path, env_yaml=True):
    root = tmp / "project"
    (root / "config").mkdir(parents=True)
    (root / "workflow" / "scripts").mkdir(parents=True)
    (root / "workflow" / "envs").mkdir(parents=True)
    (root / "samples.tsv").write_text(
        "Sample names\tCondition\ns1\tcontrol\ns2\ttreatment\n", encoding="utf-8"
    )
    (root / "counts").mkdir()
    (root / "counts" / "s1.txt").write_text("gene_id\tcount\ng1\t10\n", encoding="utf-8")
    (root / "counts" / "s2.txt").write_text("gene_id\tcount\ng1\t12\n", encoding="utf-8")
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "samples.tsv",
        "counts": {"dir": "counts", "suffix": ".txt", "table": None},
        "models": [{"name": "M1", "slug": "m1"}],
        "steps": {"run_manifest": True},
    }
    cfg_path = root / "config" / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
    if env_yaml:
        (root / "workflow" / "envs" / "rtrans.yaml").write_text(
            "name: demo\n"
            "channels:\n  - conda-forge\n"
            "dependencies:\n  - python=3.12\n  - r-base=4.5\n",
            encoding="utf-8",
        )
    return root, cfg, cfg_path


def make_plan(skip_reasons=None, annotation_manifest=None):
    return {
        "schema_version": 1,
        "organism": {
            "profile_key": "human", "code": "hsa", "name": "Homo sapiens",
            "kingdom": "animal", "legacy": True,
        },
        "profile_source": {
            "path": "workflow/organisms.yaml", "sha256": "1" * 64, "resolved": True,
        },
        "models": [{"name": "M1", "slug": "m1"}],
        "model_slugs": ["m1"],
        "steps": {},
        "enabled_steps": ["modern_de", "run_manifest"],
        "dependencies": {"run_manifest": ["modern_de"]},
        "skip_reasons": skip_reasons if skip_reasons is not None else {
            "wgcna": {"code": "disabled_by_config",
                      "detail": "steps.wgcna=false (default)"},
        },
        "inputs": {
            "samples": "samples.tsv",
            "counts": {"resolved_inputs": ["counts/*.txt"]},
            "modern_de": {"features": ["deseq2"], "gene_sets": ["H"]},
        },
        "expected_outputs": {
            "model_manifests": {
                "m1": {"modern": "models/m1/modern/modern_de.manifest.json"}
            },
            "top_manifests": [
                {"label": "(run_manifest)", "step": "run_manifest",
                 "path": "run_manifest.json"},
            ],
            "reports": [],
        },
        "resources": {
            "organism_profiles": {"file": "workflow/organisms.yaml"},
            "annotation": {
                "path": "resources/annotation_cache/hsa/annotation.manifest.json",
                "exists": annotation_manifest is not None,
                "sha256": "2" * 64 if annotation_manifest else None,
                "manifest": annotation_manifest,
            },
            "wikipathways": {"gmt_file": "resources/wikipathways/x.gmt", "exists": False},
        },
    }


def write_run(root, cfg, plan, results_dir=None, **kwargs):
    kwargs.setdefault("config_files", [root / "config" / "config.yaml"])
    kwargs.setdefault("options", {"collect_r_packages": False})
    kwargs.setdefault("output_path", (results_dir or root / "results") / RUN_MANIFEST_FILENAME)
    return write_run_manifest(
        root, cfg, results_dir=results_dir, plan=plan, **kwargs
    )


class RunManifestProvenanceTests(unittest.TestCase):
    def test_new_run_manifest_fields_provenance_and_warnings(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg, cfg_path = make_project(tmp)
            res = root / "results"
            art = res / "models" / "m1" / "de.tsv"
            art.parent.mkdir(parents=True)
            art.write_text("gene\tlogFC\ng1\t1.5\n", encoding="utf-8")
            # DESeq2 fallback manifest, QC warning and annotation coverage statuses.
            modern_manifest = res / "models" / "m1" / "modern" / "modern_de.manifest.json"
            modern_manifest.parent.mkdir(parents=True)
            modern_manifest.write_text(json.dumps({
                "step": "modern_de",
                "deseq2_shrinkage": {
                    "requested": "apeglm", "actual": "MLE", "fallback": True,
                    "reason": "contrast has no equivalent coefficient",
                    "output_file": "de_deseq2_mle.tsv",
                },
                "counts_validation": {
                    "fractional_counts": {"policy": "round", "n_values": 2}
                },
            }), encoding="utf-8")
            qc_dir = res / "qc"
            qc_dir.mkdir(parents=True)
            (qc_dir / "warning_summary.tsv").write_text(
                "warning_code\tseverity\tcategory\ttarget\tmetric\tvalue\tthreshold\tmessage\n"
                "low_library_factor\twarning\tsample\ts1\tlibrary_size\t5\t100\tlow library size\n",
                encoding="utf-8",
            )
            cov_dir = res / "annotation_coverage"
            cov_dir.mkdir(parents=True)
            (cov_dir / "annotation_coverage.manifest.json").write_text(json.dumps({
                "step": "annotation_coverage",
                "unavailable_sources": ["go_bp"],
                "input_universe_status": "ok (counts.table)",
            }), encoding="utf-8")
            (cov_dir / "annotation_coverage.tsv").write_text(
                "source\tcollection\tstatus\tstatus_reason\n"
                "GO\tgo_bp\tnot available (not configured)\tmissing\n",
                encoding="utf-8",
            )
            ann_manifest = {
                "step": "annotation_resources",
                "organism": "human",
                "collections": {
                    "go_bp": {"status": "ok", "n_terms": 10, "n_genes": 100},
                    "kegg": {"status": "skipped (download failed)",
                             "n_terms": 0, "n_genes": 0},
                },
            }
            plan = make_plan(annotation_manifest=ann_manifest)
            validation_report = {
                "valid": True,
                "override": {"mode": "replacement_experiment",
                             "experiment_override_files": ["trial.yaml"],
                             "changed_experiment_keys": ["models"]},
                "waivers": [{"scope": "consistency",
                             "reason": "replacement experiment override"}],
                "checks": [
                    {"name": "schema", "status": "passed"},
                    {"name": "consistency", "status": "waived",
                     "detail": "replacement experiment override"},
                ],
            }
            result = write_run(
                root, cfg, plan, results_dir=res,
                validation_report=validation_report,
            )
            m = result["manifest"]
            validate_run_manifest(m)
            self.assertEqual(m["schema_version"], RUN_MANIFEST_SCHEMA_VERSION)
            self.assertEqual(m["kind"], RUN_MANIFEST_KIND)
            self.assertEqual(m["mode"], "new")
            self.assertEqual(m["status"], "completed")
            self.assertIsNone(m["parent_run_id"])
            self.assertEqual(len(m["experiment_fingerprint"]), 64)
            self.assertEqual(m["resolved_config"], cfg)
            self.assertEqual(
                m["resolved_config_sha256"],
                sha256_text(canonical_json(cfg)),
            )
            self.assertEqual(
                m["analysis_plan"]["sha256"],
                sha256_text(canonical_json(plan)),
            )
            self.assertEqual(m["analysis_plan"]["enabled_steps"],
                             ["modern_de", "run_manifest"])
            archive = res / "runs" / m["run_id"]
            self.assertTrue((archive / "run_manifest.json").exists())
            self.assertTrue((archive / "analysis_plan.json").exists())
            self.assertTrue((archive / "resolved_config.json").exists())
            self.assertTrue((archive / "environment.lock.yaml").exists())
            self.assertEqual(
                json.loads((archive / "analysis_plan.json").read_text(encoding="utf-8")),
                plan,
            )
            # Git is explicitly unavailable in a temporary non-repo directory.
            self.assertFalse(m["git"]["available"])
            self.assertIsNone(m["git"]["sha"])
            self.assertIsNone(m["git"]["dirty"])
            self.assertEqual(m["git"]["status"], "unavailable")
            self.assertTrue(m["git"]["reason"])
            # Environment lock and runtime versions.
            lock = m["environment"]["lock"]
            self.assertTrue(lock["available"])
            self.assertEqual(
                lock["sha256"],
                sha256_file(root / "workflow" / "envs" / "rtrans.yaml"),
            )
            self.assertIn("python=3.12", lock["dependencies"])
            self.assertIn("name: demo", lock["content"])
            self.assertEqual(lock["archived_snapshot"],
                             f"runs/{m['run_id']}/environment.lock.yaml")
            self.assertEqual(m["environment"]["runtime"]["python"]["status"],
                             "available")
            self.assertEqual(m["environment"]["runtime"]["r"]["status"],
                             "not_collected")
            self.assertEqual(
                m["package_versions"]["python"]["pyyaml"]["status"], "available"
            )
            self.assertEqual(m["package_versions"]["r"]["status"], "not_collected")
            # Annotation versions and package versions.
            self.assertEqual(m["annotation_versions"]["organism"]["code"], "hsa")
            self.assertEqual(
                m["annotation_versions"]["collections"]["go_bp"]["status"], "ok"
            )
            self.assertEqual(
                m["annotation_versions"]["annotation_manifest"]["sha256"], "2" * 64
            )
            # Inputs and artifacts checksums.
            input_roles = {e["role"] for e in m["inputs"]["files"]}
            self.assertIn("samples", input_roles)
            self.assertIn("counts", input_roles)
            self.assertIn("config_file", input_roles)
            artifacts = {e["path"]: e for e in m["artifacts"]["files"]}
            self.assertIn("models/m1/de.tsv", artifacts)
            self.assertEqual(
                artifacts["models/m1/de.tsv"]["sha256"], sha256_file(art)
            )
            self.assertNotIn(RUN_MANIFEST_FILENAME, artifacts)
            self.assertFalse(
                any(p.startswith("runs/") for p in artifacts)
            )
            # Timings always measure manifest generation; Snakemake metadata
            # is explicitly unavailable when absent.
            self.assertIsInstance(
                m["timings"]["manifest_generation_seconds"], (int, float)
            )
            self.assertFalse(m["timings"]["snakemake"]["available"])
            self.assertTrue(m["timings"]["snakemake"]["reason"])
            # Warnings and fallbacks.
            w_codes = {w["code"] for w in m["warnings"]}
            f_codes = {f["code"] for f in m["fallbacks"]}
            self.assertIn("step_skipped", w_codes)
            self.assertIn("validation_waiver", w_codes)
            self.assertIn("annotation_resource_status", w_codes)
            self.assertIn("qc_low_library_factor", w_codes)
            self.assertIn("annotation_source_unavailable", w_codes)
            self.assertIn("annotation_coverage_status", w_codes)
            self.assertIn("fractional_counts_rounded", w_codes)
            self.assertIn("replacement_experiment_override", w_codes)
            self.assertIn("validation_waiver", f_codes)
            self.assertIn("deseq2_shrinkage_mle", f_codes)
            self.assertEqual(m["validation"]["valid"], True)
            self.assertTrue((res / "runs" / "index.json").exists())
            self.assertTrue((res / "runs" / "active_run.json").exists())

    def test_cache_summary_aggregates_step_cache_infos_and_footprint(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg, _ = make_project(tmp)
            res = root / "results"
            modern_manifest = res / "models" / "m1" / "modern" / "modern_de.manifest.json"
            modern_manifest.parent.mkdir(parents=True)
            modern_manifest.write_text(json.dumps({
                "step": "modern_de",
                "counts_cache": {
                    "status": "hit", "mode": "auto", "input_bytes": 1000,
                    "cache_bytes": 200, "published": False,
                },
            }), encoding="utf-8")
            qc_dir = res / "qc"
            qc_dir.mkdir(parents=True)
            (qc_dir / "qc.manifest.json").write_text(json.dumps({
                "step": "qc",
                "counts_cache": {
                    "status": "miss", "mode": "auto", "input_bytes": 500,
                    "cache_bytes": 200, "published": True,
                },
            }), encoding="utf-8")
            wgcna_dir = res / "wgcna"
            wgcna_dir.mkdir(parents=True)
            (wgcna_dir / "wgcna.manifest.json").write_text(json.dumps({
                "step": "wgcna",
                "counts_cache": {
                    "status": "bypassed", "mode": "auto", "input_bytes": 250,
                    "cache_bytes": 0, "published": False,
                },
            }), encoding="utf-8")
            entry = root / "resources" / "cache" / "counts" / "key1"
            entry.mkdir(parents=True)
            (entry / "matrix.rds").write_bytes(b"x" * 10)
            (entry / "manifest.json").write_text(json.dumps({
                "kind": "rtrans_counts_cache", "cache_key": "key1",
                "matrix_file": "matrix.rds", "n_genes": 1, "n_samples": 1,
            }), encoding="utf-8")
            m = write_run(root, cfg, make_plan())["manifest"]
            cs = m["cache_summary"]
            self.assertEqual(cs["reads"], 3)
            self.assertEqual(cs["hits"], 1)
            self.assertEqual(cs["misses"], 1)
            self.assertEqual(cs["bypassed"], 1)
            self.assertEqual(cs["published_entries"], 1)
            self.assertEqual(cs["input_bytes_total"], 1750)
            self.assertEqual(cs["input_bytes_avoided_by_hits"], 1000)
            self.assertEqual(cs["footprint"]["entry_count"], 1)
            self.assertEqual(cs["footprint"]["valid_count"], 1)
            self.assertGreater(cs["footprint"]["total_bytes"], 0)

    def test_snakemake_metadata_timings_are_parsed(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg, _ = make_project(tmp)
            meta_dir = root / ".snakemake" / "metadata"
            meta_dir.mkdir(parents=True)
            (meta_dir / "job1").write_text(json.dumps({
                "rule": "modern_de", "jobid": 1,
                "starttime": 100.0, "endtime": 105.5,
                "output": ["results/models/m1/modern/modern_de.manifest.json"],
            }), encoding="utf-8")
            plan = make_plan()
            m = write_run(root, cfg, plan)["manifest"]
            sm = m["timings"]["snakemake"]
            self.assertTrue(sm["available"])
            self.assertEqual(sm["parsed_files"], 1)
            self.assertIn("modern_de", sm["rules"])
            self.assertAlmostEqual(sm["rules"]["modern_de"]["total_seconds"], 5.5, places=3)
            self.assertIn("modern_de", {j["rule"] for j in sm["jobs"]})

    def test_git_info_reports_repo_sha_and_dirty_state(self):
        info = collect_git_info(ROOT)
        # The repository may be a worktree; provenance is available and the
        # SHA is a real commit hash when git is installed.
        self.assertIn("available", info)
        if info["available"]:
            self.assertTrue(info["sha"] or info["status"] == "no_commit")
            self.assertIsInstance(info["dirty"], bool)
            self.assertEqual(info["status"], "ok" if info["sha"] else "no_commit")
        else:
            self.assertEqual(info["status"], "unavailable")
            self.assertTrue(info["reason"])
            self.assertIsNone(info["sha"])

    def test_collect_r_versions_parses_versions_and_balanced_r_code(self):
        captured = {}

        def fake_run(cmd, **kwargs):
            captured["code"] = cmd[-1]
            return SimpleNamespace(
                returncode=0,
                stdout="R\t4.5.3\nPKG\tDESeq2\t1.50.2\nPKG\tWGCNA\tNOT_INSTALLED\n",
                stderr="",
            )

        orig_which = run_manifest_module.shutil.which
        orig_run = run_manifest_module.subprocess.run
        try:
            run_manifest_module.shutil.which = lambda name: "Rscript"
            run_manifest_module.subprocess.run = fake_run
            r_info, packages = run_manifest_module._collect_r_versions()
        finally:
            run_manifest_module.shutil.which = orig_which
            run_manifest_module.subprocess.run = orig_run
        code = captured["code"]
        self.assertEqual(code.count("{"), code.count("}"))
        self.assertEqual(r_info, {"status": "available", "version": "4.5.3", "reason": None})
        self.assertEqual(packages["status"], "available")
        self.assertEqual(packages["packages"]["DESeq2"],
                         {"status": "available", "version": "1.50.2"})
        self.assertEqual(packages["packages"]["WGCNA"],
                         {"status": "not_installed", "version": None})

    def test_environment_missing_lock_is_explicit_not_silent(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg, _ = make_project(tmp, env_yaml=False)
            plan = make_plan()
            m = write_run(root, cfg, plan)["manifest"]
            lock = m["environment"]["lock"]
            self.assertFalse(lock["available"])
            self.assertIsNone(lock["sha256"])
            self.assertTrue(lock["reason"])
            self.assertEqual(m["environment"]["status"], "partial (lock unavailable)")

    def test_pinned_lockfile_is_recorded_archived_and_exported(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg, _ = make_project(tmp)
            lock_text = (
                "# platform: linux-64\n"
                "@EXPLICIT\n"
                "https://conda.anaconda.org/conda-forge/linux-64/"
                "python-3.12.1-h0_0.conda\n"
                "https://conda.anaconda.org/bioconda/noarch/"
                "diamond-2.1.11-h0_0.conda\n"
            )
            lock_path = (
                root / "workflow" / "envs" / "rtrans.lock.linux-64.txt"
            )
            lock_path.write_text(lock_text, encoding="utf-8")
            plan = make_plan()
            m = write_run(root, cfg, plan)["manifest"]
            pinned = m["environment"]["pinned_lock"]
            self.assertTrue(pinned["available"])
            self.assertEqual(
                pinned["path"], "workflow/envs/rtrans.lock.linux-64.txt"
            )
            self.assertEqual(pinned["sha256"], sha256_file(lock_path))
            self.assertEqual(pinned["format"], "conda-explicit")
            self.assertEqual(pinned["platform"], "linux-64")
            self.assertEqual(pinned["package_count"], 2)
            self.assertEqual(pinned["errors"], [])
            self.assertIsNone(pinned["reason"])
            self.assertIn("@EXPLICIT", pinned["content"])
            archive = root / "results" / "runs" / m["run_id"]
            archived = archive / "environment.pinned.lock.txt"
            self.assertTrue(archived.is_file())
            self.assertEqual(archived.read_text(encoding="utf-8"), lock_text)
            self.assertEqual(
                pinned["archived_snapshot"],
                f"runs/{m['run_id']}/environment.pinned.lock.txt",
            )
            self.assertEqual(
                m["archive"]["pinned_lock"],
                f"runs/{m['run_id']}/environment.pinned.lock.txt",
            )
            # The explicit lock is part of the workflow code hash inventory.
            code_paths = {f["path"] for f in m["software"]["workflow_code"]}
            self.assertIn(
                "workflow/envs/rtrans.lock.linux-64.txt", code_paths
            )
            out = root / "rocrate-lock"
            exp = export_rocrate(
                m, root / "results", out, include_artifacts=False
            )
            self.assertIn("environment.pinned.lock.txt", exp["files"])
            self.assertEqual(
                (out / "environment.pinned.lock.txt").read_text(encoding="utf-8"),
                lock_text,
            )


class RunManifestLifecycleTests(unittest.TestCase):
    def test_resume_vs_new_run_and_prior_runs_preserved(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg, _ = make_project(tmp)
            res = root / "results"
            plan = make_plan()
            # 1) start an incomplete run (e.g. interrupted pipeline)
            r1 = write_run(root, cfg, plan, results_dir=res, status="in_progress")
            m1 = r1["manifest"]
            self.assertEqual(m1["mode"], "new")
            self.assertEqual(m1["status"], "in_progress")
            self.assertIsNone(m1["completed_at"])
            self.assertIsNone(m1["parent_run_id"])
            (res / "artifact.tsv").write_text("a\n1\n", encoding="utf-8")
            # 2) retry resumes the same run ID
            r2 = write_run(root, cfg, plan, results_dir=res, status="completed")
            m2 = r2["manifest"]
            self.assertEqual(m2["run_id"], m1["run_id"])
            self.assertEqual(m2["mode"], "resume")
            self.assertEqual(m2["initial_mode"], "new")
            self.assertEqual(m2["resume_count"], 1)
            self.assertIsNone(m2["parent_run_id"])
            self.assertEqual(m2["status"], "completed")
            self.assertEqual(m2["reason"], "resume_incomplete")
            archive1 = res / "runs" / m1["run_id"] / "run_manifest.json"
            archive1_bytes = archive1.read_bytes()
            # 3) another invocation after completion creates a NEW run ID
            r3 = write_run(root, cfg, plan, results_dir=res, status="completed")
            m3 = r3["manifest"]
            self.assertNotEqual(m3["run_id"], m1["run_id"])
            self.assertEqual(m3["mode"], "new")
            self.assertEqual(m3["parent_run_id"], m1["run_id"])
            self.assertEqual(m3["reason"], "previous_run_completed")
            # prior run archive is untouched / accessible
            self.assertEqual(archive1.read_bytes(), archive1_bytes)
            self.assertEqual(
                load_run_manifest(res, run_id=m1["run_id"])["run_id"], m1["run_id"]
            )
            self.assertEqual(
                load_run_manifest(res)["run_id"], m3["run_id"]
            )
            index = json.loads((res / "runs" / "index.json").read_text(encoding="utf-8"))
            self.assertEqual([r["run_id"] for r in index["runs"]],
                             [m1["run_id"], m3["run_id"]])
            self.assertEqual(index["runs"][1]["parent_run_id"], m1["run_id"])
            # 4) changed experiment -> new run with experiment_changed reason
            cfg2 = dict(cfg)
            cfg2["models"] = [{"name": "M1", "slug": "m1"},
                              {"name": "M2", "slug": "m2"}]
            r4 = write_run(root, cfg2, plan, results_dir=res, status="completed")
            m4 = r4["manifest"]
            self.assertEqual(m4["mode"], "new")
            self.assertEqual(m4["parent_run_id"], m3["run_id"])
            self.assertEqual(m4["reason"], "experiment_changed")
            self.assertNotIn(m4["run_id"], {m1["run_id"], m3["run_id"]})
            self.assertTrue((res / "runs" / m1["run_id"]).is_dir())
            self.assertTrue((res / "runs" / m3["run_id"]).is_dir())
            index = json.loads((res / "runs" / "index.json").read_text(encoding="utf-8"))
            self.assertEqual(len(index["runs"]), 3)
            # 5) explicit resume validates experiment fingerprint
            with self.assertRaises(ValueError):
                write_run(root, cfg2, plan, results_dir=res, mode="resume",
                          run_id=m1["run_id"])
            r5 = write_run(root, cfg2, plan, results_dir=res, mode="resume",
                           run_id=m4["run_id"])
            m5 = r5["manifest"]
            self.assertEqual(m5["run_id"], m4["run_id"])
            self.assertEqual(m5["mode"], "resume")
            self.assertEqual(m5["reason"], "explicit_resume")
            self.assertEqual(m5["resume_count"], 1)
            # explicit resume of a completed run is allowed when requested,
            # explicit new run reusing an existing ID is rejected
            with self.assertRaises(ValueError):
                write_run(root, cfg2, plan, results_dir=res, mode="new",
                          run_id=m4["run_id"])

    def test_verify_artifacts_missing_and_same_size_modified(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg, _ = make_project(tmp)
            res = root / "results"
            res.mkdir(parents=True)
            (res / "a.tsv").write_text("abc", encoding="utf-8")
            (res / "b.tsv").write_text("12345", encoding="utf-8")
            m = write_run(root, cfg, make_plan(), results_dir=res)["manifest"]
            ok = verify_manifest_integrity(m, res)
            self.assertTrue(ok["ok"])
            self.assertEqual(ok["checked"], 2)
            self.assertEqual(ok["unchanged"], 2)
            self.assertEqual(ok["problems"], [])
            # same-size content modification must be detected by SHA-256
            (res / "a.tsv").write_text("xyz", encoding="utf-8")
            self.assertEqual((res / "a.tsv").stat().st_size, 3)
            v = verify_manifest_integrity(m, res)
            self.assertFalse(v["ok"])
            self.assertEqual([e["path"] for e in v["same_size_modified"]], ["a.tsv"])
            self.assertEqual(v["unchanged"], 1)
            self.assertTrue(any("same size" in p for p in v["problems"]))
            # size modification
            (res / "a.tsv").write_text("longer content", encoding="utf-8")
            v2 = verify_manifest_integrity(m, res)
            self.assertEqual([e["path"] for e in v2["size_changed"]], ["a.tsv"])
            # missing artifact
            (res / "b.tsv").unlink()
            v3 = verify_manifest_integrity(m, res)
            self.assertEqual([e["path"] for e in v3["missing"]], ["b.tsv"])
            self.assertTrue(any("missing artifact" in p for p in v3["problems"]))
            # extra file reported only with check_extras=True
            (res / "extra.tsv").write_text("old", encoding="utf-8")
            self.assertEqual(verify_manifest_integrity(m, res)["extra"], [])
            v4 = verify_manifest_integrity(m, res, check_extras=True)
            self.assertEqual(v4["extra"], ["extra.tsv"])
            self.assertFalse(v4["ok"])

    def test_validate_run_manifest_rejects_malformed_payloads(self):
        valid = {
            "schema_version": 1,
            "kind": "rtrans_run_manifest",
            "run_id": "run-x",
            "status": "completed",
            "experiment_fingerprint": "a" * 64,
            "resolved_config": {},
            "analysis_plan": {"sha256": "b" * 64},
            "git": {},
            "environment": {},
            "package_versions": {},
            "annotation_versions": {},
            "inputs": {},
            "artifacts": {"files": []},
            "timings": {},
            "warnings": [],
            "fallbacks": [],
        }
        validate_run_manifest(valid)
        for patch in (
            {"schema_version": 2},
            {"kind": "other"},
            {"run_id": ""},
            {"status": "unknown"},
            {"experiment_fingerprint": "short"},
            {"warnings": "not-a-list"},
            {"artifacts": {"files": [{"path": "x", "size": 1, "sha256": "bad"}]}},
        ):
            bad = dict(valid)
            bad.update(patch)
            with self.assertRaises(ValueError):
                validate_run_manifest(bad)


class CheckRunAndRocrateTests(unittest.TestCase):
    def _run_cli(self, *args):
        return subprocess.run(
            [sys.executable, str(CHECK_RUN), *map(str, args)],
            cwd=ROOT, capture_output=True, text=True,
        )

    def test_check_run_cli_integrity_listing_and_history(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg, _ = make_project(tmp)
            res = root / "results"
            res.mkdir(parents=True)
            (res / "a.tsv").write_text("abc", encoding="utf-8")
            r1 = write_run(root, cfg, make_plan(), results_dir=res)
            run_id = r1["manifest"]["run_id"]
            r = self._run_cli("--results", res)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("artifacts unchanged", r.stdout)
            # same-size modified artifact
            (res / "a.tsv").write_text("xyz", encoding="utf-8")
            r = self._run_cli("--results", res, "--json")
            self.assertEqual(r.returncode, 1)
            payload = json.loads(r.stdout)
            self.assertFalse(payload["ok"])
            self.assertEqual(
                [e["path"] for e in payload["integrity"]["same_size_modified"]],
                ["a.tsv"],
            )
            # missing artifact
            (res / "a.tsv").unlink()
            r = self._run_cli("--results", res)
            self.assertEqual(r.returncode, 1)
            self.assertIn("missing artifact", r.stdout)
            # archived runs remain accessible / listable
            r = self._run_cli("--results", res, "--list-runs")
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn(run_id, r.stdout)
            r = self._run_cli("--results", res, "--list-runs", "--json")
            listing = json.loads(r.stdout)
            self.assertEqual(listing["runs"][0]["run_id"], run_id)
            # verifying archived run directly resolves results dir correctly
            r = self._run_cli("--run-manifest",
                              res / "runs" / run_id / "run_manifest.json")
            self.assertEqual(r.returncode, 1)
            self.assertIn("missing artifact", r.stdout)

    def test_rocrate_export_contains_valid_metadata_and_payload(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg, _ = make_project(tmp)
            res = root / "results"
            res.mkdir(parents=True)
            (res / "a.tsv").write_text("abc", encoding="utf-8")
            m = write_run(root, cfg, make_plan(), results_dir=res)["manifest"]
            out = tmp / "crate"
            r = self._run_cli("--results", res, "--export-rocrate", out)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            meta_path = out / "ro-crate-metadata.json"
            self.assertTrue(meta_path.exists())
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            self.assertEqual(meta["@context"], "https://w3id.org/ro/crate/1.1/context")
            graph = {e["@id"]: e for e in meta["@graph"]}
            self.assertIn("ro-crate-metadata.json", graph)
            self.assertIn("./", graph)
            self.assertEqual(graph["./"]["@type"], "Dataset")
            self.assertEqual(graph["./"]["identifier"], m["run_id"])
            self.assertEqual(graph["ro-crate-metadata.json"]["about"]["@id"], "./")
            self.assertEqual(graph["ro-crate-metadata.json"]["conformsTo"]["@id"],
                             "https://w3id.org/ro/crate/1.1")
            part_ids = {p["@id"] for p in graph["./"]["hasPart"]}
            for expected in (
                "run_manifest.json", "resolved_config.json",
                "analysis_plan.json", "environment.lock.yaml",
                "artifacts/a.tsv",
            ):
                self.assertIn(expected, part_ids)
                self.assertTrue((out / expected).is_file(), expected)
                entity = graph[expected]
                self.assertEqual(entity["sha256"],
                                 sha256_file(out / expected))
                self.assertEqual(entity["contentSize"],
                                 (out / expected).stat().st_size)
            # skip-artifacts export omits artifacts/ directory
            out2 = tmp / "crate_min"
            rr = export_rocrate(m, res, out2, include_artifacts=False)
            self.assertTrue((out2 / "ro-crate-metadata.json").exists())
            self.assertFalse((out2 / "artifacts").exists())
            self.assertIn("analysis_plan.json", rr["files"])

    def test_check_results_config_checks_run_manifest_and_same_size_artifacts(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            res.mkdir(parents=True)
            (res / "artifact.tsv").write_text("abc", encoding="utf-8")
            cfg = {
                "species": "human",
                "organism": "human",
                "results_dir": str(res),
                "log_dir": str(tmp / "logs"),
                "counts": {"dir": "counts", "suffix": ".txt", "table": None},
                "samples": "samples.tsv",
                "models": [],
                "steps": {
                    "prepare": False, "de": False, "heatmaps": False,
                    "indetails": False, "kegg_viz": False, "enrichment": {},
                    "expression_profiles": {}, "summaries": False, "wgcna": False,
                    "modern_de": False, "enrichplot_viz": False,
                    "annotation_coverage": False, "qc": False, "reports": False,
                    "gene_families": False, "overview": False,
                    "gene_lookup": False, "dashboard": False,
                    "run_manifest": True, "publication": False,
                },
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
            # write manifest with artifacts using the shared module
            plan = {
                "schema_version": 1, "organism": {"profile_key": "human", "code": "hsa"},
                "profile_source": {"path": "workflow/organisms.yaml"},
                "models": [], "model_slugs": [], "steps": {},
                "enabled_steps": ["run_manifest"], "dependencies": {},
                "skip_reasons": {},
                "inputs": {"counts": {"resolved_inputs": []}},
                "expected_outputs": {"model_manifests": {}, "top_manifests": [
                    {"label": "(run_manifest)", "step": "run_manifest",
                     "path": "run_manifest.json"}], "reports": []},
                "resources": {},
            }
            m = write_run(ROOT, cfg, plan, results_dir=res, output_path=res / "run_manifest.json")["manifest"]
            self.assertIn("artifact.tsv", [a["path"] for a in m["artifacts"]["files"]])
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            # same-size modified artifact detected through check_results --config
            (res / "artifact.tsv").write_text("xyz", encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("same size", r.stdout)
            # missing run manifest is an expected-missing error
            (res / "run_manifest.json").unlink()
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("run_manifest.json", r.stdout)


if __name__ == "__main__":
    unittest.main()
