import copy
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT, counts_table_for_samples, make_workbook

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from config_validation import (  # noqa: E402
    merge_config_dicts,
    validate_workflow_config,
)

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"
CHECK_CONFIG = ROOT / "bin" / "check_config.py"


def as_posix(path):
    return Path(path).resolve().as_posix()


def run_converter(xlsx, out_dir):
    return subprocess.run(
        [sys.executable, str(CONVERTER), str(xlsx), "--out-dir", str(out_dir)],
        cwd=ROOT, capture_output=True, text=True,
    )


def run_check_config(*args):
    return subprocess.run(
        [sys.executable, str(CHECK_CONFIG), *map(str, args)],
        cwd=ROOT, capture_output=True, text=True,
    )


def write_yaml(path, data):
    Path(path).write_text(
        yaml.safe_dump(data, sort_keys=False, allow_unicode=True), encoding="utf-8"
    )
    return Path(path)


def prepare_temp_base(tmp: Path):
    """Copy the repository config + workbook into tmp and relink all paths."""
    cfg_dir = tmp / "config"
    shutil.copytree(ROOT / "config", cfg_dir)
    xlsx = tmp / "params.xlsx"
    shutil.copy2(ROOT / "examples" / "RTrans.parameters.xlsx", xlsx)
    cfg = yaml.safe_load((cfg_dir / "config.yaml").read_text(encoding="utf-8"))
    paths = {
        "samples": as_posix(cfg_dir / "samples.tsv"),
        "annotations": as_posix(cfg_dir / "annotations.tsv"),
        "analyses_groups": as_posix(cfg_dir / "analyses_groups.tsv"),
        "parameters_file": as_posix(xlsx),
    }
    for key, value in paths.items():
        cfg[key] = value
    cfg["consistency"]["files"]["samples"]["path"] = paths["samples"]
    cfg["consistency"]["files"]["params"]["path"] = as_posix(cfg_dir / "params.tsv")
    cfg["consistency"]["files"]["annotations"]["path"] = paths["annotations"]
    cfg["consistency"]["files"]["analyses_groups"]["path"] = paths["analyses_groups"]
    base_path = write_yaml(tmp / "base_config.yaml", cfg)
    return cfg, base_path


def statuses(report):
    return {c["name"]: c["status"] for c in report["checks"]}


class ConfigMergeValidationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.repo_cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))

    def test_resource_only_override_enforces_base_consistency_and_detects_drift(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            base_cfg, base_path = prepare_temp_base(tmp)
            override = {
                "results_dir": str(tmp / "results_alt"),
                "log_dir": str(tmp / "logs_alt"),
                "resources": {"mem_mb": 16000, "de_threads": 2},
                "steps": {"reports": False},
            }
            override_path = write_yaml(tmp / "resource_override.yaml", override)
            effective = merge_config_dicts(base_cfg, override)
            report = validate_workflow_config(
                effective, ROOT,
                configfiles=[base_path, override_path],
                base_config_path=base_path,
            )
            self.assertEqual(report["override"]["mode"], "resource_only_overrides")
            self.assertEqual(report["override"]["changed_experiment_keys"], [])
            self.assertEqual(report["override"]["consistency_source"], "effective_config")
            self.assertEqual(report["effective_design"]["results_dir"], override["results_dir"])
            self.assertEqual(report["effective_design"]["model_count"], 4)
            st = statuses(report)
            self.assertEqual(st["consistency.parameters_file_sha256"], "passed")
            self.assertEqual(st["consistency.files.samples"], "passed")
            self.assertEqual(st["consistency.models_sha256"], "passed")

            # Edited sample TSV (still structurally valid) must be detected
            # even though the override only changed resource/execution keys.
            samples_path = Path(effective["samples"])
            original = samples_path.read_text(encoding="utf-8")
            samples_path.write_text(
                original.replace("DTB-129", "DTB-129_EDITED", 1), encoding="utf-8"
            )
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(
                    effective, ROOT,
                    configfiles=[base_path, override_path],
                    base_config_path=base_path,
                )
            self.assertIn("consistency.files.samples", str(ctx.exception))
            samples_path.write_text(original, encoding="utf-8")

            # Mismatched/edited workbook must be detected under resource override.
            xlsx_path = Path(effective["parameters_file"])
            original_xlsx = xlsx_path.read_bytes()
            xlsx_path.write_bytes(original_xlsx + b"\n")
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(
                    effective, ROOT,
                    configfiles=[base_path, override_path],
                    base_config_path=base_path,
                )
            self.assertIn("source workbook has changed", str(ctx.exception))
            xlsx_path.write_bytes(original_xlsx)

            # A full config copy that only changes results_dir/resources still
            # describes the same experiment and keeps base consistency enforced.
            full_copy = copy.deepcopy(base_cfg)
            full_copy["results_dir"] = as_posix(tmp / "results_copy")
            full_copy_path = write_yaml(tmp / "full_resource_override.yaml", full_copy)
            report_copy = validate_workflow_config(
                full_copy, ROOT,
                configfiles=[base_path, full_copy_path],
                base_config_path=base_path,
            )
            self.assertEqual(report_copy["override"]["mode"], "resource_only_overrides")
            self.assertEqual(report_copy["override"]["changed_experiment_keys"], [])

    def test_replacement_experiment_uses_override_consistency(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            base_cfg, base_path = prepare_temp_base(tmp)
            xlsx = make_workbook(
                tmp / "repl_params.xlsx",
                ["Sample names", "Treatment"],
                [["r1", "ctrl"], ["r2", "ctrl"], ["r3", "trt"], ["r4", "trt"]],
                basic_pairs=[
                    ("Species", "human"),
                    ("Models to Test", "Treatment"),
                    ("counts dir", "counts"),
                    ("counts suffix", ".txt"),
                ],
            )
            out = tmp / "repl"
            res = run_converter(xlsx, out)
            self.assertEqual(res.returncode, 0, res.stderr)
            repl_cfg_path = out / "config.yaml"
            repl_cfg = yaml.safe_load(repl_cfg_path.read_text(encoding="utf-8"))

            # Effective config is the recursive merge (base consistency block
            # would leak annotations/analyses_groups keys into effective config,
            # but only the override's own consistency must be applied).
            effective = merge_config_dicts(base_cfg, repl_cfg)
            repl_counts = out / "counts"
            repl_counts.mkdir(exist_ok=True)
            for sample in ("r1", "r2", "r3", "r4"):
                (repl_counts / f"{sample}.txt").write_text(
                    "g1\t1\ng2\t2\n", encoding="utf-8"
                )
            effective["counts"] = {
                "dir": as_posix(repl_counts),
                "suffix": ".txt",
                "table": None,
            }
            report = validate_workflow_config(
                effective, ROOT,
                configfiles=[base_path, repl_cfg_path],
                base_config_path=base_path,
            )
            self.assertEqual(report["override"]["mode"], "replacement_experiment")
            self.assertEqual(
                report["override"]["experiment_override_files"],
                [as_posix(repl_cfg_path)],
            )
            self.assertIn("repl", report["override"]["consistency_source"])
            self.assertEqual(report["effective_design"]["models"][0]["name"], "Treatment")
            st = statuses(report)
            self.assertEqual(st["consistency.files.samples"], "passed")
            self.assertEqual(st["consistency.files.params"], "passed")
            self.assertEqual(st["consistency.parameters_file_sha256"], "passed")
            self.assertEqual(st["consistency.models_sha256"], "passed")
            self.assertEqual(report["waivers"], [])

            # Edited TSV of the replacement experiment is detected.
            samples_path = out / "samples.tsv"
            original = samples_path.read_text(encoding="utf-8")
            samples_path.write_text(original.replace("r1", "r1_EDITED", 1), encoding="utf-8")
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(
                    effective, ROOT,
                    configfiles=[base_path, repl_cfg_path],
                    base_config_path=base_path,
                )
            self.assertIn("consistency.files.samples", str(ctx.exception))
            samples_path.write_text(original, encoding="utf-8")

            # Mismatched workbook (different bytes than recorded hash) is detected.
            wb_path = Path(effective["parameters_file"])
            original_wb = wb_path.read_bytes()
            wb_path.write_bytes(original_wb + b"\n")
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(
                    effective, ROOT,
                    configfiles=[base_path, repl_cfg_path],
                    base_config_path=base_path,
                )
            self.assertIn("source workbook has changed", str(ctx.exception))
            wb_path.write_bytes(original_wb)

            # Path mismatch against consistency.files.*.path is detected.
            alt_samples = out / "samples_alt.tsv"
            shutil.copy2(out / "samples.tsv", alt_samples)
            bad_effective = copy.deepcopy(effective)
            bad_effective["samples"] = as_posix(alt_samples)
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(
                    bad_effective, ROOT,
                    configfiles=[base_path, repl_cfg_path],
                    base_config_path=base_path,
                )
            self.assertIn("differs from the path recorded", str(ctx.exception))

    def test_replacement_override_without_consistency_waives_base_hashes(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            base_cfg, base_path = prepare_temp_base(tmp)
            samples_path = tmp / "new_samples.tsv"
            samples_path.write_text(
                "Sample names\tNewCondition\tBatch\nn1\t0\tA\nn2\t0\tA\nn3\t1\tB\nn4\t1\tB\n",
                encoding="utf-8",
            )
            wb_path = tmp / "new_params.xlsx"
            shutil.copy2(ROOT / "examples" / "RTrans.parameters.xlsx", wb_path)
            replacement_counts = counts_table_for_samples(samples_path)
            override = {
                "species": "mouse",
                "organism": "mouse",
                "parameters_file": as_posix(wb_path),
                "samples": as_posix(samples_path),
                "annotations": None,
                "analyses_groups": None,
                "wgcna_groups": None,
                "counts": {
                    "dir": "counts_data",
                    "suffix": ".counts",
                    "table": as_posix(replacement_counts) if replacement_counts else None,
                },
                "models": [{"name": "NewCondition", "slug": "newcondition"}],
            }
            override_path = write_yaml(tmp / "replacement_no_consistency.yaml", override)
            effective = merge_config_dicts(base_cfg, override)
            # Base consistency block remains in the effective config due to
            # recursive merge; it must NOT be enforced for a replacement experiment.
            self.assertIn("consistency", effective)

            report = validate_workflow_config(
                effective, ROOT,
                configfiles=[base_path, override_path],
                base_config_path=base_path,
            )
            self.assertEqual(report["override"]["mode"], "replacement_experiment")
            self.assertIsNone(report["override"]["consistency_source"])
            self.assertEqual(
                set(report["override"]["changed_experiment_keys"]),
                {"species", "organism", "parameters_file", "samples", "annotations",
                 "analyses_groups", "counts", "models"},
            )
            self.assertTrue(report["waivers"])
            self.assertIn("replacement experiment override", report["waivers"][0]["reason"])
            st = statuses(report)
            self.assertEqual(st["consistency"], "waived")
            self.assertEqual(st["consistency.files.samples"], "waived")
            self.assertEqual(st["consistency.parameters_file_sha256"], "waived")
            self.assertEqual(st["input.samples"], "passed")
            self.assertEqual(report["effective_design"]["species"], "mouse")
            self.assertEqual(
                report["predictor_selection"]["selected_predictors"], ["NewCondition"]
            )
            self.assertEqual(report["predictor_selection"]["excluded_predictors"], ["Batch"])

            # Direct validation still catches an invalid effective samples table.
            samples_path.write_text(
                samples_path.read_text(encoding="utf-8").replace("NewCondition", "Renamed"),
                encoding="utf-8",
            )
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(
                    effective, ROOT,
                    configfiles=[base_path, override_path],
                    base_config_path=base_path,
                )
            self.assertIn("predictor column(s) not found", str(ctx.exception))
            samples_path.write_text(
                samples_path.read_text(encoding="utf-8").replace("Renamed", "NewCondition"),
                encoding="utf-8",
            )

            # Direct validation also catches missing referenced TSVs.
            override_missing = copy.deepcopy(override)
            override_missing["annotations"] = as_posix(tmp / "does_not_exist.tsv")
            override_missing_path = write_yaml(
                tmp / "replacement_missing_tsv.yaml", override_missing
            )
            effective_missing = merge_config_dicts(base_cfg, override_missing)
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(
                    effective_missing, ROOT,
                    configfiles=[base_path, override_missing_path],
                    base_config_path=base_path,
                )
            self.assertIn("`annotations` file not found", str(ctx.exception))

    def test_explicit_consistency_waiver_requires_reason(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            base_cfg, _ = prepare_temp_base(tmp)
            waived = copy.deepcopy(base_cfg)
            waived["consistency"] = copy.deepcopy(base_cfg["consistency"])
            waived["consistency"]["waived"] = True
            waived["consistency"]["reason"] = "manual audit of input tables"
            report = validate_workflow_config(waived, ROOT)
            self.assertEqual(report["waivers"][0]["reason"], "manual audit of input tables")
            self.assertEqual(statuses(report)["consistency.files.samples"], "waived")
            # No reason -> explicit error (no silent waiver).
            no_reason = copy.deepcopy(waived)
            no_reason["consistency"].pop("reason")
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(no_reason, ROOT)
            self.assertIn("no reason", str(ctx.exception))

    def test_vs_auto_selection_metadata_and_report(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            vs_counts = tmp / "vs_counts"
            vs_counts.mkdir()
            for sample in ("s1", "s2", "s3", "s4"):
                (vs_counts / f"{sample}.txt").write_text(
                    "g1\t1\ng2\t2\n", encoding="utf-8"
                )
            xlsx = make_workbook(
                tmp / "vs_params.xlsx",
                [
                    "Sample names",
                    "Atl_vs_Lev_control__root",
                    "Atl_drought_vs_control__stage1_root",
                    "Condition",
                    "STAR_mapped_pct",
                    "total_sequences",
                ],
                [
                    ["s1", 0, 1, "control", 91.2, 1000],
                    ["s2", 1, 0, "drought", 90.5, 1200],
                    ["s3", 0, 0, "control", 92.0, 1100],
                    ["s4", 1, 1, "drought", 89.8, 1300],
                ],
                basic_pairs=[
                    ("Species", "human"),
                    ("Models to Test", "{auto}"),
                    ("counts dir", as_posix(vs_counts)),
                    ("counts suffix", ".txt"),
                ],
            )
            out = tmp / "vs_config"
            res = run_converter(xlsx, out)
            self.assertEqual(res.returncode, 0, res.stderr)
            self.assertIn("non-analysis columns excluded", res.stderr)
            self.assertIn("selected predictors", res.stderr)
            cfg_path = out / "config.yaml"
            cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
            selection_meta = cfg["consistency"]["model_selection"]
            selected = ["Atl_vs_Lev_control__root", "Atl_drought_vs_control__stage1_root"]
            excluded = ["Condition", "STAR_mapped_pct", "total_sequences"]
            self.assertEqual(selection_meta["mode"], "auto_vs")
            self.assertEqual(selection_meta["selected"], selected)
            self.assertEqual(selection_meta["excluded"], excluded)
            self.assertEqual([m["name"] for m in cfg["models"]], selected)

            report = validate_workflow_config(cfg, ROOT)
            self.assertEqual(report["predictor_selection"]["mode"], "auto_vs")
            self.assertEqual(report["predictor_selection"]["selected_predictors"], selected)
            self.assertEqual(report["predictor_selection"]["excluded_predictors"], excluded)
            self.assertEqual(statuses(report)["predictor_selection"], "passed")

            # Resource-only override keeps the base consistency and shows
            # the selected/excluded predictors from auto-selection metadata.
            override = {"results_dir": as_posix(tmp / "vs_results")}
            override_path = write_yaml(tmp / "vs_resource.yaml", override)
            effective = merge_config_dicts(cfg, override)
            report_merged = validate_workflow_config(
                effective, ROOT,
                configfiles=[cfg_path, override_path],
                base_config_path=cfg_path,
            )
            self.assertEqual(report_merged["override"]["mode"], "resource_only_overrides")
            self.assertEqual(report_merged["predictor_selection"]["selected_predictors"], selected)
            self.assertEqual(report_merged["predictor_selection"]["excluded_predictors"], excluded)

            # check_config.py shows selected and excluded predictors too.
            r = run_check_config(cfg_path)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("Atl_vs_Lev_control__root", r.stdout)
            self.assertIn("Atl_drought_vs_control__stage1_root", r.stdout)
            self.assertIn("Condition", r.stdout)
            self.assertIn("STAR_mapped_pct", r.stdout)
            self.assertIn("total_sequences", r.stdout)

            r_json = run_check_config(cfg_path, "--json")
            self.assertEqual(r_json.returncode, 0, r_json.stdout + r_json.stderr)
            data = json.loads(r_json.stdout)
            self.assertEqual(data["predictor_selection"]["selected_predictors"], selected)
            self.assertEqual(data["predictor_selection"]["excluded_predictors"], excluded)

    def test_check_config_cli_merged_overrides(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            base_cfg, base_path = prepare_temp_base(tmp)
            resource_override = {
                "results_dir": as_posix(tmp / "cli_results"),
                "resources": {"mem_mb": 12000},
            }
            resource_path = write_yaml(tmp / "cli_resource.yaml", resource_override)
            r = run_check_config(base_path, "--configfile", resource_path)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("override mode: resource_only_overrides", r.stdout)
            self.assertIn("consistency.files.samples: passed", r.stdout)

            # Drift in the base TSV is caught through merged resource override.
            samples_path = Path(base_cfg["samples"])
            original = samples_path.read_text(encoding="utf-8")
            samples_path.write_text(
                original.replace("DTB-129", "DTB-129_EDITED", 1), encoding="utf-8"
            )
            r_bad = run_check_config(base_path, "--configfile", resource_path)
            self.assertNotEqual(r_bad.returncode, 0)
            self.assertIn("consistency.files.samples", r_bad.stderr)
            samples_path.write_text(original, encoding="utf-8")

            # Replacement override without consistency -> explicit waiver.
            new_samples = tmp / "cli_new_samples.tsv"
            new_samples.write_text(
                "Sample names\tEffect\tBatch\nn1\t0\tA\nn2\t0\tA\nn3\t1\tB\nn4\t1\tB\n",
                encoding="utf-8",
            )
            new_wb = tmp / "cli_new_params.xlsx"
            shutil.copy2(ROOT / "examples" / "RTrans.parameters.xlsx", new_wb)
            replacement_counts = counts_table_for_samples(new_samples)
            replacement = {
                "species": "mouse",
                "organism": "mouse",
                "parameters_file": as_posix(new_wb),
                "samples": as_posix(new_samples),
                "annotations": None,
                "analyses_groups": None,
                "wgcna_groups": None,
                "counts": {
                    "dir": "counts_data",
                    "suffix": ".txt",
                    "table": as_posix(replacement_counts) if replacement_counts else None,
                },
                "models": [{"name": "Effect", "slug": "effect"}],
            }
            replacement_path = write_yaml(tmp / "cli_replacement.yaml", replacement)
            r_waived = run_check_config(base_path, "--configfile", replacement_path)
            self.assertEqual(r_waived.returncode, 0, r_waived.stdout + r_waived.stderr)
            self.assertIn("override mode: replacement_experiment", r_waived.stdout)
            self.assertIn("consistency: waived", r_waived.stdout)
            self.assertIn("selected=['Effect']", r_waived.stdout)
            self.assertIn("excluded=['Batch']", r_waived.stdout)

            # Replacement config generated by converter with own consistency.
            cli_counts = tmp / "cli_counts"
            cli_counts.mkdir()
            for sample in ("c1", "c2", "c3", "c4"):
                (cli_counts / f"{sample}.txt").write_text(
                    "g1\t1\ng2\t2\n", encoding="utf-8"
                )
            xlsx = make_workbook(
                tmp / "cli_repl.xlsx",
                ["Sample names", "Treatment"],
                [["c1", "a"], ["c2", "a"], ["c3", "b"], ["c4", "b"]],
                basic_pairs=[
                    ("Species", "human"),
                    ("Models to Test", "Treatment"),
                    ("counts dir", as_posix(cli_counts)),
                    ("counts suffix", ".txt"),
                ],
            )
            out = tmp / "cli_trial"
            res = run_converter(xlsx, out)
            self.assertEqual(res.returncode, 0, res.stderr)
            trial_cfg_path = out / "config.yaml"
            r_trial = run_check_config(trial_cfg_path)
            self.assertEqual(r_trial.returncode, 0, r_trial.stdout + r_trial.stderr)
            self.assertIn("override mode: single_config", r_trial.stdout)
            r_merged_trial = run_check_config(base_path, "--configfile", trial_cfg_path)
            self.assertEqual(
                r_merged_trial.returncode, 0, r_merged_trial.stdout + r_merged_trial.stderr
            )
            self.assertIn("override mode: replacement_experiment", r_merged_trial.stdout)
            self.assertIn("consistency.files.samples: passed", r_merged_trial.stdout)

    def test_common_smk_validation_block_prints_report(self):
        import contextlib
        import io
        import types

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            base_cfg = yaml.safe_load(
                (ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
            )
            base_path = ROOT / "config" / "config.yaml"
            override = {"results_dir": as_posix(tmp / "smk_results")}
            override_path = write_yaml(tmp / "smk_resource.yaml", override)
            effective = merge_config_dicts(base_cfg, override)
            text = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
            block = text[: text.index("RESULTS = config.get(")]
            ns = {
                "ROOT": str(ROOT),
                "config": effective,
                "workflow": types.SimpleNamespace(
                    configfiles=[str(base_path), str(override_path)]
                ),
            }
            buf = io.StringIO()
            with contextlib.redirect_stderr(buf):
                exec(compile(block, "common.smk", "exec"), ns)  # noqa: S102
            out = buf.getvalue()
            self.assertEqual(
                ns["VALIDATION_REPORT"]["override"]["mode"], "resource_only_overrides"
            )
            self.assertIn("override mode: resource_only_overrides", out)
            self.assertIn("predictors (auto_all", out)
            self.assertIn("selected=['M1c vs M1b'", out)


if __name__ == "__main__":
    unittest.main()
