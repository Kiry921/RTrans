"""Characterization tests for shared core helpers and registries (#30)."""

from __future__ import annotations

import hashlib
import sys
import tempfile
import unittest
from datetime import datetime, timedelta, timezone
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import analysis_plan  # noqa: E402
import compare_runs  # noqa: E402
import dashboard  # noqa: E402
import de_excel  # noqa: E402
import env_lock as env_lock_legacy  # noqa: E402
import gene_lookup  # noqa: E402
import multi_omics_feasibility  # noqa: E402
import publication  # noqa: E402
import report_params  # noqa: E402
import run_manifest  # noqa: E402
import splicing_feasibility  # noqa: E402
import step_registry  # noqa: E402
import summarize_benchmarks  # noqa: E402
from rtrans_core import env_lock, hashing, lock_parse, metadata, numbers, tables  # noqa: E402
from rtrans_core import io as core_io  # noqa: E402
from rtrans_core import paths as core_paths  # noqa: E402
from rtrans_core import text as core_text  # noqa: E402
from rtrans_core import time as core_time  # noqa: E402

ENV_YAML = """channels:
  - conda-forge
dependencies:
  - python=3.12
"""
LOCK_TEXT = """# platform: linux-64
@EXPLICIT
https://conda.anaconda.org/conda-forge/linux-64/python-3.12.1-h1.conda
"""


class CoreHashingAndEnvLockTests(unittest.TestCase):
    def test_hashing_matches_hashlib_and_normalizes_newlines(self):
        self.assertEqual(hashing.sha256_bytes(b"abc"), hashlib.sha256(b"abc").hexdigest())
        self.assertEqual(
            run_manifest.sha256_text("abc"),
            hashlib.sha256("abc".encode("utf-8")).hexdigest(),
        )
        self.assertEqual(
            hashing.normalized_sha256("a\r\nb\rc\n"),
            hashing.sha256_bytes(b"a\nb\nc\n"),
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "sample.txt"
            path.write_bytes(b"line1\r\nline2\r\n")
            self.assertEqual(
                hashing.sha256_file(path), hashlib.sha256(path.read_bytes()).hexdigest()
            )
            self.assertEqual(
                hashing.normalized_file_sha256(path),
                hashing.sha256_bytes(b"line1\nline2\n"),
            )

    def test_env_lock_core_and_legacy_wrapper_share_implementation(self):
        self.assertEqual(env_lock_legacy.parse_explicit_lock, env_lock.parse_explicit_lock)
        self.assertEqual(env_lock_legacy.validate_env_lock, env_lock.validate_env_lock)
        self.assertEqual(env_lock_legacy.DEFAULT_LOCK_REL, env_lock.DEFAULT_LOCK_REL)
        parsed = env_lock_legacy.parse_explicit_lock(LOCK_TEXT)
        self.assertEqual(parsed["platform"], "linux-64")
        self.assertEqual(parsed["package_count"], 1)
        self.assertEqual(parsed["packages"][0]["name"], "python")
        summary = env_lock_legacy.validate_env_lock(ENV_YAML, LOCK_TEXT)
        self.assertTrue(summary["ok"], summary["issues"])
        self.assertEqual(summary["matched_dependency_count"], 1)
        bad = env_lock.validate_env_lock(
            "channels:\n  - conda-forge\ndependencies:\n  - python=3.12\n  - numpy\n", LOCK_TEXT
        )
        self.assertFalse(bad["ok"])
        self.assertTrue(any("numpy" in issue for issue in bad["issues"]))

    def test_validate_env_lock_files_and_missing_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            env_path = Path(tmp) / "env.yaml"
            lock_path = Path(tmp) / "lock.txt"
            env_path.write_text(ENV_YAML, encoding="utf-8")
            lock_path.write_text(LOCK_TEXT, encoding="utf-8")
            result = env_lock.validate_env_lock_files(env_path, lock_path)
            self.assertTrue(result["ok"], result["issues"])
            self.assertEqual(result["lock_sha256"], hashing.sha256_file(lock_path))
            missing = env_lock.validate_env_lock_files(Path(tmp) / "nope.yaml", lock_path)
            self.assertFalse(missing["ok"])
            self.assertTrue(
                any("environment file not found" in issue for issue in missing["issues"])
            )


class CoreIoTests(unittest.TestCase):
    def test_atomic_write_and_read_helpers(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            text_path = root / "nested" / "a.txt"
            core_io.atomic_write_text(text_path, "hello\n")
            core_io.atomic_write_text(text_path, "replaced\n")
            self.assertEqual(text_path.read_text(encoding="utf-8"), "replaced\n")
            self.assertEqual([p.name for p in text_path.parent.iterdir()], ["a.txt"])

            json_path = root / "payload.json"
            core_io.atomic_write_json(json_path, {"b": 2, "a": 1}, indent=None, sort_keys=True)
            raw = json_path.read_text(encoding="utf-8")
            self.assertEqual(raw, '{"a": 1, "b": 2}\n')
            self.assertEqual(core_io.read_json_strict(json_path), {"a": 1, "b": 2})
            self.assertEqual(core_io.read_json_or_none(json_path), {"a": 1, "b": 2})
            self.assertIsNone(core_io.read_json_or_none(root / "missing.json"))
            corrupt = root / "bad.json"
            corrupt.write_text("{not json", encoding="utf-8")
            self.assertIsNone(core_io.read_json_or_none(corrupt))
            payload, error = core_io.read_json_result(corrupt)
            self.assertIsNone(payload)
            self.assertIsInstance(error, str)
            with self.assertRaises(FileNotFoundError):
                core_io.read_json_strict(root / "missing.json")

    def test_write_tsv_mapping_sequence_cell_and_atomic(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "table.tsv"
            core_io.write_tsv(
                path,
                ["a", "b"],
                [{"a": 1, "b": True}, ["x\ty"]],
                atomic=True,
            )
            raw = path.read_text(encoding="utf-8")
            self.assertEqual(raw, 'a\tb\n1\tTRUE\n"x\ty"\tNA\n')
            self.assertEqual(
                core_io.default_tsv_value({"x": 1}),
                '{"x": 1}',
            )
            self.assertEqual(core_io.default_tsv_value(False), "FALSE")
            hidden = Path(tmp) / "custom.tsv"
            core_io.write_tsv(
                hidden,
                ["col"],
                [{"col": 2}],
                header_cell=lambda h: h.upper(),
                cell=lambda v: f"<{v}>",
            )
            self.assertEqual(hidden.read_text(encoding="utf-8"), "COL\n<2>\n")


class CorePathsMetadataTextTests(unittest.TestCase):
    def test_paths_helpers(self):
        self.assertEqual(
            core_paths.default_project_root(anchor=ROOT / "workflow" / "scripts" / "x.py"),
            ROOT,
        )
        self.assertEqual(core_paths.default_project_root(root="abc"), Path("abc"))
        self.assertEqual(
            core_paths.resolve_config_path(ROOT, "config/config.yaml"), ROOT / "config/config.yaml"
        )
        abs_path = ROOT / "config" / "config.yaml"
        self.assertEqual(core_paths.resolve_config_path(ROOT, abs_path), abs_path)
        self.assertEqual(core_paths.display_path(None, ROOT), None)
        self.assertEqual(
            core_paths.display_path(ROOT / "config" / "config.yaml", ROOT),
            "config/config.yaml",
        )
        self.assertEqual(
            core_paths.safe_relative_path("./a/b", strip_leading_dot=True),
            "a/b",
        )
        self.assertIsNone(core_paths.safe_relative_path(None, allow_none=True))
        for bad in ("", "/abs/path", "C:/abs/path", "../escape", "a/../b", "a//b", "a/./b"):
            with self.assertRaises(ValueError, msg=bad):
                core_paths.safe_relative_path(bad)

    def test_metadata_numbers_and_time(self):
        self.assertEqual(metadata.normalize_time_unit(" Days "), "days")
        self.assertEqual(metadata.normalize_time_unit("h"), "hours")
        self.assertIsNone(metadata.normalize_time_unit("h", allow_hours=False))
        self.assertIsNone(metadata.normalize_time_unit("fortnight"))
        self.assertEqual(metadata.parse_finite_number(" -1.5e2 "), -150.0)
        self.assertIsNone(metadata.parse_finite_number("nan"))
        self.assertIsNone(metadata.parse_finite_number("inf"))
        self.assertIsNone(metadata.parse_finite_number("1,5"))
        self.assertTrue(numbers.is_missing_token(None))
        self.assertTrue(numbers.is_missing_token(" n/a "))
        self.assertFalse(numbers.is_missing_token("0"))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "samples.tsv"
            path.write_text("\ufeff sample_id \t group \nS1\tA\n", encoding="utf-8")
            self.assertEqual(
                metadata.parse_samples_tsv(path),
                (["sample_id", "group"], [["S1", "A"]]),
            )
            empty = Path(tmp) / "empty.tsv"
            empty.write_text("", encoding="utf-8")
            self.assertEqual(metadata.parse_samples_tsv(empty), ([], []))

    def test_core_time_text_and_lock_parse(self):
        self.assertEqual(
            core_time.utc_now_iso(datetime(2026, 1, 2, 3, 4, 5)),
            "2026-01-02T03:04:05Z",
        )
        tz = timezone(timedelta(hours=3))
        self.assertEqual(
            core_time.utc_now_iso(datetime(2026, 1, 2, 6, 4, 5, tzinfo=tz)),
            "2026-01-02T03:04:05Z",
        )
        self.assertEqual(core_text.html_escape(None), "")
        self.assertEqual(core_text.html_escape("<a>", na="NA"), "&lt;a&gt;")
        self.assertEqual(core_text.first_scalar_string(["", "NA", "x"], treat_na_as_none=True), "x")
        self.assertEqual(core_text.first_scalar_string(["", "NA"]), "NA")
        self.assertIsNone(core_text.first_scalar_string(["", "x"], first_item_only=True))
        self.assertEqual(core_text.first_scalar_string({"k": "v"}), None)
        self.assertEqual(core_text.first_scalar_string({"b", "a"}), "a")

        deps = """channels: [conda-forge]
dependencies:
  - python=3.12
  - pip:
      - alpha
      - beta
  - extra: value
"""
        self.assertEqual(
            lock_parse.parse_conda_lock_dependencies(deps, dict_format="colon"),
            ["python=3.12", "pip::alpha", "pip::beta", "extra::value"],
        )
        self.assertEqual(
            lock_parse.parse_conda_lock_dependencies(deps, dict_format="json"),
            [
                "python=3.12",
                '{"pip": ["alpha", "beta"]}',
                '{"extra": "value"}',
            ],
        )
        self.assertEqual(
            lock_parse.parse_conda_lock_dependencies("- foo\n- bar\n"),
            ["foo", "bar"],
        )


class CoreTablesTests(unittest.TestCase):
    def test_strict_tsv_and_required_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "t.tsv"
            path.write_text("a\tb\n1\t 2 \n", encoding="utf-8")
            header, rows = tables.read_strict_tsv(path)
            self.assertEqual(header, ["a", "b"])
            self.assertEqual(rows, [{"a": "1", "b": "2"}])

            dup = Path(tmp) / "dup.tsv"
            dup.write_text("a\ta\n1\t2\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate column"):
                tables.read_strict_tsv(dup)
            ragged = Path(tmp) / "ragged.tsv"
            ragged.write_text("a\tb\n1\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "expected 2"):
                tables.read_strict_tsv(ragged)
            empty = Path(tmp) / "empty.tsv"
            empty.write_text("", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "empty"):
                tables.read_strict_tsv(empty)
            with self.assertRaises(FileNotFoundError):
                tables.read_strict_tsv(Path(tmp) / "missing.tsv")

        diags = []

        def add(diags, code, message, **details):
            diags.append({"code": code, "message": message, **details})

        self.assertTrue(tables.require_table_columns(["a"], ["a"], "t.tsv", diags, "X", add))
        self.assertEqual(diags, [])
        self.assertFalse(tables.require_table_columns(["a"], ["a", "b"], "t.tsv", diags, "X", add))
        self.assertEqual(diags[0]["code"], "X")
        self.assertEqual(diags[0]["missing_columns"], ["b"])
        self.assertEqual(diags[0]["table"], "t.tsv")


class LegacyModuleCompatibilityTests(unittest.TestCase):
    def test_run_manifest_and_config_validation_aliases(self):
        self.assertEqual(run_manifest._default_root(), ROOT.resolve())
        self.assertRegex(run_manifest._now_iso(), r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z$")
        self.assertEqual(run_manifest.sha256_bytes(b"abc"), hashing.sha256_bytes(b"abc"))
        self.assertEqual(
            run_manifest._parse_lock_dependencies(deps_yaml()),
            [
                "python=3.12",
                '{"pip": ["alpha"]}',
            ],
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "manifest.json"
            run_manifest._write_json_atomic(path, {"b": 2, "a": 1}, sort_keys=True)
            self.assertEqual(run_manifest._read_json_if_exists(path), {"a": 1, "b": 2})
            self.assertIsNone(run_manifest._read_json_if_exists(Path(tmp) / "missing.json"))
            run_manifest._write_text_atomic(Path(tmp) / "x.txt", "data")
            self.assertEqual((Path(tmp) / "x.txt").read_text(encoding="utf-8"), "data")

    def test_compare_runs_dashboard_and_gene_lookup_aliases(self):
        self.assertEqual(compare_runs._safe_rel("./models/m1/file.tsv"), "models/m1/file.tsv")
        with self.assertRaises(compare_runs.CompareError):
            compare_runs._safe_rel("../escape.tsv")
        with self.assertRaises(compare_runs.CompareError):
            compare_runs._safe_rel("C:/abs.tsv")
        self.assertEqual(compare_runs._scalar(["", "NA", "value"]), "value")
        self.assertEqual(compare_runs._now_iso(), core_time.utc_now_iso())
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "c.tsv"
            compare_runs._write_tsv(path, ["a", "b"], [{"a": True, "b": None}])
            self.assertEqual(path.read_text(encoding="utf-8"), "a\tb\nTRUE\tNA\n")
            cpath = Path(tmp) / "c.json"
            compare_runs._write_json_atomic(cpath, {"x": 1})
            self.assertEqual(cpath.read_text(encoding="utf-8"), '{\n  "x": 1\n}\n')
            self.assertEqual(
                compare_runs._write_text_atomic(Path(tmp) / "t.txt", "x"), Path(tmp) / "t.txt"
            )

            dpath = Path(tmp) / "d.json"
            dashboard._atomic_write_text(dpath, '{"k": 1}\n')
            self.assertEqual(dashboard._read_json(dpath), ({"k": 1}, None))
            bad, err = dashboard._read_json(Path(tmp) / "missing.json")
            self.assertIsNone(bad)
            self.assertIsInstance(err, str)
            self.assertEqual(dashboard._safe_rel("models/m1/x.tsv"), "models/m1/x.tsv")
            self.assertIsNone(dashboard._safe_rel("../x.tsv"))
            self.assertIsNone(dashboard._safe_rel(None))
            self.assertEqual(dashboard._default_root(), ROOT.resolve())
            self.assertEqual(dashboard._default_root(tmp), Path(tmp))

            gdump = Path(tmp) / "g.json"
            gene_lookup._atomic_write_json(gdump, {"b": [1, 2], "a": "x"})
            self.assertEqual(gdump.read_text(encoding="utf-8"), '{"b":[1,2],"a":"x"}\n')
            self.assertEqual(gene_lookup._read_json(gdump), {"b": [1, 2], "a": "x"})
            self.assertIsNone(gene_lookup._read_json(Path(tmp) / "missing.json"))
            self.assertEqual(gene_lookup._html_escape(None), "")
            self.assertEqual(gene_lookup._html_escape("<b>"), "&lt;b&gt;")
            gtsv = Path(tmp) / "g.tsv"
            gene_lookup._write_tsv(
                gtsv,
                ["n", "f", "s"],
                [{"n": True, "f": 1.5, "s": "a\tb"}],
            )
            self.assertEqual(gtsv.read_text(encoding="utf-8"), "n\tf\ts\nTRUE\t1.5\ta b\n")
            self.assertEqual(gene_lookup._fmt_num(None), "NA")
            self.assertEqual(gene_lookup._fmt_num(float("nan")), "NA")
            text = Path(tmp) / "g.txt"
            gene_lookup._atomic_write_text(text, "abc")
            self.assertEqual(text.read_text(encoding="utf-8"), "abc")

    def test_publication_de_excel_report_params_and_benchmark_aliases(self):
        self.assertEqual(
            publication.PUBLICATION_OUTPUTS, list(step_registry.PUBLICATION_STEP_OUTPUTS)
        )
        self.assertEqual(publication.PUBLICATION_STEP, "publication")
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "f.txt"
            src.write_text("abc", encoding="utf-8")
            self.assertEqual(publication._sha256_file(src), hashing.sha256_file(src))
            self.assertIsNone(publication._sha256_file(Path(tmp) / "missing.txt"))
            self.assertEqual(
                publication._parse_lock_dependencies(deps_yaml()),
                ["python=3.12", "pip::alpha"],
            )
            pub_tsv = Path(tmp) / "pub.tsv"
            publication._write_tsv(
                pub_tsv,
                ["h1", "h2"],
                [{"h1": ["a", "b"], "h2": None}, ["x"]],
            )
            self.assertEqual(pub_tsv.read_text(encoding="utf-8"), "h1\th2\na; b\tNA\nx\tNA\n")
            pub_json = Path(tmp) / "pub.json"
            publication._write_json(pub_json, {"x": [1, 2]})
            self.assertEqual(
                pub_json.read_text(encoding="utf-8"), '{\n  "x": [\n    1,\n    2\n  ]\n}\n'
            )
            self.assertEqual(
                publication._write_text(Path(tmp) / "pub.txt", "hi"), Path(tmp) / "pub.txt"
            )

            self.assertEqual(de_excel._scalar([" a ", "b"]), "a")
            self.assertIsNone(de_excel._scalar(["", "b"]))
            self.assertIsNone(de_excel._scalar({"x": 1}))
            self.assertIsNone(de_excel._scalar(None))
            dx = Path(tmp) / "de.json"
            de_excel.write_json_atomic(dx, {"b": 1, "a": 2})
            self.assertEqual(de_excel.read_json_file(dx), {"a": 2, "b": 1})
            self.assertEqual(dx.read_text(encoding="utf-8"), '{\n  "b": 1,\n  "a": 2\n}\n')

            rp = Path(tmp) / "rp.json"
            returned = report_params._atomic_write_json(rp, {"b": 1, "a": 2})
            self.assertEqual(returned, str(rp))
            self.assertEqual(rp.read_text(encoding="utf-8"), '{\n  "a": 2,\n  "b": 1\n}\n')

            self.assertEqual(summarize_benchmarks._html_escape(None), "NA")
            self.assertEqual(summarize_benchmarks._html_escape(float("nan")), "NA")
            self.assertEqual(summarize_benchmarks._html_escape("<x>"), "&lt;x&gt;")
            bench = Path(tmp) / "bench.tsv"
            summarize_benchmarks._write_tsv(
                bench,
                ["k", "v"],
                [{"k": "a", "v": True}, {"k": "b", "v": None}],
            )
            self.assertEqual(bench.read_text(encoding="utf-8"), "k\tv\na\ttrue\nb\tNA\n")

    def test_feasibility_strict_tsv_delegates_to_core(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.tsv"
            path.write_text("id\tvalue\nA\t1\n", encoding="utf-8")
            for module in (multi_omics_feasibility, splicing_feasibility):
                header, rows = module._read_tsv(path)
                self.assertEqual(header, ["id", "value"])
                self.assertEqual(rows, [{"id": "A", "value": "1"}])
            bad = Path(tmp) / "bad.tsv"
            bad.write_text("id\tid\n1\t2\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                splicing_feasibility._read_tsv(bad)
        diags = []
        code = "SPLICING_INVALID_TABLE"
        self.assertFalse(
            splicing_feasibility._require_columns(["a"], ["a", "b"], "t.tsv", diags, code)
        )
        self.assertEqual(diags[0]["code"], code)


def deps_yaml() -> str:
    return """dependencies:
  - python=3.12
  - pip:
      - alpha
"""


class StepRegistryTests(unittest.TestCase):
    def test_flag_specs_defaults_and_order(self):
        self.assertEqual(step_registry.FLAG_SPECS[0].id, "prepare")
        self.assertEqual(step_registry.FLAG_SPECS[-1].id, "profile_topgo_enriched")
        self.assertEqual(len(step_registry.FLAG_SPECS), 60)
        self.assertTrue(step_registry.default_for_flag("prepare"))
        self.assertFalse(step_registry.default_for_flag("wgcna"))
        self.assertFalse(step_registry.default_for_flag("survival"))
        self.assertFalse(step_registry.default_for_flag("enrichment_summary"))
        self.assertFalse(step_registry.default_for_flag("enrichment.go_classic"))
        self.assertFalse(step_registry.default_for_flag("expression_profiles.topgo_enriched"))
        self.assertTrue(step_registry.default_for_flag("unknown.flag", fallback=True))
        self.assertEqual(
            step_registry.FLAG_PATH_TO_STEP_ID["enrichment.go_classic"],
            "enrichment_go_classic",
        )
        self.assertEqual(step_registry.STEP_DEFAULTS["survival"], False)
        self.assertEqual(step_registry.STEP_DEFAULTS["modern_de"], True)
        ids = [spec.id for spec in step_registry.iter_flag_specs()]
        self.assertEqual(len(ids), len(set(ids)))

    def test_every_registry_flag_exists_in_config_schema(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        steps_props = schema["properties"]["steps"]["properties"]
        for spec in step_registry.FLAG_SPECS:
            parts = spec.flag.split(".")
            if len(parts) == 1:
                self.assertIn(parts[0], steps_props, spec.flag)
            else:
                self.assertIn(parts[0], steps_props, spec.flag)
                nested = steps_props[parts[0]].get("properties", {})
                self.assertIn(parts[1], nested, spec.flag)

    def test_manifest_and_report_entries(self):
        enabled = {
            "prepare": True,
            "summaries": False,
            "wgcna": False,
            "annotation_coverage": False,
            "qc": True,
            "de_excel": False,
            "survival": False,
            "time_course": False,
            "cross_model": False,
            "gene_lookup": True,
            "dashboard": False,
            "run_manifest": True,
            "publication": False,
            "modern_de": True,
            "de": True,
            "enrichment_go_classic": True,
            "profile_go": False,
        }
        top = step_registry.top_manifest_entries(enabled)
        self.assertEqual(
            [(e["step"], e["path"]) for e in top],
            [
                ("prepare", "prepare.manifest.json"),
                ("qc", "qc/qc.manifest.json"),
                ("gene_lookup", "gene_lookup/gene_lookup.manifest.json"),
                ("run_manifest", "run_manifest.json"),
            ],
        )
        models = step_registry.model_manifest_entries("m1", enabled)
        self.assertEqual(
            models,
            {
                "modern": "models/m1/modern/modern_de.manifest.json",
                "de": "models/m1/de/de.manifest.json",
                "enrichment_go_classic": (
                    "models/m1/enrichment_go_classic/enrichment_go_classic.manifest.json"
                ),
            },
        )
        reports = step_registry.report_entries(["m1", "m2"], {"reports": True})
        self.assertEqual(
            [r["path"] for r in reports],
            [
                "models/m1/report/model_report.html",
                "models/m2/report/model_report.html",
                "reports/summary_report.html",
            ],
        )
        self.assertEqual(step_registry.report_entries(["m1"], {"reports": False}), [])
        self.assertIsNone(step_registry.top_manifest_path("nope"))
        self.assertEqual(
            step_registry.PUBLICATION_STEP_OUTPUTS,
            analysis_plan.PUBLICATION_STEP_OUTPUTS,
        )
        self.assertEqual(
            list(analysis_plan.PUBLICATION_STEP_OUTPUTS),
            list(publication.PUBLICATION_OUTPUTS),
        )

    def test_analysis_plan_flag_mapping_and_publication_use_registry(self):
        defaults = analysis_plan._flag_mapping({})
        self.assertEqual(defaults["wgcna"], ("wgcna", False, "default"))
        self.assertEqual(defaults["survival"], ("survival", False, "default"))
        configured = analysis_plan._flag_mapping({"steps": {"wgcna": True}})
        self.assertEqual(configured["wgcna"], ("wgcna", True, "config"))
        self.assertIn("modern_de_plots", analysis_plan.STEP_ORDER)
        self.assertEqual(analysis_plan.STEP_ORDER, step_registry.STEP_ORDER)

    def test_r_design_spec_module_is_wired(self):
        scripts = ROOT / "workflow" / "scripts"
        common = (scripts / "common.R").read_text(encoding="utf-8")
        qc = (scripts / "step_qc.R").read_text(encoding="utf-8")
        modern = (scripts / "modern_de_design_impl.R").read_text(encoding="utf-8")
        time_course = (scripts / "time_course.R").read_text(encoding="utf-8")
        design_spec = (scripts / "design_spec.R").read_text(encoding="utf-8")
        self.assertIn("design_spec.R", common)
        self.assertIn("design_effect_estimable", common)
        for name in (
            "design_normalize_contrast",
            "design_parse_formula",
            "design_resolve_paired",
            "design_matrix_info",
            "design_contrast_vector",
            "design_effect_estimable",
            "design_coefficient_vector",
        ):
            self.assertIn(f"{name} <- function", design_spec)
        self.assertIn("design_normalize_contrast", qc)
        self.assertIn("design_parse_formula", qc)
        self.assertIn("design_resolve_paired", qc)
        self.assertIn("design_matrix_info", qc)
        self.assertIn("design_contrast_vector", qc)
        self.assertIn("design_effect_estimable", qc)
        self.assertIn("design_normalize_contrast", modern)
        self.assertIn("design_parse_formula", modern)
        self.assertIn("design_resolve_paired", modern)
        self.assertIn("design_matrix_info", modern)
        self.assertIn("design_contrast_vector", modern)
        self.assertIn("design_effect_estimable", modern)
        self.assertIn("design_matrix_info", time_course)
        ci = yaml.safe_load((ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8"))
        r_runs = "\n".join(str(step.get("run", "")) for step in ci["jobs"]["r-tests"]["steps"])
        self.assertIn("Rscript tests/test_design_spec.R", r_runs)


if __name__ == "__main__":
    unittest.main()
