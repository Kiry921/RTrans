import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT


def _load_module(name: str, rel_path: str):
    path = ROOT / rel_path
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _load_check_docs():
    return _load_module("rtrans_check_docs", "bin/check_docs.py")


def _load_gen_config_reference():
    return _load_module("rtrans_gen_config_reference", "bin/gen_config_reference.py")


class DocumentationStructureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.check_docs_mod = _load_check_docs()

    def test_documentation_checks_pass(self):
        result = self.check_docs_mod.check_docs(ROOT)
        self.assertTrue(result["ok"], result["errors"])
        self.assertEqual(result["errors"], [])
        self.assertTrue(result["config_reference_checked"])
        self.assertTrue(result["statuses_checked"])
        self.assertGreaterEqual(result["markdown_files"], 8)
        self.assertGreater(result["links_checked"], 20)
        self.assertGreater(result["stale_paths_checked"], 50)
        self.assertGreater(result["commands_checked"], 20)
        self.assertGreater(result["snakemake_targets_checked"], 10)
        self.assertGreater(result["code_fences_checked"], 40)
        self.assertGreater(result["headings_checked"], 100)
        self.assertEqual(result["headings_inside_fences"], 0)
        self.assertEqual(result["empty_sections"], 0)

    def test_check_docs_cli_json_summary(self):
        proc = subprocess.run(
            [sys.executable, str(ROOT / "bin" / "check_docs.py"), "--json"],
            capture_output=True,
            text=True,
            encoding="utf-8",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertTrue(payload["ok"])
        self.assertEqual(payload["errors"], [])
        self.assertTrue(payload["config_reference_checked"])

    def test_required_pages_statuses_and_feasibility_markers(self):
        for rel in (
            "README.md",
            "docs/user_guide.md",
            "docs/ru/user_guide.md",
            "docs/configuration_reference.md",
            "docs/developer_architecture.md",
            "docs/methods_and_limitations.md",
            "docs/architecture.md",
            "docs/feasibility/README.md",
            "docs/feasibility/alternative_splicing.md",
            "docs/feasibility/multi_omics.md",
            "examples/metadata/README.md",
        ):
            self.assertTrue((ROOT / rel).is_file(), rel)

        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        readme_lower = readme.lower()
        for label in ("implemented", "opt-in", "experimental", "feasibility-only"):
            self.assertIn(label, readme_lower)
        self.assertIn("not pipeline steps", readme_lower)
        self.assertIn("docs/feasibility/alternative_splicing.md", readme)
        self.assertIn("docs/feasibility/multi_omics.md", readme)
        for issue in ("#25", "#26"):
            lines = [line.lower() for line in readme.splitlines() if issue in line.lower()]
            self.assertTrue(
                any("feasibility-only" in line for line in lines),
                f"README must mark {issue} feasibility-only",
            )
        # The verbose test/implementation diaries moved out of README.
        self.assertNotIn("## Тесты и CI", readme)
        self.assertNotIn("## Структура репозитория", readme)
        self.assertLessEqual(len(readme.splitlines()), 600)

        methods = (ROOT / "docs" / "methods_and_limitations.md").read_text(encoding="utf-8")
        methods_lower = methods.lower()
        for label in ("implemented", "opt-in", "experimental", "feasibility-only"):
            self.assertIn(label, methods_lower)
        self.assertIn("not pipeline steps", methods_lower)
        for issue in ("#25", "#26"):
            lines = [line.lower() for line in methods.splitlines() if issue in line.lower()]
            self.assertTrue(any("feasibility-only" in line for line in lines), issue)

    def test_readme_keeps_required_wiring_anchors(self):
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        for needle in (
            "de_excel",
            "issue #27",
            "de_comparison",
            "не является независимой валидацией",
            "custom_gene_sets",
            "id_mappings",
            "gene_lookup",
            "gene_lookup_all",
            "gene_lookup.html",
            "gene_lookup.manifest.json",
            "steps.gene_lookup",
            "gene_lookup/",
            "issue #19",
            "examples/metadata/",
            "examples/metadata/paired/",
            "examples/metadata/time_course_irregular/",
            "examples/metadata/survival_right_censored/",
            "docs/feasibility/alternative_splicing.md",
            "docs/feasibility/multi_omics.md",
            "e2e-fixture",
            "workflow/envs/rtrans-e2e-ci.yaml",
            "benchmarks/run_fixture.py generate",
            "--profile ci_smoke",
            "snakemake all --cores 2",
            "bin/check_e2e_fixture.py",
            "bioc-integration",
            "tests/test_bioc_integration.R",
            "tests/bioc/update_baselines.R",
            "tests/fixtures/bioc",
            "tests/reference/bioc/baseline.json",
            "workflow/envs/rtrans-bioc-ci.yaml",
            "tests/bioc/README.md",
        ):
            self.assertIn(needle, readme, needle)
        self.assertIn("issue #25", readme.lower())
        self.assertIn("issue #26", readme.lower())

    def test_relative_link_and_anchor_resolution_helpers(self):
        mod = self.check_docs_mod
        with tempfile.TemporaryDirectory() as td:
            root = Path(td).resolve()
            docs = root / "docs"
            docs.mkdir()
            source = docs / "page.md"
            target = docs / "target.md"
            source.write_text(
                "# Page\n\n[ok](target.md#section-one)\n[bad](missing.md)\n",
                encoding="utf-8",
            )
            target.write_text("# Target\n\n## Section One\n", encoding="utf-8")
            errors = []
            stats = {"links_checked": 0, "anchors_checked": 0}
            self.assertEqual(mod._slugify("Section One"), "section-one")
            anchors = mod._extract_anchors(target.read_text(encoding="utf-8"))
            self.assertIn("section-one", anchors)
            mod._resolve_link(source, "target.md#section-one", root, errors, stats)
            mod._resolve_link(source, "target.md#missing-anchor", root, errors, stats)
            mod._resolve_link(source, "missing.md", root, errors, stats)
            self.assertEqual(len(errors), 2)
            self.assertTrue(any("missing.md" in e for e in errors))
            self.assertTrue(any("missing-anchor" in e for e in errors))
            self.assertEqual(stats["links_checked"], 3)
            self.assertEqual(stats["anchors_checked"], 2)

    def _check_markdown_text(self, text: str):
        mod = self.check_docs_mod
        errors: list[str] = []
        stats = {
            "code_fences_checked": 0,
            "headings_checked": 0,
            "headings_inside_fences": 0,
            "empty_sections": 0,
        }
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "sample.md"
            path.write_text(text, encoding="utf-8")
            mod._check_code_fences_and_sections(
                path.read_text(encoding="utf-8"), "sample.md", errors, stats
            )
        return errors, stats

    def test_markdown_structure_valid_document_passes(self):
        errors, stats = self._check_markdown_text(
            "# Title\n\nIntro text.\n\n## First\n\nBody with a list:\n\n"
            "- item\n\n"
            "```bash\n# shell comment is not a heading\necho ok\n```\n\n"
            "## Second\n\nAnother body.\n"
        )
        self.assertEqual(errors, [])
        self.assertEqual(stats["headings_inside_fences"], 0)
        self.assertEqual(stats["empty_sections"], 0)
        self.assertGreaterEqual(stats["code_fences_checked"], 1)
        self.assertGreaterEqual(stats["headings_checked"], 3)

    def test_markdown_structure_detects_unbalanced_fence(self):
        errors, stats = self._check_markdown_text(
            "# Title\n\n```bash\necho hi\n\n## Not closed\n"
        )
        self.assertTrue(any("unbalanced code fences" in error for error in errors), errors)
        self.assertTrue(any("opened at line 3" in error for error in errors), errors)
        self.assertEqual(stats["headings_inside_fences"], 1)

    def test_markdown_structure_detects_heading_nested_in_fence(self):
        errors, stats = self._check_markdown_text(
            "# Title\n\n```bash\n# shell comment\necho ok\n\n"
            "## Configuration presets\n\nstill code\n```\n"
        )
        self.assertEqual(stats["headings_inside_fences"], 1)
        self.assertTrue(
            any("heading nested in fenced code block" in error.lower() for error in errors),
            errors,
        )
        self.assertTrue(any("Configuration presets" in error for error in errors), errors)
        self.assertFalse(any("shell comment" in error for error in errors), errors)

    def test_markdown_structure_detects_heading_in_markdown_fence(self):
        errors, stats = self._check_markdown_text(
            "# Title\n\n````markdown\n# Nested title\n````\n"
        )
        self.assertEqual(stats["headings_inside_fences"], 1)
        self.assertTrue(any("Nested title" in error for error in errors), errors)

    def test_markdown_structure_detects_empty_section(self):
        errors, stats = self._check_markdown_text(
            "# Title\n\n## Empty section\n\n## Next\n\nHas body.\n"
        )
        self.assertEqual(stats["empty_sections"], 1)
        self.assertTrue(any("empty section 'Empty section'" in error for error in errors), errors)
        # A parent section followed by a non-empty subheading is not empty.
        errors, stats = self._check_markdown_text(
            "# Title\n\n## Parent\n\n### Child\n\nBody.\n"
        )
        self.assertEqual(errors, [])
        self.assertEqual(stats["empty_sections"], 0)


class ConfigurationReferenceGeneratorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.gen = _load_gen_config_reference()

    def test_generated_reference_matches_schema_and_cli_check(self):
        reference_path = ROOT / "docs" / "configuration_reference.md"
        schema_path = ROOT / "workflow" / "schemas" / "config.schema.yaml"
        expected = self.gen.render_reference_text(schema_path)
        actual = reference_path.read_text(encoding="utf-8")
        self.assertEqual(expected.replace("\r\n", "\n"), actual.replace("\r\n", "\n"))
        self.assertIn("Generated by bin/gen_config_reference.py", actual)

        proc = subprocess.run(
            [
                sys.executable,
                str(ROOT / "bin" / "gen_config_reference.py"),
                "--check",
            ],
            cwd=ROOT,
            capture_output=True,
            text=True,
            encoding="utf-8",
        )
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("OK:", proc.stdout)

    def test_reference_documents_every_schema_key(self):
        check_docs_mod = _load_check_docs()
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        reference = (ROOT / "docs" / "configuration_reference.md").read_text(encoding="utf-8")
        for top_key in schema["properties"]:
            self.assertIn(f"`{top_key}`", reference, top_key)
        for path in (
            "counts.fractional_policy",
            "counts.cache",
            "models[].formula",
            "models[].contrast",
            "models[].paired",
            "steps.survival",
            "steps.time_course",
            "organism.custom_gene_sets",
            "organism.id_mappings",
            "paired.subject_column",
            "survival.event_codes",
            "survival.censor_codes",
            "time_course.time_column",
            "time_course.time_unit",
            "time_course.hypotheses",
            "de_excel.top_n",
            "qc.pairing_columns",
            "run_manifest.env_file",
            "consistency.waived",
        ):
            self.assertIn(f"`{path}`", reference, path)
        schema_paths = check_docs_mod._schema_property_paths(schema)
        self.assertGreater(len(schema_paths), 100)
        for path in schema_paths:
            self.assertIn(f"`{path}`", reference, path)

    def test_generator_check_mode_detects_missing_and_stale_output(self):
        schema_path = ROOT / "workflow" / "schemas" / "config.schema.yaml"
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "reference.md"
            self.assertEqual(
                self.gen.main(["--schema", str(schema_path), "--out", str(out), "--check"]),
                1,
            )
            self.assertEqual(
                self.gen.main(["--schema", str(schema_path), "--out", str(out)]),
                0,
            )
            self.assertEqual(
                self.gen.main(["--schema", str(schema_path), "--out", str(out), "--check"]),
                0,
            )
            out.write_text(out.read_text(encoding="utf-8") + "\nstale\n", encoding="utf-8")
            self.assertEqual(
                self.gen.main(["--schema", str(schema_path), "--out", str(out), "--check"]),
                1,
            )


if __name__ == "__main__":
    unittest.main()
