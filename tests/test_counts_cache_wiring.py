import sys
import unittest

import yaml

from helpers import ROOT, load_repo_plan_fixture

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402


def balanced_brackets(text):
    """Lightweight bracket-balance check ignoring R comments and strings."""
    stack = []
    pairs = {")": "(", "]": "[", "}": "{"}
    closers = {"(": ")", "[": "]", "{": "}"}
    i = 0
    n = len(text)
    state = None
    while i < n:
        ch = text[i]
        if state == "comment":
            if ch == "\n":
                state = None
            i += 1
            continue
        if state in ("'", '"', "`"):
            if ch == "\\" and state != "`":
                i += 2
                continue
            if ch == state:
                state = None
            i += 1
            continue
        if ch == "#":
            state = "comment"
            i += 1
            continue
        if ch in ("'", '"', "`"):
            state = ch
            i += 1
            continue
        if ch in closers:
            stack.append(ch)
        elif ch in pairs:
            if not stack or stack[-1] != pairs[ch]:
                return False, f"unexpected {ch!r} at offset {i}"
            stack.pop()
        i += 1
    if state in ("'", '"', "`"):
        return False, f"unterminated string {state!r}"
    if stack:
        return False, f"unclosed {stack[-1]!r}"
    return True, ""


class CountsCacheConfigAndPlanTests(unittest.TestCase):
    def _cfg(self):
        cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        cfg["counts"].setdefault("cache", "auto")
        return cfg

    def test_schema_and_repo_config_include_counts_cache(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        cache_spec = schema["properties"]["counts"]["properties"]["cache"]
        self.assertEqual(cache_spec["enum"], ["auto", "on", "off"])
        self.assertEqual(cache_spec["default"], "auto")
        threshold_spec = schema["properties"]["counts"]["properties"]["cache_auto_max_bytes"]
        self.assertEqual(threshold_spec["type"], "integer")
        self.assertEqual(threshold_spec["minimum"], 0)
        self.assertEqual(threshold_spec["default"], 1048576)
        cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        self.assertEqual(cfg["counts"]["cache"], "auto")
        self.assertEqual(cfg["counts"]["cache_auto_max_bytes"], 1048576)
        converter = (ROOT / "bin" / "rtrans-params-to-yaml.py").read_text(encoding="utf-8")
        self.assertIn('"cache": "auto"', converter)
        self.assertIn('"cache_auto_max_bytes": 1048576', converter)

    def test_config_validation_modes(self):
        validate_workflow_config(self._cfg(), ROOT)
        for mode in ("auto", "on", "off"):
            cfg = self._cfg()
            cfg["counts"]["cache"] = mode
            validate_workflow_config(cfg, ROOT)
        cfg = self._cfg()
        cfg["counts"]["cache"] = "always"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("counts.cache", str(ctx.exception))
        for bad in (-1, "65536", True, 1.5):
            cfg = self._cfg()
            cfg["counts"]["cache_auto_max_bytes"] = bad
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(cfg, ROOT)
            self.assertIn("cache_auto_max_bytes", str(ctx.exception))

    def test_analysis_plan_inputs_include_cache_mode(self):
        plan = build_analysis_plan(self._cfg(), ROOT)
        self.assertEqual(plan["inputs"]["counts"]["cache"], "auto")
        cfg = self._cfg()
        cfg["counts"]["cache"] = "off"
        plan_off = build_analysis_plan(cfg, ROOT)
        self.assertEqual(plan_off["inputs"]["counts"]["cache"], "off")
        snapshot = load_repo_plan_fixture()
        self.assertEqual(snapshot["inputs"]["counts"]["cache"], "auto")
        # Cache artifacts live under resources/, never canonical results/.
        outputs = plan["expected_outputs"]["all_results_outputs"]
        self.assertFalse(any("resources/cache" in p for p in outputs))
        self.assertFalse(any("cache/counts" in p for p in outputs))

    def test_gitignore_excludes_counts_cache(self):
        text = (ROOT / ".gitignore").read_text(encoding="utf-8")
        self.assertIn("resources/cache/", text)


class CountsCacheWiringTests(unittest.TestCase):
    def test_common_and_rules_wire_cache_inputs_and_cli(self):
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        self.assertIn("def counts_cache_mode():", common)
        self.assertIn("counts.get(\"cache\", \"auto\")", common)
        self.assertIn("def counts_cache_auto_max_bytes():", common)
        self.assertIn("counts.get(\"cache_auto_max_bytes\", 1048576)", common)
        qc_inputs = common[common.index("def qc_inputs("):common.index("def qc_targets(")]
        self.assertIn('"count_cache.R"', qc_inputs)
        design_inputs = common[common.index("def modern_de_inputs("):
                               common.index("def modern_de_stage_state(")]
        self.assertIn('"count_cache.R"', design_inputs)
        for smk_name in ("qc.smk", "modern_de.smk", "wgcna.smk"):
            smk = (ROOT / "workflow" / "rules" / smk_name).read_text(encoding="utf-8")
            self.assertIn("counts_cache = counts_cache_mode()", smk, smk_name)
            self.assertIn("counts_cache_auto_max_bytes = counts_cache_auto_max_bytes()", smk, smk_name)
            self.assertIn("--counts-cache {params.counts_cache:q}", smk, smk_name)
            self.assertIn(
                "--counts-cache-auto-max-bytes {params.counts_cache_auto_max_bytes}",
                smk, smk_name,
            )
        wgcna = (ROOT / "workflow" / "rules" / "wgcna.smk").read_text(encoding="utf-8")
        self.assertIn('"count_cache.R"', wgcna)

    def test_r_scripts_use_cached_loader_and_surface_status(self):
        scripts = ROOT / "workflow" / "scripts"
        design_cli = (scripts / "step_modern_de_design.R").read_text(encoding="utf-8")
        mono_cli = (scripts / "step_modern_de.R").read_text(encoding="utf-8")
        self.assertIn('"count_cache.R"', design_cli)
        self.assertIn('"count_cache.R"', mono_cli)
        design_impl = (scripts / "modern_de_design_impl.R").read_text(encoding="utf-8")
        self.assertIn("read_counts_validated_cached(", design_impl)
        self.assertIn("resolve_counts_cache_mode(args", design_impl)
        self.assertIn("resolve_counts_cache_auto_max_bytes(args)", design_impl)
        self.assertIn("auto_max_bytes = counts_cache_auto_max_bytes", design_impl)
        self.assertIn("counts_cache = counts_cache", design_impl)
        manifest_impl = (scripts / "modern_de_manifest_impl.R").read_text(encoding="utf-8")
        self.assertIn("counts_cache = if (!is.null(counts_cache))", manifest_impl)
        for name, context in (("step_qc.R", "qc"), ("step_wgcna.R", "wgcna")):
            text = (scripts / name).read_text(encoding="utf-8")
            self.assertIn('"count_cache.R"', text, name)
            self.assertIn("read_counts_validated_cached(", text, name)
            self.assertIn(f'context = "{context}"', text, name)
            self.assertIn("counts_cache = counts_cache", text, name)
            self.assertIn("counts_cache_log_line(counts_cache)", text, name)
            self.assertIn("resolve_counts_cache_auto_max_bytes(args)", text, name)
            self.assertIn("auto_max_bytes = counts_cache_auto_max_bytes", text, name)
        wgcna = (scripts / "step_wgcna.R").read_text(encoding="utf-8")
        self.assertIn('status = "not_used"', wgcna)
        qc = (scripts / "step_qc.R").read_text(encoding="utf-8")
        self.assertIn("Counts cache:", qc)

    def test_cache_script_contract_and_safety_rails(self):
        text = (ROOT / "workflow" / "scripts" / "count_cache.R").read_text(encoding="utf-8")
        for needle in (
            "read_counts_validated_cached <- function(",
            "counts_cache_build_fingerprint <- function(",
            "counts_cache_load <- function(",
            "counts_cache_publish <- function(",
            "counts_cache_quarantine_invalid <- function(",
            "COUNTS_CACHE_SCHEMA_VERSION",
            "COUNTS_CACHE_READER_VERSION",
            "direct_file_over_merged_parts",
            "fingerprint_json",
            "matrix_sha256",
            "genes_sha256",
            "sample_map",
            "merge_policy",
            "fractional_policy",
            "COUNTS_CACHE_AUTO_POLICY_VERSION",
            "COUNTS_CACHE_AUTO_SMALL_MAX_BYTES",
            "counts_cache_input_stats <- function(",
            "counts_cache_auto_policy_decision <- function(",
            "resolve_counts_cache_auto_max_bytes <- function(",
            "bypass_small_input",
            "auto_policy",
        ):
            self.assertIn(needle, text, needle)
        self.assertIn("incomplete cache entry", text)
        self.assertIn("cache matrix checksum mismatch", text)
        self.assertIn("Counts cache entry is invalid", text)
        self.assertIn("Counts cache publish failed", text)
        self.assertIn("RTRANS_COUNTS_CACHE_DIR", text)
        self.assertIn('status = "disabled"', text)
        self.assertIn('status <- "fallback"', text)
        self.assertIn('"bypassed"', text)
        self.assertIn("read_counts_validated(", text)
        self.assertIn("file.rename(tmp, final)", text)

    def test_count_io_exposes_source_resolver(self):
        text = (ROOT / "workflow" / "scripts" / "count_io.R").read_text(encoding="utf-8")
        self.assertIn("COUNT_IO_READER_VERSION <-", text)
        self.assertIn("resolve_per_sample_sources <- function(", text)
        self.assertIn("resolve_per_sample_sources(counts_abs", text)
        self.assertIn("direct_file_over_merged_parts", text)

    def test_run_manifest_surfaces_cache_fallback(self):
        text = (ROOT / "workflow" / "scripts" / "run_manifest.py").read_text(encoding="utf-8")
        self.assertIn("counts_cache_fallback", text)
        self.assertIn('cache_info.get("status") == "fallback"', text)
        cache_py = (ROOT / "workflow" / "scripts" / "rtrans_core" / "cache.py").read_text(
            encoding="utf-8"
        )
        self.assertIn('"bypassed"', cache_py)
        self.assertIn('"bypassed": statuses["bypassed"]', cache_py)

    def test_ci_runs_r_cache_tests_with_digest(self):
        ci_text = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        ci = yaml.safe_load(ci_text)
        r_tests = ci["jobs"]["r-tests"]
        steps_text = "\n".join(str(s.get("run", "")) for s in r_tests["steps"])
        self.assertIn("Rscript tests/test_count_cache.R", steps_text)
        # setup-r-dependencies is an action step; packages live in `with`
        self.assertIn("any::digest", ci_text)
        self.assertIn("any::R.utils", ci_text)
        bioc = yaml.safe_load(
            (ROOT / "workflow" / "envs" / "rtrans-bioc-ci.yaml").read_text(encoding="utf-8")
        )
        deps = {str(d).split("=")[0] for d in bioc["dependencies"]}
        self.assertIn("r-digest", deps)
        self.assertIn("r-r.utils", deps)


class CountsCacheRSyntaxTests(unittest.TestCase):
    def test_changed_r_files_balanced(self):
        files = [
            "workflow/scripts/count_io.R",
            "workflow/scripts/count_cache.R",
            "workflow/scripts/modern_de_design_impl.R",
            "workflow/scripts/modern_de_manifest_impl.R",
            "workflow/scripts/step_modern_de_design.R",
            "workflow/scripts/step_modern_de.R",
            "workflow/scripts/step_qc.R",
            "workflow/scripts/step_wgcna.R",
            "tests/test_count_cache.R",
            "tests/test_modern_de.R",
            "tests/test_modern_de_stages.R",
            "tests/test_qc.R",
            "tests/test_bioc_integration.R",
            "benchmarks/counts_cache_benchmark.R",
        ]
        for rel in files:
            path = ROOT / rel
            self.assertTrue(path.is_file(), rel)
            ok, detail = balanced_brackets(path.read_text(encoding="utf-8"))
            self.assertTrue(ok, f"{rel}: {detail}")


if __name__ == "__main__":
    unittest.main()
