import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from env_lock import (  # noqa: E402
    DEFAULT_ENV_REL,
    DEFAULT_LOCK_REL,
    parse_explicit_lock,
    validate_env_lock,
    validate_env_lock_files,
)
from run_manifest import collect_environment  # noqa: E402

CHECK_ENV_LOCK = ROOT / "bin" / "check_env_lock.py"


def _pkg_url(name, version, build="h0_0", channel="conda-forge", subdir="linux-64", ext=".conda"):
    return f"https://conda.anaconda.org/{channel}/{subdir}/{name}-{version}-{build}{ext}"


ENV_TEXT = """\
name: demo
channels:
  - conda-forge
  - bioconda
  - nodefaults
dependencies:
  - python=3.12
  - snakemake-minimal=9.*
  - r-base>=4.5
  - r-wgcna
  - diamond
"""


def _lock_text(urls):
    return "# platform: linux-64\n@EXPLICIT\n" + "\n".join(urls) + "\n"


GOOD_LOCK = _lock_text(
    [
        _pkg_url("python", "3.12.16", "h5f976f7_0_cpython"),
        _pkg_url(
            "snakemake-minimal", "9.27.2", "pyhdfd78af_0", channel="bioconda", subdir="noarch"
        ),
        _pkg_url("r-base", "4.5.3", "h06db8f6_9"),
        _pkg_url("r-wgcna", "1.74", "r45h0df16ae_1", channel="bioconda"),
        _pkg_url("diamond", "2.1.11", "h43a9b1a_0", channel="bioconda"),
        _pkg_url("libzlib", "1.3.2", "hc0fcb76_4"),
    ]
)


class EnvLockParserTests(unittest.TestCase):
    def test_parse_explicit_lock_extracts_conda_and_tar_bz2(self):
        text = _lock_text(
            [
                _pkg_url("python", "3.12.16", "h_0"),
                _pkg_url("_r-mutex", "1.0.1", "anacondar_1", subdir="noarch", ext=".tar.bz2"),
            ]
        )
        parsed = parse_explicit_lock(text)
        self.assertEqual(parsed["format"], "conda-explicit")
        self.assertEqual(parsed["platform"], "linux-64")
        self.assertEqual(parsed["package_count"], 2)
        self.assertEqual(parsed["errors"], [])
        by_name = {p["name"]: p for p in parsed["packages"]}
        self.assertEqual(by_name["_r-mutex"]["version"], "1.0.1")
        self.assertEqual(by_name["_r-mutex"]["build"], "anacondar_1")
        self.assertEqual(by_name["_r-mutex"]["subdir"], "noarch")
        self.assertEqual(by_name["python"]["channel"], "conda-forge")

    def test_repository_lockfile_matches_environment_spec(self):
        env_path = ROOT / DEFAULT_ENV_REL
        lock_path = ROOT / DEFAULT_LOCK_REL
        self.assertTrue(env_path.is_file(), env_path)
        self.assertTrue(lock_path.is_file(), lock_path)
        res = validate_env_lock_files(env_path, lock_path)
        self.assertTrue(res["ok"], res.get("issues"))
        self.assertEqual(res["lock_platform"], "linux-64")
        self.assertGreaterEqual(res["package_count"], 300)
        self.assertGreaterEqual(res["matched_dependency_count"], 20)
        self.assertEqual(res["issues"], [])
        lock_text = lock_path.read_text(encoding="utf-8")
        self.assertIn("/diamond-", lock_text)
        self.assertNotIn("bioconductor-wgcna-", lock_text)
        env_text = env_path.read_text(encoding="utf-8")
        self.assertIn("r-wgcna", env_text)
        self.assertIn("diamond", env_text)


class EnvLockValidationTests(unittest.TestCase):
    def test_valid_synthetic_lock(self):
        res = validate_env_lock(ENV_TEXT, GOOD_LOCK)
        self.assertTrue(res["ok"], res["issues"])
        self.assertEqual(res["package_count"], 6)
        self.assertEqual(res["env_dependency_count"], 5)
        self.assertEqual(res["matched_dependency_count"], 5)
        self.assertIn("conda-forge", res["lock_channels"])

    def test_missing_dependency_is_reported(self):
        lock = _lock_text(
            [
                _pkg_url("python", "3.12.16"),
                _pkg_url("snakemake-minimal", "9.27.2", channel="bioconda", subdir="noarch"),
                _pkg_url("r-base", "4.5.3"),
                _pkg_url("diamond", "2.1.11", channel="bioconda"),
            ]
        )
        res = validate_env_lock(ENV_TEXT, lock)
        self.assertFalse(res["ok"])
        self.assertTrue(any("r-wgcna" in i and "missing" in i for i in res["issues"]))

    def test_version_constraint_mismatch_is_reported(self):
        lock = _lock_text(
            [
                _pkg_url("python", "3.11.9"),
                _pkg_url("snakemake-minimal", "9.27.2", channel="bioconda", subdir="noarch"),
                _pkg_url("r-base", "4.4.2"),
                _pkg_url("r-wgcna", "1.74", channel="bioconda"),
                _pkg_url("diamond", "2.1.11", channel="bioconda"),
            ]
        )
        res = validate_env_lock(ENV_TEXT, lock)
        self.assertFalse(res["ok"])
        issues = "\n".join(res["issues"])
        self.assertIn("python=3.12", issues)
        self.assertIn("r-base>=4.5", issues)

    def test_wrong_platform_and_unexpected_channel_are_reported(self):
        lock = (
            "# platform: osx-64\n@EXPLICIT\n"
            + _pkg_url("python", "3.12.16", subdir="osx-64", channel="defaults")
            + "\n"
        )
        res = validate_env_lock(ENV_TEXT, lock)
        self.assertFalse(res["ok"])
        issues = "\n".join(res["issues"])
        self.assertIn("platform 'osx-64'", issues)
        self.assertIn("channel 'defaults'", issues)
        self.assertIn("unsupported platform subdir 'osx-64'", issues)

    def test_malformed_and_duplicate_lock_entries_are_reported(self):
        good_without_marker = _lock_text(
            [
                _pkg_url("python", "3.12.16"),
                _pkg_url("python", "3.12.16"),
                "https://conda.anaconda.org/conda-forge/linux-64/no-version.conda",
            ]
        ).replace("@EXPLICIT\n", "")
        bad = "not-an-explicit-line\n" + good_without_marker
        res = validate_env_lock(ENV_TEXT, bad)
        self.assertFalse(res["ok"])
        issues = "\n".join(res["issues"])
        self.assertIn("missing @EXPLICIT", issues)
        self.assertIn("invalid explicit lockfile line", issues)
        self.assertIn("duplicate package URL", issues)
        self.assertIn("unsupported conda archive filename", issues)

    def test_duplicate_package_name_with_different_url_is_reported(self):
        lock = _lock_text(
            [
                _pkg_url("python", "3.12.16"),
                _pkg_url("python", "3.12.15"),
                _pkg_url("snakemake-minimal", "9.27.2", channel="bioconda", subdir="noarch"),
                _pkg_url("r-base", "4.5.3"),
                _pkg_url("r-wgcna", "1.74", channel="bioconda"),
                _pkg_url("diamond", "2.1.11", channel="bioconda"),
            ]
        )
        res = validate_env_lock(ENV_TEXT, lock)
        self.assertFalse(res["ok"])
        self.assertIn("duplicate package 'python'", "\n".join(res["issues"]))

    def test_cli_json_and_exit_codes(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            env_file = td / "env.yaml"
            lock_file = td / "lock.txt"
            env_file.write_text(ENV_TEXT, encoding="utf-8")
            lock_file.write_text(GOOD_LOCK, encoding="utf-8")
            ok = subprocess.run(
                [
                    sys.executable,
                    str(CHECK_ENV_LOCK),
                    "--env-file",
                    str(env_file),
                    "--lockfile",
                    str(lock_file),
                    "--json",
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(ok.returncode, 0, ok.stderr)
            payload = json.loads(ok.stdout)
            self.assertTrue(payload["ok"])
            self.assertEqual(payload["package_count"], 6)
            self.assertEqual(payload["matched_dependencies"][0]["name"], "python")

            lock_file.write_text("# platform: linux-64\n@EXPLICIT\n", encoding="utf-8")
            bad = subprocess.run(
                [
                    sys.executable,
                    str(CHECK_ENV_LOCK),
                    "--env-file",
                    str(env_file),
                    "--lockfile",
                    str(lock_file),
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(bad.returncode, 1)
            self.assertIn("FAILED", bad.stderr)
            self.assertIn("missing", bad.stderr)

    def test_missing_files_fail_explicitly(self):
        res = validate_env_lock_files("/no/such/env.yaml", "/no/such/lock.txt")
        self.assertFalse(res["ok"])
        self.assertEqual(len(res["issues"]), 2)
        self.assertIn("environment file not found", res["issues"][0])
        self.assertIn("lockfile not found", res["issues"][1])


class EnvLockCiWiringTests(unittest.TestCase):
    def test_ci_validates_and_runs_e2e_from_explicit_lock(self):
        ci = yaml.safe_load((ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8"))
        jobs = ci["jobs"]
        self.assertIn("lockfile-check", jobs)
        self.assertIn("lockfile-e2e", jobs)
        check_steps = jobs["lockfile-check"]["steps"]
        check_runs = "\n".join(str(s.get("run", "")) for s in check_steps)
        self.assertIn("bin/check_env_lock.py", check_runs)

        job = jobs["lockfile-e2e"]
        self.assertIn("timeout-minutes", job)
        steps = job["steps"]
        mm = [s for s in steps if str(s.get("uses", "")).startswith("mamba-org/setup-micromamba@")]
        self.assertEqual(len(mm), 1)
        with_mm = mm[0]["with"]
        self.assertEqual(with_mm.get("environment-file"), DEFAULT_LOCK_REL)
        self.assertEqual(with_mm.get("environment-name"), "rtrans-lock")
        self.assertTrue(with_mm.get("cache-environment"))
        runs = "\n".join(str(s.get("run", "")) for s in steps)
        self.assertIn("bin/check_env_lock.py", runs)
        self.assertIn("benchmarks/run_fixture.py generate", runs)
        self.assertIn("--profile ci_smoke", runs)
        self.assertIn("snakemake all --cores 2", runs)
        self.assertIn("bin/check_e2e_fixture.py", runs)
        uploads = [
            s for s in steps if str(s.get("uses", "")).startswith("actions/upload-artifact@")
        ]
        self.assertEqual(len(uploads), 1)
        self.assertEqual(uploads[0].get("if"), "always()")

    def test_collect_environment_records_pinned_lock_metadata(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            envs = root / "workflow" / "envs"
            envs.mkdir(parents=True)
            (envs / "rtrans.yaml").write_text(ENV_TEXT, encoding="utf-8")
            (envs / "rtrans.lock.linux-64.txt").write_text(GOOD_LOCK, encoding="utf-8")
            env = collect_environment(root, collect_r_packages=False)
            self.assertTrue(env["lock"]["available"])
            pinned = env["pinned_lock"]
            self.assertTrue(pinned["available"])
            self.assertEqual(pinned["path"], "workflow/envs/rtrans.lock.linux-64.txt")
            self.assertEqual(pinned["format"], "conda-explicit")
            self.assertEqual(pinned["platform"], "linux-64")
            self.assertEqual(pinned["package_count"], 6)
            self.assertEqual(len(pinned["sha256"]), 64)
            self.assertIn("@EXPLICIT", pinned["content"])
            self.assertIsNone(pinned["reason"])
            self.assertEqual(pinned["errors"], [])

    def test_collect_environment_missing_pinned_lock_is_explicit(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            (root / "workflow" / "envs").mkdir(parents=True)
            (root / "workflow" / "envs" / "rtrans.yaml").write_text(ENV_TEXT, encoding="utf-8")
            env = collect_environment(root, collect_r_packages=False)
            pinned = env["pinned_lock"]
            self.assertFalse(pinned["available"])
            self.assertIsNone(pinned["sha256"])
            self.assertIn("pinned lockfile not found", pinned["reason"])


if __name__ == "__main__":
    unittest.main()
