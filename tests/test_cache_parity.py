"""Parity tests between ``bin/rtrans.py cache`` and ``bin/rtrans-cache.py`` (#57).

Both CLIs consume the canonical lifecycle core in ``rtrans_core.cache`` (the
``rtrans cache`` view is built by ``rtrans_core.cache_adapter``).  These tests
check that list/info/prune agree on valid/invalid/incomplete entries, checksum
verification (sha256/md5), in-use lock protection and explicit pruning.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

from helpers import ROOT

RTRANS_PY = ROOT / "bin" / "rtrans.py"
CACHE_CLI = ROOT / "bin" / "rtrans-cache.py"


def _run(*parts):
    flat = []
    for part in parts:
        if isinstance(part, (list, tuple)):
            flat.extend(part)
        else:
            flat.append(part)
    if flat and isinstance(flat[0], Path):
        cli = flat[0]
        argv = [str(p) for p in flat[1:]]
    else:
        cli = RTRANS_PY
        argv = [str(p) for p in flat]
    env = dict(os.environ)
    env.pop("RTRANS_COUNTS_CACHE_DIR", None)
    env["PYTHONIOENCODING"] = "utf-8"
    return subprocess.run(
        [sys.executable, str(cli), *argv],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=env,
    )


def _write_entry(
    cache_dir: Path,
    key: str,
    *,
    matrix: bytes = b"matrix-bytes",
    mtime: float | None = None,
    manifest_updates: dict | None = None,
    hash_algorithm: str = "sha256",
    checksum_override: str | None = None,
    write_matrix: bool = True,
    write_manifest: bool = True,
    raw_manifest: str | None = None,
) -> Path:
    entry = cache_dir / key
    entry.mkdir(parents=True, exist_ok=True)
    if write_matrix:
        (entry / "matrix.rds").write_bytes(matrix)
    if write_manifest:
        if raw_manifest is not None:
            (entry / "manifest.json").write_text(raw_manifest, encoding="utf-8")
        else:
            digest = hashlib.new(hash_algorithm, matrix).hexdigest()
            manifest = {
                "schema_version": 1,
                "kind": "rtrans_counts_cache",
                "created": "2026-01-01T00:00:00Z",
                "cache_key": key,
                "hash_algorithm": hash_algorithm,
                "reader_version": "1",
                "matrix_file": "matrix.rds",
                "matrix_sha256": checksum_override or digest,
                "samples": ["s1", "s2"],
                "n_samples": 2,
                "n_genes": 3,
                "fractional_policy": "reject",
                "input_files": 2,
                "input_bytes": 20,
                "fingerprint": {
                    "counts_config": {"dir": "counts", "suffix": ".txt", "table": None}
                },
            }
            if manifest_updates:
                manifest.update(manifest_updates)
            (entry / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    if mtime is not None:
        for p in list(entry.rglob("*")) + [entry]:
            os.utime(p, (mtime, mtime))
    return entry


def _make_fixture(cache_dir: Path, *, now: float | None = None) -> dict:
    now = time.time() if now is None else now
    old = now - 40 * 86400
    mid = now - 5 * 86400
    _write_entry(cache_dir, "good-sha", mtime=old, matrix=b"good-matrix-bytes")
    _write_entry(cache_dir, "good-md5", mtime=mid, hash_algorithm="md5", matrix=b"md5-bytes")
    _write_entry(cache_dir, "badsum", mtime=mid, checksum_override="0" * 64)
    _write_entry(
        cache_dir,
        "invalid-key",
        mtime=mid,
        manifest_updates={"cache_key": "wrong-key"},
    )
    (cache_dir / "incomplete").mkdir(parents=True)
    _write_entry(cache_dir, "badjson", mtime=mid, raw_manifest="{not json")
    _write_entry(cache_dir, "no-matrix", mtime=mid, write_matrix=False)
    locked = _write_entry(cache_dir, "locked", mtime=old, matrix=b"locked-bytes")
    lock = locked / f".in-use-{os.getpid()}-parity"
    lock.write_text("lock", encoding="utf-8")
    locked_dead = _write_entry(cache_dir, "stale-lock", mtime=old, matrix=b"stale-bytes")
    stale_lock = locked_dead / f".in-use-{999999999}-old"
    stale_lock.write_text("stale", encoding="utf-8")
    os.utime(stale_lock, (old, old))
    os.utime(locked, (old, old))
    (cache_dir / ".tmp-staging").mkdir()
    (cache_dir / ".tmp-staging" / "part").write_bytes(b"x" * 10)
    old_tmp = cache_dir / ".tmp-old"
    old_tmp.mkdir()
    (old_tmp / "part").write_bytes(b"y" * 7)
    os.utime(old_tmp, (old, old))
    (cache_dir / "stray.txt").write_text("junk", encoding="utf-8")
    return {"now": now, "old": old, "mid": mid, "locked": locked}


class CacheCliParityTests(unittest.TestCase):
    def test_list_parity_valid_invalid_hidden_and_locks(self):
        with tempfile.TemporaryDirectory() as td:
            cache_dir = Path(td) / "cache"
            _make_fixture(cache_dir)

            canonical_proc = _run(CACHE_CLI, ["--cache-dir", cache_dir, "--json", "list"])
            self.assertEqual(canonical_proc.returncode, 0, canonical_proc.stderr)
            canonical = json.loads(canonical_proc.stdout)

            legacy_proc = _run(
                ["cache", "list", "--root", Path(td), "--cache-dir", cache_dir, "--json"]
            )
            self.assertEqual(legacy_proc.returncode, 0, legacy_proc.stderr)
            legacy = json.loads(legacy_proc.stdout)
            self.assertTrue(legacy["ok"])
            self.assertTrue(legacy["read_only"])
            self.assertTrue(legacy["exists"])

            canonical_by_key = {e["key"]: e for e in canonical["entries"]}
            legacy_by_key = {e["cache_key"]: e for e in legacy["entries"]}
            # Stray files are surfaced by the legacy view but are not cache entries.
            self.assertEqual(legacy_by_key["stray.txt"]["status"], "unexpected_file")
            self.assertNotIn("stray.txt", canonical_by_key)
            for key, centry in canonical_by_key.items():
                lentry = legacy_by_key[key]
                self.assertEqual(lentry["bytes"], centry["bytes"], key)
                self.assertEqual(lentry["status"] == "ok", centry["valid"], key)
                if centry["n_genes"] is not None:
                    self.assertEqual(lentry["manifest"]["n_genes"], centry["n_genes"], key)
                    self.assertEqual(lentry["manifest"]["n_samples"], centry["n_samples"], key)
                self.assertFalse(lentry["hidden"], key)
            for key in ("invalid-key", "incomplete", "badjson", "no-matrix"):
                self.assertFalse(canonical_by_key[key]["valid"], key)
                self.assertIn(legacy_by_key[key]["status"], ("invalid", "incomplete"), key)
            self.assertEqual(canonical_by_key["badjson"]["status"], "invalid")
            self.assertEqual(canonical["in_use_count"], 1)
            self.assertEqual(
                canonical["valid_count"], 5
            )  # good-sha, good-md5, badsum (checksum not checked), locked, stale-lock
            self.assertEqual(
                legacy["totals"]["valid_entries"],
                canonical["valid_count"],
            )
            self.assertEqual(
                legacy["totals"]["hidden_entries"],
                canonical["hidden_count"],
            )
            hidden_keys = {e["cache_key"] for e in legacy["entries"] if e["hidden"]}
            self.assertIn(".tmp-staging", hidden_keys)
            self.assertIn(".tmp-old", hidden_keys)

    def test_checksum_verify_parity_sha256_and_md5(self):
        with tempfile.TemporaryDirectory() as td:
            cache_dir = Path(td) / "cache"
            _make_fixture(cache_dir)
            for key, expected_ok in (("good-sha", True), ("good-md5", True), ("badsum", False)):
                canonical_proc = _run([CACHE_CLI, "--cache-dir", cache_dir, "--json", "info", key])
                self.assertEqual(canonical_proc.returncode, 0, canonical_proc.stderr)
                canonical = json.loads(canonical_proc.stdout)
                self.assertEqual(canonical["entry"]["checksum_ok"], expected_ok, key)

                legacy_proc = _run(
                    ["cache", "info", key, "--root", td, "--cache-dir", cache_dir, "--json"]
                )
                self.assertEqual(legacy_proc.returncode, 0, legacy_proc.stderr)
                legacy = json.loads(legacy_proc.stdout)
                lentry = legacy["entry"]
                self.assertTrue(lentry["checksum_checked"], key)
                self.assertEqual(lentry["matrix"]["checksum_matches_manifest"], expected_ok, key)
                self.assertEqual(lentry["status"] == "ok", expected_ok, key)

            # --no-verify skips hashing without changing entry validity/lookup.
            no_verify = _run(
                [
                    "cache",
                    "info",
                    "badsum",
                    "--no-verify",
                    "--root",
                    td,
                    "--cache-dir",
                    cache_dir,
                    "--json",
                ]
            )
            self.assertEqual(no_verify.returncode, 0, no_verify.stderr)
            payload = json.loads(no_verify.stdout)["entry"]
            self.assertFalse(payload["checksum_checked"])
            self.assertIsNone(payload["matrix"]["checksum_matches_manifest"])
            self.assertEqual(payload["status"], "ok")

            missing = _run(
                ["cache", "info", "nope", "--root", td, "--cache-dir", cache_dir, "--json"]
            )
            self.assertEqual(missing.returncode, 1)
            self.assertFalse(json.loads(missing.stdout)["ok"])

    def test_prune_dry_run_and_apply_parity_with_locks_and_invalid(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            dir_a = base / "cache_a"
            dir_b = base / "cache_b"
            _make_fixture(dir_a)
            _make_fixture(dir_b)
            common_args = ["--ttl-days", "30", "--max-entries", "3"]

            dry_canonical = _run([CACHE_CLI, "--cache-dir", dir_a, "--json", "prune", *common_args])
            self.assertEqual(dry_canonical.returncode, 0, dry_canonical.stderr)
            c_dry = json.loads(dry_canonical.stdout)

            dry_legacy = _run(
                [
                    "cache",
                    "prune",
                    "--root",
                    td,
                    "--cache-dir",
                    dir_b,
                    "--json",
                    *common_args,
                ]
            )
            self.assertEqual(dry_legacy.returncode, 0, dry_legacy.stderr)
            l_dry = json.loads(dry_legacy.stdout)

            self.assertTrue(c_dry["dry_run"])
            self.assertTrue(l_dry["dry_run"])
            self.assertEqual(c_dry["dry_run"], l_dry["dry_run"])
            self.assertEqual(c_dry["status"], l_dry["status"])
            self.assertEqual(
                {r["key"]: r["reason"] for r in c_dry["removed"]},
                {r["key"]: r["reason"] for r in l_dry["removed"]},
            )
            self.assertEqual(
                [item["key"] for item in c_dry["skipped_in_use"]],
                [item["key"] for item in l_dry["skipped_in_use"]],
            )
            self.assertIn("locked", [item["key"] for item in l_dry["skipped_in_use"]])
            self.assertIn(
                "invalid",
                {r["reason"] for r in l_dry["removed"]}.union(
                    {r["reason"] for r in c_dry["removed"]}
                ),
            )
            # Dry-run never mutates either fixture.
            for d in (dir_a, dir_b):
                self.assertTrue((d / "locked").is_dir())
                self.assertTrue((d / "good-sha").is_dir())
                self.assertTrue((d / ".tmp-old").is_dir())

            apply_canonical = _run(
                [
                    CACHE_CLI,
                    "--cache-dir",
                    dir_a,
                    "--json",
                    "prune",
                    "--apply",
                    *common_args,
                ]
            )
            self.assertEqual(apply_canonical.returncode, 0, apply_canonical.stderr)
            c_apply = json.loads(apply_canonical.stdout)
            apply_legacy = _run(
                [
                    "cache",
                    "prune",
                    "--apply",
                    "--root",
                    td,
                    "--cache-dir",
                    dir_b,
                    "--json",
                    *common_args,
                ]
            )
            self.assertEqual(apply_legacy.returncode, 0, apply_legacy.stderr)
            l_apply = json.loads(apply_legacy.stdout)

            self.assertFalse(c_apply["dry_run"])
            self.assertFalse(l_apply["dry_run"])
            self.assertEqual(
                sorted(p.name for p in dir_a.iterdir()),
                sorted(p.name for p in dir_b.iterdir()),
            )
            self.assertEqual(
                {r["key"] for r in c_apply["removed"] if r.get("removed")},
                {r["key"] for r in l_apply["removed"] if r.get("removed")},
            )
            self.assertTrue((dir_a / "locked").is_dir())
            self.assertTrue((dir_b / "locked").is_dir())
            self.assertFalse((dir_a / "invalid-key").exists())
            self.assertFalse((dir_b / "invalid-key").exists())
            self.assertFalse((dir_a / ".tmp-old").exists())
            self.assertFalse((dir_b / ".tmp-old").exists())

            invalid_policy = _run(["cache", "prune", "--root", td, "--cache-dir", dir_b, "--json"])
            self.assertEqual(invalid_policy.returncode, 2)
            self.assertFalse(json.loads(invalid_policy.stdout)["ok"])

    def test_env_cache_dir_override_matches_explicit_cache_dir(self):
        with tempfile.TemporaryDirectory() as td:
            cache_dir = Path(td) / "cache"
            _write_entry(cache_dir, "env-key")
            other_root = Path(td) / "other"
            other_root.mkdir()
            env = dict(os.environ)
            env.pop("RTRANS_COUNTS_CACHE_DIR", None)
            env["RTRANS_COUNTS_CACHE_DIR"] = str(cache_dir)
            env["PYTHONIOENCODING"] = "utf-8"
            by_env = subprocess.run(
                [
                    sys.executable,
                    str(RTRANS_PY),
                    "cache",
                    "list",
                    "--root",
                    str(other_root),
                    "--json",
                ],
                capture_output=True,
                text=True,
                encoding="utf-8",
                env=env,
            )
            by_flag = _run(["cache", "list", "--root", td, "--cache-dir", cache_dir, "--json"])
            self.assertEqual(by_env.returncode, 0, by_env.stderr)
            self.assertEqual(by_flag.returncode, 0, by_flag.stderr)
            env_payload = json.loads(by_env.stdout)
            flag_payload = json.loads(by_flag.stdout)
            self.assertEqual(env_payload["totals"], flag_payload["totals"])
            self.assertEqual(
                [e["cache_key"] for e in env_payload["entries"]],
                [e["cache_key"] for e in flag_payload["entries"]],
            )


if __name__ == "__main__":
    unittest.main()
