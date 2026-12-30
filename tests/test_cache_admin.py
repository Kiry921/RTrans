"""Tests for counts cache lifecycle admin, CLI and run-summary footprint (#35)."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from rtrans_core.cache import (  # noqa: E402
    inspect_cache_entry,
    prune_cache,
    scan_cache,
    summarize_cache_usage,
)

CLI = ROOT / "bin" / "rtrans-cache.py"


def make_entry(
    root: Path,
    key: str,
    *,
    size: int = 100,
    mtime: float | None = None,
    valid: bool = True,
    n_genes: int = 10,
    n_samples: int = 2,
) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    entry = root / key
    entry.mkdir(parents=True, exist_ok=True)
    matrix = entry / "matrix.rds"
    matrix.write_bytes(b"R" * size)
    manifest = {
        "schema_version": 1,
        "kind": "rtrans_counts_cache",
        "cache_key": key,
        "matrix_file": "matrix.rds",
        "matrix_sha256": "0" * 64,
        "n_genes": n_genes,
        "n_samples": n_samples,
        "input_files": 2,
        "input_bytes": 50,
        "created": "2026-12-20T10:00:00Z",
        "hash_algorithm": "sha256",
        "fractional_policy": "reject",
    }
    if not valid:
        manifest["cache_key"] = "wrong-key"
    (entry / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    if mtime is not None:
        for p in (matrix, entry / "manifest.json"):
            os.utime(p, (mtime, mtime))
        os.utime(entry, (mtime, mtime))
    return entry


class CacheAdminTests(unittest.TestCase):
    def test_scan_list_and_info(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            make_entry(root, "keyA", size=120, n_genes=7, n_samples=3)
            make_entry(root, "badKey", valid=False)
            (root / ".tmp-staging").mkdir()
            (root / ".tmp-staging" / "part").write_bytes(b"x" * 10)
            scan = scan_cache(root)
            self.assertTrue(scan["exists"])
            self.assertEqual(scan["entry_count"], 2)
            self.assertEqual(scan["valid_count"], 1)
            self.assertEqual(scan["invalid_count"], 1)
            self.assertEqual(scan["hidden_count"], 1)
            self.assertEqual(scan["orphan_bytes"], 10)
            by_key = {e["key"]: e for e in scan["entries"]}
            self.assertTrue(by_key["keyA"]["valid"])
            self.assertEqual(by_key["keyA"]["n_genes"], 7)
            self.assertEqual(
                by_key["keyA"]["bytes"], 120 + len((root / "keyA" / "manifest.json").read_bytes())
            )
            self.assertFalse(by_key["badKey"]["valid"])
            self.assertEqual(by_key["badKey"]["status"], "invalid")

            info = inspect_cache_entry(root, "keyA", verify=True)
            self.assertIsNotNone(info)
            self.assertFalse(info["checksum_ok"])  # fixture checksum deliberately bogus
            self.assertIsNone(inspect_cache_entry(root, "../escape"))
            self.assertIsNone(inspect_cache_entry(root, "missing"))

    def test_prune_dry_run_ttl_entries_bytes_and_invalid(self):
        now = 2_000_000_000.0
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            old = now - 40 * 86400
            mid = now - 5 * 86400
            recent = now - 60
            make_entry(root, "old", size=100, mtime=old)
            make_entry(root, "mid", size=100, mtime=mid)
            make_entry(root, "recent", size=100, mtime=recent)
            make_entry(root, "invalid_old", size=80, mtime=old, valid=False)
            (root / ".tmp-old").mkdir()
            (root / ".tmp-old" / "x").write_bytes(b"x" * 5)
            os.utime(root / ".tmp-old", (old, old))

            dry = prune_cache(root, ttl_days=30, now=now, dry_run=True, max_entries=None)
            self.assertTrue(dry["dry_run"])
            self.assertEqual(dry["status"], "ok")
            planned = {r["key"]: r["reason"] for r in dry["removed"]}
            self.assertEqual(planned.get("old"), "ttl")
            self.assertEqual(planned.get("invalid_old"), "invalid")
            self.assertEqual(dry["orphans_removed_count"], 1)
            # dry run must not mutate the filesystem
            self.assertTrue((root / "old").is_dir())
            self.assertTrue((root / ".tmp-old").is_dir())

            applied = prune_cache(root, ttl_days=30, now=now, dry_run=False)
            self.assertEqual(applied["status"], "ok")
            self.assertFalse((root / "old").exists())
            self.assertFalse((root / "invalid_old").exists())
            self.assertTrue((root / "mid").is_dir())
            self.assertTrue((root / "recent").is_dir())
            self.assertFalse((root / ".tmp-old").exists())
            self.assertTrue(applied["removed_bytes"] > 0)
            self.assertFalse(any(p.name.startswith(".prune-") for p in root.iterdir()))

            # LRU by mtime: max_entries=1 keeps the newest (recent)
            res = prune_cache(root, max_entries=1, now=now, dry_run=False)
            self.assertEqual(res["status"], "ok")
            self.assertTrue((root / "recent").is_dir())
            self.assertFalse((root / "mid").exists())
            self.assertEqual(
                {r["key"]: r["reason"] for r in res["removed"]}.get("mid"),
                "max_entries",
            )

    def test_prune_max_bytes_lru(self):
        now = 2_000_000_000.0
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            make_entry(root, "k1", size=100, mtime=now - 400)
            make_entry(root, "k2", size=100, mtime=now - 300)
            make_entry(root, "k3", size=100, mtime=now - 200)
            sizes = {
                p.name: sum(f.stat().st_size for f in p.rglob("*") if f.is_file())
                for p in root.iterdir()
                if p.is_dir()
            }
            limit = max(sizes.values()) + 1
            res = prune_cache(root, max_bytes=limit, now=now, dry_run=True, min_age_seconds=0)
            self.assertTrue(res["dry_run"])
            reasons = {r["key"]: r["reason"] for r in res["removed"]}
            self.assertIn("k1", reasons)
            self.assertIn("k2", reasons)
            self.assertEqual(set(reasons.values()), {"max_bytes"})
            self.assertTrue(res["target_met"])
            applied = prune_cache(root, max_bytes=limit, now=now, dry_run=False, min_age_seconds=0)
            self.assertEqual(applied["status"], "ok")
            remaining = [p.name for p in root.iterdir() if p.is_dir()]
            self.assertEqual(remaining, ["k3"])

    def test_prune_skips_active_in_use_lock_and_cleans_stale(self):
        now = 2_000_000_000.0
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            entry = make_entry(root, "locked", size=100, mtime=now - 100)
            lock = entry / f".in-use-{os.getpid()}-abc123"
            lock.write_text("lock", encoding="utf-8")
            other = make_entry(root, "deletable", size=100, mtime=now - 50)
            # stale lock from a dead pid and very old marker should not protect
            stale = other / ".in-use-999999999-stale"
            stale.write_text("stale", encoding="utf-8")
            old_time = now - 5000
            os.utime(stale, (old_time, old_time))
            res = prune_cache(root, max_bytes=0, now=now, dry_run=False, lock_stale_seconds=60)
            self.assertEqual(res["in_use_entries"], 1)
            self.assertEqual(res["skipped_in_use"][0]["key"], "locked")
            self.assertTrue((root / "locked").is_dir())
            self.assertFalse((root / "deletable").exists())
            self.assertTrue(res["target_met"] is False)
            self.assertTrue(res["protected_bytes"] > 0)

    def test_prune_requires_policy_and_validates_numbers(self):
        with tempfile.TemporaryDirectory() as td:
            with self.assertRaises(ValueError):
                prune_cache(td)
            with self.assertRaises(ValueError):
                prune_cache(td, ttl_days=0)
            with self.assertRaises(ValueError):
                prune_cache(td, max_bytes=-1)
            with self.assertRaises(ValueError):
                prune_cache(td, max_entries=-1)

    def test_summarize_cache_usage_and_footprint(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            make_entry(root, "k1", size=50)
            infos = [
                {"status": "hit", "input_bytes": 1000, "cache_bytes": 50, "published": False},
                {"status": "hit", "input_bytes": 1000, "cache_bytes": 50, "published": False},
                {"status": "miss", "input_bytes": 500, "cache_bytes": 50, "published": True},
                {"status": "fallback", "input_bytes": 500, "cache_bytes": 0, "published": True},
                {"status": "disabled", "enabled": False, "cache_bytes": 0},
                {
                    "status": "bypassed",
                    "mode": "auto",
                    "enabled": True,
                    "input_bytes": 400,
                    "cache_bytes": 0,
                    "published": False,
                },
            ]
            summary = summarize_cache_usage(infos, cache_root=root)
            self.assertEqual(summary["reads"], 6)
            self.assertEqual(summary["hits"], 2)
            self.assertEqual(summary["misses"], 1)
            self.assertEqual(summary["fallbacks"], 1)
            self.assertEqual(summary["disabled"], 1)
            self.assertEqual(summary["bypassed"], 1)
            self.assertEqual(summary["other"], 0)
            self.assertEqual(summary["published_entries"], 2)
            self.assertEqual(summary["input_bytes_total"], 3400)
            self.assertEqual(summary["input_bytes_avoided_by_hits"], 2000)
            self.assertEqual(summary["footprint"]["entry_count"], 1)
            self.assertEqual(summary["footprint"]["valid_count"], 1)
            self.assertTrue(summary["footprint"]["exists"])

    def test_cli_list_info_prune_json(self):
        now = 2_000_000_000.0
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            make_entry(root, "key1", size=100, mtime=now - 10 * 86400)
            make_entry(root, "key2", size=100, mtime=now - 60)
            env = dict(os.environ)
            env["PYTHONIOENCODING"] = "utf-8"
            r = subprocess.run(
                [sys.executable, str(CLI), "--cache-dir", str(root), "--json", "list"],
                capture_output=True,
                text=True,
                encoding="utf-8",
                env=env,
            )
            self.assertEqual(r.returncode, 0, r.stderr)
            data = json.loads(r.stdout)
            self.assertEqual(data["entry_count"], 2)

            r_info = subprocess.run(
                [
                    sys.executable,
                    str(CLI),
                    "--cache-dir",
                    str(root),
                    "--json",
                    "info",
                    "key1",
                    "--no-verify",
                ],
                capture_output=True,
                text=True,
                encoding="utf-8",
                env=env,
            )
            self.assertEqual(r_info.returncode, 0, r_info.stderr)
            info = json.loads(r_info.stdout)
            self.assertTrue(info["ok"])
            self.assertEqual(info["entry"]["key"], "key1")
            r_missing = subprocess.run(
                [sys.executable, str(CLI), "--cache-dir", str(root), "--json", "info", "nope"],
                capture_output=True,
                text=True,
                encoding="utf-8",
                env=env,
            )
            self.assertEqual(r_missing.returncode, 1)

            r_prune = subprocess.run(
                [
                    sys.executable,
                    str(CLI),
                    "--cache-dir",
                    str(root),
                    "--json",
                    "prune",
                    "--ttl-days",
                    "5",
                    "--max-entries",
                    "1",
                ],
                capture_output=True,
                text=True,
                encoding="utf-8",
                env=env,
            )
            self.assertEqual(r_prune.returncode, 0, r_prune.stderr)
            planned = json.loads(r_prune.stdout)
            self.assertTrue(planned["dry_run"])
            self.assertTrue((root / "key1").is_dir())

            r_apply = subprocess.run(
                [
                    sys.executable,
                    str(CLI),
                    "--cache-dir",
                    str(root),
                    "--json",
                    "prune",
                    "--ttl-days",
                    "5",
                    "--max-entries",
                    "1",
                    "--apply",
                ],
                capture_output=True,
                text=True,
                encoding="utf-8",
                env=env,
            )
            self.assertEqual(r_apply.returncode, 0, r_apply.stderr)
            applied = json.loads(r_apply.stdout)
            self.assertFalse(applied["dry_run"])
            self.assertFalse((root / "key1").exists())
            self.assertTrue((root / "key2").is_dir())

            r_bad = subprocess.run(
                [sys.executable, str(CLI), "--cache-dir", str(root), "--json", "prune"],
                capture_output=True,
                text=True,
                encoding="utf-8",
                env=env,
            )
            self.assertEqual(r_bad.returncode, 2)
            self.assertFalse(json.loads(r_bad.stdout)["ok"])


if __name__ == "__main__":
    unittest.main()
