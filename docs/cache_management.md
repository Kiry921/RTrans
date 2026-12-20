# Validated raw-counts cache lifecycle (issue #35)

The shared validated raw-counts cache (issue #10) lives under
`resources/cache/counts/<cache_key>/` (or an explicit cache directory) with
`manifest.json` and `matrix.rds`. Hidden `.tmp-*`/`.invalid-*`/`.prune-*`
directories are never cache hits. See `benchmarks/README.md` and
`benchmarks/baselines/counts_cache_measured.yaml` for the performance
measurements behind the policy recommendations.

## CLI

```bash
python bin/rtrans-cache.py list
python bin/rtrans-cache.py info <cache_key> [--no-verify]
python bin/rtrans-cache.py prune --dry-run --ttl-days 30 --max-mb 512 --max-entries 100
python bin/rtrans-cache.py prune --apply --ttl-days 30 --max-mb 512
```

Options:

- `--root PATH` / `--cache-dir PATH` select the project root / cache store.
- `--json` prints machine-readable JSON for every subcommand.
- `list` reports entry count, status (`valid`/`invalid`/`incomplete`), bytes,
  mtime, dimensions and in-use markers; hidden staging directories are listed
  separately.
- `info KEY` prints manifest metadata and verifies `matrix.rds` SHA-256 against
  `matrix_sha256` (disable with `--no-verify`); missing keys exit 1.
- `prune` supports policies `--ttl-days N` (older than N days), `--max-bytes N`
  / `--max-mb N` (total footprint), `--max-entries N` and invalid/incomplete
  entry cleanup (`--remove-invalid`, default) plus old hidden staging directory
  cleanup (`--clean-orphans`, default; `--min-age-seconds` protects recent
  staging dirs). Precedence: invalid, TTL, max-entries, then max-bytes. Entries
  are ordered by last activity (entry file mtime) and the oldest are evicted.
- **Dry-run is the default.** `--apply` performs deletions; `--dry-run` is an
  explicit alias. `python bin/rtrans-cache.py prune ...` without `--apply`
  never modifies files. A prune without any TTL/size/entry policy is rejected
  (exit code 2); invalid configuration is also exit code 2.

## Safety semantics

- **In-use protection:** while `count_cache.R::counts_cache_load()` reads an
  entry it creates a short-lived `.in-use-<pid>-<token>` marker inside the
  entry and removes it on exit. `prune` skips entries with a live pid or a
  fresh lock marker (within `--lock-stale-seconds`, default 600); stale markers
  from dead processes do not protect forever and are removed with the entry or
  ignored. Protected bytes/counts still count toward the target; when a target
  cannot be met because entries are in use, the report sets `target_met: false`
  and prints a warning (dry-run exits 0; apply exits 0 unless a deletion error
  occurred).
- **Atomic deletion:** selected entries are first renamed to a hidden
  `.prune-<key>-<pid>-<token>` directory and then removed recursively; on a
  delete failure the rename is rolled back so a partially deleted entry is
  never visible under its canonical key. Concurrent readers/writers see either
  the complete entry or a cache miss (the hidden directory is ignored).
- **Corruption handling:** invalid/incomplete entries are reported by `list`/
  `info`, removed by `prune` unless `--no-remove-invalid`, and in `auto` mode
  the R reader already falls back to a direct read, quarantines and republishes
  the entry with an explicit warning/status.
- **Footprint/hit-miss summary:** `run_manifest.py` aggregates `counts_cache`
  blocks from active model/QC/WGCNA manifests into `run_manifest.json` →
  `cache_summary` (`reads`, `hits`, `misses`, `fallbacks`, `disabled`,
  `published_entries`, `input_bytes_total`,
  `input_bytes_avoided_by_hits`, `cache_bytes_reported`, and `footprint` from
  the cache store scan: entries/valid/invalid/in_use/total/orphan bytes).

## Adaptive `auto` policy guidance

The benchmark (300 genes × 8 samples, 9 consumer processes) showed cache hits
reduce read I/O by ~29% for overlapping consumers, while small/disjoint
single-consumer workloads are slightly slower with cache (`auto` vs direct) and
disjoint workloads ~2x slower because fingerprint/publication overhead is paid
without reuse. `counts.cache: auto` therefore remains the default for
multi-model/QC/WGCNA runs and cross-run reuse, and records an
`auto_policy_hint` in the `counts_cache` status/manifest block for small inputs
(< 64 KB) noting that `counts.cache: "off"` may be faster for one-off
single-consumer or disjoint workloads. Recommended default: use `"off"` for
one-off small/disjoint analyses; use `"on"` when a valid cache is required and
silent fallback is unacceptable; use `"auto"` otherwise. This guidance is
recorded in `docs/user_guide.md`, `docs/ru/user_guide.md`,
`benchmarks/README.md` and the config schema description.
