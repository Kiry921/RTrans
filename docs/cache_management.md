# Validated raw-counts cache lifecycle (issues #35/#59)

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

`python bin/rtrans.py cache list|info [--no-verify]|prune ...` is an equivalent
interface over the same `rtrans_core.cache` adapter (`rtrans cache` keeps the
legacy read-only `list`/`info` view and supports dry-run-by-default `prune`
with the same JSON fields/exit codes as `bin/rtrans-cache.py`; see
`docs/architecture_refactor.md`).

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

## Adaptive `auto` policy (issue #59)

`counts.cache: auto` (default) is now adaptive rather than always-on:

- **Below the threshold (`counts.cache_auto_max_bytes`, default `1048576` =
  1 MiB):** before any content hashing/fingerprinting, `auto` resolves the
  actual source files (direct-file over merged-parts precedence, or
  `counts.table`), sums their sizes, and performs a direct validated read with
  `status="bypassed"`. It does **not** build a fingerprint, publish an entry,
  create the cache directory, or acquire/quarantine cache entries. The
  `counts_cache` block carries `auto_policy` (`policy_version`,
  `threshold_bytes`, `input_bytes`, `input_files`, `source_mode`,
  `use_cache: false`, `decision: "bypass_small_input"`) plus `reason` and
  `auto_policy_hint`; `hash_algorithm` is `null` because no hash was computed.
- **At/above the threshold:** the normal cache lookup/publish path is used
  unchanged (manifest/fingerprint/checksum verification, corrupt-entry
  quarantine and `status="fallback"` in `auto`, explicit errors in `"on"`,
  atomic publish, `.in-use-*` reader locks). `auto_policy.decision` is
  `"use_cache_above_threshold"`.
- **Explicit `"on"`:** ignores the size threshold and always uses/requires the
  cache (miss -> publish, hit, or explicit error on invalid/publish failure).
  `auto_policy` is `null`.
- **Explicit `"off"`:** never reads/writes the cache (`status="disabled"`),
  regardless of size.
- **Threshold configuration:** `counts.cache_auto_max_bytes` (YAML, default
  `1048576`, `0` disables the bypass), CLI
  `--counts-cache-auto-max-bytes` on the R step scripts, or the R API argument
  `read_counts_validated_cached(..., auto_max_bytes=)`. Invalid/negative
  values fail explicitly.

`run_manifest.json` `cache_summary` adds an explicit `bypassed` counter (and
keeps `reads`, `hits`, `misses`, `fallbacks`, `disabled`, `published_entries`,
`input_bytes_total`, `input_bytes_avoided_by_hits`, `cache_bytes_reported`,
`other`, `footprint`); `bypassed` reads are not hits, do not count as cache
savings, and have `published=false`/`cache_bytes=0`.

### Measured evidence and acceptance thresholds

Synthetic fixture, 9 consumer Rscript processes, 3 repeated runs per size,
modes interleaved per consumer to reduce shared-host load drift (measurements
2026-12-30 on `eimb2-internal`, R 4.5.3; snapshot
`benchmarks/baselines/counts_cache_auto_policy.yaml`, raw outputs under
`/tmp/rtrans_issue59/` on the server). Ratios are `elapsed_total` cache/auto
vs direct (`counts.cache: off`); medians across the 3 runs.

| Scenario | Input bytes/consumer | Auto decision | Auto/direct elapsed ratio (median, range) | Forced `on`/direct median | Published entries |
|---|---|---|---|---|---|
| small overlapping (300 genes × 8) | 37,870 (<1 MiB) | bypassed ×9 | 0.998 (0.906–1.094) | 1.21 | 0 |
| small disjoint (300 genes × 2) | 9,473 (<1 MiB) | bypassed ×9 | 1.016 (1.007–1.082) | 1.88 | 0 |
| medium overlapping (3000 × 8) | 378,686 (<1 MiB) | bypassed ×9 | 0.985 (0.970–1.012) | 1.18 | 0 |
| medium disjoint (3000 × 2) | 94,656 (<1 MiB) | bypassed ×9 | 1.002 (0.851–1.191) | 1.70 | 0 |
| large overlapping (20000 × 8) | 2,525,108 (>1 MiB) | 1 miss + 8 hits | 0.996 (0.919–1.024); pooled 6 runs median 0.965 | 0.97 | 1 |
| large disjoint below threshold (20000 × 2) | 631,206 (<1 MiB) | bypassed ×9 | 1.033 (0.996–1.060) | 1.85 | 0 |
| large disjoint above threshold (20000 × 8) | 2,525,108 (>1 MiB) | 9 misses | 1.702 (1.680–1.891) | 1.67 | 9 |

All `all_matrices_equal=true`: cache/auto/forced/off matrices and validation
reports are identical. For large overlapping inputs, cache hits keep elapsed
time neutral-to-better (≤1.02x direct in every run, pooled median 0.965), but
`rchar` counters are ~8x higher (55.2 MB vs 6.9 MB total) because fingerprinting
hashes every input file and reads `matrix.rds`, whereas direct
`data.table::fread` uses mmap on Linux (not counted in `rchar`). This is
recorded explicitly rather than hidden; the cache benefit is primarily avoiding
re-validation/parsing across consumers and cross-run reuse, not raw syscall
read bytes.

Acceptance thresholds used for this policy (recorded in the baseline file):

1. **Small/below-threshold bypass:** every consumer records
   `status="bypassed"`, `published=false`, 0 published entries, no cache
   directory/entry writes, matrices identical to direct; median auto/direct
   elapsed ratio ≤ 1.25. Measured medians 0.985–1.033 — **pass**.
2. **Small/disjoint forced-cache overhead:** explicit `"on"` is measurably
   slower than adaptive `auto` on below-threshold disjoint workloads (expected
   ~1.7–1.9x direct). Measured 1.70–1.88 — **confirms bypass removes the
   overhead**.
3. **At/above-threshold overlapping reuse:** auto gets ≥8/9 hits for 9
   consumers, 1 published entry, matrices identical, median auto/direct
   elapsed ratio ≤ 1.05. Measured 8 hits/1 miss, ratio 0.965–0.996 — **pass**.
4. **Large disjoint guidance:** above-threshold disjoint consumers get 0 hits
   and pay publication/fingerprint overhead (~1.7x slower); results remain
   identical. Documented recommendation: use `counts.cache: "off"` for known
   single-consumer/disjoint large workloads.
5. **Semantics/integrity:** explicit `on`/`off`, fingerprint/checksum
   validation, quarantine/fallback, atomic publish, in-use locks and
   manifest/`cache_summary` fields (including `bypassed`) are covered by
   `tests/test_count_cache.R`, `tests/test_counts_cache_wiring.py`,
   `tests/test_cache_admin.py`, `tests/test_run_manifest.py` and the benchmark
   tests.

Regenerate with the benchmark commands in `benchmarks/README.md`; do not
fabricate baseline numbers after reader/fixture changes.

### Migration guidance

- **Default change:** previously `auto` always fingerprinted/published even for
  tiny inputs. Now inputs below 1 MiB are served by the direct validated read
  and the step manifests/`cache_summary` report `status="bypassed"` plus a
  structured `auto_policy`. Code that expected `"hit"`/`"miss"` for small
  fixtures should accept `"bypassed"` (or set `cache_auto_max_bytes: 0` /
  `counts.cache: "on"` to force old cache-on behavior).
- **To keep caching small inputs** (e.g. many cross-run consumers of a small
  matrix, or an explicit cache contract): set `counts.cache: "on"` (always uses
  and requires the cache, errors instead of fallback) or lower
  `counts.cache_auto_max_bytes` (e.g. `0` to disable the bypass). Quote
  `"on"`/`"off"` in YAML 1.1 because unquoted values parse as booleans.
- **For one-off single-consumer or disjoint workloads** (especially larger
  inputs where the threshold would otherwise enable the cache): set
  `counts.cache: "off"` for direct validated reads only.
- **For multi-model/QC/WGCNA runs and cross-run reuse:** keep `"auto"`; small
  inputs bypass safely, larger inputs reuse the validated cache. No changes to
  cache fingerprints/keys, manifest fields (only additive `auto_policy` and
  `bypassed` status/counters), lifecycle CLI (`bin/rtrans-cache.py`) or
  `resources/cache/counts/` layout are required; existing cache entries remain
  valid for at/above-threshold inputs.
- **Custom thresholds:** prefer `counts.cache_auto_max_bytes` in
  `config/config.yaml` (validated as a non-negative integer; schema default
  1048576) and document the value alongside benchmark evidence if changed. The
  R API accepts `auto_max_bytes=...` for tests/benchmarks; CLI steps accept
  `--counts-cache-auto-max-bytes N`.

This guidance is recorded in `docs/user_guide.md`, `docs/ru/user_guide.md`,
`benchmarks/README.md`, `benchmarks/baselines/counts_cache_auto_policy.yaml`
and the config schema descriptions.
