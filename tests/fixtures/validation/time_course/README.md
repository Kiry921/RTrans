# Realistic time-course validation fixture (issue #58)

Deterministic synthetic longitudinal bulk RNA-seq-style counts generated
by `python benchmarks/validation_fixtures.py generate` with seed `58058`.  Synthetic identifiers (`SYNTC*`) make clear
this is **not** biological data; the design and count model are
realistic (negative-binomial counts, gene-specific dispersion, unequal
library sizes, repeated subjects, zero/low-count genes).

- `realistic_samples.tsv`: 2 groups (A/B) x 4 subjects x 3 timepoints
  (0, 3, 14 days) = 24 samples; repeated measures per subject plus
  unused `batch`/`sex` metadata columns.
- `realistic_counts.tsv`: 200 genes x 24 samples.

Regenerate/verify (offline):

```bash
python benchmarks/validation_fixtures.py generate --out-dir tests/fixtures/validation
python benchmarks/validation_fixtures.py verify --out-dir tests/fixtures/validation
```
