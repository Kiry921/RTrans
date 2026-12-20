# Representative workload benchmark and resource calibration (issue #34)

Reproducible server measurement of a larger offline fixture profile
(`representative`: 24 samples = 12 control vs 12 treatment, 3 balanced models
`Condition`/`Batch`/`Group`, 2000 synthetic genes, 50 gene sets, features
`deseq2` + `limma_voom` + `limma_trend` + `plots`). The run used the production
environment on `eimb2-internal`:

```bash
Rscript --version   # R 4.5.3; Snakemake 9.27.2; Python 3.12.16
python benchmarks/run_fixture.py run \
  --profile representative --out-dir /tmp/rtrans_issue34_bench \
  --cores 4 --target all --link-mode copy --force-generate
```

Result: **41/41 steps**, wall elapsed **30.6 s**, summary status `ok`,
40/40 benchmark jobs parsed with **0 attirbutable issues, 0 unattributable,
0 excluded**. Raw artifacts are copied to
`docs/validation/representative_workload/` (`benchmark_by_rule.tsv`,
`benchmark_summary.tsv`, `benchmark_summary.manifest.json`,
`benchmark_jobs.tsv`, `benchmark_summary.html`) and the reviewed machine
snapshot is `benchmarks/baselines/representative_measured_2026-12-20.yaml`.

## Calibration table

`default mem_mb` is the requested scheduling fallback from
`benchmarks/resource_defaults.yaml` (a scheduling request, not measured memory);
`peak RSS` is the maximum per-rule peak RSS observed in this run.

| rule | jobs | elapsed max (s) | peak RSS (MB) | default mem_mb | headroom x |
|---|---:|---:|---:|---:|---:|
| modern_de_de | 3 | 7.94 | 908.04 | 16000 | 17.6 |
| enrichplot_viz | 3 | 6.58 | 690.56 | 12000 | 17.4 |
| report | 3 | 5.60 | 484.8 | 8000 | 16.5 |
| modern_de_plots | 3 | 3.36 | 227.91 | 4000 | 17.6 |
| modern_de_design | 3 | 1.67 | 94.3 | 16000 | 169.7 |
| summary_report | 1 | 4.11 | 314.2 | 8000 | 25.5 |
| de_comparison | 3 | 1.96 | 131.74 | 4000 | 30.4 |
| de_excel | 3 | 1.18 | 71.09 | 4000 | 56.3 |
| gene_lookup | 1 | 1.68 | 122.7 | - | - |
| modern_de_genesets | 3 | 0.79 | 80.03 | 16000 | 199.9 |
| report_params | 3 | 0.54 | NA | 200 | - |
| qc | 1 | 1.27 | 97.06 | 4000 | 41.2 |
| cross_model | 1 | 1.15 | 80.7 | 8000 | 99.1 |
| modern_de | 3 | 0.32 | 80.14 | 2000 | 25.0 |
| dashboard | 1 | 0.59 | 56.5 | 2000 | 35.4 |
| de_excel_joint | 1 | 0.56 | 48.05 | 8000 | 166.5 |
| summary_report_params | 1 | 0.53 | NA | 200 | - |
| run_manifest | 1 | 0.47 | 32.89 | 500 | 15.2 |
| analysis_plan | 1 | 0.18 | NA | 200 | - |
| publication | 1 | 0.15 | 38.14 | 2000 | 52.4 |

`NA` means the job finished before Snakemake sampled memory/CPU (explicit
missing value, never zero-filled). `report` VMS includes Quarto/Deno virtual
address reservation; peak RSS is the meaningful memory metric.

## Decision and rationale

- **Existing conservative defaults are retained.** On the representative
  fixture the largest measured peak RSS was **908 MB** (`modern_de_de`), at
  least **15x** below the smallest relevant default headroom for every rule
  with a configurable memory request. Defaults are intentionally conservative
  scheduling requests because real studies can have more genes/samples/models,
  larger annotation/gene-set collections and DESeq2/limma memory overhead not
  captured by a 2000-gene synthetic fixture. Lowering defaults based on this
  single synthetic fixture could cause real runs to be under-provisioned, so
  `benchmarks/resource_defaults.yaml` now records status
  `measured_conservative` with this calibration evidence and the baseline
  reference; no scheduling fallback values were changed.
- **When to revisit:** re-run this profile (or a larger real dataset) when
  gene/sample/model counts grow substantially or when real runs approach
  configured `*_mem_mb`; raise defaults with new measurements rather than
  lowering them without evidence.
- **`resources.mem_mb` deprecated.** The legacy global `resources.mem_mb` key
  was never read by any rule. It is removed from newly generated configs
  (`bin/rtrans-params-to-yaml.py`, `config/config.yaml`), kept accepted in the
  JSON schema with `deprecated: true` for backward compatibility, and
  `config_validation` emits an explicit `resources_mem_mb_deprecated` warning
  when an old config still sets it. Use per-rule `resources.<step>_mem_mb`
  keys instead (see `docs/configuration_reference.md` and
  `benchmarks/README.md`).

## Reproducibility and limitations

- Fixture generation is deterministic (seed 20261219); the representative
  profile definition is `benchmarks/profiles/representative.yaml`.
- The fixture is synthetic/offline (custom organism, cached synthetic
  annotation/gene sets) and does not measure annotation download or real
  biological data characteristics.
- `descriptive`, `replicated` and `many_model` baseline measurements from
  issue #33 remain in `benchmarks/baselines/measured_baseline.yaml`; this
  report adds the larger `representative` scale requested by issue #34.
