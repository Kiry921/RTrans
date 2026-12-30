# Report redaction for shareable copies (issue #52)

RTrans generates self-contained offline HTML/JSON/TSV report artifacts from
local analysis results. Those report copies can contain sample identifiers,
subject/patient/donor IDs or clinical/phenotype metadata that should not be
shared outside the local analysis environment.

Issue #52 adds an explicit, opt-in redaction mode applied only at **report
generation time**. Raw machine-readable results under `results/` (validated
counts, CPM matrices, DE tables, QC tables, manifests and other primary step
outputs) are **never modified**; only generated report copies (HTML, embedded
JSON/data chunks, report companion JSON/TSV files and publication copies) are
redacted. Default behaviour is unchanged (`local` mode).

> **Redaction is not access control.** It reduces accidental disclosure in
> generated report copies, but it does not protect the local results tree,
> raw plots, source data, logs or archived run directories. Anyone with file
> or server access can still see the original metadata. Use filesystem/SSH/
> repository access controls and separate shared export directories when real
> confidentiality is required.

## Configuration

Redaction is configured under `reporting.redaction` (flat aliases under
`reporting.*` are also accepted):

```yaml
reporting:
  redaction:
    enabled: true          # default false (local behaviour)
    mode: share            # local (default) | share; mode: share enables redaction
    sensitive_columns:     # explicit phenotype/clinical metadata columns
      - ClinicalStatus
      - PatientGroup
    identifier_columns:    # explicit identifier columns (stable pseudonyms)
      - DonorID
    mask_columns: []       # alias merged into sensitive_columns
    auto_identifiers: true # default true in share mode
    mask_value: "[REDACTED]"
```

Shorthand forms are accepted too:

```yaml
reporting:
  share_mode: true
  sensitive_columns: [ClinicalStatus]
  identifier_columns: [PatientID]
```

`enabled: false` with `mode: share` is rejected by configuration validation
(no silent conflict resolution).

### Safe defaults in `share` mode

When `mode: share` (or `enabled: true`, or CLI `--share`/`--redact`):

* Sample identifiers from the configured samples table (`Sample names` /
  `sample` / `sample_id` / `sample_name` columns) and sample columns in
  embedded matrices/expression metadata are consistently replaced by stable
  pseudonyms `REDACTED_SAMPLE_001`, `REDACTED_SAMPLE_002`, ... across tables,
  embedded JSON, tooltips, links and plot data (dashboard plots are rendered
  in-browser from the redacted payload).
* Sample-metadata columns that look like identifiers or clinical/phenotype
  fields are masked with `mask_value` (`[REDACTED]`): tokens
  `subject`, `patient`, `donor`, `individual`, `participant`, `clinical`,
  `phenotype`, `diagnosis`, `disease`, `medical`, `health`, `sex`, `gender`,
  `age`, `bmi`, `race`, `ethnicity`, plus any column ending in `_id`.
  Analysis design fields such as `Condition`, `Batch`, `Treatment`, `Group`,
  `Time`, `Event`, `gene_id`, model/method columns and gene identifiers are
  deliberately kept so reports remain interpretable.
* `auto_identifiers: false` disables automatic sensitive-column detection;
  only explicitly configured `sensitive_columns`/`mask_columns` and
  `identifier_columns` (plus sample-ID pseudonymization) are applied.
* Explicit `identifier_columns` are replaced by stable per-column pseudonyms
  `REDACTED_<COLUMN>_001`, ...; explicit `sensitive_columns` are masked.

`local` mode (default) records `redaction.status: disabled` and
`contains_sensitive_metadata: true` with a warning when potentially sensitive
sample metadata/identifiers are detected, but leaves report content unchanged.
`run_manifest.json` also records a `reporting_redaction_disabled` warning when
`reporting.redaction` is configured but not enabled.

## Coverage

The redaction context (`workflow/scripts/report_redaction.py` and
`workflow/scripts/report_redaction.R`) is applied to report outputs:

* Offline HTML reports: `dashboard`, `gene_lookup`, `overview/index.html`,
  `qc_report.html`, `annotation_coverage.html`, `cross_model.html`,
  `de_comparison.html`, `time_course.html` / `time_course_trajectories.html`,
  `survival.html`, `batch_sensitivity.html`, Quarto
  `model_report.html` / `summary_report.html`.
* Self-contained embedded data: dashboard `dashboard_data.json` + gzip+base64
  table chunks, overview `overview_data.json`/`findings.*`, gene lookup
  `gene_lookup_data.json` + compressed chunks, compare report
  `compare_report.{json,html}` and TSV exports, publication `methods.md` /
  `methods.docx` / `supplementary_tables/*.tsv` copies.
* HTML tables (column-aware), free text, titles/captions, tooltips, HTML
  attributes and links (raw, HTML-escaped and URL-encoded variants of known
  sensitive values).
* Plot data/labels derived from redacted payloads (dashboard client-side
  plots; report tables used to build figures in reports).

Each report manifest/params records the redaction metadata:

```json
"redaction": {
  "status": "redacted",
  "redaction_status": "applied",
  "enabled": true,
  "mode": "share",
  "mask_value": "[REDACTED]",
  "configured_sensitive_columns": ["ClinicalStatus"],
  "configured_identifier_columns": ["DonorID"],
  "auto_sensitive_columns": ["PatientID"],
  "masked_columns": ["ClinicalStatus", "PatientID"],
  "identifier_columns": ["Sample names", "DonorID"],
  "n_values_redacted": 42,
  "n_tables_redacted": 7,
  "sample_ids_redacted": 4,
  "contains_sensitive_metadata": true,
  "warnings": [],
  "limitations": ["..."]
}
```

Quarto reports carry the policy/status in `report_params.json` and a hidden
`<div id="rtrans-redaction-meta">` element in the rendered HTML (the Snakemake
rules also run `report_redaction.py apply` on the rendered HTML).

## CLI flags

* Report generators (`dashboard.py`, `overview.py`, `gene_lookup.py`,
  `publication.py`, `compare_runs.py`) accept `--redact` / `--share` to force
  redaction regardless of configuration (`compare_runs.py` also accepts
  repeated `--sensitive-column` / `--identifier-column`).
* R report scripts accept `--redaction-b64 <base64-json>` passed by Snakemake
  (`reporting_redaction_config()` in `workflow/rules/common.smk`); standalone
  runs fall back to `config/config.yaml` and accept `--redact` / `--share`.
* `python workflow/scripts/report_redaction.py apply --input <file> --root
  <root> --redaction-b64 <...>` post-processes already-rendered HTML/JSON.

## Limitations and caveats

* Redaction is **not access control** (see above).
* Raster plots/images (PNG/PDF/base64-embedded figures in R HTML reports) are
  **not pixel-redacted**. Existing raster figures rendered from raw sample
  labels can still visually expose identifiers; regenerate figures from
  redacted labels or review plots manually before sharing. Dashboard plots are
  drawn in-browser from the redacted JSON and do not have this issue.
* Free-text replacement is only applied for distinctive known values (sample
  IDs and configured/auto-detected metadata values); short numeric or common
  values are redacted column-aware inside tables/JSON structures rather than
  by global text substitution to avoid corrupting numbers/prose.
* Unknown arbitrary free-text fields, external URLs or metadata columns not
  configured and not matching the automatic patterns are not guaranteed to be
  detected; configure `sensitive_columns`/`identifier_columns` explicitly for
  study-specific fields and review shared artifacts.
* Redaction never modifies local raw result files (`results/models/...`,
  counts, CPM matrices, QC/DE TSVs, manifests), so the local copy remains
  unredacted by design.
* Redaction status/columns are recorded in step manifests and validated by
  `bin/check_results.py`; local default mode stays backwards compatible.
