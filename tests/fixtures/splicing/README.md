# Splicing feasibility fixture (issue #25)

Tiny deterministic synthetic fixture used by
`tests/test_feasibility_splicing.py` and the scoping validator
`workflow/scripts/splicing_feasibility.py`.  It is **not** a biological
validation dataset and **not** a runnable splicing pipeline; it only locks the
proposed input contract, identifier checks and PSI definition.

## Scenario

- 6 samples in 2 conditions, 3 biological replicates each:
  `ctrl_1..ctrl_3` (`control`) and `treat_1..treat_3` (`treated`).
- 2 genes on opposite strands with one cassette-exon event each:
  - `G1` (chr1, `+`): exons `E1-E2-E3`; `EV1` targets `E2`. Inclusion
    transcript `T1_G1` (junctions `J1=E1->E2`, `J2=E2->E3`); skipping
    transcript `T2_G1` (junction `J3=E1->E3`). Inclusion is high in `control`
    and low in `treated`.
  - `G2` (chr2, `-`): exons `E4-E5-E6` in transcript orientation; `EV2` targets
    `E5`. Inclusion transcript `T1_G2` (`J4=E4->E5`, `J5=E5->E6`); skipping
    transcript `T2_G2` (`J6=E4->E6`). Inclusion is low in `control` and high in
    `treated`.
- Counts are hand-written small integers: exon-level (`exon_counts.tsv`,
  DEXSeq-style input), transcript-level (`transcript_counts.tsv`,
  DRIMSeq/SUPPA2-style input) and junction-level (`junction_counts.tsv`,
  rMATS/leafcutter-style input).  The exon/transcript matrices are validated
  for schema/identifiers only; PSI in this feasibility artifact is computed
  from junction counts.

## Files

| File | Contract |
| --- | --- |
| `samples.tsv` | `sample_id`, `condition` |
| `annotation_exons.tsv` | transcript/exon annotation: `transcript_id`, `gene_id`, `exon_id`, `exon_number`, `chromosome`, `start`, `end`, `strand` |
| `junctions.tsv` | junction annotation: `junction_id`, `gene_id`, `chromosome`, `strand`, `upstream_exon_id`, `downstream_exon_id` (upstream/downstream in transcript orientation) |
| `events.tsv` | cassette-exon events: `event_id`, `gene_id`, `event_type`, `target_exon_id`, `inclusion_junctions`, `skipping_junctions` (`|`-separated) |
| `exon_counts.tsv` | exon counts: `feature_id` = `exon_id`, one column per sample |
| `transcript_counts.tsv` | transcript counts: `feature_id` = `transcript_id`, one column per sample |
| `junction_counts.tsv` | junction-spanning read counts: `feature_id` = `junction_id`, one column per sample |

All count values are non-negative integers.  Missing values (`NA`), negative
values, non-numeric values and fractional counts are rejected explicitly (no
silent zero-fill or rounding), consistent with `workflow/scripts/count_io.R`.

## PSI definition

For a cassette exon event:

```
inclusion_reads = sum(junction counts of inclusion_junctions)
skipping_reads  = sum(junction counts of skipping_junctions)
PSI = inclusion_reads / (inclusion_reads + skipping_reads)
```

If the denominator is 0, PSI is reported as explicit `null`/`NA` with the
`SPLICING_ZERO_DENOMINATOR` warning; it is never replaced by 0.  Condition
means are computed from non-missing replicates; `delta_psi` is
`mean(comparison) - mean(reference)` using the condition order in
`samples.tsv`.

## Unsupported-input variants

The test suite copies this directory to a temporary location and mutates it to
verify explicit diagnostics (`SPLICING_NO_SPLICE_INPUTS`,
`SPLICING_MISSING_JUNCTION_COUNTS`, `SPLICING_MISSING_ANNOTATION`,
`SPLICING_ID_MISMATCH`, `SPLICING_ID_VERSION_MISMATCH`,
`SPLICING_INSUFFICIENT_REPLICATES`, `SPLICING_INVALID_COUNTS`,
`SPLICING_NON_INTEGER_COUNTS`, `SPLICING_ANNOTATION_INCONSISTENT`, etc.).
