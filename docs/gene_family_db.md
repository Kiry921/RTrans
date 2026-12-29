# Shared gene-family database and DIAMOND fallback

**Status:** implemented (`bin/rtrans-gene-family-db`, `gene_families` providers
`shared_orthofinder_db`, `shared_orthofinder_db_diamond`,
`diamond_self_clusters`).

RTrans can use a versioned **shared reference gene-family database** built with
OrthoFinder from reference proteomes. Organisms registered in the database get
a direct lookup; organisms outside the database are projected onto it with
DIAMOND, and genes that remain unmapped can optionally be clustered de novo
within the organism.

The shared database is separate from the existing per-organism sources
(`hgnc_gene_groups`, `ensembl_paralogues`, `eggnog_og`, `pfam`, `mapman_bin`,
`custom_table`, `import_orthogroups`). Sources are never merged: the overview
and gene lookup keep the source name and version on every membership.

## Database layout

```text
resources/gene_family_db/<release>/
  manifest.json
  species_registry.tsv
  families.tsv
  members.tsv
  protein_family.tsv
  reference_proteins.faa
  primary_proteomes/<profile_key>.faa
  protein_maps/<profile_key>.protein_map.tsv
```

- `species_registry.tsv` records the registered organism profile, code, taxon,
  assembly/annotation metadata, raw proteome SHA-256, counts and primary
  proteome path/SHA-256.
- `families.tsv` and `members.tsv` contain normalized family definitions and
  organism gene memberships.
- `reference_proteins.faa` contains one primary protein per gene with headers
  `<profile_key>|<gene_id>`; `protein_family.tsv` maps these reference IDs to
  families and genes for DIAMOND projection.
- `manifest.json` records the release, OrthoFinder command/version, species,
  counts, warnings, file sizes and SHA-256 checksums.

## Building the database

The builder is a standalone CLI because OrthoFinder is a heavy offline step:

```bash
# Optional dedicated environment with orthofinder, diamond and mcl
# (see workflow/envs/rtrans-familydb.yaml)
python bin/rtrans-gene-family-db build \
  --species-table species.tsv \
  --out-dir resources/gene_family_db/orthofinder_2026_12 \
  --release orthofinder_2026_12 \
  --run-orthofinder --threads 64

python bin/rtrans-gene-family-db validate \
  --db resources/gene_family_db/orthofinder_2026_12
```

`species.tsv` has columns:

```text
profile_key code name taxid assembly annotation_release fasta_path gene_id_regex strip_version orthofinder_column
```

The builder:

1. collapses each proteome to the longest isoform per gene (gene IDs can come
   from an explicit `gene_id_regex`, the Ensembl `gene:` header tag, or the
   default isoform-suffix stripping);
2. writes normalized `primary_proteomes/<profile_key>.faa` files;
3. runs OrthoFinder (`-S diamond -og`) or imports an existing
   `Orthogroups.tsv` via `--orthogroups-tsv` / `--orthofinder-dir`;
4. normalizes orthogroups into `families.tsv`, `members.tsv`,
   `protein_family.tsv` and `reference_proteins.faa`. Orthogroups gene cells
   are normalized with the same rules as the collapsed proteome (configured
   `gene_id_regex`/`strip_version`, canonical isoform-suffix stripping and the
   collapsed protein-ID map), so real `.1`/`.t1` protein IDs match their gene
   IDs instead of silently producing zero memberships;
5. writes and validates `manifest.json`.

Unassigned genes are reported explicitly and are not turned into artificial
families. Any unmapped Orthogroups gene reference is recorded as a warning
with its count; an import producing zero usable memberships fails with an
explicit error, and `validate` rejects a database whose `members.tsv` has no
rows. A database built by another pipeline can be imported if it is first
normalized to this layout, or its OrthoFinder output can be passed to the
builder.

## Runtime configuration

```yaml
organism:
  proteins_fasta: /path/to/query_proteins.faa   # needed for DIAMOND projection/fallback

gene_families:
  sources: auto
  shared_db:
    path: resources/gene_family_db/orthofinder_2026_12
    diamond:
      executable: diamond
      threads: 16
      evalue: 1e-5
      max_targets: 25
      pident: 30
      query_cover: 0.5
      subject_cover: 0.5
      bitscore_ratio: 0.8
      mode: sensitive
    fallback_de_novo:
      enabled: true
      executable: diamond
      threads: 16
      evalue: 1e-5
      max_targets: 25
      pident: 30
      query_cover: 0.5
      subject_cover: 0.5
      mode: sensitive
      mcl_executable: mcl
      mcl_inflation: 1.5
      min_cluster_size: 2
```

`query_fasta` under `gene_families` is an alternative to
`organism.proteins_fasta`. In `sources: auto` mode:

- if the organism profile/code (or explicit `shared_db.registry_id`) matches
  `species_registry.tsv` and the optional proteome SHA-256 matches, RTrans uses
  **`shared_orthofinder_db`** direct lookup without BLAST;
- if a registered organism's configured proteome SHA-256 differs from the
  registry entry, or direct lookup maps zero annotation genes, auto mode retries
  explicitly with **`shared_orthofinder_db_diamond`** (and de novo clustering
  when enabled). The fallback reason (`proteome_sha256_mismatch` or
  `zero_mapped_memberships`), fallback source and warning are recorded in
  `gene_families.manifest.json` (`fallbacks`, source `fallback_reason`/
  `fallback_from`, `resolved_sources` and `warnings`). Unrelated provider errors
  (for example an unreadable `members.tsv`) are not masked as fallbacks;
- for an unregistered organism RTrans uses
  **`shared_orthofinder_db_diamond`** directly: DIAMOND `makedb` on
  `reference_proteins.faa`, DIAMOND `blastp` of the query proteome, and
  best-hit family assignment. Conflicting best hits to multiple families
  within `bitscore_ratio` are left unassigned and counted as ambiguous;
- when `fallback_de_novo.enabled` is true, **`diamond_self_clusters`** runs
  DIAMOND all-vs-all only on genes that remain unmapped after previous sources,
  clusters hits with MCL (falling back to connected components with an explicit
  warning if MCL is unavailable), and writes them as separate
  `self_cluster_*` families.

Explicit `sources` lists can select any provider, including the legacy
per-organism sources and direct `shared_orthofinder_db` only; explicit lists
are authoritative and never trigger unexpected automatic fallback.
`diamond_self_clusters` families are within-organism paralog clusters, not
cross-species orthogroups; they are never merged into shared-database family
IDs.

## Caching and provenance

DIAMOND database and BLAST outputs are cached under
`resources/annotation_cache/<code>/families/<source>/` with metadata sidecars
containing query/reference SHA-256, DIAMOND version/parameters, command,
timestamps and hit counts. A second run reuses the cache when the fingerprint
matches. The `gene_families.manifest.json` records the resolved sources,
fallbacks/reasons, statuses, mapped/unmapped/ambiguous counts, parameters,
cache-hit flags and warnings; `overview` and `gene_lookup` consume only the
manifest-declared tables.

## Limitations

- DIAMOND transfer is homology-based, not a proof of orthology; thresholds,
  ambiguous hits and unmapped genes must be reviewed for distant or
  lineage-specific genes.
- Direct lookup is only safe when the organism assembly/annotation/ID space
  matches the registry entry; a configured proteome SHA-256 mismatch or
  zero-mapped direct lookup falls back explicitly to DIAMOND in `auto` mode,
  while explicit `sources` lists do not fall back automatically.
- Orthogroups import validation cannot recover arbitrary ID-space mismatches:
  review `parse_stats.n_unmapped` and manifest warnings; zero-membership
  imports/empty DBs are rejected explicitly.
- OrthoFinder and MCL require the external tools listed in
  `workflow/envs/rtrans-familydb.yaml`; the builder records their versions.
- The shared database is a separate versioned resource and is not rebuilt by
  the default `all` target.
