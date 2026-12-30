# Gene search: structured queries, bulk lookup, deep links and custom panel export (issue #79)

**Status:** implemented (`gene_lookup`, `overview`, `gene_panels`;
offline/self-contained; issue #79, parent roadmap #72).

`results/gene_lookup/gene_lookup.html` extends the original exact-ID/symbol/
alias/Entrez search with faceted/structured queries, bulk pasted/uploaded gene
lists, selected-gene export to a custom `gene_panels` workbook, and deep links
from the unified overview, gene-family browser and gene-panel manifests. All
data stay embedded in the offline HTML (gzip+base64 compact payload; no CDN,
no network requests, no external scripts).

The same syntax and semantics are implemented in Python
(`parse_search_query`, `evaluate_search_query`, `search_genes_structured`,
`search_genes`, `bulk_search_genes`, `format_bulk_results_tsv`,
`format_gene_selection_tsv` in `workflow/scripts/gene_lookup.py`) and mirrored
in the inline HTML JavaScript (`parseStructuredQuery`,
`evaluateStructuredQuery`, `searchGenesIndexed`, `bulkSearchGenes`,
`formatBulkResultsTsv`). The existing `search_genes(query, genes)` contract
(`found`/`ambiguous`/`not_found`/`empty_query`, exact stable ID precedence,
version-suffix fallback, explicit candidate lists) is unchanged; the HTML
uses the original behavior for single free-text terms and the structured
evaluator for facet/operator/multi-term/OR queries.

## Query syntax

Terms are separated by whitespace. Quotes (`"..."` or `'...'`) group values
containing spaces and backslash escapes the next character. Default
combination is **AND** (all terms in a group must match). Uppercase `AND` may
be written explicitly; uppercase `OR` separates alternative AND-groups and has
lower precedence:

```text
model:inferential_a method:edger_ql padj<0.05 |log2FC|>=1 direction:up
PTEN padj<0.05 OR TP53 pvalue<=0.01
family_source:"shared_orthofinder_db_diamond" family:"OG0001234"
```

`OR`/`AND` are recognized only as unquoted uppercase tokens; a quoted
`"OR"` or a gene symbol is treated as free text. A query ending or starting
with `OR`/`AND` returns `invalid_query`.

### Terms

- **Free text**: any term without a recognized facet/operator is resolved by
  the existing `search_genes` disambiguation (stable `gene_id` exact normalized
  match with version-suffix fallback, then exact symbol/alias/Entrez, then
  documented compact-key fallback). A unique match restricts the query to that
  gene; an ambiguous free-text term always returns `status: "ambiguous"` with
  all candidates and no silent selection; a missing term makes that AND-group
  empty (the overall result is `not_found` if no group matches).
- **Facets** (`facet:value`; keys are case-insensitive):
  - `model:<slug-or-name>` (e.g. `model:inferential_a`,
    `model:"Model A"`). Requires a DE record in that model; restricts the
    active model set used by all other facets/thresholds/consensus.
  - `method:<key-or-label>` (e.g. `method:edger_ql`,
    `method:"edgeR QL F-test"`). Requires a DE record for that method in an
    active model; restricts the active method set used by threshold and
    direction terms.
  - `direction:up|down|zero|none`. `up`/`down`/`zero` require at least one
    active model/method DE record whose finite log2FC has that sign
    (`zero` = exactly 0). `none` matches genes with **no** active DE record
    carrying a finite log2FC (no DE record or only NA log2FC).
  - `family:<family_id-or-name>` and `orthogroup:<id>` (alias): matches a
    gene's `families` membership by normalized family_id first, else family
    name (if the same name maps to distinct ids in different sources the
    value is `ambiguous`). `family_source:<source>` restricts by family source.
  - `panel:<panel_id-or-label>`: matches manifest-declared gene_panels
    membership (`gene["panels"]`) by panel id first, else panel label.
  - `consensus:robust_consensus|direction_conflict|method_disagreement|not_significant|insufficient_methods|disabled|not_applicable|not_available`:
    matches a gene whose consensus record in any active model has that exact
    `consensus_status` (method facets do not restrict consensus because
    consensus is computed across methods).
  - `consensus:>=k/N` (also `<`, `<=`, `>`, `=`, and `>=k` without `/N`):
    `k/N` requires at least one active model consensus record with
    `n_methods_available == N` and `n_methods_significant <op> k`.
- **Thresholds** (no spaces inside the token; quoted expressions with spaces
  are also accepted):
  - `padj<0.05`, `padj<=0.05`, `padj>0.05`, `padj>=0.05`, `padj=0.05`
    (threshold must be finite and in `[0, 1]`);
  - `pvalue<0.01` (same operators/range);
  - `|log2FC|>=1` and `abs_log2FC>=1` (absolute log2FC, threshold `>= 0`);
  - `log2FC>=1`, `log2FC<=-1`, `log2FC=0` (signed log2FC);
  - `stat>=4`, `statistic>=4` (method statistic, e.g. limma moderated t,
    DESeq2 Wald stat, edgeR QL F; any finite numeric field).
  A threshold is satisfied when **at least one active DE record** (models
  restricted by `model:` facets, methods restricted by `method:` facets;
  otherwise all models/methods) has a finite value satisfying the comparison.
  Missing/NA values never satisfy a threshold and are never treated as 0;
  descriptive two-sample models have no padj/pvalue/statistic and therefore
  never match those thresholds (their log2FC can match log2FC thresholds).
  Terms are evaluated independently over the active record set (each AND term
  must hold for at least one active record); a gene can satisfy one term in a
  descriptive model and another in an inferential model unless `model:`/
  `method:` facets restrict the active set. With `model:a model:b`, both model
  terms must hold (DE in each model) and threshold/direction terms are
  evaluated over records from `{a, b}`; `method:x method:y` requires both
  methods in active models.

`padj:0.05` (colon instead of operator) is rejected as `invalid_query` with an
explanatory message. Unknown facet keys and unknown/ambiguous facet values
also return `invalid_query`/`ambiguous` with explicit `candidates` (valid
facet names or available values, never silent matches).

### Python result contract

`search_genes_structured(query, genes, *, models=None, max_results=500,
vocabulary=None, index=None)` / `evaluate_search_query(parsed, genes, ...)`
returns a JSON-serializable dict:

- `query`, `normalized_query`, `status`
  (`empty_query`/`invalid_query`/`ambiguous`/`found`/`not_found`);
- `message` (human-readable; includes truncation note when capped);
- `matches` (sorted gene IDs, capped), `total_matches`, `shown_matches`,
  `truncated`, `max_results`;
- `candidates` (free-text candidate records with `kind: "gene"` or facet
  candidates `{kind: "facet_value", facet, value, label}`);
- `active_models`, `active_methods` and `parsed` (parsed syntax tree).

`parse_search_query(query)` performs pure syntax validation and returns
`status` (`ok`/`empty_query`/`invalid_query`), `groups` (OR alternatives of
AND term lists), flattened `terms`/`free_terms`/`facet_terms`/
`threshold_terms`/`consensus_threshold_terms`, `uses_facets`, `uses_or`, and
`syntax_version: 1`.

### HTML/JavaScript mirror

The main HTML payload embeds a compact search index per gene
(`_sf`: compact DE rows `[model_idx, method_idx, log2fc, padj, pvalue,
statistic]` and consensus rows `[model_idx, status_idx, n_available,
n_significant]`) with vocabulary metadata under
`DATA._search_index_meta` (`format: "compact-facets-v1"`). Numeric values in
the HTML index are rounded to the embedded significant digits (exact values
remain in `gene_lookup_data.json` and `gene_lookup.tsv`/DE TSVs), so a
threshold within less than the rounding precision of a value can differ
between the exact Python helper and the offline HTML display; all UI-displayed
numbers use the same rounded representation. The JS evaluates the same
grammar/semantics and renders up to the same cap with explicit
total/shown/truncated counts.

## Bulk gene list search

The HTML bulk section accepts a pasted list or an uploaded local text/TSV/CSV
file (read client-side with `FileReader`; no upload/network). Inputs are
separated by whitespace, commas or newlines. Each entry is resolved with
`search_genes` disambiguation and reported in a table and TSV export
(`gene_lookup_bulk_results.tsv`) with statuses:

- `mapped` — unique stable ID/symbol/alias/Entrez match (`gene_id`, symbol,
  biotype, description, match field/value);
- `ambiguous` — candidates listed (capped per entry by
  `max_bulk_candidates_per_item`; truncation flagged with total count and full
  JSON candidates in the TSV);
- `unmapped` — explicit not-found message, no record synthesized;
- `duplicate` — repeated normalized input, `duplicate_of` points to the first
  input index and resolved fields are copied for reference;
- `empty` — empty input token (overall empty input returns `empty_query`).

Python helpers: `bulk_search_genes(raw_input, genes, *, models=None,
max_items=2000, max_candidates=20, index=None)` and
`format_bulk_results_tsv(result)`. The table/TSV columns are `input, status,
gene_id, symbol, biotype, description, match_field, matched_value, match_type,
duplicate_of, candidates_total, candidates_truncated, candidate_gene_ids,
candidates_json, message`. Inputs beyond `max_bulk_items` are omitted with
`truncated: true`, explicit `omitted`/summary counts and a visible warning
(no silent truncation).

## Caps, truncation and performance

- `DEFAULT_MAX_SEARCH_RESULTS = 500`: structured/UI search caps `matches` and
  reports `total_matches`, `shown_matches`, `truncated`, `max_results` (UI
  shows "Matches: shown of total; search cap; truncated: yes/no").
- `DEFAULT_MAX_BULK_ITEMS = 2000`, `DEFAULT_MAX_BULK_CANDIDATES = 20`;
- `DEFAULT_MAX_SELECTED_GENES = 5000` for the UI selection/export workflow;
  select-all stops at the cap and reports how many results were omitted.
- All limits are recorded in `gene_lookup.manifest.json` under `limits` and
  `search` (including grammar version, facets, operators, truncation policy
  and compact search-index metadata), and shown in the HTML UI.
- Python uses a precomputed `build_gene_search_index(genes)` for repeated
  lookups (bulk lists, structured free-text terms); the HTML builds an
  equivalent in-memory index once and uses the compact `_sf` facet index, so
  filtering does not decode gene-detail chunks.

## Deep-link URL contract

`results/gene_lookup/gene_lookup.html` reads URL query parameters on load
(the UI does not rewrite the URL while typing; overview, family and panel
links generate reproducible URLs):

| Parameter | Behavior |
|---|---|
| `gene=<id>` | original behavior: fills search and opens the gene card (with a model filter if `model` is also given); combined with `query`/`panel`/`family` opens the gene after applying the query |
| `q=<free text>` | fills search with free text and runs the existing disambiguation |
| `query=<structured query>` | fills search and runs the structured parser/evaluator on load |
| `panel=<id>` | structured query `panel:<id>` (facet/quote escaping applied) |
| `family=<id>` / `orthogroup=<id>` | structured query `family:<id>` / `orthogroup:<id>` |
| `family_source=<source>` | structured query `family_source:<source>` |
| `method=<key-or-label>` | structured query `method:<key-or-label>` |
| `direction=<up\|down\|zero\|none>` | structured query `direction:<value>` |
| `consensus=<status-or-operator>` | structured query `consensus:<value>` |
| `model=<slug>` | sets the model filter `<select>` when the slug exists; when no query is given it runs `model:<slug>` search; an unknown slug becomes an explicit `invalid_query` with model candidates |
| `padj=<value>`, `pvalue=<value>` | shorthand threshold `padj<value` / `pvalue<value` unless value starts with a comparison operator |
| `abs_log2fc=<value>`, `log2fc=<value>` | shorthand `abs_log2FC>=value` / `log2FC>=value` unless value starts with an operator |

Multiple shorthand parameters combine with AND (e.g.
`?family_source=orthofinder&family=OG0001234` becomes
`family_source:"orthofinder" family:"OG0001234"`). If both `query` and
shorthand parameters are present, `query` takes precedence (shorthand is
ignored); `model` is always applied as the UI model filter when known.
`model` additionally applies the UI model filter (gene card sections
restricted to that model). Invalid/ambiguous values display explicit
candidates/messages, never a silent match.

### Links from overview, families and panels

- `overview.py` gene findings link to `gene_lookup/gene_lookup.html?gene=<id>`
  and add `&model=<slug>` for model-specific findings (`top_effect`,
  `method_disagreement` including consensus-derived, and single-model shared/
  robust hits). Family anchors `#family-<anchor>` and existing deep links are
  preserved; the family detail card adds a filtered gene-lookup link for
  `family_source:<source> family:<id>`.
- `gene_panels.py` records per-panel `gene_lookup_url` in
  `results/gene_panels/gene_panels.manifest.json` and `README.txt` (relative
  URL from the gene_panels output directory to
  `../gene_lookup/gene_lookup.html?query=panel:<panel_id>`), plus top-level
  `links.panel_gene_lookup_urls`.

## Selected genes → custom panel/workbook export

Search results (single free-text candidates and structured query matches),
bulk mapped rows and ambiguous candidate rows have checkboxes; the selection
panel shows the selected count/limit, **Select all results**, **Clear
selection**, **Export selected genes (TSV)**, **Export selected gene IDs (one
per line)**, and a copyable reproducible command:

```bash
python bin/rtrans-gene-panel --results results --config config/config.yaml \
  --out results/gene_panels_custom --panel custom \
  --genes-file gene_lookup_selection.tsv
```

The TSV export (`gene_lookup_selection.tsv`) has `gene_id` first, followed by
`symbol, biotype, description, entrez, aliases`; the ID list export
(`gene_lookup_selection_ids.txt`) contains one ID per line. Exports are built
from the embedded (possibly redacted) payload in the browser; share-mode
redaction is applied before embedding, so selection/bulk exports never expose
fields not present in the redacted HTML/JSON.

### `bin/rtrans-gene-panel --genes-file PATH`

`workflow/scripts/gene_panels.py` adds `load_genes_file(path)` and the CLI
option `--genes-file PATH`:

- accepts a `gene_lookup` selection TSV (`gene_id` header column, or `gene`/
  `id`/`geneid` header; any column position), a tab-separated file without a
  recognized header (first column), or plain text with one gene ID per line;
- ignores blank lines and `#` comments; trims whitespace; drops duplicates
  preserving first-seen order and records duplicate/empty counts;
- fails with exit code 2 when the file is missing, unreadable or has no gene
  IDs;
- creates/exports an ad-hoc panel (id from `--panel` or `custom`) with
  `explicit_genes` (combined with `--genes` if both are given), building the
  workbook/TSVs/manifest as usual;
- records `inputs.selection_file`, `inputs.selection` and top-level `selection`
  (`file`, `sha256`, `size_bytes`, `n_genes`, `n_rows`, `n_duplicates`,
  `n_empty`, `header`, `column_index`, parsed `genes`) plus a
  `gene_selection_file` provenance record in the `Sources` sheet and README;
  selection IDs absent from the annotation table trigger an explicit
  `selection_genes_missing_from_annotation` warning and remain explicit genes
  with NA annotation fields (never invented annotations).

The reproducible command is also embedded as initial text in the HTML
`#selection-command` textarea (updated with the configured results directory)
and can be copied with the **Copy command** button (with an explicit message
when browser clipboard access is unavailable).

## Redaction, escaping, localization and accessibility

- All catalog UI strings exist in both `workflow/scripts/locales/en.json` and
  `workflow/scripts/locales/ru.json` with key parity; new labels/dynamic
  counters use the catalog (`L`/`LF` in JS, `i18n.t` in Python).
- All user query text, bulk inputs, result labels and candidate fields are
  inserted via `textContent` or `escapeHtml`/`_html_escape`; TSV exports
  replace tabs/newlines with spaces and quote JSON safely; no raw HTML is
  built from query/result data.
- New controls have labels, `aria-live` status regions, `role="status"`,
  checkbox `aria-label`s, and the existing combobox keyboard navigation
  (ArrowUp/ArrowDown/Enter/Escape) is preserved; Ctrl/Cmd+Enter runs the bulk
  list.
- Share-mode redaction (`reporting.redaction.mode: share`) runs on the data
  before HTML compaction/embedding, so `_sf` search facets, families, panels,
  bulk/selection downloads and the embedded chunks never contain redacted
  values; `manifest.redaction` records the redaction metadata.

## Manifest additions

`gene_lookup.manifest.json` adds:

- `limits.max_search_results`, `limits.max_bulk_items`,
  `limits.max_bulk_candidates_per_item`, `limits.max_selection_genes`;
- `search`: `syntax_version`, `docs` (`docs/gene_search.md`), facets,
  comparison operators, consensus statuses, directions, limits, bulk/selection
  filenames, `truncation_policy`, `html_search_index` metadata and
  `evaluation_semantics`.
- `gene_lookup_data.json` remains the exact full data source; the HTML main
  catalogue gains compact `_sf` facets and `_search_index_meta` (no change to
  existing gene fields or chunk format).

No config schema change is required; generation options/limits are recorded
rather than configured, and `docs/configuration_reference.md` is unchanged.

## Tests

`tests/test_gene_search.py` covers query parsing (quotes/escapes/OR/AND,
invalid facets/operators), structured evaluation across models/methods/
consensus/families/panels, result caps/truncation, bulk search statuses/
duplicates/caps/TSV escaping, selection TSV/ID/command helpers, HTML JS syntax
(node `--check` when available), deep-link params, localization key parity,
HTML escaping of `<script>`/quotes, redaction share mode, and `gene_panels`
`--genes-file` workbook/manifest/README provenance. Existing
`test_gene_lookup*.py`, `test_overview.py`, `test_gene_panels.py`,
`test_i18n.py` and `test_report_redaction.py` continue to cover the original
contracts and new links.
