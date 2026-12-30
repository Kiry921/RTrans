#!/usr/bin/env python3
"""Generate publication materials from actual RTrans manifests and config.

Outputs (under ``<results_dir>/publication/`` by default):

* ``methods.md``            - editable Methods text generated from factual
                              config/sample/manifest data (skipped steps,
                              descriptive models and fallbacks are explicit and
                              never described as performed);
* ``methods.docx``          - DOCX export of the same structured content
                              (stdlib-only OOXML writer, no external deps);
* ``software_versions.tsv`` - component/version/source/status table using ONLY
                              recorded run_manifest/environment-lock facts
                              (missing versions are explicit, never invented);
* ``references.bib``        - BibTeX entries for tools/methods actually used;
* ``supplementary_tables/`` - sample/group summary, model design, DE methods,
                              de_comparison summary, QC summary with
                              thresholds/warnings, configured resources and
                              timings, and skipped/fallback status table;
* ``publication.manifest.json`` - files/file_sizes/status/inputs/facts for
                              ``bin/check_results.py``.

This module is independent of Snakemake so it can be shared by the rule,
``bin/check_results.py`` and standalone tests.
"""

from __future__ import annotations

import sys
from pathlib import Path

# Import sibling modules when executed as a script from workflow/scripts.
_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from publication_docx import write_docx  # noqa: E402
from report_redaction import RedactionContext, redact_columns  # noqa: E402
from de_method_registry import maybe_get_method as _maybe_get_de_method  # noqa: E402

from publication_lib.constants import (  # noqa: E402,F401
    PUBLICATION_OUTPUTS,
    PUBLICATION_SCHEMA_VERSION,
    PUBLICATION_STEP,
)

# Backward-compatible re-exports from publication_lib submodules (#57).
from publication_lib.cli import main  # noqa: E402,F401
from publication_lib.citations import (  # noqa: E402,F401
    CITATIONS,
    METHOD_CITATIONS,
    METHOD_PACKAGES,
)
from publication_lib.facts import (  # noqa: E402,F401
    _MaybeDict,
    _collections_from_manifest,
    _is_missing_value,
    _manifest_files,
    _model_predictors,
    _read_samples,
    _records,
    _scan_generic_fallbacks,
    collect_facts,
)
from publication_lib.helpers import (  # noqa: E402,F401
    _as_list,
    _bool_str,
    _first_str,
    _fmt,
    _lock_lookup,
    _parse_lock_dependencies,
    _read_yaml,
    _rel,
    _resolve,
    _safe_cell,
    _sha256_file,
    _status_is_failed,
    _status_is_skipped,
    _threshold_text,
    _write_json,
    _write_text,
    _write_tsv,
)
from publication_lib.software import (  # noqa: E402,F401
    _build_bibtex,
    _build_software_rows,
    _collect_version_sources,
    _entry_to_version,
    _lock_version,
    _lookup_version_entry,
    steps_enabled,
)
from publication_lib.tables import _supplementary_tables  # noqa: E402,F401


# ---------------------------------------------------------------------------
# Methods content (structured blocks shared by Markdown and DOCX)
# ---------------------------------------------------------------------------
def build_methods_blocks(facts):
    blocks = []
    plan = facts["plan"]
    organism = facts.get("organism") or {}
    samples = facts["samples"]
    models = facts["models"]

    def para(text):
        blocks.append({"type": "paragraph", "text": text})

    def heading(text, level=2):
        blocks.append({"type": "heading", "level": level, "text": text})

    def bullets(items):
        items = [str(x) for x in items if str(x).strip()]
        if items:
            blocks.append({"type": "bullet", "items": items})

    def table(headers, rows):
        if rows:
            blocks.append({"type": "table", "headers": headers, "rows": rows})

    blocks.append({"type": "heading", "level": 1, "text": "Methods"})
    para(
        "This editable draft was generated automatically from the effective "
        "configuration, sample table, step manifests and provenance available "
        "at run time. Only analyses recorded as performed are described as "
        "performed; skipped steps, descriptive models and fallbacks are "
        "reported explicitly. Values not present in the recorded manifests or "
        "environment lock are marked as not recorded rather than invented."
    )

    # ---- Study design and samples --------------------------------------
    heading("Study design and samples")
    profile_name = _first_str(organism.get("name"), "not recorded")
    profile_code = _first_str(organism.get("code"), "not recorded")
    profile_key = _first_str(organism.get("profile_key"), "unresolved")
    species = _first_str(plan.get("species") or facts["config"].get("species"), "not recorded")
    para(
        f"Species: {species}. Organism profile: {profile_name} "
        f"(profile={profile_key}, code={profile_code}, "
        f"kingdom={_first_str(organism.get('kingdom'), 'not recorded')}, "
        f"legacy_pipeline_applicable={_fmt(bool(organism.get('legacy', True)))})."
    )
    if organism.get("unresolved"):
        para(
            "Warning: the organism/species profile could not be resolved; only "
            "explicitly recorded facts are reported."
        )
    if samples.get("available"):
        para(
            f"The sample table contained {samples['n_samples']} sample(s)"
            + (
                f" with metadata columns: {', '.join(samples['metadata_columns'])}."
                if samples["metadata_columns"]
                else "."
            )
            + f" {len(models)} configured model(s) were evaluated."
        )
    else:
        para(
            f"The sample table was not available ({samples.get('reason') or 'unknown reason'}); "
            f"sample counts are not recorded. {len(models)} configured model(s) were present in the configuration."
        )
    if models:
        rows = []
        for m in models:
            # model status summary
            if m.get("descriptive"):
                status = "descriptive two-sample"
            elif m.get("performed"):
                status = "inferential DE performed"
            elif m.get("modern_status") in ("missing_manifest", "skipped"):
                status = m["modern_status"].replace("_", " ")
            else:
                status = str(m.get("modern_status") or "not performed")
            cfg = m.get("config") or {}
            design_parts = []
            if _first_str(m.get("design_formula_used")):
                design_parts.append(f"used: {m['design_formula_used']}")
            elif _first_str(m.get("design_formula_display")):
                design_parts.append(f"reported: {m['design_formula_display']}")
            elif cfg.get("formula"):
                design_parts.append(f"configured: {cfg.get('formula')}")
            else:
                design_parts.append("derived from model name/predictors")
            if _first_str(m.get("coefficient")) or cfg.get("coefficient"):
                design_parts.append(
                    f"coefficient={_first_str(m.get('coefficient') or cfg.get('coefficient'))}"
                )
            if m.get("contrast") or cfg.get("contrast"):
                design_parts.append(f"contrast={_fmt(m.get('contrast') or cfg.get('contrast'))}")
            refs = cfg.get("reference_levels")
            if isinstance(refs, dict) and refs:
                design_parts.append("reference_levels=" + _fmt(refs))
            elif isinstance(m.get("reference_levels"), dict) and m["reference_levels"]:
                design_parts.append("reference_levels=" + _fmt(m["reference_levels"]))
            else:
                design_parts.append("reference_levels=not configured")
            rows.append(
                [
                    m["name"],
                    m["slug"],
                    status,
                    "; ".join(design_parts),
                    _first_str(m.get("effect_description"), "not recorded"),
                ]
            )
        table(["model", "slug", "status", "design", "effect_description"], rows)
    groups = facts.get("sample_groups") or []
    if groups:
        para(
            "Sample counts per configured model predictor are recorded in "
            "`supplementary_tables/sample_groups.tsv` and the sample metadata "
            "in `supplementary_tables/samples.tsv`."
        )

    # ---- Annotation resources -----------------------------------------
    ann = facts.get("annotation_resources") or {}
    heading("Organism annotation resources")
    if ann.get("available"):
        man = ann.get("manifest") or {}
        para(
            f"Cached organism annotation was available at `{ann.get('path')}` "
            f"with {_fmt(man.get('n_genes'))} annotated gene(s) "
            f"({_fmt(man.get('n_genes_with_symbol'))} with symbol, "
            f"{_fmt(man.get('n_genes_with_entrez'))} with Entrez ID)."
        )
        cols = man.get("collections") if isinstance(man.get("collections"), dict) else {}
        ok_cols = []
        bad_cols = []
        for name in sorted(cols):
            val = cols[name]
            st = val.get("status") if isinstance(val, dict) else val
            if st is None:
                continue
            if str(st).lower().startswith("ok"):
                ok_cols.append(
                    f"{name} ({_fmt(val.get('n_terms') if isinstance(val, dict) else None, 'n/a')} terms)"
                )
            else:
                bad_cols.append(f"{name}: {st}")
        if ok_cols:
            para(
                "Annotation gene-set collections recorded as available: " + "; ".join(ok_cols) + "."
            )
        if bad_cols:
            para(
                "Annotation collections with skipped/unavailable status are listed under skipped/fallbacks: "
                + "; ".join(bad_cols)
                + "."
            )
    elif ann.get("reason"):
        para(f"No annotation resource manifest was available: {ann.get('reason')}.")
    else:
        para("No annotation resource manifest was available.")

    # ---- Differential expression ---------------------------------------
    heading("Differential expression analysis")
    inferential_models = [m for m in models if m.get("performed") and m.get("de_methods")]
    if inferential_models:
        para(
            "Inferential differential expression results were recorded for "
            f"{len(inferential_models)} model(s). Method calls were read from "
            "the recorded manifests and output tables."
        )
        for m in inferential_models:
            heading(f"{m['name']} ({m['slug']})", level=3)
            detail_bits = []
            if m.get("effect_description"):
                detail_bits.append(f"effect: {m['effect_description']}")
            if m.get("design_formula_used") or m.get("design_formula_display"):
                detail_bits.append(
                    "design formula: "
                    + (m.get("design_formula_used") or m.get("design_formula_display"))
                )
            if m.get("coefficient"):
                detail_bits.append(f"coefficient: {m['coefficient']}")
            if m.get("contrast"):
                detail_bits.append(f"contrast: {_fmt(m['contrast'])}")
            if m.get("n_samples_used") is not None:
                detail_bits.append(f"samples used: {m['n_samples_used']}")
            cfg_refs = (m.get("config") or {}).get("reference_levels")
            if not (isinstance(cfg_refs, dict) and cfg_refs):
                cfg_refs = m.get("reference_levels")
            if isinstance(cfg_refs, dict) and cfg_refs:
                detail_bits.append(f"reference levels: {_fmt(cfg_refs)}")
            if detail_bits:
                para("; ".join(detail_bits) + ".")
            method_lines = []
            for meth in m["de_methods"]:
                key = meth.get("method_key")
                de_spec = _maybe_get_de_method(key) if key else None
                if key == "deseq2_mle":
                    method_lines.append(
                        f"{de_spec['label'] if de_spec else 'DESeq2 (MLE log2FC; unshrunken)'}: "
                        "unshrunken MLE log2 fold changes "
                        "(apeglm shrinkage was requested but not applied; this is "
                        f"recorded as a fallback: {_fmt(meth.get('detail'), 'reason not recorded')}); "
                        f"output `{meth.get('output_file')}`."
                    )
                elif de_spec is not None:
                    method_lines.append(
                        f"{de_spec['label']} was used ({de_spec['estimator_semantics']}); "
                        f"output `{meth.get('output_file')}`."
                    )
                elif key == "fgsea":
                    method_lines.append(
                        "fgsea gene set enrichment was run"
                        + (f" ({meth.get('detail')})" if meth.get("detail") else "")
                        + f"; output `{meth.get('output_file')}`."
                    )
                elif key == "gsva":
                    method_lines.append(
                        "GSVA gene set variation scores were computed"
                        + (f" ({meth.get('detail')})" if meth.get("detail") else "")
                        + f"; output `{meth.get('output_file')}`."
                    )
                elif key == "ssgsea":
                    method_lines.append(
                        f"ssGSEA gene set variation scores were computed; output `{meth.get('output_file')}`."
                    )
                elif key in ("camera", "fry", "roast"):
                    method_lines.append(
                        f"{key} correlation-aware competitive gene-set testing was run"
                        + (f" ({meth.get('detail')})" if meth.get("detail") else "")
                        + f"; output `{meth.get('output_file')}`."
                    )
                elif key in ("kegga", "goana"):
                    method_lines.append(
                        f"{key} over-representation testing (ORA-like, thresholded DE list; "
                        "not equivalent to GSEA/camera/fry) was run"
                        + (f" ({meth.get('detail')})" if meth.get("detail") else "")
                        + f"; output `{meth.get('output_file')}`."
                    )
            bullets(method_lines)
        de_rows = []
        for meth in facts["methods"]:
            de_rows.append(
                [
                    meth.get("model"),
                    meth.get("slug"),
                    meth.get("method_key"),
                    meth.get("method_label"),
                    meth.get("role"),
                    meth.get("status"),
                    meth.get("fallback"),
                    meth.get("output_file"),
                    meth.get("detail"),
                ]
            )
        table(
            [
                "model",
                "slug",
                "method_key",
                "method",
                "role",
                "status",
                "fallback",
                "output_file",
                "detail",
            ],
            de_rows,
        )
    else:
        para(
            "No inferential differential expression analysis was recorded in the available manifests."
        )
        table(
            [
                "model",
                "slug",
                "method_key",
                "method",
                "role",
                "status",
                "fallback",
                "output_file",
                "detail",
            ],
            [],
        )

    # ---- Descriptive two-sample models ---------------------------------
    if facts.get("descriptive"):
        heading("Descriptive two-sample models")
        para(
            "The following models had fewer than three samples with complete "
            "predictor values and were analysed in descriptive two-sample mode. "
            "Only descriptive log2 fold changes (difference of group mean "
            "log2-CPM) were computed; no inferential p-values or adjusted "
            "p-values were produced, and inferential/pathway methods were not "
            "applicable to these models."
        )
        items = []
        for d in facts["descriptive"]:
            items.append(
                f"{d.get('name')} ({d.get('slug')}): groups {d.get('groups')}; "
                f"samples used={_fmt(d.get('n_samples_used'))}; "
                f"effect={_fmt(d.get('effect_description'), 'descriptive log2FC')}; "
                f"output `{_fmt(d.get('output_file'), 'de_log2fc_only.tsv')}`."
            )
        bullets(items)

    # ---- Gene set / pathway / enrichment -------------------------------
    heading("Gene set and pathway analyses")
    enrich_entries = [
        e
        for e in facts.get("enrichplot") or []
        if e.get("status")
        and not _status_is_skipped(e.get("status"))
        and not _status_is_failed(e.get("status"))
        and e.get("files")
    ]
    gene_set_methods = [
        m for m in facts["methods"] if m.get("method_key") in ("fgsea", "gsva", "ssgsea")
    ]
    legacy_enrich = []
    for sid, val in (facts.get("legacy") or {}).items():
        if not (sid.startswith("enrichment_") or sid.startswith("profile_")):
            continue
        if isinstance(val, list):
            if any(x.get("performed") for x in val):
                legacy_enrich.append(sid)
        elif isinstance(val, dict) and val.get("performed"):
            legacy_enrich.append(sid)
    if gene_set_methods or enrich_entries or legacy_enrich:
        if gene_set_methods:
            by_model = {}
            for m in gene_set_methods:
                by_model.setdefault(f"{m.get('model')} ({m.get('slug')})", []).append(m)
            for label, items in by_model.items():
                lines = []
                for it in items:
                    if it["method_key"] == "fgsea":
                        lines.append(
                            "fgsea enrichment was run"
                            + (f" ({it.get('detail')})" if it.get("detail") else "")
                            + f"; output `{it.get('output_file')}`."
                        )
                    elif it["method_key"] == "gsva":
                        lines.append(
                            "GSVA scores were computed"
                            + (f" ({it.get('detail')})" if it.get("detail") else "")
                            + f"; output `{it.get('output_file')}`."
                        )
                    elif it["method_key"] == "ssgsea":
                        lines.append(
                            f"ssGSEA scores were computed; output `{it.get('output_file')}`."
                        )
                heading(label, level=3)
                bullets(lines)
        if enrich_entries:
            para(
                "Over-representation analysis (ORA) and enrichment visualisation "
                "were performed with clusterProfiler/enrichplot from the "
                "manifest-declared DE table(s):"
            )
            items = []
            for e in enrich_entries:
                bits = [
                    f"{e.get('model')} ({e.get('slug')})",
                    f"DE source={_fmt(e.get('de_method'), 'not recorded')}",
                    f"gene sets={_fmt(e.get('gene_sets'))}",
                    f"padj_cutoff={_fmt(e.get('padj_cutoff'))}",
                    f"lfc_cutoff={_fmt(e.get('lfc_cutoff'))}",
                    f"min_ora_genes={_fmt(e.get('min_ora_genes'))}",
                    f"significant_input_genes={_fmt(e.get('n_significant_strict'))}",
                ]
                ora_rows = _records(e.get("ora"))
                ok_db = []
                for row in ora_rows:
                    if _first_str(row.get("status")).lower().startswith("ok"):
                        ok_db.append(
                            f"{_first_str(row.get('database'))} ({_fmt(row.get('n_terms'))} terms)"
                        )
                if ok_db:
                    bits.append("ORA databases=" + ", ".join(ok_db))
                if e.get("gsea_status"):
                    bits.append(f"GSEA plotting status={e.get('gsea_status')}")
                items.append("; ".join(bits) + ".")
            bullets(items)
        if legacy_enrich:
            bullets(
                [
                    f"Legacy enrichment/expression-profile step `{sid}` produced recorded output files."
                    for sid in sorted(set(legacy_enrich))
                ]
            )
    else:
        para("No gene set or pathway analysis was recorded in the available manifests.")

    # ---- QC / annotation coverage --------------------------------------
    heading("Quality control and annotation coverage")
    qc = facts.get("qc") or {}
    if qc.get("performed"):
        qm = qc.get("manifest") or {}
        qbits = [
            f"samples total={_fmt(qm.get('n_samples_total'))}",
            f"samples preserved={_fmt(qm.get('n_samples_preserved'))}",
            f"samples flagged={_fmt(qm.get('n_samples_flagged'))}",
            f"genes={_fmt(qm.get('n_genes'))}",
            f"warning_count={_fmt(qm.get('warning_count'))}",
        ]
        if isinstance(qm.get("warnings_by_code"), dict) and qm["warnings_by_code"]:
            qbits.append("warnings_by_code=" + _fmt(qm["warnings_by_code"]))
        para("Experiment QC and model design diagnostics were performed: " + "; ".join(qbits) + ".")
        th = qm.get("thresholds") or facts["thresholds"].get("qc_manifest")
        if th:
            para("QC thresholds: " + _threshold_text(th) + ".")
        status_bits = []
        for key in (
            "pca_status",
            "mds_status",
            "correlation_status",
            "clustering_status",
            "design_status",
        ):
            if key in qm and qm.get(key) is not None:
                status_bits.append(f"{key}={_fmt(qm.get(key))}")
        if status_bits:
            para("QC component statuses: " + "; ".join(status_bits) + ".")
    elif qc.get("available") or facts["steps"].get("qc", {}).get("enabled"):
        para(
            "QC results were not recorded as performed: "
            + _fmt(qc.get("reason") or "QC manifest unavailable")
            + "."
        )
    else:
        para("QC was not performed (step disabled or skipped).")

    cov = facts.get("annotation_coverage") or {}
    if cov.get("performed"):
        cm = cov.get("manifest") or {}
        bits = [
            f"annotation genes={_fmt(cm.get('n_annotation_genes'))}",
            f"input universe status={_fmt(cm.get('input_universe_status'))}",
            f"input universe genes={_fmt(cm.get('input_universe_genes'))}",
            f"set size range={_fmt(cm.get('min_set_size'))}-{_fmt(cm.get('max_set_size'))}",
        ]
        unav = _as_list(cm.get("unavailable_sources"))
        if unav:
            bits.append("unavailable sources=" + "; ".join(unav))
        para("Annotation coverage assessment was performed: " + "; ".join(bits) + ".")
    elif cov.get("available") or facts["steps"].get("annotation_coverage", {}).get("enabled"):
        para(
            "Annotation coverage results were not recorded as performed: "
            + _fmt(cov.get("reason") or "annotation coverage manifest unavailable")
            + "."
        )
    else:
        para("Annotation coverage assessment was not performed (step disabled or skipped).")

    # ---- WGCNA / cross_model / de_comparison / legacy ------------------
    wg = facts.get("wgcna") or {}
    if wg.get("performed"):
        heading("Weighted gene co-expression network analysis (WGCNA)")
        wm = wg.get("manifest") or {}
        bits = [
            f"input genes={_fmt(wm.get('n_input_genes'))}",
            f"selected genes={_fmt(wm.get('n_selected_genes'))}",
            f"max_genes={_fmt(wm.get('max_genes'))}",
            f"soft_power={_fmt(wm.get('soft_power'))}",
            f"min_module_size={_fmt(wm.get('min_module_size'))}",
            f"merge_cut_height={_fmt(wm.get('merge_cut_height'))}",
            f"modules={_fmt(wm.get('n_modules'))}",
            f"traits={_fmt(wm.get('traits'))}",
            f"scale_free_r2={_fmt(wm.get('scale_free_r2'))}",
        ]
        para(
            "WGCNA was performed on the recorded selected genes and traits ("
            + "; ".join(bits)
            + ")."
        )

    xm = facts.get("cross_model") or {}
    if xm.get("performed"):
        heading("Cross-model comparison")
        m = xm.get("manifest") or {}
        bits = [
            f"models configured={_fmt(m.get('n_models_configured'))}",
            f"inferential={_fmt(m.get('n_models_inferential'))}",
            f"descriptive={_fmt(m.get('n_models_descriptive'))}",
            f"unavailable={_fmt(m.get('n_models_unavailable'))}",
            f"gene_set_status={_fmt(m.get('geneset_status'))}",
            f"descriptive_separated={_fmt(m.get('descriptive_separated'))}",
        ]
        para(
            "A study-wide cross-model comparison was performed ("
            + "; ".join(bits)
            + "). Inferential and descriptive two-sample "
            "models were kept in separate matrices, plots and intersections."
        )
        th = m.get("thresholds") or facts["thresholds"].get("cross_model")
        if th:
            para("Cross-model thresholds/options: " + _threshold_text(th) + ".")

    dc_entries = [
        e for e in facts.get("de_comparison") or [] if e.get("comparison_performed") == "true"
    ]
    if dc_entries:
        heading("Per-model DE method comparison")
        para(
            "Within-model agreement between available DE methods was compared "
            "using the configured thresholds. This agreement check is not an "
            "independent validation of either method."
        )
        items = []
        for e in dc_entries:
            items.append(
                f"{e.get('model')} ({e.get('slug')}): usable_methods="
                f"{e.get('usable_methods')}; missing_methods={e.get('missing_methods')}; "
                f"thresholds={_fmt(e.get('thresholds'))}; "
                f"effect={_fmt(e.get('effect_description'), 'not recorded')}."
            )
        bullets(items)

    # Legacy performed steps description
    legacy_bits = []
    for sid in ("prepare", "summaries"):
        val = (facts.get("legacy") or {}).get(sid)
        if isinstance(val, dict) and val.get("performed"):
            legacy_bits.append(f"legacy step `{sid}` produced recorded outputs")
    legacy_de = (facts.get("legacy") or {}).get("de") or []
    if legacy_de:
        for e in legacy_de:
            legacy_bits.append(
                f"legacy DE for {e.get('model')} ({e.get('slug')}) used "
                f"package={e.get('de_package')}, main_test={e.get('main_test')}"
            )
    for sid in ("heatmaps", "indetails", "kegg_viz"):
        val = (facts.get("legacy") or {}).get(sid)
        if isinstance(val, list):
            perf = [x for x in val if x.get("performed")]
            if perf:
                legacy_bits.append(f"legacy step `{sid}` produced outputs for {len(perf)} model(s)")
    if legacy_bits:
        heading("Legacy pipeline analyses")
        bullets([x + "." for x in legacy_bits])

    # ---- Software and resources ---------------------------------------
    heading("Software, resources and provenance")
    rm = facts.get("run_manifest") or {}
    if rm.get("available") and isinstance(rm.get("data"), dict):
        rm_data = rm["data"]
        git = rm_data.get("git") if isinstance(rm_data.get("git"), dict) else {}
        para(
            f"Provenance was recorded in `{rm.get('path')}` (run_id="
            f"{_fmt(rm_data.get('run_id'))}, status={_fmt(rm_data.get('status'))}, "
            f"git_sha={_fmt(git.get('sha'))}, dirty={_fmt(git.get('dirty'))})."
        )
        timings = rm_data.get("timings")
        if isinstance(timings, dict) and timings:
            simple = {
                k: v
                for k, v in timings.items()
                if isinstance(v, (str, int, float, bool)) or v is None
            }
            if simple:
                para("Recorded run timings: " + _fmt(simple) + ".")
    else:
        para(
            f"`{rm.get('path')}` was not available "
            f"({_fmt(rm.get('reason'), 'not recorded')}); software versions "
            "were taken from the environment lock where possible and otherwise "
            "marked as not recorded."
        )
    res_cfg = facts.get("resources") or {}
    if res_cfg:
        disabled_steps = {
            sid for sid, st in (facts.get("steps") or {}).items() if not st.get("enabled")
        }
        res_items = {}
        for key, val in res_cfg.items():
            prefix = ""
            for suffix in ("_threads", "_mem_mb"):
                if key.endswith(suffix):
                    prefix = key[: -len(suffix)]
                    break
            if prefix == "enrichment":
                if not any(
                    sid.startswith("enrichment_") and st.get("enabled")
                    for sid, st in (facts.get("steps") or {}).items()
                ):
                    continue
            elif prefix == "annotation":
                if not ((facts.get("steps") or {}).get("annotation_resources") or {}).get(
                    "enabled"
                ):
                    continue
            elif prefix and prefix in disabled_steps:
                continue
            res_items[key] = val
        if res_items:
            para("Configured workflow resources: " + _threshold_text(res_items) + ".")
    # Mention key versions only if available (never invent).
    key_rows = [
        r
        for r in facts.get("software") or []
        if r.get("component") in ("Python", "R", "Snakemake", "Quarto")
    ]
    if key_rows:
        para(
            "Runtime/tool versions: "
            + "; ".join(f"{r['component']}={r['version']} ({r['status']})" for r in key_rows)
            + ". Full component versions, sources and statuses are in "
            "`software_versions.tsv`."
        )
    else:
        para("Software versions are recorded in `software_versions.tsv`.")
    para(
        "BibTeX references for the tools and methods actually used are in "
        "`references.bib`. Supplementary source tables are in "
        "`supplementary_tables/`."
    )

    # ---- Fallbacks and deviations --------------------------------------
    heading("Fallbacks and deviations")
    if facts.get("fallbacks"):
        bullets(
            [
                f"[{f.get('code')}] {f.get('step')}"
                + (f" / model {f.get('model')}" if f.get("model") not in (None, "NA", "") else "")
                + f": {_fmt(f.get('detail'), 'no detail recorded')} "
                f"(source: {f.get('source')})."
                for f in facts["fallbacks"]
            ]
        )
    else:
        para("No fallbacks were recorded in the available manifests or run manifest.")

    # ---- Skipped / not performed ---------------------------------------
    heading("Skipped or not performed analyses")
    skip_entries = list(facts.get("skipped") or [])
    if skip_entries:
        items = []
        for s in skip_entries:
            scope_parts = []
            if s.get("step") not in (None, "NA", ""):
                scope_parts.append(f"step `{s.get('step')}`")
            if s.get("model") not in (None, "NA", ""):
                scope_parts.append(f"model `{s.get('model')}`")
            scope = ", ".join(scope_parts) or "analysis"
            items.append(
                f"Not performed — {scope}: {s.get('code')} "
                f"({_fmt(s.get('status'))}; {_fmt(s.get('detail'), 'no detail recorded')})."
            )
        bullets(items)
    else:
        para("No skipped or not performed analyses were recorded.")
    if facts.get("warnings"):
        para(
            f"{len(facts['warnings'])} warning(s) were recorded; details are "
            "listed in `supplementary_tables/skipped_fallbacks.tsv`."
        )
    return blocks


def render_markdown(blocks):
    lines = []
    for block in blocks or []:
        kind = block.get("type")
        if kind == "heading":
            level = max(1, min(int(block.get("level", 1) or 1), 6))
            lines.append("#" * level + " " + str(block.get("text", "")))
            lines.append("")
        elif kind == "paragraph":
            text = str(block.get("text", "")).strip()
            if text:
                lines.append(text)
                lines.append("")
        elif kind == "bullet":
            items = block.get("items")
            if items is None:
                items = [block.get("text", "")]
            for item in items:
                lines.append(f"- {item}")
            if items:
                lines.append("")
        elif kind == "table":
            headers = [str(h) for h in (block.get("headers") or [])]
            rows = list(block.get("rows") or [])
            if not headers or not rows:
                continue
            lines.append(
                "| " + " | ".join(h.replace("|", "\\|").replace("\n", " ") for h in headers) + " |"
            )
            lines.append("| " + " | ".join("---" for _ in headers) + " |")
            for row in rows:
                vals = list(row) if isinstance(row, (list, tuple)) else [row]
                vals = (vals + [""] * len(headers))[: len(headers)]
                lines.append(
                    "| "
                    + " | ".join(
                        str(v).replace("|", "\\|").replace("\r", " ").replace("\n", " ")
                        for v in vals
                    )
                    + " |"
                )
            lines.append("")
    return "\n".join(lines).rstrip() + "\n"


# ---------------------------------------------------------------------------
# Manifest / writer
# ---------------------------------------------------------------------------
def _manifest_inputs(facts):
    root = facts["root"]
    entries = {}
    candidates = list(facts.get("input_files") or [])
    for cfg_key in ("samples",):
        p = _resolve(root, facts["config"].get(cfg_key))
        if p:
            candidates.append(p)
    cfg_path = root / "config" / "config.yaml"
    if cfg_path.exists():
        candidates.append(cfg_path)
    prof_path = (facts["plan"].get("profile_source") or {}).get("path")
    if prof_path:
        p = _resolve(root, prof_path)
        if p:
            candidates.append(p)
    seen = set()
    for p in candidates:
        if p is None:
            continue
        rel = _rel(p, root)
        if rel in seen:
            continue
        seen.add(rel)
        entries[rel] = {
            "path": rel,
            "exists": bool(p.exists() and p.is_file()),
            "sha256": _sha256_file(p),
        }
    return entries


def _redact_publication_facts(facts, ctx):
    if not ctx.enabled:
        return
    samples = facts.get("samples") if isinstance(facts.get("samples"), dict) else None
    if samples and samples.get("available"):
        if isinstance(samples.get("sample_ids"), list):
            samples["sample_ids"] = [
                ctx.redact_column_value(v, "Sample names") for v in samples["sample_ids"]
            ]
        if isinstance(samples.get("rows"), list):
            samples["rows"] = [
                ctx.redact_row_dict(r) if isinstance(r, dict) else r for r in samples["rows"]
            ]
    for row in facts.get("sample_groups") or []:
        if not isinstance(row, dict):
            continue
        predictor = row.get("predictor")
        if ctx.column_mode(predictor) is None:
            continue
        for key in (
            "level",
            "configured_reference_level",
            "contrast_numerator",
            "contrast_denominator",
        ):
            val = row.get(key)
            if val is None or str(val).strip() in ("", "NA", "not configured"):
                continue
            row[key] = ctx.redact_column_value(val, predictor)
    for key in ("warnings", "fallbacks", "skipped"):
        if key in facts and facts[key] is not None:
            facts[key] = ctx.redact_obj(facts[key])


def _redact_publication_blocks(blocks, ctx):
    if not ctx.enabled:
        return blocks
    out = []
    for block in blocks or []:
        if not isinstance(block, dict):
            out.append(ctx.redact_obj(block))
            continue
        if block.get("type") == "table":
            headers = list(block.get("headers") or [])
            rows = [
                list(r) if isinstance(r, (list, tuple)) else [r] for r in block.get("rows") or []
            ]
            redacted_rows = redact_columns(headers, rows, ctx)
            out.append({**block, "rows": redacted_rows})
        else:
            out.append(ctx.redact_obj(block))
    return out


def write_publication_outputs(
    root,
    config=None,
    results_dir=None,
    out_dir=None,
    plan=None,
    config_path=None,
    redaction=None,
    share=False,
    redact=False,
):
    """Generate all publication outputs + manifest. Returns manifest dict."""
    root = Path(root).resolve()
    config = config if isinstance(config, dict) else {}
    redaction_ctx = RedactionContext.from_config(
        root, config, explicit=redaction, share=share, redact=redact
    )
    if results_dir is None:
        results_dir = config.get("results_dir", "results") or "results"
    results_abs = _resolve(root, results_dir)
    if out_dir is None:
        out_abs = results_abs / "publication"
    else:
        out_abs = _resolve(root, out_dir)
    out_abs.mkdir(parents=True, exist_ok=True)
    # Publish only the canonical publication file set; remove stale known
    # outputs (and the supplementary_tables directory) from earlier configs.
    if out_abs.name == "publication":
        for child in list(out_abs.iterdir()):
            try:
                if child.is_dir():
                    import shutil

                    shutil.rmtree(child)
                else:
                    child.unlink()
            except OSError:
                pass
    else:
        for rel in PUBLICATION_OUTPUTS:
            sub = rel[len("publication/") :] if rel.startswith("publication/") else rel
            if sub == "publication.manifest.json":
                continue
            target = out_abs / sub
            if target.is_dir():
                try:
                    import shutil

                    shutil.rmtree(target)
                except OSError:
                    pass
            elif target.exists():
                try:
                    target.unlink()
                except OSError:
                    pass

    facts = collect_facts(root, config, results_dir=results_dir, plan=plan)
    if config_path is not None:
        cp = Path(config_path)
        if cp.exists() and cp.is_file():
            facts.setdefault("input_files", []).append(cp)
    _redact_publication_facts(facts, redaction_ctx)

    blocks = _redact_publication_blocks(build_methods_blocks(facts), redaction_ctx)
    methods_md = render_markdown(blocks)
    if redaction_ctx.enabled:
        methods_md = redaction_ctx.redact_free_text_scalar(methods_md)
    _write_text(out_abs / "methods.md", methods_md)
    write_docx(out_abs / "methods.docx", blocks)

    software = facts.get("software") or []
    _write_tsv(
        out_abs / "software_versions.tsv",
        ["component", "role", "version", "source", "status", "detail"],
        [
            [
                r.get("component"),
                r.get("role"),
                r.get("version"),
                r.get("source"),
                r.get("status"),
                r.get("detail"),
            ]
            for r in software
        ],
    )

    bib_text = facts.get("references") or ""
    _write_text(out_abs / "references.bib", bib_text)

    tables = _supplementary_tables(facts)
    for rel, (headers, rows) in tables.items():
        if redaction_ctx.enabled:
            rows = redact_columns(list(headers), [list(r) for r in rows], redaction_ctx)
        _write_tsv(out_abs / rel, headers, rows)

    # Manifest file list excludes the manifest itself (check_results contract).
    output_rels = [
        rel for rel in PUBLICATION_OUTPUTS if rel != "publication/publication.manifest.json"
    ]
    files = []
    file_sizes = {}
    for rel in sorted(output_rels):
        sub = rel[len("publication/") :] if rel.startswith("publication/") else rel
        p = out_abs / sub
        files.append(sub)
        file_sizes[sub] = int(p.stat().st_size) if p.exists() else 0

    skip_counts = {}
    for s in facts.get("skipped") or []:
        code = str(s.get("code") or "skipped")
        skip_counts[code] = skip_counts.get(code, 0) + 1
    fallback_counts = {}
    for f in facts.get("fallbacks") or []:
        code = str(f.get("code") or "fallback")
        fallback_counts[code] = fallback_counts.get(code, 0) + 1

    manifest = {
        "schema_version": PUBLICATION_SCHEMA_VERSION,
        "step": PUBLICATION_STEP,
        "model": None,
        "status": "ok",
        "files": files,
        "file_sizes": file_sizes,
        "redaction": redaction_ctx.metadata(),
        "inputs": _manifest_inputs(facts),
        "facts": {
            "organism": {
                "profile_key": (facts.get("organism") or {}).get("profile_key"),
                "code": (facts.get("organism") or {}).get("code"),
                "name": (facts.get("organism") or {}).get("name"),
                "unresolved": bool((facts.get("organism") or {}).get("unresolved")),
            },
            "n_models_configured": len(facts.get("models") or []),
            "n_samples": (facts.get("samples") or {}).get("n_samples"),
            "samples_available": bool((facts.get("samples") or {}).get("available")),
            "steps_enabled": [
                sid for sid, st in (facts.get("steps") or {}).items() if st.get("enabled")
            ],
            "steps_skipped": skip_counts,
            "methods_used": sorted(
                {m.get("method_key") for m in (facts.get("methods") or []) if m.get("method_key")}
            ),
            "descriptive_models": [d.get("slug") for d in (facts.get("descriptive") or [])],
            "fallbacks": fallback_counts,
            "warnings_count": len(facts.get("warnings") or []),
            "references": sorted(facts.get("used_citations") or []),
            "software_components": [r.get("component") for r in software],
            "run_manifest_available": bool((facts.get("run_manifest") or {}).get("available")),
            "env_lock_available": bool((facts.get("env_lock") or {}).get("available")),
        },
    }
    _write_json(out_abs / "publication.manifest.json", manifest)
    return manifest


if __name__ == "__main__":
    sys.exit(main())
