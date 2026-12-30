#!/usr/bin/env Rscript
# Tests for sensitive-metadata redaction helper (issue #52).

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1L) normalizePath(args[[1]], winslash = "/", mustWork = TRUE) else normalizePath(".", winslash = "/", mustWork = FALSE)
helper <- file.path(root, "workflow", "scripts", "report_redaction.R")
if (!file.exists(helper)) stop("report_redaction.R not found: ", helper)
source(helper)

ok <- function(cond, msg) {
  if (!isTRUE(cond)) stop("ASSERT FAILED: ", msg, call. = FALSE)
}

tmp <- tempfile("rtrans_redaction_test_")
dir.create(file.path(tmp, "config"), recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
writeLines(c(
  "Sample names\tCondition\tPatientID\tClinicalStatus\tBatch",
  "SENSITIVE_SAMPLE_001\tcontrol\tSENSITIVE_PATIENT_XYZ\tCLINICAL_SECRET_123\tB1",
  "SENSITIVE_SAMPLE_002\ttreatment\tPATIENT_2\tCLINIC_2\tB2"
), file.path(tmp, "config", "samples.tsv"))

cfg <- list(
  samples = "config/samples.tsv",
  reporting = list(
    redaction = list(
      mode = "share",
      sensitive_columns = list("ClinicalStatus")
    )
  )
)
policy <- rtrans_redaction_resolve_config(cfg)
ok(isTRUE(policy$enabled), "share mode enables redaction")
ok(identical(policy$mode, "share"), "mode should be share")
ok("ClinicalStatus" %in% policy$sensitive_columns, "explicit sensitive column kept")

ctx <- rtrans_redaction_context(policy, root = tmp)
ok(isTRUE(ctx$enabled), "context enabled")
ok(identical(ctx$format_value("SENSITIVE_SAMPLE_001", "Sample names"), "REDACTED_SAMPLE_001"),
   "sample IDs use stable pseudonyms")
ok(identical(ctx$format_value("CONTROL", "Condition"), "CONTROL"),
   "analysis design columns are not masked")
ok(identical(ctx$format_value("SENSITIVE_PATIENT_001", "PatientID"), "[REDACTED]"),
   "auto-detected patient identifiers are masked")
ok(identical(ctx$format_value("CLINICAL_SECRET_123", "ClinicalStatus"), "[REDACTED]"),
   "configured sensitive columns are masked")
ok(identical(ctx$format_value("ENSG00000141510", "gene_id"), "ENSG00000141510"),
   "gene identifiers are preserved")
# Idempotence: already pseudonymized values are not re-mapped.
ok(identical(ctx$format_value("REDACTED_SAMPLE_001", "Sample names"), "REDACTED_SAMPLE_001"),
   "pseudonyms are idempotent")

df <- data.frame(
  `Sample names` = c("SENSITIVE_SAMPLE_001", "SENSITIVE_SAMPLE_002"),
  Condition = c("control", "treatment"),
  PatientID = c("SENSITIVE_PATIENT_XYZ", "PATIENT_2"),
  ClinicalStatus = c("CLINICAL_SECRET_123", "CLINIC_2"),
  gene_id = c("G1", "G2"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
red_df <- rtrans_redaction_data_frame(ctx, df)
ok(identical(red_df$`Sample names`, c("REDACTED_SAMPLE_001", "REDACTED_SAMPLE_002")),
   "data.frame sample IDs pseudonymized")
ok(identical(red_df$Condition, df$Condition), "data.frame design column preserved")
ok(all(red_df$PatientID == "[REDACTED]"), "data.frame PatientID masked")
ok(all(red_df$ClinicalStatus == "[REDACTED]"), "data.frame ClinicalStatus masked")
ok(identical(red_df$gene_id, df$gene_id), "data.frame gene_id preserved")

html <- paste0(
  "<html><body><p>Sample SENSITIVE_SAMPLE_001 patient SENSITIVE_PATIENT_XYZ ",
  "link ?s=SENSITIVE_SAMPLE_001&amp;p=SENSITIVE_PATIENT_XYZ</p>",
  "<table><thead><tr><th>Sample names</th><th>PatientID</th>",
  "<th>ClinicalStatus</th><th>Condition</th><th>gene_id</th></tr></thead>",
  "<tbody><tr><td>SENSITIVE_SAMPLE_001</td><td>SENSITIVE_PATIENT_XYZ</td>",
  "<td>CLINICAL_SECRET_123</td><td>control</td><td>G1</td></tr></tbody></table>",
  "</body></html>"
)
red_html <- rtrans_redaction_html(ctx, html)
for (s in c("SENSITIVE_SAMPLE_001", "SENSITIVE_PATIENT_XYZ", "CLINICAL_SECRET_123")) {
  ok(!grepl(s, red_html, fixed = TRUE), paste("sentinel leaked into HTML:", s))
}
ok(grepl("REDACTED_SAMPLE_001", red_html, fixed = TRUE), "HTML contains pseudonym")
ok(grepl("[REDACTED]", red_html, fixed = TRUE), "HTML contains mask")
ok(grepl("<td>control</td>", red_html, fixed = TRUE), "HTML preserves design column")
ok(grepl("<td>G1</td>", red_html, fixed = TRUE), "HTML preserves gene_id")
ok(grepl("id=\"rtrans-redaction-meta\"", red_html, fixed = TRUE), "HTML records redaction meta")

meta <- rtrans_redaction_metadata(ctx)
ok(identical(meta$status, "redacted"), "metadata status redacted")
ok(isTRUE(meta$enabled), "metadata enabled")
ok("ClinicalStatus" %in% unlist(meta$configured_sensitive_columns), "metadata configured columns")
ok(length(meta$masked_columns) > 0L, "metadata masked columns")
ok(length(meta$identifier_columns) > 0L, "metadata identifier columns")
ok(meta$n_values_redacted > 0L, "metadata value counter")
ok(meta$sample_ids_redacted == 2L, "metadata sample counter")

# Default local (disabled) mode: unchanged HTML/data + explicit warning.
disabled_cfg <- list(samples = "config/samples.tsv")
disabled_policy <- rtrans_redaction_resolve_config(disabled_cfg)
ok(!isTRUE(disabled_policy$enabled), "default mode disabled")
disabled_ctx <- rtrans_redaction_context(disabled_policy, root = tmp)
ok(identical(rtrans_redaction_html(disabled_ctx, html), html),
   "disabled mode preserves HTML")
dmeta <- rtrans_redaction_metadata(disabled_ctx)
ok(identical(dmeta$status, "disabled"), "disabled metadata status")
ok(isTRUE(dmeta$contains_sensitive_metadata), "disabled metadata detects sensitive fields")
ok(length(dmeta$warnings) >= 1L, "disabled metadata warns about sensitive fields")

# Safe default patterns: PatientID/ClinicalStatus/patientid detection, gene_id safe.
ok(rtrans_redaction_is_auto_sensitive("PatientID", sample_metadata = TRUE), "PatientID auto")
ok(rtrans_redaction_is_auto_sensitive("ClinicalStatus", sample_metadata = TRUE), "ClinicalStatus auto")
ok(rtrans_redaction_is_auto_sensitive("patientid", sample_metadata = TRUE), "patientid auto")
ok(!rtrans_redaction_is_auto_sensitive("gene_id", sample_metadata = TRUE), "gene_id safe")
ok(!rtrans_redaction_is_auto_sensitive("Condition", sample_metadata = TRUE), "Condition safe")

# Invalid configs rejected.
bad <- tryCatch({ rtrans_redaction_resolve_config(list(reporting = list(redaction = list(mode = "public")))); FALSE },
                error = function(e) TRUE)
ok(bad, "invalid mode rejected")
bad2 <- tryCatch({ rtrans_redaction_resolve_config(list(reporting = list(redaction = list(enabled = FALSE, mode = "share")))); FALSE },
                 error = function(e) TRUE)
ok(bad2, "enabled=false with share mode rejected")

cat("RTrans redaction R tests: OK\n")
