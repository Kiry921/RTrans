# Generic, organism-independent annotation resource builder.
#
# Downloads public annotation files (Ensembl / Ensembl Plants / Ensembl Fungi
# GTF, custom GTF, GO GAF/TSV, KEGG REST, Plant Reactome, PLAZA GO/MapMan,
# WikiPathways GMT) into a per-organism cache and writes:
#   resources/annotation_cache/_raw/...            (download cache)
#   resources/annotation_cache/<code>/annotation.tsv
#   resources/annotation_cache/<code>/sets/<collection>.tsv.gz
#   resources/annotation_cache/<code>/annotation.manifest.json
#
# Hard safety guard: downloads whose advertised size exceeds 20 GB are refused
# unless explicitly allowed (ask the user first for such databases).

MAX_DOWNLOAD_BYTES <- 20 * 1024^3

annotation_log <- function(...) log_msg("annotation", ...)

sanitize_filename <- function(url, fallback = "download.bin") {
  base <- basename(sub("[?#].*$", "", as.character(url)))
  base <- gsub("[^A-Za-z0-9._-]+", "_", base)
  if (!nzchar(base)) fallback else base
}

# Network helpers use the system curl client (IPv4, retries).  The R curl
# package can hang on black-holed IPv6 routes on some compute servers, so all
# downloads go through the command-line client, chunked into cached files.
CURL_USER_AGENT <- "RTrans-snakemake/1.0"

# ---------------------------------------------------------------------------
# Pinned external resources, provenance and checksum helpers (issue #37)
# ---------------------------------------------------------------------------
# Reproducibility policy:
#   * explicit pins (Ensembl release, explicit URLs, SHA-256 checksums) are
#     verified before use; a mismatch is a fatal rtrans_pin_error (never a
#     silent fallback);
#   * every source file whose provenance is recorded is checksummed with
#     SHA-256 and stamped with fetch date and tool version;
#   * unpinned sources are still recorded with observed URL/release/date/SHA
#     so drift is visible in annotation.manifest.json.
ANNOT_TOOL_NAME <- "RTrans annotation_resources (Snakemake workflow)"
.ANNOT_PROVENANCE <- new.env(parent = emptyenv())
.ANNOT_ROOT <- new.env(parent = emptyenv())

ann_or <- function(a, b) if (is.null(a) || length(a) == 0) b else a

ann_scalar_chr <- function(x) {
  if (is.null(x) || !length(x) || is.list(x)) return(NULL)
  v <- trimws(as.character(x)[1])
  if (is.na(v) || !nzchar(v) || tolower(v) %in% c("null", "na", "none")) return(NULL)
  v
}

ann_pin_abort <- function(...) {
  stop(structure(
    class = c("rtrans_pin_error", "error", "condition"),
    list(message = paste0(...), call = NULL)
  ))
}

is_annotation_pin_error <- function(e) inherits(e, "rtrans_pin_error")

ann_pkg_version <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) return(NA_character_)
  tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_)
}

ann_tool_versions <- function() {
  list(
    tool = ANNOT_TOOL_NAME,
    r_version = R.version.string,
    packages = list(
      data.table = ann_pkg_version("data.table"),
      jsonlite = ann_pkg_version("jsonlite"),
      digest = ann_pkg_version("digest"),
      yaml = ann_pkg_version("yaml"),
      GO.db = ann_pkg_version("GO.db"),
      AnnotationDbi = ann_pkg_version("AnnotationDbi")
    )
  )
}

ann_tool_version_full <- function(extra = NULL) {
  tv <- ann_tool_versions()
  pkgs <- tv$packages
  ok <- vapply(pkgs, function(x) !is.null(x) && length(x) == 1L && !is.na(x) && nzchar(x), logical(1))
  parts <- c(
    tv$tool,
    tv$r_version,
    if (any(ok)) paste(sprintf("%s %s", names(pkgs)[ok], unlist(pkgs[ok], use.names = FALSE)), collapse = "; ") else NULL,
    extra
  )
  paste(unlist(parts), collapse = "; ")
}

ann_tool_version_string <- function(extra = NULL) ann_tool_version_full(extra = extra)

ann_sha256_file <- function(path) {
  if (is.null(path) || length(path) != 1L || is.na(path) || !file.exists(path) || dir.exists(path)) {
    return(NA_character_)
  }
  if (requireNamespace("digest", quietly = TRUE)) {
    v <- tryCatch(
      as.character(digest::digest(object = path, file = TRUE, algo = "sha256")),
      error = function(e) NA_character_
    )
    if (!is.na(v) && nzchar(v)) return(tolower(v))
  }
  out <- tryCatch(
    suppressWarnings(system(sprintf("sha256sum %s 2>/dev/null", shQuote(path)), intern = TRUE)),
    error = function(e) character()
  )
  if (length(out)) {
    v <- tolower(strsplit(trimws(out[1]), "[[:space:]]+")[[1]][1])
    if (grepl("^[0-9a-f]{64}$", v)) return(v)
  }
  NA_character_
}

ann_norm_sha256 <- function(x, label = "checksum") {
  v <- ann_scalar_chr(x)
  if (is.null(v)) return(NULL)
  v <- tolower(v)
  if (!grepl("^[0-9a-f]{64}$", v)) {
    ann_pin_abort(sprintf("Invalid SHA-256 pin for %s: %s (expected 64 hex characters)", label, x))
  }
  v
}

ann_verify_sha256 <- function(path, expected, label = NULL) {
  if (is.null(expected) || !length(expected)) return(invisible(TRUE))
  lbl <- ann_or(label, path)
  exp <- ann_norm_sha256(expected, lbl)
  actual <- ann_sha256_file(path)
  if (is.na(actual) || !nzchar(actual)) {
    ann_pin_abort(sprintf("Cannot compute SHA-256 for %s (%s) to verify pinned checksum", lbl, path))
  }
  if (!identical(tolower(actual), exp)) {
    ann_pin_abort(sprintf("SHA-256 mismatch for %s: pinned %s, got %s", lbl, exp, actual))
  }
  invisible(TRUE)
}

ann_pins_map <- function(org) {
  p <- org$pins
  if (is.null(p) || length(p) == 0) return(list())
  if (!is.list(p)) ann_pin_abort("Organism `pins` must be a mapping")
  p
}

ann_pin_release <- function(org, key = "ensembl", explicit = NULL, numeric_only = identical(key, "ensembl")) {
  vals <- list()
  add <- function(v, src) {
    v <- ann_scalar_chr(v)
    if (is.null(v)) return(invisible(NULL))
    vals[[length(vals) + 1L]] <<- list(value = v, source = src)
    invisible(NULL)
  }
  p <- ann_pins_map(org)
  add(explicit, paste0(key, ".release"))
  if (identical(key, "ensembl")) {
    ens <- org$ensembl
    if (is.list(ens)) add(ens$release, "ensembl.release")
    add(p$ensembl_release, "pins.ensembl_release")
  }
  if (is.list(p$release)) {
    add(p$release[[key]], paste0("pins.release.", key))
  } else if (!is.null(p$release) && identical(key, "annotation")) {
    add(p$release, "pins.release")
  }
  if (!length(vals)) return(NULL)
  norm <- vapply(vals, function(x) {
    v <- x$value
    if (numeric_only) {
      v2 <- sub("^release-", "", v, ignore.case = TRUE)
      if (!grepl("^[0-9]+$", v2)) {
        ann_pin_abort(sprintf("Invalid release pin for %s: %s (expected numeric release number)",
                              key, v))
      }
      v2
    } else {
      v
    }
  }, character(1))
  if (length(unique(norm)) > 1L) {
    detail <- paste(sprintf("%s=%s", vapply(vals, `[[`, character(1), "source"), norm),
                    collapse = ", ")
    ann_pin_abort(sprintf("Conflicting release pins for %s: %s", key, detail))
  }
  unname(norm[[1]])
}

ann_pin_url <- function(org, key, configured = character()) {
  p <- ann_pins_map(org)
  vals <- character()
  if (is.list(p$urls)) {
    v <- ann_scalar_chr(p$urls[[key]])
    if (!is.null(v)) vals <- c(vals, v)
  }
  if (identical(key, "ensembl")) {
    v <- ann_scalar_chr(p$ensembl_url)
    if (!is.null(v)) vals <- c(vals, v)
  }
  vals <- unique(vals)
  if (length(vals) > 1L) {
    ann_pin_abort(sprintf("Conflicting URL pins for %s: %s", key, paste(vals, collapse = ", ")))
  }
  pin <- if (length(vals)) vals[[1]] else NULL
  conf <- trimws(as.character(configured))
  conf <- unique(conf[!is.na(conf) & nzchar(conf)])
  if (is.null(pin)) return(if (length(conf)) conf else character())
  if (length(conf) > 1L) {
    ann_pin_abort(sprintf("URL pin for %s conflicts with %d configured URLs; pin individual entries instead",
                          key, length(conf)))
  }
  if (length(conf) == 1L && !identical(conf, pin)) {
    ann_pin_abort(sprintf("URL pin mismatch for %s: pinned %s but profile configures %s",
                          key, pin, conf))
  }
  pin
}

ann_pin_sha256 <- function(org, keys = character(), urls = character(),
                           explicit = NULL, label = NULL) {
  p <- ann_pins_map(org)
  shas <- p$sha256
  if (!is.null(shas) && !is.list(shas)) {
    ann_pin_abort("Organism `pins.sha256` must be a mapping of source key/URL to SHA-256")
  }
  found <- list()
  add <- function(v, src) {
    v <- ann_scalar_chr(v)
    if (is.null(v)) return(invisible(NULL))
    found[[length(found) + 1L]] <<- list(sha = ann_norm_sha256(v, paste0(label %||% "", src)),
                                         source = src)
    invisible(NULL)
  }
  add(explicit, "inline")
  if (is.list(shas)) {
    for (k in unique(as.character(keys))) {
      if (nzchar(k) && k %in% names(shas)) add(shas[[k]], paste0("pins.sha256.", k))
    }
    for (u in unique(as.character(urls))) {
      if (nzchar(u) && u %in% names(shas)) add(shas[[u]], paste0("pins.sha256[", u, "]"))
    }
  }
  if (!length(found)) return(NULL)
  vals <- vapply(found, `[[`, character(1), "sha")
  uniq <- unique(vals)
  if (length(uniq) > 1L) {
    srcs <- paste(sprintf("%s=%s", vapply(found, `[[`, character(1), "source"), vals),
                  collapse = ", ")
    ann_pin_abort(sprintf("Conflicting SHA-256 pins for %s: %s", ann_or(label, "source"), srcs))
  }
  uniq[[1]]
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

ann_release_token_present <- function(text, release) {
  rel <- sub("^release-", "", as.character(release), ignore.case = TRUE)
  tokens <- strsplit(as.character(text), "[[:space:]]+")[[1]]
  tokens <- tokens[nzchar(tokens)]
  # Accept ".115.", "release-115", "release_115", "r115." tokens in the URL,
  # path or filename.
  pat <- sprintf("(^|[._/_:-])(release[-_]?|r)?%s([._/:-]|$)", rel)
  any(vapply(tokens, function(tok) {
    u <- sub("[?#].*$", "", tok)
    grepl(pat, u, ignore.case = TRUE, perl = TRUE) ||
      grepl(pat, basename(u), ignore.case = TRUE, perl = TRUE)
  }, logical(1)))
}

ann_verify_release <- function(text, release, label = "Ensembl") {
  if (is.null(release) || !nzchar(as.character(release))) return(invisible(TRUE))
  if (!ann_release_token_present(text, release)) {
    ann_pin_abort(sprintf(paste0(
      "Cannot confirm pinned %s release %s from '%s': filename/URL does not ",
      "carry an explicit release token (use an explicit URL/filename containing ",
      "release-%s or .%s. or update the pin)"), label, release, text, release, release))
  }
  invisible(TRUE)
}

ann_write_download_meta <- function(path, url = NULL, extra = list()) {
  meta <- list(
    url = url,
    fetched_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    fetched_utc_source = "download",
    sha256 = ann_sha256_file(path),
    bytes = as.numeric(file.info(path)$size),
    tool_version = ann_tool_version_full()
  )
  if (is.list(extra)) meta <- c(meta, extra)
  tryCatch(write_json_file(meta, paste0(path, ".meta.json")),
           error = function(e) NULL)
  invisible(meta)
}

ann_ensure_download_meta <- function(path, url = NULL) {
  meta_file <- paste0(path, ".meta.json")
  if (file.exists(meta_file)) return(invisible(TRUE))
  if (!file.exists(path)) return(invisible(FALSE))
  meta <- list(
    url = url,
    fetched_utc = format(as.POSIXct(file.info(path)$mtime, tz = "UTC"),
                         "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    fetched_utc_source = "file_mtime",
    sha256 = ann_sha256_file(path),
    bytes = as.numeric(file.info(path)$size),
    tool_version = ann_tool_version_full()
  )
  tryCatch(write_json_file(meta, meta_file), error = function(e) NULL)
  invisible(TRUE)
}

ann_read_download_meta <- function(path) {
  if (is.null(path) || !length(path)) return(NULL)
  meta_file <- paste0(path, ".meta.json")
  if (!file.exists(meta_file)) return(NULL)
  tryCatch(jsonlite::fromJSON(meta_file, simplifyVector = FALSE), error = function(e) NULL)
}

ann_rel_path <- function(path) {
  if (is.null(path) || !length(path) || is.na(path)) return(NULL)
  p <- normalizePath(path, winslash = "/", mustWork = FALSE)
  r <- .ANNOT_ROOT$root
  if (!is.null(r) && nzchar(r)) {
    prefix <- paste0(sub("/+$", "", r), "/")
    if (startsWith(tolower(p), tolower(prefix))) return(substring(p, nchar(prefix) + 1L))
  }
  p
}

ann_prov_reset <- function(root = NULL) {
  if (length(ls(envir = .ANNOT_PROVENANCE, all.names = TRUE))) {
    rm(list = ls(envir = .ANNOT_PROVENANCE, all.names = TRUE), envir = .ANNOT_PROVENANCE)
  }
  .ANNOT_ROOT$root <- if (is.null(root)) NULL else normalizePath(root, winslash = "/", mustWork = FALSE)
  invisible(NULL)
}

ann_source_record <- function(path = NULL, url = NULL, release = NULL,
                              release_source = NULL, source_api = NULL,
                              tool_version = NULL, role = NULL, label = NULL,
                              sha256 = NULL, status = NULL, extra = list()) {
  meta <- if (!is.null(path)) ann_read_download_meta(path) else NULL
  fetched <- NULL
  fetched_src <- NULL
  if (!is.null(meta) && !is.null(meta$fetched_utc)) {
    fetched <- as.character(meta$fetched_utc)[1]
    fetched_src <- ann_or(ann_scalar_chr(meta$fetched_utc_source), "download_metadata")
  } else if (!is.null(path) && file.exists(path)) {
    fetched <- format(as.POSIXct(file.info(path)$mtime, tz = "UTC"),
                      "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    fetched_src <- "file_mtime"
  }
  url_out <- ann_scalar_chr(url)
  if (is.null(url_out) && !is.null(meta)) url_out <- ann_scalar_chr(meta$url)
  sha <- ann_scalar_chr(sha256)
  if (is.null(sha) && !is.null(path) && file.exists(path)) sha <- ann_sha256_file(path)
  if (!is.null(path) && !is.na(path) && file.exists(path)) {
    # Prefer a live checksum of the actual file over a stale recorded one.
    live <- ann_sha256_file(path)
    if (!is.na(live) && nzchar(live)) sha <- live
  }
  rel <- if (!is.null(path)) ann_rel_path(path) else NULL
  rec <- list(
    role = role,
    label = label,
    source_url = url_out,
    source_api = source_api,
    release = ann_scalar_chr(release),
    release_source = if (!is.null(release)) ann_or(release_source, "configured") else NULL,
    fetched_utc = fetched,
    fetched_utc_source = fetched_src,
    sha256 = sha,
    bytes = if (!is.null(path) && file.exists(path)) as.numeric(file.info(path)$size) else NULL,
    source_file = rel,
    tool_version = ann_or(tool_version, ann_tool_version_full()),
    status = status
  )
  if (is.list(extra)) rec <- c(rec, extra)
  rec
}

ann_prov_add <- function(collection, record) {
  for (coll in unique(as.character(collection))) {
    if (is.na(coll) || !nzchar(coll)) next
    cur <- get0(coll, envir = .ANNOT_PROVENANCE, inherits = FALSE)
    if (is.null(cur)) cur <- list()
    cur[[length(cur) + 1L]] <- record
    assign(coll, cur, envir = .ANNOT_PROVENANCE)
  }
  invisible(record)
}

ann_prov_records <- function(collection) {
  rec <- get0(collection, envir = .ANNOT_PROVENANCE, inherits = FALSE)
  if (is.null(rec)) list() else rec
}

ann_prov_load_previous <- function(manifest_path, collection = "annotation") {
  if (!file.exists(manifest_path)) return(invisible(FALSE))
  old <- tryCatch(jsonlite::fromJSON(manifest_path, simplifyVector = FALSE),
                  error = function(e) NULL)
  if (!is.list(old)) return(invisible(FALSE))
  recs <- NULL
  if (identical(collection, "annotation")) {
    if (is.list(old$annotation) && is.list(old$annotation$sources)) {
      recs <- old$annotation$sources
    }
  } else if (is.list(old$collections) && is.list(old$collections[[collection]]) &&
             is.list(old$collections[[collection]]$provenance) &&
             is.list(old$collections[[collection]]$provenance$sources)) {
    recs <- old$collections[[collection]]$provenance$sources
  }
  if (!length(recs)) return(invisible(FALSE))
  for (r in recs) {
    if (is.list(r)) ann_prov_add(collection, r)
  }
  invisible(TRUE)
}

ann_prov_dedup <- function(records) {
  if (!length(records)) return(records)
  keys <- vapply(records, function(r) {
    paste(ann_or(r$role, ""), ann_or(r$source_url, ""), ann_or(r$sha256, ""),
          ann_or(r$source_file, ""), sep = "|")
  }, character(1))
  records[!duplicated(keys)]
}

ann_prov_field <- function(records, field) {
  vals <- vapply(records, function(r) {
    v <- r[[field]]
    if (is.null(v) || !length(v)) NA_character_ else as.character(v)[1]
  }, character(1))
  vals[!is.na(vals) & nzchar(vals)]
}

ann_prov_summary <- function(collection, status_entry = NULL,
                             collection_rel = NULL, collection_path = NULL) {
  recs <- ann_prov_dedup(ann_prov_records(collection))
  if (!is.list(status_entry)) status_entry <- list()
  urls <- unique(ann_prov_field(recs, "source_url"))
  status_url <- ann_scalar_chr(status_entry$source_url)
  if (!is.null(status_url) && !(status_url %in% urls)) urls <- c(status_url, urls)
  rel <- ann_scalar_chr(status_entry$release)
  rel_source <- if (!is.null(rel)) ann_or(ann_scalar_chr(status_entry$release_source), "recorded") else NULL
  if (is.null(rel)) {
    rels <- unique(ann_prov_field(recs, "release"))
    if (length(rels) == 1L) {
      rel <- rels[[1]]
      rel_source <- "source"
    } else if (length(rels) > 1L) {
      rel <- paste(rels, collapse = "; ")
      rel_source <- "multiple_sources"
    }
  }
  fetched <- sort(unique(ann_prov_field(recs, "fetched_utc")))
  src_sha <- unique(ann_prov_field(recs, "sha256"))
  coll_sha <- NULL
  if (!is.null(collection_path) && file.exists(collection_path)) {
    coll_sha <- ann_sha256_file(collection_path)
    if (is.na(coll_sha) || !nzchar(coll_sha)) coll_sha <- NULL
  }
  apis <- unique(ann_prov_field(recs, "source_api"))
  user_tools <- unique(ann_prov_field(recs, "tool_version"))
  tools <- unique(c(user_tools, ann_tool_version_full()))
  list(
    source_url = if (length(urls)) urls[[1]] else status_url,
    source_urls = as.list(urls),
    source_api = if (length(apis)) paste(apis, collapse = "; ") else NULL,
    release = rel,
    release_source = rel_source,
    fetched_utc = if (length(fetched)) fetched[[length(fetched)]] else NULL,
    fetched_utcs = as.list(fetched),
    sha256 = if (length(src_sha) == 1L) src_sha[[1]] else if (length(src_sha) > 1L) as.list(src_sha) else NULL,
    source_sha256 = as.list(src_sha),
    collection_file = collection_rel,
    collection_sha256 = coll_sha,
    tool = ann_tool_version_full(),
    tool_versions = as.list(tools),
    sources = recs
  )
}

http_content_length <- function(url) {
  tryCatch({
    cmd <- sprintf("curl -4 -sIL --max-time 45 --connect-timeout 25 -A %s %s",
                   shQuote(CURL_USER_AGENT), shQuote(url))
    txt <- suppressWarnings(system(cmd, intern = TRUE, ignore.stderr = TRUE))
    if (!length(txt)) return(NA_real_)
    cl <- txt[grepl("^content-length:", tolower(txt))]
    if (!length(cl)) return(NA_real_)
    suppressWarnings(as.numeric(trimws(sub("^[^:]+:", "", cl[length(cl)]))))
  }, error = function(e) NA_real_)
}

fetch_text_retry <- function(url, retries = 4L, timeout = 90L) {
  last_err <- NULL
  for (att in seq_len(retries)) {
    cmd <- sprintf("curl -4 -fsSL --max-time %d --connect-timeout 25 --retry 2 --retry-delay 2 -A %s %s",
                   as.integer(timeout), shQuote(CURL_USER_AGENT), shQuote(url))
    out <- tryCatch({
      res <- suppressWarnings(system(cmd, intern = TRUE, ignore.stderr = TRUE))
      st <- attr(res, "status")
      if (!is.null(st) && !identical(as.integer(st), 0L)) stop("curl exit status ", st)
      txt <- paste(res, collapse = "\n")
      if (!nzchar(txt)) stop("empty response")
      txt
    }, error = function(e) {
      last_err <<- conditionMessage(e)
      NULL
    })
    if (!is.null(out)) return(out)
    Sys.sleep(min(20, 2 * att))
  }
  warning(sprintf("Cannot fetch %s: %s", url, if (is.null(last_err)) "unknown error" else last_err))
  NULL
}

curl_header_args <- function(accept = NULL, referer = NULL) {
  extra <- character()
  if (!is.null(accept) && nzchar(as.character(accept))) {
    extra <- c(extra, "-H", shQuote(paste0("Accept: ", accept)))
  }
  if (!is.null(referer) && nzchar(as.character(referer))) {
    extra <- c(extra, "-e", shQuote(referer))
  }
  paste(extra, collapse = " ")
}

# Quick speed probe for large files from slow mirrors.  Returns estimated
# seconds for the full download or NA when the size/speed is unknown.
probe_download_seconds <- function(url, content_length, accept = NULL, referer = NULL) {
  if (is.na(content_length) || content_length < 1e6) return(NA_real_)
  hdr <- curl_header_args(accept, referer)
  cmd <- sprintf("curl -4 -sL -m 8 --connect-timeout 5 -r 0-65535 -o /dev/null -w '%%{size_download} %%{speed_download}' -A %s %s %s",
                 shQuote(CURL_USER_AGENT), hdr, shQuote(url))
  out <- tryCatch(suppressWarnings(system(cmd, intern = TRUE, ignore.stderr = TRUE)), error = function(e) character())
  vals <- suppressWarnings(as.numeric(strsplit(trimws(paste(out, collapse = " ")), "[[:space:]]+")[[1]]))
  if (length(vals) < 2 || !is.finite(vals[2]) || vals[2] <= 1) return(Inf)
  content_length / vals[2]
}

download_cached <- function(url, dest, force = FALSE, min_bytes = 100,
                            retries = 4L, timeout = 3600L,
                            max_bytes = MAX_DOWNLOAD_BYTES,
                            accept = NULL, referer = NULL,
                            probe_max_seconds = NULL,
                            expected_sha256 = NULL, label = NULL) {
  if (!force && file.exists(dest) && file.info(dest)$size >= min_bytes) {
    ann_ensure_download_meta(dest, url)
    if (!is.null(expected_sha256) && length(expected_sha256)) {
      ann_verify_sha256(dest, expected_sha256, ann_or(label, url))
    }
    return(dest)
  }
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  cl <- http_content_length(url)
  if (!is.na(cl) && cl > max_bytes) {
    stop(sprintf("Refusing to download %s (%.2f GB): exceeds the 20 GB guard. Ask the user before downloading such a database.",
                 url, cl / 1024^3))
  }
  if (!is.null(probe_max_seconds) && is.finite(as.numeric(probe_max_seconds))) {
    est <- probe_download_seconds(url, cl, accept = accept, referer = referer)
    if (is.finite(est) && est > as.numeric(probe_max_seconds)) {
      stop(sprintf(paste0("Download skipped: %s is %.1f MB and the mirror is too slow here ",
                          "(estimated %.0f s > limit %.0f s). Pre-cache the file at %s ",
                          "or raise the timeout in the organism profile."),
                   url, if (is.na(cl)) NA_real_ else cl / 1024^2, est,
                   as.numeric(probe_max_seconds), dest))
    }
  }
  tmp <- paste0(dest, ".part")
  hdr <- curl_header_args(accept, referer)
  for (att in seq_len(retries)) {
    if (file.exists(tmp)) unlink(tmp)
    cmd <- sprintf(paste0("curl -4 -fL --retry 3 --retry-delay 3 --connect-timeout 30 ",
                          "--max-time %d --speed-time 180 --speed-limit 10 -A %s %s -o %s %s"),
                   as.integer(timeout), shQuote(CURL_USER_AGENT), hdr, shQuote(tmp), shQuote(url))
    status <- suppressWarnings(system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE))
    ok <- identical(as.integer(status), 0L) && file.exists(tmp) &&
      file.info(tmp)$size >= min_bytes
    if (isTRUE(ok)) {
      if (file.exists(dest)) unlink(dest)
      if (!file.rename(tmp, dest)) {
        file.copy(tmp, dest, overwrite = TRUE)
        unlink(tmp)
      }
      ann_write_download_meta(dest, url)
      if (!is.null(expected_sha256) && length(expected_sha256)) {
        ann_verify_sha256(dest, expected_sha256, ann_or(label, url))
      }
      return(dest)
    }
    warning(sprintf("Download attempt %d failed for %s (curl status %s)", att, url, as.character(status)))
    Sys.sleep(min(30, 3 * att))
  }
  if (file.exists(tmp)) unlink(tmp)
  stop(sprintf("Failed to download %s after %d attempts", url, retries))
}

raw_cache_dir <- function(root) {
  d <- file.path(root, "resources", "annotation_cache", "_raw")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

# ---------------------------------------------------------------------------
# GTF/GFF parsing (including lenient custom GTFs such as Linum YY5)
# ---------------------------------------------------------------------------
extract_gtf_gene_lines <- function(gtf_file) {
  # Try gene features first; if the file uses GFF3-style or has no gene rows,
  # fall back to all gene-like rows.
  gz <- grepl("\\.gz$", gtf_file, ignore.case = TRUE)
  decomp <- if (gz) sprintf("gzip -dc %s", shQuote(gtf_file)) else sprintf("cat %s", shQuote(gtf_file))
  cmd <- sprintf("%s | awk -F'\\t' '$3 == \"gene\" || $3 == \"gene_models\" {print $9}'", decomp)
  lines <- tryCatch(data.table::fread(cmd = cmd, sep = "\n", header = FALSE, quote = "",
                                      showProgress = FALSE, data.table = FALSE, fill = TRUE)[[1]],
                    error = function(e) character())
  lines <- as.character(lines)
  if (!length(lines)) {
    cmd <- sprintf("%s | awk -F'\\t' '$9 != \"\" && $3 != \"exon\" && $3 != \"CDS\" {print $9}'", decomp)
    lines <- tryCatch(data.table::fread(cmd = cmd, sep = "\n", header = FALSE, quote = "",
                                        showProgress = FALSE, data.table = FALSE, fill = TRUE)[[1]],
                      error = function(e) character())
    lines <- unique(as.character(lines))
  }
  lines[nzchar(trimws(lines))]
}

parse_gene_attributes <- function(lines, lenient = FALSE, strip_version = TRUE) {
  if (!length(lines)) {
    return(data.frame(gene_id = character(), symbol = character(),
                      description = character(), biotype = character(),
                      stringsAsFactors = FALSE))
  }
  grab <- function(pattern) {
    res <- regmatches(lines, regexec(pattern, lines, perl = TRUE))
    vapply(res, function(x) if (length(x) >= 2L) x[[2L]] else NA_character_,
           character(1))
  }
  parse_kv <- function(key) {
    # GTF: key "value"; GFF3: key=value (optionally gene:value)
    v_gtf <- grab(sprintf('%s "([^"]+)"', key))
    v_gff <- grab(sprintf('(?:^|;)\\s*%s=([^;]+)', key))
    out <- ifelse(!is.na(v_gtf) & nzchar(v_gtf), v_gtf, v_gff)
    out <- ifelse(is.na(out), NA_character_, sub("^gene:", "", trimws(out), ignore.case = TRUE))
    out
  }
  gid <- parse_kv("gene_id")
  if (all(is.na(gid) | !nzchar(gid))) {
    id_v <- parse_kv("ID")
    name_v <- parse_kv("Name")
    gid <- ifelse(!is.na(id_v) & nzchar(id_v), id_v, name_v)
  }
  # GFF3 may only have ID=gene:Name + Name=Name
  id_v <- parse_kv("ID")
  name_v <- parse_kv("Name")
  fill <- is.na(gid) | !nzchar(gid)
  if (any(fill) && any(!is.na(name_v) & nzchar(name_v))) gid[fill] <- name_v[fill]
  fill <- is.na(gid) | !nzchar(gid)
  if (any(fill) && any(!is.na(id_v) & nzchar(id_v))) gid[fill] <- id_v[fill]
  if (lenient && any(is.na(gid) | !nzchar(gid))) {
    # Linum YY5 gene lines carry a bare token in column 9 (e.g. "jg32717")
    miss <- is.na(gid) | !nzchar(gid)
    raw <- trimws(lines[miss])
    raw <- sub("^\"|\"$", "", raw)
    raw <- sub(";.*$", "", raw)
    raw <- trimws(raw)
    raw[nchar(raw) > 200] <- NA_character_
    gid[miss] <- raw
  }
  symbol <- parse_kv("gene_name")
  if (all(is.na(symbol) | !nzchar(symbol))) symbol <- name_v
  desc <- parse_kv("description")
  if (all(is.na(desc) | !nzchar(desc))) {
    desc2 <- parse_kv("Note")
    desc <- ifelse(!is.na(desc2) & nzchar(desc2), desc2, desc)
  }
  biotype <- parse_kv("gene_biotype")
  if (all(is.na(biotype) | !nzchar(biotype))) {
    bt2 <- parse_kv("gene_type")
    if (all(is.na(bt2) | !nzchar(bt2))) bt2 <- parse_kv("biotype")
    biotype <- bt2
  }
  if (strip_version) {
    has_dot <- !is.na(gid) & grepl("\\.[0-9]+$", gid)
    gid[has_dot] <- sub("\\.[0-9]+$", "", gid[has_dot])
  }
  out <- data.frame(gene_id = gid, symbol = symbol, description = desc,
                    biotype = biotype, stringsAsFactors = FALSE)
  out <- out[!is.na(out$gene_id) & nzchar(out$gene_id), , drop = FALSE]
  out <- out[!duplicated(out$gene_id), , drop = FALSE]
  out
}

parse_gtf_gene_attributes <- function(gtf_file, strip_version = TRUE, lenient = FALSE) {
  parse_gene_attributes(extract_gtf_gene_lines(gtf_file), lenient = lenient,
                        strip_version = strip_version)
}

extract_archive_gtf <- function(archive, raw_dir, member = NULL, pattern = NULL) {
  # List archive members (tar.gz/tar/zip) and extract the requested GTF/GFF.
  lower <- tolower(archive)
  members <- character()
  if (grepl("\\.zip$", lower)) {
    members <- tryCatch(utils::unzip(archive, list = TRUE)$Name, error = function(e) character())
  } else {
    cmd <- if (grepl("\\.(tar\\.gz|tgz)$", lower)) sprintf("tar -tzf %s", shQuote(archive)) else sprintf("tar -tf %s", shQuote(archive))
    members <- tryCatch(system(cmd, intern = TRUE), error = function(e) character())
  }
  if (!length(members)) stop("Cannot list archive members: ", archive)
  chosen <- NULL
  if (!is.null(member) && nzchar(as.character(member))) {
    chosen <- members[members == as.character(member)]
    if (!length(chosen)) chosen <- members[grepl(as.character(member), members, fixed = TRUE)]
  }
  if (!length(chosen)) {
    pat <- if (!is.null(pattern) && nzchar(as.character(pattern))) as.character(pattern) else "\\.(gtf|gff3?)(\\.gz)?$"
    cand <- members[grepl(pat, members, ignore.case = TRUE)]
    cand <- cand[!grepl("(chr\\.|_chr\\.|scaffold|\\.cds\\.|\\.protein\\.|\\.transcript\\.|\\.exon\\.|\\.pep\\.)", basename(cand), ignore.case = TRUE)]
    if (!length(cand)) cand <- members[grepl(pat, members, ignore.case = TRUE)]
    if (length(cand)) chosen <- cand[which.min(nchar(basename(cand)))]
  }
  if (is.null(chosen) || !length(chosen)) stop("No GTF/GFF member found in archive ", archive)
  chosen <- chosen[1]
  if (grepl("\\.zip$", lower)) {
    exdir <- file.path(raw_dir, paste0("extracted_", tools::md5sum(archive), "_", gsub("[^A-Za-z0-9]+", "_", dirname(chosen))))
    dir.create(exdir, recursive = TRUE, showWarnings = FALSE)
    utils::unzip(archive, files = chosen, exdir = exdir, overwrite = TRUE)
    out <- file.path(exdir, chosen)
  } else {
    exdir <- file.path(raw_dir, paste0("extracted_", as.character(tools::md5sum(archive))[1]))
    dir.create(exdir, recursive = TRUE, showWarnings = FALSE)
    out <- file.path(exdir, chosen)
    if (!file.exists(out) || file.info(out)$size < 1000) {
      system(sprintf("tar -xzf %s -C %s %s", shQuote(archive), shQuote(exdir), shQuote(chosen)), intern = TRUE)
    }
    if (!file.exists(out)) {
      # try tar without -z for uncompressed
      system(sprintf("tar -xf %s -C %s %s", shQuote(archive), shQuote(exdir), shQuote(chosen)), intern = TRUE)
    }
  }
  if (!file.exists(out)) stop("Failed to extract ", chosen, " from ", archive)
  out
}

fetch_organism_gtf <- function(root, org, raw_dir) {
  ens <- org$ensembl
  if (is.null(ens)) return(NULL)
  release <- ann_pin_release(org, "ensembl")
  record_gtf <- function(path, url, role, api = NULL, release_val = release,
                         release_source = NULL) {
    ann_prov_add("annotation", ann_source_record(
      path = path, url = url,
      release = release_val,
      release_source = if (!is.null(release_val) && is.null(release_source)) "pinned" else release_source,
      source_api = ann_or(api, "Ensembl FTP/HTTP"),
      role = role
    ))
  }
  local_gtf <- ens$local_path
  if (!is.null(local_gtf) && nzchar(as.character(local_gtf))) {
    lp <- as.character(local_gtf)
    if (!grepl("^(/|[A-Za-z]:)", lp)) lp <- file.path(root, lp)
    if (!file.exists(lp)) stop("GTF local_path not found: ", lp)
    lp <- normalizePath(lp, winslash = "/", mustWork = TRUE)
    expected <- ann_pin_sha256(
      org, keys = c("ensembl", "gtf"), urls = c(lp, basename(lp)),
      explicit = ens$sha256, label = "ensembl GTF"
    )
    if (!is.null(release)) ann_verify_release(basename(lp), release, "Ensembl")
    ann_verify_sha256(lp, expected, label = paste0("local GTF ", lp))
    record_gtf(lp, NULL, role = "local_gtf", api = "local file",
               release_source = if (!is.null(release)) "pinned" else NULL)
    return(lp)
  }
  source <- tolower(as.character(if (is.null(ens$source)) "none" else ens$source))
  if (identical(source, "none") || !nzchar(source)) return(NULL)
  if (identical(source, "custom")) {
    configured_url <- ann_scalar_chr(ens$url)
    pinned <- ann_pin_url(org, "ensembl", configured = if (is.null(configured_url)) character() else configured_url)
    url <- ann_scalar_chr(pinned)
    if (is.null(url)) {
      ann_pin_abort("Custom Ensembl source requires ensembl.url (or an explicit pins.urls.ensembl pin)")
    }
    fname <- if (!is.null(ens$filename) && nzchar(as.character(ens$filename))) as.character(ens$filename) else sanitize_filename(url)
    if (!is.null(release)) {
      ann_verify_release(paste0(url, " ", fname), release, "Ensembl")
    }
    expected <- ann_pin_sha256(
      org, keys = c("ensembl", "gtf"),
      urls = unique(c(url, fname, basename(fname))),
      explicit = ens$sha256, label = "ensembl GTF"
    )
    dest <- file.path(raw_dir, fname)
    if (isTRUE(ens$archive_gtf)) {
      dest <- download_cached(url, dest, min_bytes = 1000, timeout = 7200L,
                              referer = ens$referer, accept = ens$accept,
                              expected_sha256 = expected,
                              label = paste0("Ensembl/custom archive ", fname))
      record_gtf(dest, url, role = "custom_gtf_archive", api = "custom URL")
      return(extract_archive_gtf(dest, raw_dir, member = ens$archive_member,
                                 pattern = ens$archive_pattern))
    }
    dest <- download_cached(url, dest, min_bytes = 1000, timeout = 7200L,
                            referer = ens$referer, accept = ens$accept,
                            expected_sha256 = expected,
                            label = paste0("Ensembl/custom GTF ", fname))
    record_gtf(dest, url, role = "custom_gtf", api = "custom URL")
    return(dest)
  }
  base <- switch(source,
                 ensembl = "https://ftp.ensembl.org/pub/current/gtf",
                 plants = "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/gtf",
                 fungi = "https://ftp.ensemblgenomes.ebi.ac.uk/pub/fungi/current/gtf",
                 stop("Unknown ensembl.source: ", source))
  api_name <- switch(source,
                     ensembl = "Ensembl FTP release directory",
                     plants = "Ensembl Genomes Plants FTP release directory",
                     fungi = "Ensembl Genomes Fungi FTP release directory")
  if (!is.null(release)) {
    base <- sub("/current$", paste0("/release-", release), base)
  }
  pinned_url <- ann_scalar_chr(ann_pin_url(org, "ensembl", configured = character()))
  if (!is.null(pinned_url)) {
    fname <- sanitize_filename(pinned_url, "ensembl.gtf.gz")
    if (!is.null(release)) ann_verify_release(paste0(pinned_url, " ", fname), release, "Ensembl")
    expected <- ann_pin_sha256(
      org, keys = c("ensembl", "gtf"), urls = unique(c(pinned_url, fname, basename(fname))),
      explicit = ens$sha256, label = "ensembl GTF"
    )
    dest <- file.path(raw_dir, fname)
    download_cached(pinned_url, dest, min_bytes = 50000, timeout = 3600L,
                    expected_sha256 = expected,
                    label = paste0("Ensembl GTF ", fname))
    record_gtf(dest, pinned_url, role = "ensembl_gtf", api = api_name,
               release_source = if (!is.null(release)) "pinned" else "url_pin")
    return(dest)
  }
  sp_dir <- as.character(ens$dir)
  if (is.null(sp_dir) || !nzchar(sp_dir)) {
    sp_dir <- as.character(org$code)
  }
  base_url <- sprintf("%s/%s/", base, sp_dir)
  listing <- fetch_text_retry(base_url, retries = 4L, timeout = 90L)
  if (is.null(listing)) {
    # Maybe the directory uses a different species dir; try code.
    base_url <- sprintf("%s/%s/", base, org$code)
    listing <- fetch_text_retry(base_url, retries = 4L, timeout = 90L)
  }
  if (is.null(listing)) {
    if (!is.null(release)) {
      ann_pin_abort(sprintf("Pinned Ensembl release %s is not available: cannot list %s",
                            release, base_url))
    }
    stop("Cannot list Ensembl GTF directory: ", base_url)
  }
  files <- unlist(regmatches(listing, gregexpr('href="[^"]+\\.gtf\\.gz"', listing)))
  files <- unique(sub('^href="', "", sub('"$', "", files)))
  files <- files[!grepl("(chr_patch|abinitio|chromosome|\\.chr\\.|_chr\\.)", files)]
  if (!length(files)) stop("No GTF files found at ", base_url)
  if (!is.null(release)) {
    rel_re <- sprintf("\\.%s\\.gtf\\.gz$", release)
    cand <- files[grepl(rel_re, files)]
    if (!length(cand)) {
      ann_pin_abort(sprintf(
        "Ensembl release pin mismatch at %s: no GTF file for release %s (found: %s)",
        base_url, release, paste(utils::head(files, 5), collapse = ", ")
      ))
    }
    gtf_file <- cand[which.min(nchar(cand))]
    release_val <- release
    release_src <- "pinned"
  } else {
    gtf_file <- files[which.min(nchar(files))]
    observed <- sub("^.*\\.([0-9]+)\\.gtf\\.gz$", "\\1", gtf_file)
    release_val <- if (identical(observed, gtf_file)) NULL else observed
    release_src <- if (!is.null(release_val)) "observed_from_filename" else "not_available"
  }
  source_url <- paste0(base_url, gtf_file)
  expected <- ann_pin_sha256(
    org, keys = c("ensembl", "gtf"), urls = unique(c(source_url, gtf_file)),
    explicit = ens$sha256, label = "ensembl GTF"
  )
  # Reuse a previously cached Ensembl GTF from the legacy layout if present.
  legacy_cached <- file.path(root, "resources", "annotation_cache", sp_dir, gtf_file)
  if (file.exists(legacy_cached) && file.info(legacy_cached)$size > 50000) {
    ann_verify_sha256(legacy_cached, expected, label = paste0("cached Ensembl GTF ", gtf_file))
    dest <- file.path(raw_dir, gtf_file)
    if (!file.exists(dest)) link_or_copy_file(legacy_cached, dest)
    ann_ensure_download_meta(dest, source_url)
    record_gtf(dest, source_url, role = "ensembl_gtf", api = api_name,
               release_val = release_val, release_source = release_src)
    return(dest)
  }
  dest <- file.path(raw_dir, gtf_file)
  download_cached(source_url, dest, min_bytes = 50000, timeout = 3600L,
                  expected_sha256 = expected,
                  label = paste0("Ensembl GTF ", gtf_file))
  record_gtf(dest, source_url, role = "ensembl_gtf", api = api_name,
             release_val = release_val, release_source = release_src)
  dest
}

# ---------------------------------------------------------------------------
# Identifier normalisation and lookup (gene_id / symbol / entrez / synonyms)
# ---------------------------------------------------------------------------
normalize_id_key <- function(x) {
  s <- toupper(gsub("[^A-Za-z0-9]", "", as.character(x)))
  s <- sub("^AFUA([0-9])", "AFU\\1", s)
  s <- gsub("G0+([0-9])", "G\\1", s)
  s
}

build_id_lookup <- function(ann) {
  keys <- character()
  vals <- character()
  add <- function(key_vec, gene_vec) {
    ok <- !is.na(key_vec) & nzchar(as.character(key_vec)) &
      !is.na(gene_vec) & nzchar(as.character(gene_vec))
    if (!any(ok)) return(invisible(NULL))
    kv <- as.character(key_vec)[ok]
    gv <- as.character(gene_vec)[ok]
    for (kf in list(function(z) trimws(z), function(z) toupper(trimws(z)), normalize_id_key)) {
      kk <- kf(kv)
      good <- !is.na(kk) & nzchar(kk)
      if (any(good)) {
        keys <<- c(keys, kk[good])
        vals <<- c(vals, gv[good])
      }
    }
    invisible(NULL)
  }
  add(ann$gene_id, ann$gene_id)
  if ("symbol" %in% names(ann)) add(ann$symbol, ann$gene_id)
  if ("entrez" %in% names(ann)) add(ann$entrez, ann$gene_id)
  add(ann$gene_id, ann$gene_id)
  # Collapse duplicates (first wins) for faster matching.
  keep <- !duplicated(keys)
  keys <- keys[keep]
  vals <- vals[keep]
  list(keys = keys, vals = vals)
}

lookup_ids <- function(lookup, candidates) {
  candidates <- as.character(candidates)
  n <- length(candidates)
  if (!n) return(character())
  res <- rep(NA_character_, n)
  base <- trimws(candidates)
  for (kf in list(function(z) z, function(z) toupper(z), normalize_id_key)) {
    kk <- kf(base)
    idx <- match(kk, lookup$keys)
    hit <- is.na(res) & !is.na(idx)
    if (any(hit)) res[hit] <- lookup$vals[idx[hit]]
    if (!any(is.na(res))) break
  }
  res
}

# ---------------------------------------------------------------------------
# OrgDb helpers
# ---------------------------------------------------------------------------
orgdb_get <- function(pkg) {
  if (is.null(pkg) || !nzchar(pkg)) return(NULL)
  if (!requireNamespace(pkg, quietly = TRUE)) return(NULL)
  getExportedValue(pkg, pkg)
}

ann_orgdb_source_record <- function(pkg, role = "orgdb", api = "Bioconductor OrgDb") {
  if (is.null(pkg) || is.na(pkg) || !nzchar(as.character(pkg))) return(NULL)
  pkg <- as.character(pkg)
  installed <- requireNamespace(pkg, quietly = TRUE)
  ver <- if (installed) tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_) else NA_character_
  built <- tryCatch(as.character(utils::packageDescription(pkg, fields = "Built")),
                    error = function(e) NA_character_)
  date <- tryCatch(as.character(utils::packageDescription(pkg, fields = "Date")),
                   error = function(e) NA_character_)
  fetched <- if (!is.na(built) && nzchar(built)) built else if (!is.na(date) && nzchar(date)) date else NULL
  desc_path <- tryCatch(system.file("DESCRIPTION", package = pkg), error = function(e) "")
  sha <- if (nzchar(desc_path) && file.exists(desc_path)) ann_sha256_file(desc_path) else NULL
  ann_source_record(
    path = NULL,
    url = paste0("Bioconductor package ", pkg),
    release = if (installed && !is.na(ver)) ver else NULL,
    release_source = if (installed && !is.na(ver)) "package_version" else NULL,
    source_api = api,
    tool_version = ann_tool_version_full(extra = sprintf("%s %s", pkg, ann_or(ver, "not installed"))),
    role = role,
    sha256 = sha,
    extra = list(package = pkg, built = fetched)
  )
}

orgdb_annotation_fill <- function(org, ann) {
  od <- org$orgdb
  if (is.null(od) || is.null(od$package)) return(ann)
  pkg <- as.character(od$package)
  obj <- orgdb_get(pkg)
  if (is.null(obj)) {
    warning(sprintf("OrgDb package %s is not installed; annotation relies on GTF/GAF only", pkg))
    return(ann)
  }
  ann_prov_add("annotation", ann_orgdb_source_record(pkg, role = "orgdb_annotation",
                                                     api = "Bioconductor OrgDb annotation"))
  keytype <- as.character(if (is.null(od$keytype)) "ENSEMBL" else od$keytype)
  kt <- tryCatch(AnnotationDbi::keytypes(obj), error = function(e) character())
  if (!(keytype %in% kt)) {
    warning(sprintf("Keytype %s is not available in %s", keytype, pkg))
    return(ann)
  }
  all_keys <- tryCatch(AnnotationDbi::keys(obj, keytype = keytype), error = function(e) character())
  wanted <- intersect(unique(ann$gene_id), all_keys)
  if (!length(wanted)) {
    warning(sprintf("No GTF gene IDs matched %s keytype %s", pkg, keytype))
    return(ann)
  }
  cols <- c("SYMBOL", "ENTREZID", "GENENAME")
  col_avail <- tryCatch(AnnotationDbi::columns(obj), error = function(e) character())
  if ("GENETYPE" %in% col_avail) cols <- c(cols, "GENETYPE")
  cols <- intersect(cols, col_avail)
  tab <- tryCatch(
    suppressMessages(suppressWarnings(
      AnnotationDbi::select(obj, keys = wanted, keytype = keytype, columns = cols)
    )),
    error = function(e) { warning("OrgDb select failed: ", conditionMessage(e)); NULL })
  if (is.null(tab) || !nrow(tab)) return(ann)
  names(tab)[names(tab) == keytype] <- "gene_id"
  tab <- tab[!duplicated(tab$gene_id), , drop = FALSE]
  idx <- match(ann$gene_id, tab$gene_id)
  if ("SYMBOL" %in% names(tab)) {
    empty <- is.na(ann$symbol) | !nzchar(ann$symbol)
    ann$symbol[empty] <- as.character(tab$SYMBOL[idx])[empty]
  }
  if ("ENTREZID" %in% names(tab)) ann$entrez <- as.character(tab$ENTREZID[idx])
  if ("GENENAME" %in% names(tab)) {
    empty <- is.na(ann$description) | !nzchar(ann$description)
    ann$description[empty] <- as.character(tab$GENENAME[idx])[empty]
  }
  if ("GENETYPE" %in% names(tab)) {
    empty <- is.na(ann$biotype) | !nzchar(ann$biotype)
    ann$biotype[empty] <- as.character(tab$GENETYPE[idx])[empty]
  }
  ann
}

read_external_annotation_tsv <- function(root, org) {
  ap_raw <- org$annotation_tsv
  if (is.null(ap_raw) || !length(ap_raw)) return(NULL)
  entry_sha <- NULL
  entry_release <- NULL
  if (is.list(ap_raw)) {
    entry_sha <- ap_raw$sha256
    entry_release <- ap_raw$release
    ap <- ann_scalar_chr(ann_or(ap_raw$url, ap_raw$path))
  } else {
    ap <- ann_scalar_chr(ap_raw)
  }
  if (is.null(ap)) return(NULL)
  if (!grepl("^(/|[A-Za-z]:|https?://)", ap)) ap <- file.path(root, ap)
  configured <- ap
  pinned <- ann_pin_url(org, "annotation_tsv", configured = configured)
  if (length(pinned)) ap <- pinned[[1]]
  is_remote <- grepl("^https?://", ap)
  release <- ann_pin_release(org, "annotation_tsv", explicit = entry_release,
                             numeric_only = FALSE)
  expected <- ann_pin_sha256(
    org,
    keys = c("annotation_tsv", "annotation_tsv_sha256"),
    urls = unique(c(ap, basename(ap))),
    explicit = ann_or(entry_sha, org$annotation_tsv_sha256),
    label = "annotation_tsv"
  )
  path <- ap
  if (is_remote) {
    dest <- file.path(raw_cache_dir(root), sanitize_filename(ap, "annotation_table.tsv"))
    path <- tryCatch(
      download_cached(ap, dest, min_bytes = 20, timeout = 600L,
                      expected_sha256 = expected,
                      label = paste0("annotation_tsv ", ap)),
      error = function(e) {
        if (is_annotation_pin_error(e)) stop(e)
        warning("annotation_tsv download failed: ", conditionMessage(e)); NULL
      }
    )
    if (is.null(path)) return(NULL)
  }
  if (!file.exists(path)) {
    warning("annotation_tsv not found: ", path)
    return(NULL)
  }
  if (!is_remote) ann_verify_sha256(path, expected, label = paste0("annotation_tsv ", path))
  ann_prov_add("annotation", ann_source_record(
    path = path,
    url = if (is_remote) ap else NULL,
    release = release,
    release_source = if (!is.null(release)) "pinned" else NULL,
    source_api = if (is_remote) "HTTP annotation table" else "local annotation table",
    role = "annotation_tsv"
  ))
  dt <- tryCatch(data.table::fread(path, sep = "\t", header = TRUE, fill = TRUE,
                                   colClasses = "character", data.table = FALSE,
                                   showProgress = FALSE, check.names = FALSE),
                 error = function(e) NULL)
  if (is.null(dt) || !nrow(dt)) return(NULL)
  nms <- tolower(names(dt))
  clean_vals <- function(v) {
    v <- trimws(as.character(v))
    v[v %in% c("", "NA", "gene_name", "NA_character_")] <- NA_character_
    v
  }
  if (all(c("gene_id", "description") %in% nms)) {
    pick <- function(cands, default = NA_character_) {
      hit <- names(dt)[tolower(names(dt)) %in% cands]
      if (length(hit)) as.character(dt[[hit[1]]]) else default
    }
    gene <- pick(c("gene_id"))
    sym <- pick(c("symbol", "external_gene_name"))
    desc <- pick(c("description"))
    bio <- pick(c("biotype", "gene_biotype"))
    entrez <- pick(c("entrez", "entrezgene_id", "entrezid"))
  } else {
    if (ncol(dt) < 2) return(NULL)
    gene <- as.character(dt[[1]])
    sym <- as.character(dt[[2]])
    desc <- NA_character_
    bio <- NA_character_
    entrez <- NA_character_
    if (ncol(dt) >= 3) {
      c3 <- trimws(as.character(dt[[3]]))
      c4 <- if (ncol(dt) >= 4) as.character(dt[[4]]) else rep(NA_character_, nrow(dt))
      nonempty3 <- c3[!is.na(c3) & nzchar(c3)]
      quirky <- length(nonempty3) > 0 && all(nonempty3 == "gene_name")
      if (quirky) {
        # e.g. Atlant.annotation.biomaRt.table.tsv: gene_id, symbol, "gene_name", description, ...
        desc <- c4
      } else {
        desc <- c3
        if (ncol(dt) >= 4) bio <- c4
        if (ncol(dt) >= 5) entrez <- as.character(dt[[5]])
      }
    }
  }
  out <- data.frame(gene_id = clean_vals(gene), symbol = clean_vals(sym),
                    description = clean_vals(desc), biotype = clean_vals(bio),
                    entrez = clean_vals(entrez), stringsAsFactors = FALSE)
  out <- out[!is.na(out$gene_id) & nzchar(out$gene_id), , drop = FALSE]
  out <- out[!duplicated(out$gene_id), , drop = FALSE]
  out
}

build_generic_annotation <- function(root, org, raw_dir, cache_dir, force = FALSE) {
  out_file <- file.path(cache_dir, "annotation.tsv")
  if (!force && file.exists(out_file) && file.info(out_file)$size > 100) {
    if (!length(ann_prov_records("annotation"))) {
      ann_prov_load_previous(file.path(cache_dir, "annotation.manifest.json"), "annotation")
    }
    if (!length(ann_prov_records("annotation"))) {
      ann_prov_add("annotation", ann_source_record(
        path = out_file,
        source_api = "cached annotation table (external sources not re-resolved)",
        role = "cached_annotation_table",
        status = "cached"
      ))
    }
    return(as.data.frame(data.table::fread(out_file, sep = "\t", data.table = FALSE,
                                           check.names = FALSE, showProgress = FALSE)))
  }
  gtf <- fetch_organism_gtf(root, org, raw_dir)
  ann <- NULL
  if (!is.null(gtf)) {
    annotation_log(sprintf("Parsing GTF/GFF %s ...", basename(gtf)))
    strip_version <- if (!is.null(org$ensembl$strip_version)) isTRUE(org$ensembl$strip_version) else TRUE
    lenient <- if (!is.null(org$ensembl$lenient_gtf)) isTRUE(org$ensembl$lenient_gtf) else FALSE
    ann <- parse_gtf_gene_attributes(gtf, strip_version = strip_version, lenient = lenient)
  }
  # Optional external annotation table (custom species / unpublished genomes):
  # legacy biomaRt layout (ensembl_gene_id, external_gene_name, description,
  # gene_biotype, entrezgene_id) or modern (gene_id, symbol, description,
  # biotype, entrez).  Values fill missing columns; extra genes are appended.
  ext_tab <- read_external_annotation_tsv(root, org)
  if (!is.null(ext_tab) && nrow(ext_tab)) {
    if (is.null(ann) || !nrow(ann)) {
      ann <- ext_tab
    } else {
      for (cn in c("symbol", "description", "biotype", "entrez")) {
        if (!(cn %in% names(ann))) ann[[cn]] <- NA_character_
        ann[[cn]] <- as.character(ann[[cn]])
      }
      idx <- match(ann$gene_id, ext_tab$gene_id)
      for (cn in c("symbol", "description", "biotype", "entrez")) {
        target <- ann[[cn]]
        source <- as.character(ext_tab[[cn]])
        empty <- is.na(target) | !nzchar(target)
        hit <- empty & !is.na(idx) & !is.na(source[idx]) & nzchar(source[idx])
        target[hit] <- source[idx][hit]
        ann[[cn]] <- target
      }
      extra <- ext_tab[!(ext_tab$gene_id %in% ann$gene_id), , drop = FALSE]
      if (nrow(extra)) {
        for (cn in setdiff(names(ann), names(extra))) extra[[cn]] <- NA_character_
        ann <- rbind(ann, extra[, names(ann), drop = FALSE])
      }
    }
    annotation_log(sprintf("External annotation table %s: %d genes", basename(as.character(org$annotation_tsv)), nrow(ext_tab)))
  }
  od <- org$orgdb
  if (is.null(ann) || !nrow(ann)) {
    if (is.null(od) || is.null(od$package) || !requireNamespace(od$package, quietly = TRUE)) {
      stop(sprintf("No annotation source available for organism '%s': no GTF/local_path, no annotation_tsv and no installed OrgDb", org$code))
    }
    obj <- orgdb_get(od$package)
    ann_prov_add("annotation", ann_orgdb_source_record(od$package, role = "orgdb_annotation",
                                                       api = "Bioconductor OrgDb annotation"))
    keytype <- as.character(if (is.null(od$keytype)) "ENSEMBL" else od$keytype)
    ks <- AnnotationDbi::keys(obj, keytype = keytype)
    tab <- suppressMessages(suppressWarnings(
      AnnotationDbi::select(obj, keys = ks, keytype = keytype,
                            columns = intersect(c("SYMBOL", "ENTREZID", "GENENAME"), AnnotationDbi::columns(obj)))))
    names(tab)[names(tab) == keytype] <- "gene_id"
    tab <- tab[!duplicated(tab$gene_id), , drop = FALSE]
    ann <- data.frame(gene_id = tab$gene_id,
                      symbol = if ("SYMBOL" %in% names(tab)) tab$SYMBOL else NA_character_,
                      description = if ("GENENAME" %in% names(tab)) tab$GENENAME else NA_character_,
                      biotype = NA_character_, stringsAsFactors = FALSE)
    if ("ENTREZID" %in% names(tab)) ann$entrez <- as.character(tab$ENTREZID) else ann$entrez <- NA_character_
  }
  ann$entrez <- if ("entrez" %in% names(ann)) as.character(ann$entrez) else NA_character_
  if (nrow(ann)) ann <- fill_functional_annotation(ann, org, raw_dir)
  ann <- orgdb_annotation_fill(org, ann)
  # Legacy RefSeq descriptions (human/mouse/chimp etc.)
  refseq_file <- file.path(root, "legacy", "RTrans_main_scripts",
                           sprintf("%s.Ensembl.Genes.Info.txt", org$code))
  if (file.exists(refseq_file) && nrow(ann)) {
    rs <- tryCatch(
      read.delim(refseq_file, header = FALSE, skip = 1, sep = "\t", quote = "",
                 col.names = c("gene_id", "rs_symbol", "rs_description"),
                 stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL)
    if (!is.null(rs) && nrow(rs)) {
      rs <- rs[!duplicated(rs$gene_id), , drop = FALSE]
      idx <- match(ann$gene_id, rs$gene_id)
      use_rs <- !is.na(idx) & !is.na(rs$rs_description[idx]) & nzchar(rs$rs_description[idx])
      ann$description[use_rs] <- rs$rs_description[idx][use_rs]
      empty_sym <- is.na(ann$symbol) | !nzchar(ann$symbol)
      fill_sym <- empty_sym & !is.na(idx) & !is.na(rs$rs_symbol[idx]) & nzchar(rs$rs_symbol[idx])
      ann$symbol[fill_sym] <- rs$rs_symbol[idx][fill_sym]
      ann_prov_add("annotation", ann_source_record(
        path = refseq_file, source_api = "legacy RefSeq gene info table",
        role = "refseq_legacy"
      ))
    }
  }
  for (cn in c("symbol", "description", "biotype", "entrez")) {
    if (!(cn %in% names(ann))) ann[[cn]] <- NA_character_
    v <- as.character(ann[[cn]])
    v[is.na(v) | !nzchar(v)] <- NA_character_
    ann[[cn]] <- v
  }
  ann <- ann[, c("gene_id", "symbol", "description", "biotype", "entrez"), drop = FALSE]
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(ann, out_file, sep = "\t", na = "NA")
  annotation_log(sprintf("Annotation table for %s saved: %s (%d genes)", org$code, out_file, nrow(ann)))
  ann
}

# ---------------------------------------------------------------------------
# GO term metadata and TERM2GENE set files
# ---------------------------------------------------------------------------
GO_ONTOLOGY_MAP <- c(P = "BP", F = "MF", C = "CC", BP = "BP", MF = "MF", CC = "CC",
                     biological_process = "BP", molecular_function = "MF",
                     cellular_component = "CC", "biological process" = "BP",
                     "molecular function" = "MF", "cellular component" = "CC")

go_term_info <- function(go_ids, fallback_aspect = NULL) {
  ids <- unique(as.character(go_ids))
  n <- length(ids)
  term <- setNames(rep(ids, n), ids)
  ont <- setNames(rep(NA_character_, n), ids)
  if (n && requireNamespace("GO.db", quietly = TRUE) && requireNamespace("AnnotationDbi", quietly = TRUE)) {
    res <- tryCatch(
      suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys = ids, keytype = "GOID",
                                             columns = c("TERM", "ONTOLOGY"))),
      error = function(e) NULL)
    if (!is.null(res) && nrow(res)) {
      res <- res[!duplicated(res$GOID), , drop = FALSE]
      ok <- !is.na(res$TERM) & nzchar(res$TERM)
      term[res$GOID[ok]] <- as.character(res$TERM[ok])
      ok2 <- !is.na(res$ONTOLOGY) & nzchar(res$ONTOLOGY)
      ont[res$GOID[ok2]] <- as.character(res$ONTOLOGY[ok2])
    } else {
      got <- tryCatch(AnnotationDbi::mget(ids, GO.db::GOTERM, ifnotfound = NA), error = function(e) NULL)
      if (!is.null(got)) {
        term <- vapply(got, function(x) if (is.null(x) || identical(x, NA) || is.na(x)) NA_character_ else tryCatch(x@Term, error = function(e) NA_character_), character(1))
        ont <- vapply(got, function(x) if (is.null(x) || identical(x, NA) || is.na(x)) NA_character_ else tryCatch(x@Ontology, error = function(e) NA_character_), character(1))
      }
    }
  }
  if (!is.null(fallback_aspect)) {
    fa <- GO_ONTOLOGY_MAP[as.character(fallback_aspect)]
    fa <- unname(fa)
    need <- is.na(ont[ids])
    ont[ids[need]] <- fa[need]
  }
  list(term = term, ontology = ont)
}

write_sets_tsv <- function(df, path) {
  if (is.null(df) || !nrow(df)) {
    if (file.exists(path)) unlink(path)
    return(list(n_terms = 0L, n_genes = 0L))
  }
  df <- data.table::as.data.table(df)
  df[, `:=`(term_id = as.character(term_id), term_name = as.character(term_name),
            namespace = as.character(namespace), gene_id = as.character(gene_id))]
  df <- unique(df[!is.na(term_id) & nzchar(term_id) & !is.na(gene_id) & nzchar(gene_id)])
  data.table::setcolorder(df, c("term_id", "term_name", "namespace", "gene_id"))
  data.table::setorder(df, term_id, gene_id)
  data.table::fwrite(df, path, sep = "\t", compress = "gzip")
  list(n_terms = length(unique(df$term_id)), n_genes = length(unique(df$gene_id)),
       n_pairs = nrow(df))
}

empty_go_stats <- function(status) {
  one <- list(status = status, n_terms = 0L, n_genes = 0L)
  list(go_bp = one, go_cc = one, go_mf = one, status = status, n_terms = 0L, n_genes = 0L)
}

write_go_collections <- function(go_records, sets_dir, source_label = "go") {
  # go_records: data.frame/list with gene_id, go_id, aspect (optional), term_name (optional)
  if (is.null(go_records)) return(empty_go_stats("skipped (no GO source)"))
  go <- data.table::as.data.table(go_records)
  if (!nrow(go)) return(empty_go_stats("skipped (no GO annotations matched genes)"))
  go[, `:=`(gene_id = as.character(gene_id), term_id = toupper(trimws(as.character(go_id))))]
  go <- go[!is.na(gene_id) & nzchar(gene_id) & !is.na(term_id) & grepl("^GO:", term_id)]
  if (!nrow(go)) return(empty_go_stats("skipped (no GO annotations matched genes)"))
  if (!("aspect" %in% names(go))) go[, aspect := NA_character_]
  if (!("term_name" %in% names(go))) go[, term_name := NA_character_]
  info <- go_term_info(unique(go$term_id), fallback_aspect = go$aspect)
  go[, `:=`(term_name_db = unname(info$term[term_id]),
            namespace = unname(info$ontology[term_id]))]
  need <- is.na(go$namespace) & !is.na(go$aspect)
  if (any(need)) go[need, namespace := unname(GO_ONTOLOGY_MAP[as.character(aspect)])]
  go[is.na(term_name_db) | !nzchar(term_name_db), term_name_db := ifelse(!is.na(term_name) & nzchar(term_name), term_name, term_id)]
  go[is.na(namespace) | !nzchar(namespace), namespace := "GO"]
  go <- unique(go[, .(term_id, term_name = term_name_db, namespace, gene_id)])
  stats <- list()
  total_terms <- 0L
  total_genes <- 0L
  for (ns in c("BP", "CC", "MF")) {
    sub <- go[namespace == ns]
    key <- switch(ns, BP = "go_bp", CC = "go_cc", MF = "go_mf")
    st <- write_sets_tsv(as.data.frame(sub), file.path(sets_dir, paste0(key, ".tsv.gz")))
    stats[[key]] <- list(status = if (st$n_terms > 0) "ok" else "skipped (empty)", n_terms = st$n_terms, n_genes = st$n_genes, source = source_label)
    total_terms <- total_terms + st$n_terms
    total_genes <- max(total_genes, st$n_genes)
  }
  stats$status <- if (total_terms > 0) "ok" else "skipped (no GO annotations matched genes)"
  stats$n_terms <- total_terms
  stats$n_genes <- total_genes
  stats
}

# Parse GAF 2.x (gzip) and map to gene IDs.  Returns data.frame(gene_id, go_id, aspect).
parse_gaf_go <- function(path, lookup, label = basename(path)) {
  magic <- tryCatch(readBin(path, "raw", n = 2), error = function(e) raw())
  is_gz <- length(magic) == 2 && identical(as.integer(magic), c(31L, 139L))
  decomp <- if (is_gz) sprintf("gzip -dc %s", shQuote(path)) else sprintf("cat %s", shQuote(path))
  cmd <- sprintf("%s | grep -v '^!' | cut -f2,3,4,5,9,10,11", decomp)
  gaf <- tryCatch(
    data.table::fread(cmd = cmd, sep = "\t", header = FALSE, quote = "", fill = TRUE,
                      showProgress = FALSE, data.table = FALSE,
                      col.names = c("object_id", "symbol", "qualifier", "go_id",
                                    "aspect", "object_name", "synonyms")),
    error = function(e) { warning("GAF read failed: ", conditionMessage(e)); NULL })
  if (is.null(gaf) || !nrow(gaf)) return(data.frame())
  # Drop NOT qualifiers
  qual <- as.character(gaf$qualifier)
  keep <- !grepl("(^|\\|)NOT(\\||$)", qual, ignore.case = TRUE)
  gaf <- gaf[keep, , drop = FALSE]
  if (!nrow(gaf)) return(data.frame())
  gene <- lookup_ids(lookup, gaf$object_id)
  miss <- is.na(gene)
  if (any(miss)) {
    g2 <- lookup_ids(lookup, gaf$symbol[miss])
    gene[miss] <- g2
  }
  miss <- is.na(gene)
  if (any(miss)) {
    rows <- which(miss)
    syn_split <- strsplit(as.character(gaf$synonyms[rows]), "\\|", fixed = FALSE)
    syn_flat <- trimws(unlist(syn_split, use.names = FALSE))
    if (length(syn_flat)) {
      syn_hit <- lookup_ids(lookup, syn_flat)
      row_id <- rep(rows, lengths(syn_split))
      ok <- !is.na(syn_hit)
      if (any(ok)) {
        rid <- row_id[ok]
        first <- !duplicated(rid)
        gene[rid[first]] <- syn_hit[ok][first]
      }
    }
  }
  aspect <- unname(GO_ONTOLOGY_MAP[as.character(gaf$aspect)])
  out <- data.frame(gene_id = gene, go_id = toupper(trimws(as.character(gaf$go_id))),
                    aspect = aspect, stringsAsFactors = FALSE)
  out <- out[!is.na(out$gene_id) & !is.na(out$go_id) & grepl("^GO:", out$go_id), , drop = FALSE]
  out <- out[!is.na(out$aspect), , drop = FALSE]
  out <- unique(out)
  annotation_log(sprintf("GAF %s: %d annotations mapped to %d genes", label, nrow(out), length(unique(out$gene_id))))
  out
}

parse_go_tsv_linum <- function(path, lookup) {
  dt <- data.table::fread(path, sep = "\t", header = TRUE, data.table = TRUE,
                          showProgress = FALSE, select = c("GO", "gene", "Description", "level"))
  names(dt) <- tolower(names(dt))
  data.table::setnames(dt, c("go", "gene", "description", "level"), c("go_id", "gene_raw", "term_name", "level"),
                       skip_absent = TRUE)
  if (!all(c("go_id", "gene_raw", "level") %in% names(dt))) stop("Unexpected linum_go columns in ", path)
  if (!("term_name" %in% names(dt))) dt[, term_name := NA_character_]
  dt[, `:=`(go_id = toupper(trimws(as.character(go_id))),
            gene_raw = trimws(as.character(gene_raw)),
            term_name = trimws(as.character(term_name)))]
  dt[, aspect := unname(GO_ONTOLOGY_MAP[tolower(trimws(as.character(level)))] )]
  dt <- dt[grepl("^GO:", go_id) & !is.na(aspect)]
  uniq_genes <- unique(dt$gene_raw)
  mapped <- lookup_ids(lookup, uniq_genes)
  map_dt <- data.table::data.table(gene_raw = uniq_genes, gene_id = mapped)
  dt <- merge(dt, map_dt, by = "gene_raw", all.x = TRUE, sort = FALSE)
  dt <- dt[!is.na(gene_id)]
  out <- unique(dt[, .(gene_id, go_id, aspect, term_name)])
  annotation_log(sprintf("GO TSV %s: %d annotations mapped to %d genes", basename(path), nrow(out), length(unique(out$gene_id))))
  as.data.frame(out)
}

orgdb_go_records <- function(org, ann) {
  od <- org$orgdb
  if (is.null(od) || is.null(od$package)) return(NULL)
  obj <- orgdb_get(as.character(od$package))
  if (is.null(obj)) return(NULL)
  keytype <- as.character(if (is.null(od$keytype)) "ENSEMBL" else od$keytype)
  cols <- tryCatch(AnnotationDbi::columns(obj), error = function(e) character())
  go_col <- if ("GOALL" %in% cols) "GOALL" else if ("GO" %in% cols) "GO" else NULL
  if (is.null(go_col)) return(NULL)
  keys_present <- intersect(unique(ann$gene_id), tryCatch(AnnotationDbi::keys(obj, keytype = keytype), error = function(e) character()))
  if (!length(keys_present)) return(NULL)
  tab <- tryCatch(
    suppressMessages(suppressWarnings(
      AnnotationDbi::select(obj, keys = keys_present, keytype = keytype, columns = go_col))),
    error = function(e) { warning("OrgDb GO select failed: ", conditionMessage(e)); NULL })
  if (is.null(tab) || !nrow(tab)) return(NULL)
  names(tab)[names(tab) == keytype] <- "gene_id"
  names(tab)[names(tab) == go_col] <- "go_id"
  tab <- tab[!is.na(tab$go_id) & nzchar(as.character(tab$go_id)), c("gene_id", "go_id"), drop = FALSE]
  tab$gene_id <- as.character(tab$gene_id)
  tab$go_id <- as.character(tab$go_id)
  tab$aspect <- NA_character_
  tab$term_name <- NA_character_
  unique(tab)
}

# ---------------------------------------------------------------------------
# KEGG REST, KO->pathway and PLANT Reactome
# ---------------------------------------------------------------------------
clean_kegg_pathway_name <- function(x) {
  x <- trimws(as.character(x))
  y <- sub(" - [^-]+$", "", x)
  ifelse(nzchar(y), y, x)
}

build_kegg_rest_sets <- function(org, ann, lookup, raw_dir, sets_dir) {
  code <- org$kegg$code
  if (is.null(code) || !nzchar(as.character(code))) {
    return(list(status = "skipped (no KEGG organism code)", n_terms = 0L, n_genes = 0L))
  }
  code <- as.character(code)
  kegg_release <- ann_pin_release(org, "kegg", explicit = org$kegg$release, numeric_only = FALSE)
  link_url <- sprintf("https://rest.kegg.jp/link/pathway/%s", code)
  list_url <- sprintf("https://rest.kegg.jp/list/pathway/%s", code)
  link_sha <- ann_pin_sha256(
    org, keys = c("kegg_link", "kegg_link_pathway"),
    urls = unique(c(link_url, basename(link_url))), label = "KEGG link/pathway"
  )
  list_sha <- ann_pin_sha256(
    org, keys = c("kegg_list", "kegg_list_pathway"),
    urls = unique(c(list_url, basename(list_url))), label = "KEGG list/pathway"
  )
  link_file <- download_cached(link_url, file.path(raw_dir, sprintf("kegg_link_pathway_%s.tsv", code)),
                               min_bytes = 20, timeout = 300L,
                               expected_sha256 = link_sha,
                               label = paste0("KEGG link/pathway/", code))
  ann_prov_add("kegg", ann_source_record(
    path = link_file, url = link_url, release = kegg_release,
    release_source = if (!is.null(kegg_release)) "pinned" else NULL,
    source_api = "KEGG REST API https://rest.kegg.jp", role = "kegg_link_pathway"
  ))
  list_file <- tryCatch(download_cached(list_url, file.path(raw_dir, sprintf("kegg_list_pathway_%s.tsv", code)),
                                        min_bytes = 20, timeout = 300L,
                                        expected_sha256 = list_sha,
                                        label = paste0("KEGG list/pathway/", code)),
                        error = function(e) {
                          if (is_annotation_pin_error(e)) stop(e)
                          NULL
                        })
  if (!is.null(list_file)) {
    ann_prov_add("kegg", ann_source_record(
      path = list_file, url = list_url, release = kegg_release,
      release_source = if (!is.null(kegg_release)) "pinned" else NULL,
      source_api = "KEGG REST API https://rest.kegg.jp", role = "kegg_list_pathway"
    ))
  }
  link <- tryCatch(data.table::fread(link_file, sep = "\t", header = FALSE, quote = "",
                                     showProgress = FALSE, data.table = FALSE, fill = TRUE),
                   error = function(e) NULL)
  if (is.null(link) || !nrow(link) || ncol(link) < 2) {
    return(list(status = "skipped (empty KEGG link table)", n_terms = 0L, n_genes = 0L))
  }
  genes_raw <- sub("^[^:]+:", "", as.character(link[[1]]))
  paths_raw <- sub("^path:", "", as.character(link[[2]]))
  paths_raw <- sub("^[^:]+:", "", paths_raw)
  gids <- lookup_ids(lookup, genes_raw)
  keep <- !is.na(gids) & nzchar(paths_raw)
  if (!any(keep)) {
    return(list(status = sprintf("skipped (0 genes matched KEGG %s IDs)", code), n_terms = 0L, n_genes = 0L))
  }
  path_name <- setNames(paths_raw, paths_raw)
  if (!is.null(list_file)) {
    lt <- tryCatch(data.table::fread(list_file, sep = "\t", header = FALSE, quote = "",
                                     showProgress = FALSE, data.table = FALSE, fill = TRUE),
                   error = function(e) NULL)
    if (!is.null(lt) && nrow(lt) && ncol(lt) >= 2) {
      ids <- sub("^path:", "", as.character(lt[[1]]))
      ids <- sub("^[^:]+:", "", ids)
      nm <- clean_kegg_pathway_name(lt[[2]])
      path_name <- setNames(nm, ids)
    }
  }
  df <- data.frame(
    term_id = paths_raw[keep],
    term_name = ifelse(paths_raw[keep] %in% names(path_name), unname(path_name[paths_raw[keep]]), paths_raw[keep]),
    namespace = "kegg",
    gene_id = gids[keep],
    stringsAsFactors = FALSE
  )
  df <- df[!is.na(df$term_name) | TRUE, , drop = FALSE]
  st <- write_sets_tsv(df, file.path(sets_dir, "kegg.tsv.gz"))
  if (st$n_terms == 0) return(list(status = "skipped (no KEGG terms)", n_terms = 0L, n_genes = 0L))
  list(status = "ok (KEGG REST)", n_terms = st$n_terms, n_genes = st$n_genes,
       source_url = link_url, release = kegg_release,
       n_genes_matched = length(unique(gids[keep])))
}

# KO table parser: supports Linum KOannotation.gene.tsv
# (gene, KO, pathway, description) and optional gene->KO tables.
parse_ko_tsv_sets <- function(org, lookup, raw_dir, sets_dir) {
  entries <- org$ko_tsv
  if (is.null(entries) || !length(entries)) return(NULL)
  if (is.list(entries) && !is.null(entries$url)) entries <- list(entries)
  ko_records <- list()
  kegg_records <- list()
  source_urls <- character()
  for (ent in entries) {
    ent <- if (is.list(ent)) ent else list(url = ent)
    url <- ann_scalar_chr(ent$url)
    if (is.null(url)) next
    fname <- if (!is.null(ent$filename) && nzchar(as.character(ent$filename))) as.character(ent$filename) else sanitize_filename(url, "ko_table.tsv")
    rel <- ann_pin_release(org, "kegg", explicit = ent$release, numeric_only = FALSE)
    expected <- ann_pin_sha256(
      org, keys = c("ko_tsv", "kegg"),
      urls = unique(c(url, basename(url))),
      explicit = ent$sha256, label = paste0("KO TSV ", url)
    )
    path <- download_cached(url, file.path(raw_dir, fname), min_bytes = 20, timeout = 1800L,
                            expected_sha256 = expected, label = paste0("KO TSV ", url))
    ann_prov_add("kegg", ann_source_record(
      path = path, url = url, release = rel,
      release_source = if (!is.null(rel)) "pinned" else NULL,
      source_api = "custom KO/pathway TSV", role = "ko_tsv"
    ))
    source_urls <- c(source_urls, url)
    dt <- tryCatch(data.table::fread(path, sep = "\t", header = TRUE, data.table = TRUE,
                                     showProgress = FALSE), error = function(e) NULL)
    if (is.null(dt) || !nrow(dt)) next
    names(dt) <- tolower(names(dt))
    gene_col <- intersect(c("gene", "gene_id", "query", "protein"), names(dt))[1]
    if (is.na(gene_col)) gene_col <- names(dt)[1]
    genes_raw <- trimws(as.character(dt[[gene_col]]))
    gids <- lookup_ids(lookup, genes_raw)
    if ("ko" %in% names(dt)) {
      ko <- trimws(as.character(dt[["ko"]]))
      ok <- !is.na(gids) & grepl("^K[0-9]+", ko)
      if (any(ok)) ko_records[[length(ko_records) + 1L]] <- data.table::data.table(gene_id = gids[ok], ko = ko[ok])
    }
    if ("pathway" %in% names(dt)) {
      pw <- trimws(as.character(dt[["pathway"]]))
      desc <- if ("description" %in% names(dt)) trimws(as.character(dt[["description"]])) else pw
      pw <- sub("^path:", "", pw)
      ok <- !is.na(gids) & nzchar(pw)
      if (any(ok)) kegg_records[[length(kegg_records) + 1L]] <- data.table::data.table(
        gene_id = gids[ok], term_id = pw[ok],
        term_name = ifelse(nzchar(desc[ok]), desc[ok], pw[ok]))
    }
  }
  if (!length(kegg_records) && length(ko_records)) {
    # Generic KO -> reference pathway mapping through KEGG REST.
    ko_all <- data.table::rbindlist(ko_records, fill = TRUE)
    link_url <- "https://rest.kegg.jp/link/pathway/ko"
    ko_link_sha <- ann_pin_sha256(
      org, keys = c("kegg_link_ko", "kegg_link"),
      urls = unique(c(link_url, basename(link_url))), label = "KEGG link/pathway/ko"
    )
    ko_release <- ann_pin_release(org, "kegg", numeric_only = FALSE)
    link_file <- tryCatch(
      download_cached(link_url, file.path(raw_dir, "kegg_link_pathway_ko.tsv"),
                      min_bytes = 20, timeout = 300L,
                      expected_sha256 = ko_link_sha, label = "KEGG link/pathway/ko"),
      error = function(e) {
        if (is_annotation_pin_error(e)) stop(e)
        NULL
      }
    )
    if (!is.null(link_file)) {
      ann_prov_add("kegg", ann_source_record(
        path = link_file, url = link_url, release = ko_release,
        release_source = if (!is.null(ko_release)) "pinned" else NULL,
        source_api = "KEGG REST API https://rest.kegg.jp", role = "kegg_link_pathway_ko"
      ))
      lk <- tryCatch(data.table::fread(link_file, sep = "\t", header = FALSE, quote = "",
                                       showProgress = FALSE, data.table = FALSE, fill = TRUE),
                     error = function(e) NULL)
      if (!is.null(lk) && nrow(lk) && ncol(lk) >= 2) {
        ko_ids <- sub("^[^:]+:", "", as.character(lk[[1]]))
        pw_ids <- sub("^path:", "", as.character(lk[[2]]))
        pw_ids <- sub("^[^:]+:", "", pw_ids)
        merged <- merge(ko_all, data.table::data.table(ko = ko_ids, term_id = pw_ids), by = "ko", allow.cartesian = TRUE)
        if (nrow(merged)) {
          kegg_records[[1]] <- data.table::data.table(gene_id = merged$gene_id, term_id = merged$term_id,
                                                      term_name = merged$term_id)
        }
      }
    }
  }
  if (!length(kegg_records)) return(NULL)
  kegg_dt <- data.table::rbindlist(kegg_records, fill = TRUE)
  kegg_dt <- unique(kegg_dt[!is.na(gene_id) & nzchar(term_id)])
  nm <- unique(kegg_dt[, .(term_id, term_name)])[!duplicated(term_id)]
  kegg_dt <- merge(kegg_dt[, .(gene_id, term_id)], nm, by = "term_id", all.x = TRUE, sort = FALSE)
  kegg_dt[, namespace := "kegg"]
  st <- write_sets_tsv(as.data.frame(kegg_dt[, .(term_id, term_name, namespace, gene_id)]),
                       file.path(sets_dir, "kegg.tsv.gz"))
  list(status = "ok (KO table)", n_terms = st$n_terms, n_genes = st$n_genes,
       source_url = paste(source_urls, collapse = "; "),
       release = ann_pin_release(org, "kegg", numeric_only = FALSE))
}

build_plant_reactome_sets <- function(org, lookup, raw_dir, sets_dir) {
  pr <- org$plant_reactome
  if (is.null(pr) || is.null(pr$species) || !nzchar(as.character(pr$species))) return(NULL)
  sp <- as.character(pr$species)
  configured_url <- ann_scalar_chr(pr$url)
  pinned <- ann_pin_url(org, "plant_reactome",
                        configured = if (is.null(configured_url)) character() else configured_url)
  url <- ann_scalar_chr(pinned)
  if (is.null(url)) url <- "https://plantreactome.gramene.org/download/current/Ensembl2PlantReactome.txt"
  release <- ann_pin_release(org, "plant_reactome", explicit = pr$release, numeric_only = FALSE)
  expected <- ann_pin_sha256(
    org, keys = c("plant_reactome", "plant_reactome_url"),
    urls = unique(c(url, basename(url))),
    explicit = pr$sha256, label = "Plant Reactome mapping"
  )
  max_sec <- if (!is.null(pr$max_seconds)) as.numeric(pr$max_seconds) else 900
  to <- if (!is.null(pr$timeout)) as.numeric(pr$timeout) else 3600
  rt <- if (!is.null(pr$retries)) as.integer(pr$retries) else 2L
  path <- download_cached(url, file.path(raw_dir, "Ensembl2PlantReactome.txt"),
                          min_bytes = 1000, timeout = to, retries = rt,
                          probe_max_seconds = max_sec,
                          expected_sha256 = expected,
                          label = "Plant Reactome Ensembl2PlantReactome.txt")
  ann_prov_add("plant_reactome", ann_source_record(
    path = path, url = url, release = release,
    release_source = if (!is.null(release)) "pinned" else NULL,
    source_api = "Plant Reactome download", role = "ensembl2plantreactome"
  ))
  dt <- tryCatch(data.table::fread(path, sep = "\t", header = FALSE, quote = "",
                                    showProgress = FALSE, data.table = TRUE, fill = TRUE,
                                    nrows = 5000000L),
                 error = function(e) NULL)
  if (is.null(dt) || nrow(dt) < 3 || ncol(dt) < 6) {
    return(list(status = "skipped (cannot parse Plant Reactome file)", n_terms = 0L, n_genes = 0L))
  }
  data.table::setnames(dt, 1:6, c("gene_raw", "term_id", "url", "term_name", "evidence", "species"))
  dt <- dt[tolower(trimws(as.character(species))) == tolower(sp)]
  if (!nrow(dt)) return(list(status = sprintf("skipped (species '%s' not found in Plant Reactome)", sp), n_terms = 0L, n_genes = 0L))
  genes_raw <- trimws(as.character(dt$gene_raw))
  gids <- lookup_ids(lookup, genes_raw)
  if (anyNA(gids)) {
    stripped <- sub("_[A-Za-z0-9]+$", "", genes_raw)
    miss <- is.na(gids)
    gids[miss] <- lookup_ids(lookup, stripped[miss])
  }
  if (anyNA(gids)) {
    stripped <- sub("\\.[0-9]+$", "", sub("_[A-Za-z0-9]+$", "", genes_raw))
    miss <- is.na(gids)
    gids[miss] <- lookup_ids(lookup, stripped[miss])
  }
  ok <- !is.na(gids) & nzchar(as.character(dt$term_id))
  if (!any(ok)) return(list(status = "skipped (0 genes matched Plant Reactome IDs)", n_terms = 0L, n_genes = 0L))
  df <- data.frame(term_id = trimws(as.character(dt$term_id[ok])),
                   term_name = trimws(as.character(dt$term_name[ok])),
                   namespace = "plant_reactome", gene_id = gids[ok], stringsAsFactors = FALSE)
  df$term_name[!nzchar(df$term_name)] <- df$term_id[!nzchar(df$term_name)]
  st <- write_sets_tsv(df, file.path(sets_dir, "plant_reactome.tsv.gz"))
  list(status = "ok (Plant Reactome)", n_terms = st$n_terms, n_genes = st$n_genes,
       source_url = url, release = release)
}

# ---------------------------------------------------------------------------
# PLAZA GO / MapMan
# ---------------------------------------------------------------------------
fetch_plaza_sources <- function(org, lookup, raw_dir, sets_dir) {
  last_go <- NULL
  last_mapman <- NULL
  pz <- org$plaza
  if (is.null(pz) || is.null(pz$species) || !nzchar(as.character(pz$species))) return(list(go = NULL, mapman = NULL))
  sp <- as.character(pz$species)
  base <- if (!is.null(pz$base_url) && nzchar(as.character(pz$base_url))) sub("/+$", "", as.character(pz$base_url)) else
    "https://ftp.psb.ugent.be/pub/plaza/plaza_public_dicots_05"
  plaza_release <- ann_pin_release(org, "plaza", explicit = pz$release, numeric_only = FALSE)
  gs <- as.character(unlist(org$gene_sets))
  # --- PLAZA GO (only when no faster/species-specific GO source is configured) ---
  no_other_go <- is.null(org$go_quickgo_taxid) && is.null(org$go_gaf) && is.null(org$go_tsv) &&
    !identical(tolower(as.character(org$functional_source$type)), "amaranth_gdb_v3")
  if (no_other_go || isTRUE(pz$use_go)) {
    url <- sprintf("%s/GO/go.%s.csv.gz", base, sp)
    go_sha <- ann_pin_sha256(
      org, keys = c("plaza_go", "plaza"),
      urls = unique(c(url, basename(url))),
      explicit = pz$go_sha256, label = "PLAZA GO"
    )
    ok <- tryCatch({
      path <- download_cached(url, file.path(raw_dir, sprintf("plaza_go_%s.csv.gz", sp)),
                              min_bytes = 100, timeout = 600L,
                              expected_sha256 = go_sha, label = "PLAZA GO")
      ann_prov_add("go", ann_source_record(
        path = path, url = url, release = plaza_release,
        release_source = if (!is.null(plaza_release)) "pinned" else NULL,
        source_api = "PLAZA FTP (GO)", role = "plaza_go"
      ))
      cmd <- sprintf("gzip -dc %s | grep -v '^#' | cut -f1,3,8", shQuote(path))
      dt <- data.table::fread(cmd = cmd, sep = "\t", header = FALSE, quote = "", fill = TRUE,
                              showProgress = FALSE, data.table = FALSE,
                              col.names = c("gene_raw", "go_id", "term_name"))
      TRUE
    }, error = function(e) {
      if (is_annotation_pin_error(e)) stop(e)
      warning("PLAZA GO failed: ", conditionMessage(e)); FALSE
    })
    if (ok && nrow(dt)) {
      ugenes <- unique(as.character(dt$gene_raw))
      mapped <- lookup_ids(lookup, ugenes)
      map_dt <- data.table::data.table(gene_raw = ugenes, gene_id = mapped)
      dt <- merge(data.table::as.data.table(dt), map_dt, by = "gene_raw", all.x = TRUE, sort = FALSE)
      dt <- dt[!is.na(gene_id)]
      if (nrow(dt)) {
        last_go <- as.data.frame(unique(dt[, .(gene_id, go_id = toupper(trimws(as.character(go_id))),
                                              aspect = NA_character_,
                                              term_name = trimws(as.character(term_name)))]))
        annotation_log(sprintf("PLAZA GO %s: %d annotations mapped to %d genes", sp, nrow(last_go), length(unique(last_go$gene_id))))
      }
    }
  }
  # --- PLAZA MapMan ---
  if ("mapman" %in% gs) {
    url <- sprintf("%s/MapMan/mapman.%s.csv.gz", base, sp)
    mm_sha <- ann_pin_sha256(
      org, keys = c("plaza_mapman", "mapman"),
      urls = unique(c(url, basename(url))),
      explicit = pz$mapman_sha256, label = "PLAZA MapMan"
    )
    ok <- tryCatch({
      path <- download_cached(url, file.path(raw_dir, sprintf("plaza_mapman_%s.csv.gz", sp)),
                              min_bytes = 100, timeout = 300L,
                              expected_sha256 = mm_sha, label = "PLAZA MapMan")
      ann_prov_add("mapman", ann_source_record(
        path = path, url = url, release = plaza_release,
        release_source = if (!is.null(plaza_release)) "pinned" else NULL,
        source_api = "PLAZA FTP (MapMan)", role = "plaza_mapman"
      ))
      cmd <- sprintf("gzip -dc %s | grep -v '^#'", shQuote(path))
      raw <- data.table::fread(cmd = cmd, sep = "\t", header = FALSE, quote = "", fill = TRUE,
                               showProgress = FALSE, data.table = FALSE, colClasses = "character")
      if (nrow(raw) && any(grepl("gene_id", as.character(unlist(raw[1, ]))))) raw <- raw[-1, , drop = FALSE]
      if (ncol(raw) < 5) stop("unexpected MapMan column count")
      raw <- raw[, 1:5]
      names(raw) <- c("id", "sp", "gene_raw", "mapman_id", "mapman_description")
      TRUE
    }, error = function(e) {
      if (is_annotation_pin_error(e)) stop(e)
      warning("PLAZA MapMan failed: ", conditionMessage(e)); FALSE
    })
    if (ok && exists("raw") && nrow(raw)) {
      ugenes <- unique(trimws(raw$gene_raw))
      mapped <- lookup_ids(lookup, ugenes)
      map_dt <- data.table::data.table(gene_raw = ugenes, gene_id = mapped)
      rdt <- merge(data.table::as.data.table(raw), map_dt, by = "gene_raw", all.x = TRUE, sort = FALSE)
      rdt <- rdt[!is.na(gene_id) & nzchar(trimws(mapman_id))]
      if (nrow(rdt)) {
        map_terms <- rdt[, .(term_id = paste0("MapMan:", trimws(mapman_id)),
                             term_name = ifelse(nzchar(trimws(mapman_description)),
                                                trimws(mapman_description), trimws(mapman_id)))]
        last_mapman <- data.frame(term_id = map_terms$term_id, term_name = map_terms$term_name,
                                  namespace = "mapman", gene_id = rdt$gene_id, stringsAsFactors = FALSE)
        last_mapman <- unique(last_mapman)
        annotation_log(sprintf("PLAZA MapMan %s: %d pairs mapped to %d genes", sp, nrow(last_mapman), length(unique(last_mapman$gene_id))))
      }
    }
  }
  list(go = last_go, mapman = last_mapman)
}

# ---------------------------------------------------------------------------
# WikiPathways GMT -> TERM2GENE
# ---------------------------------------------------------------------------
build_wikipathways_sets <- function(org, lookup, gmt_path, sets_dir) {
  if (!("wikipathways" %in% as.character(unlist(org$gene_sets)))) return(NULL)
  if (is.null(gmt_path) || !nzchar(gmt_path) || !file.exists(gmt_path)) {
    return(list(status = "skipped (WikiPathways GMT not available)", n_terms = 0L, n_genes = 0L))
  }
  wp_meta <- NULL
  wp_meta_file <- paste0(gmt_path, ".meta.json")
  if (file.exists(wp_meta_file)) {
    wp_meta <- tryCatch(jsonlite::fromJSON(wp_meta_file, simplifyVector = FALSE),
                        error = function(e) NULL)
  }
  wp_sha_expected <- ann_pin_sha256(
    org, keys = c("wikipathways", "wikipathways_gmt"),
    urls = unique(c(gmt_path, basename(gmt_path))),
    label = "WikiPathways GMT"
  )
  ann_verify_sha256(gmt_path, wp_sha_expected, label = "WikiPathways GMT")
  wp_release_pin <- ann_pin_release(org, "wikipathways", numeric_only = FALSE)
  wp_release_obs <- if (!is.null(wp_meta)) ann_scalar_chr(ann_or(wp_meta$release_date, wp_meta$release)) else NULL
  if (is.null(wp_release_obs)) {
    m <- regmatches(basename(gmt_path), regexpr("[0-9]{8}", basename(gmt_path)))
    if (length(m) && nzchar(m)) wp_release_obs <- m[[1]]
  }
  if (!is.null(wp_release_pin)) {
    if (is.null(wp_release_obs) || !identical(as.character(wp_release_pin), as.character(wp_release_obs))) {
      ann_pin_abort(sprintf(
        "WikiPathways release mismatch: pinned %s, observed %s (%s)",
        wp_release_pin, ann_or(wp_release_obs, "unknown"), gmt_path
      ))
    }
  }
  ann_prov_add("wikipathways", ann_source_record(
    path = gmt_path,
    url = if (!is.null(wp_meta)) ann_scalar_chr(ann_or(wp_meta$source_url, wp_meta$listing_url)) else NULL,
    release = ann_or(wp_release_pin, wp_release_obs),
    release_source = if (!is.null(wp_release_pin)) "pinned" else if (!is.null(wp_release_obs)) "observed_metadata" else NULL,
    source_api = "WikiPathways current GMT (fetch_wikipathways.py)",
    tool_version = ann_tool_version_full(extra = "fetch_wikipathways.py"),
    role = "wikipathways_gmt",
    extra = if (!is.null(wp_meta)) list(meta_file = ann_rel_path(wp_meta_file),
                                         meta_downloaded_utc = ann_scalar_chr(wp_meta$downloaded_utc)) else list()
  ))
  lines <- readLines(gmt_path, warn = FALSE, encoding = "UTF-8")
  lines <- lines[nzchar(trimws(lines))]
  if (!length(lines)) return(list(status = "skipped (WikiPathways GMT is empty for species)", n_terms = 0L, n_genes = 0L))
  recs <- list()
  for (ln in lines) {
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    if (length(parts) < 3) next
    meta <- parts[1]
    if (grepl("%", meta, fixed = TRUE)) {
      mf <- strsplit(meta, "%", fixed = TRUE)[[1]]
      term_name <- mf[1]
      wp <- mf[grepl("^WP[0-9]+$", mf)]
      term_id <- if (length(wp)) wp[1] else mf[1]
      genes <- parts[-(1:2)]
    } else {
      term_id <- meta
      term_name <- parts[2]
      genes <- if (length(parts) > 2) parts[-(1:2)] else character()
    }
    genes <- trimws(genes)
    genes <- genes[nzchar(genes)]
    if (!length(genes)) next
    recs[[length(recs) + 1L]] <- data.frame(term_id = term_id, term_name = term_name,
                                            namespace = "wikipathways", gene_raw = genes,
                                            stringsAsFactors = FALSE)
  }
  if (!length(recs)) return(list(status = "skipped (no WikiPathways records)", n_terms = 0L, n_genes = 0L))
  dt <- data.table::rbindlist(recs, fill = TRUE)
  ugenes <- unique(dt$gene_raw)
  mapped <- lookup_ids(lookup, ugenes)
  map_dt <- data.table::data.table(gene_raw = ugenes, gene_id = mapped)
  dt <- merge(dt, map_dt, by = "gene_raw", all.x = TRUE, sort = FALSE)
  dt <- dt[!is.na(gene_id)]
  if (!nrow(dt)) return(list(status = "skipped (0 genes matched WikiPathways IDs)", n_terms = 0L, n_genes = 0L))
  st <- write_sets_tsv(as.data.frame(dt[, .(term_id, term_name, namespace, gene_id)]),
                       file.path(sets_dir, "wikipathways.tsv.gz"))
  list(status = "ok", n_terms = st$n_terms, n_genes = st$n_genes)
}

# ---------------------------------------------------------------------------
# AmaranthusGDB v3 archive: GTF + readable functional CSV (DESCRIPTION/GO),
# eggNOG-mapper TSV (KEGG pathways) and Mercator4 TSV (MapMan bins).
# ---------------------------------------------------------------------------
functional_archive_path <- function(org, raw_dir) {
  ens <- org$ensembl
  fname <- if (!is.null(ens$filename) && nzchar(as.character(ens$filename))) {
    as.character(ens$filename)
  } else if (!is.null(ens$url)) {
    sanitize_filename(ens$url, "functional_archive.tar.gz")
  } else "functional_archive.tar.gz"
  file.path(raw_dir, fname)
}

extract_archive_members <- function(archive, raw_dir, members) {
  members <- unique(as.character(members)[!is.na(members) & nzchar(as.character(members))])
  if (!length(members)) return(character())
  if (!file.exists(archive)) stop("Archive not found: ", archive)
  exdir <- file.path(raw_dir, paste0("extracted_", as.character(tools::md5sum(archive))[1]))
  dir.create(exdir, recursive = TRUE, showWarnings = FALSE)
  listing <- tryCatch(system(sprintf("tar -tzf %s", shQuote(archive)), intern = TRUE),
                      error = function(e) character())
  if (!length(listing)) stop("Cannot list archive: ", archive)
  resolved <- character(length(members))
  names(resolved) <- members
  for (i in seq_along(members)) {
    m <- members[i]
    hit <- listing[listing == m]
    if (!length(hit)) hit <- listing[grepl(m, listing, fixed = TRUE)]
    if (!length(hit)) hit <- listing[grepl(basename(m), listing, fixed = TRUE)]
    resolved[i] <- if (length(hit)) hit[1] else NA_character_
  }
  ok <- !is.na(resolved)
  todo <- unique(resolved[ok])
  if (length(todo)) {
    dst <- file.path(exdir, todo)
    need <- !file.exists(dst) | file.info(dst)$size < 50
    if (any(need)) {
      system(sprintf("tar -xzf %s -C %s %s", shQuote(archive), shQuote(exdir),
                     paste(shQuote(todo[need]), collapse = " ")))
    }
  }
  out <- ifelse(ok, file.path(exdir, resolved), NA_character_)
  names(out) <- members
  out
}

fill_functional_annotation <- function(ann, org, raw_dir) {
  fs <- org$functional_source
  if (is.null(fs) || !identical(tolower(as.character(fs$type)), "amaranth_gdb_v3")) return(ann)
  member <- if (!is.null(fs$readable_csv)) as.character(fs$readable_csv) else
    "Ahypochondriacus_v3/functional_annotation/hypochondriacus_gene_annotation_readable.csv"
  paths <- tryCatch(extract_archive_members(functional_archive_path(org, raw_dir), raw_dir, member),
                    error = function(e) { warning("Functional archive extraction failed: ", conditionMessage(e)); character() })
  p <- if (length(paths)) unname(paths[[member]]) else NA_character_
  if (!length(p) || is.na(p) || !file.exists(p)) return(ann)
  ann_prov_add("annotation", ann_source_record(
    path = functional_archive_path(org, raw_dir),
    url = ann_scalar_chr(org$ensembl$url),
    release = ann_pin_release(org, "ensembl"),
    release_source = if (!is.null(ann_pin_release(org, "ensembl"))) "pinned" else NULL,
    source_api = "AmaranthusGDB v3 archive",
    role = "functional_archive_readable_csv",
    extra = list(archive_member = member)
  ))
  rd <- tryCatch(data.table::fread(p, sep = ",", header = TRUE, data.table = FALSE,
                                   showProgress = FALSE, check.names = FALSE),
                 error = function(e) NULL)
  if (is.null(rd) || !nrow(rd) || !all(c("gene_id", "Description") %in% names(rd))) return(ann)
  rd <- rd[!duplicated(rd$gene_id), , drop = FALSE]
  idx <- match(ann$gene_id, rd$gene_id)
  desc <- as.character(rd$Description[idx])
  desc[is.na(desc) | desc %in% c("", "NA")] <- NA_character_
  empty <- is.na(ann$description) | !nzchar(ann$description)
  ann$description[empty] <- desc[empty]
  if ("Preferred_name" %in% names(rd)) {
    sym <- as.character(rd$Preferred_name[idx])
    sym[is.na(sym) | sym %in% c("", "NA")] <- NA_character_
    empty <- is.na(ann$symbol) | !nzchar(ann$symbol)
    ann$symbol[empty] <- sym[empty]
  }
  ann
}

load_amaranth_functional_sources <- function(org, ann, lookup, raw_dir, sets_dir) {
  res <- list(go = NULL, mapman_status = NULL, kegg_status = NULL)
  fs <- org$functional_source
  if (is.null(fs) || !identical(tolower(as.character(fs$type)), "amaranth_gdb_v3")) return(res)
  archive <- functional_archive_path(org, raw_dir)
  member_readable <- if (!is.null(fs$readable_csv)) as.character(fs$readable_csv) else
    "Ahypochondriacus_v3/functional_annotation/hypochondriacus_gene_annotation_readable.csv"
  member_eggnog <- if (!is.null(fs$eggnog_tsv)) as.character(fs$eggnog_tsv) else
    "Ahypochondriacus_v3/functional_annotation/eggnog_mapper/MM_yhvn4wzw.emapper.annotations.tsv"
  member_mercator <- if (!is.null(fs$mercator_tsv)) as.character(fs$mercator_tsv) else
    "Ahypochondriacus_v3/functional_annotation/mercator4_v7/ahyp_v3_mercator4_v7.results.correct_ids.txt"
  paths <- tryCatch(extract_archive_members(archive, raw_dir,
                                            c(member_readable, member_eggnog, member_mercator)),
                    error = function(e) { warning("Amaranth archive extraction failed: ", conditionMessage(e)); character() })
  if (!length(paths)) return(res)
  am_release <- ann_pin_release(org, "ensembl")
  am_url <- ann_scalar_chr(org$ensembl$url)
  am_record <- function(coll, role, member) {
    ann_prov_add(coll, ann_source_record(
      path = archive, url = am_url,
      release = am_release,
      release_source = if (!is.null(am_release)) "pinned" else NULL,
      source_api = "AmaranthusGDB v3 archive",
      role = role,
      extra = list(archive_member = member)
    ))
  }

  # --- GO from readable CSV ---
  rd_path <- unname(paths[[member_readable]])
  if (!is.na(rd_path) && file.exists(rd_path)) {
    am_record("go", "amaranthgdb_readable_go", member_readable)
    rd <- tryCatch(data.table::fread(rd_path, sep = ",", header = TRUE, select = c("gene_id", "GOs"),
                                     data.table = TRUE, showProgress = FALSE),
                   error = function(e) NULL)
    if (!is.null(rd) && nrow(rd) && all(c("gene_id", "GOs") %in% names(rd))) {
      rd <- rd[!is.na(gene_id) & !is.na(GOs) & nzchar(trimws(as.character(GOs)))]
      if (nrow(rd)) {
        rd <- unique(data.table::data.table(gene_id = as.character(rd$gene_id),
                                            GOs = as.character(rd$GOs)))
        sp <- strsplit(rd$GOs, ",", fixed = TRUE)
        go_dt <- data.table::data.table(
          gene_id = rep(rd$gene_id, lengths(sp)),
          go_id = toupper(trimws(unlist(sp, use.names = FALSE)))
        )
        go_dt <- go_dt[grepl("^GO:[0-9]+", go_id)]
        go_dt[, gene_id := lookup_ids(lookup, gene_id)]
        go_dt <- go_dt[!is.na(gene_id)]
        if (nrow(go_dt)) {
          res$go <- unique(as.data.frame(go_dt[, .(gene_id, go_id, aspect = NA_character_,
                                                  term_name = NA_character_)]))
          annotation_log(sprintf("AmaranthGDB readable CSV GO: %d annotations mapped to %d genes",
                                 nrow(res$go), length(unique(res$go$gene_id))))
        }
      }
    }
  }

  # --- MapMan from Mercator4 result table ---
  mm_path <- unname(paths[[member_mercator]])
  if (!is.na(mm_path) && file.exists(mm_path)) {
    am_record("mapman", "amaranthgdb_mercator4_mapman", member_mercator)
    mm <- tryCatch(data.table::fread(mm_path, sep = "\t", header = TRUE, quote = "'",
                                     data.table = TRUE, showProgress = FALSE, colClasses = "character"),
                   error = function(e) NULL)
    if (is.null(mm) || !all(c("BINCODE", "NAME", "IDENTIFIER") %in% names(mm))) {
      mm <- tryCatch(data.table::fread(mm_path, sep = "\t", header = TRUE, quote = "",
                                       data.table = TRUE, showProgress = FALSE, colClasses = "character"),
                     error = function(e) NULL)
    }
    if (!is.null(mm) && nrow(mm) && all(c("BINCODE", "NAME", "IDENTIFIER") %in% names(mm))) {
      for (cn in c("BINCODE", "NAME", "IDENTIFIER")) {
        mm[[cn]] <- gsub("^'|'$", "", trimws(as.character(mm[[cn]])))
      }
      mm <- mm[!is.na(IDENTIFIER) & nzchar(IDENTIFIER) & !is.na(BINCODE) & nzchar(BINCODE)]
      gids <- lookup_ids(lookup, sub("\\.[0-9]+$", "", mm$IDENTIFIER))
      keep <- !is.na(gids)
      if (any(keep)) {
        full_name <- mm$NAME[keep]
        last_name <- trimws(sub("^.*\\.", "", full_name))
        last_name[!nzchar(last_name)] <- full_name[!nzchar(last_name)]
        df <- data.frame(term_id = paste0("MapMan:", mm$BINCODE[keep]),
                         term_name = last_name, namespace = "mapman",
                         gene_id = gids[keep], stringsAsFactors = FALSE)
        st <- write_sets_tsv(df, file.path(sets_dir, "mapman.tsv.gz"))
        res$mapman_status <- list(
          status = if (st$n_terms > 0) "ok (AmaranthusGDB Mercator4)" else "skipped (no MapMan terms)",
          n_terms = st$n_terms, n_genes = st$n_genes,
          source_url = "AmaranthusGDB v3 Mercator4")
        annotation_log(sprintf("AmaranthGDB Mercator4: %d MapMan pairs mapped to %d genes",
                               nrow(unique(df)), length(unique(df$gene_id))))
      } else {
        res$mapman_status <- list(status = "skipped (0 genes matched Mercator IDs)", n_terms = 0L, n_genes = 0L)
      }
    }
  }

  # --- KEGG pathways from eggNOG-mapper KEGG_Pathway (map IDs) ---
  eg_path <- unname(paths[[member_eggnog]])
  if (!is.na(eg_path) && file.exists(eg_path)) {
    am_record("kegg", "amaranthgdb_eggnog_kegg", member_eggnog)
    cmd <- sprintf("grep -v '^##' %s | sed 's/^#query/query/'", shQuote(eg_path))
    eg <- tryCatch(data.table::fread(cmd = cmd, sep = "\t", header = TRUE, quote = "", fill = TRUE,
                                     data.table = TRUE, showProgress = FALSE, colClasses = "character"),
                   error = function(e) NULL)
    if (!is.null(eg) && nrow(eg) && all(c("query", "KEGG_Pathway") %in% names(eg))) {
      eg <- eg[!is.na(KEGG_Pathway) & nzchar(trimws(KEGG_Pathway)) & trimws(KEGG_Pathway) != "-"]
      if (nrow(eg)) {
        gids <- lookup_ids(lookup, sub("\\.[0-9]+$", "", trimws(eg$query)))
        keep <- !is.na(gids)
        if (any(keep)) {
          pw_list <- strsplit(trimws(eg$KEGG_Pathway[keep]), ",", fixed = TRUE)
          gene_exp <- rep(gids[keep], lengths(pw_list))
          raw_pw <- trimws(unlist(pw_list, use.names = FALSE))
          ok <- grepl("^(map|ko)[0-9]+$", raw_pw)
          gene_exp <- gene_exp[ok]
          raw_pw <- ifelse(startsWith(raw_pw[ok], "ko"), sub("^ko", "map", raw_pw[ok]), raw_pw[ok])
          pw_dt <- unique(data.table::data.table(gene_id = gene_exp, term_id = raw_pw))
          if (nrow(pw_dt)) {
            map_names <- character()
            map_url <- "https://rest.kegg.jp/list/pathway/map"
            map_sha <- ann_pin_sha256(
              org, keys = c("kegg_list_map", "kegg_list_pathway_map"),
              urls = unique(c(map_url, basename(map_url))), label = "KEGG list/pathway/map"
            )
            tryCatch({
              lf <- download_cached(map_url,
                                    file.path(raw_dir, "kegg_list_pathway_map.tsv"),
                                    min_bytes = 20, timeout = 120L,
                                    expected_sha256 = map_sha,
                                    label = "KEGG list/pathway/map")
              ann_prov_add("kegg", ann_source_record(
                path = lf, url = map_url, release = ann_pin_release(org, "kegg", numeric_only = FALSE),
                release_source = if (!is.null(ann_pin_release(org, "kegg", numeric_only = FALSE))) "pinned" else NULL,
                source_api = "KEGG REST API https://rest.kegg.jp", role = "kegg_list_pathway_map"
              ))
              lt <- data.table::fread(lf, sep = "\t", header = FALSE, quote = "",
                                      showProgress = FALSE, data.table = FALSE, fill = TRUE)
              if (nrow(lt) && ncol(lt) >= 2) {
                ids <- sub("^path:", "", as.character(lt[[1]]))
                ids <- sub("^map", "map", ids)
                map_names <- setNames(clean_kegg_pathway_name(lt[[2]]), ids)
              }
            }, error = function(e) {
              if (is_annotation_pin_error(e)) stop(e)
              warning("KEGG map pathway names failed: ", conditionMessage(e))
            })
            tname <- unname(map_names[pw_dt$term_id])
            tname[is.na(tname) | !nzchar(tname)] <- pw_dt$term_id[is.na(tname) | !nzchar(tname)]
            df <- data.frame(term_id = pw_dt$term_id, term_name = tname, namespace = "kegg",
                             gene_id = pw_dt$gene_id, stringsAsFactors = FALSE)
            st <- write_sets_tsv(df, file.path(sets_dir, "kegg.tsv.gz"))
            res$kegg_status <- list(
              status = if (st$n_terms > 0) "ok (AmaranthusGDB eggNOG KEGG pathways)" else "skipped (no KEGG pathways)",
              n_terms = st$n_terms, n_genes = st$n_genes,
              source_url = "AmaranthusGDB v3 eggNOG-mapper")
            annotation_log(sprintf("AmaranthGDB eggNOG: %d KEGG pairs mapped to %d genes",
                                   st$n_terms, st$n_genes))
          }
        } else {
          res$kegg_status <- list(status = "skipped (0 genes matched eggNOG query IDs)", n_terms = 0L, n_genes = 0L)
        }
      }
    }
  }
  res
}

# ---------------------------------------------------------------------------
# Custom gene sets and ID mapping / orthology projection (issue #28)
# ---------------------------------------------------------------------------
CUSTOM_RESERVED_COLLECTIONS <- c(
  "go_bp", "go_cc", "go_mf", "go", "kegg", "interpro", "mapman",
  "wikipathways", "plant_reactome"
)

cust_chr <- function(x, default = NULL) {
  if (is.null(x) || !length(x)) return(default)
  v <- trimws(as.character(x)[1])
  if (is.na(v) || !nzchar(v) || tolower(v) %in% c("null", "na", "none")) return(default)
  v
}

cust_num <- function(x, default = NA_real_) {
  v <- suppressWarnings(as.numeric(cust_chr(x, NA_character_)))
  if (length(v) != 1L || is.na(v) || !is.finite(v)) return(default)
  v
}

cust_list <- function(x) {
  if (is.null(x) || !length(x)) return(list())
  if (is.list(x) && !is.null(names(x)) && length(names(x)) && !is.null(x$id)) return(list(x))
  if (!is.list(x)) return(list())
  x
}

cust_sha256 <- function(path) {
  tryCatch(
    as.character(digest::digest(object = path, file = TRUE, algo = "sha256")),
    error = function(e) NA_character_
  )
}

cust_sha256_text <- function(text) {
  tryCatch(
    as.character(digest::digest(object = enc2utf8(as.character(text)),
                                algo = "sha256", serialize = FALSE)),
    error = function(e) NA_character_
  )
}

cust_read_lines <- function(path) {
  magic <- tryCatch(readBin(path, "raw", n = 2), error = function(e) raw())
  is_gz <- length(magic) == 2 && identical(as.integer(magic), c(31L, 139L))
  con <- if (is_gz) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  readLines(con, warn = FALSE, encoding = "UTF-8")
}

cust_clean_token <- function(x) {
  v <- trimws(as.character(x))
  v[is.na(v) | v %in% c("", "NA", "NA_character_", "NULL", "null")] <- NA_character_
  v
}

cust_resolve_source <- function(root, raw_dir, s_path = NULL, s_url = NULL,
                                filename = NULL, default_filename = "custom_input.tsv",
                                min_bytes = 10, timeout = 1800,
                                expected_sha256 = NULL, label = NULL) {
  p <- cust_chr(s_path)
  u <- cust_chr(s_url)
  src_label <- ann_or(label, ann_or(u, p))
  if (!is.null(p)) {
    pp <- p
    if (!grepl("^(/|[A-Za-z]:)", pp)) pp <- file.path(root, pp)
    if (!file.exists(pp) || dir.exists(pp)) {
      return(list(ok = FALSE, status = sprintf("missing source file: %s", p),
                  path = NULL, source = p, source_type = "local_path",
                  bytes = NA_real_, sha256 = NA_character_))
    }
    sz <- file.info(pp)$size
    local_sha <- ann_sha256_file(pp)
    if (is.na(sz) || sz < min_bytes) {
      return(list(ok = FALSE, status = sprintf("source file is empty/too small: %s", p),
                  path = normalizePath(pp, winslash = "/", mustWork = FALSE),
                  source = p, source_type = "local_path",
                  bytes = as.numeric(sz), sha256 = local_sha))
    }
    ann_verify_sha256(pp, expected_sha256, label = paste0(src_label, " (", p, ")"))
    return(list(ok = TRUE, status = "ok", path = normalizePath(pp, winslash = "/", mustWork = FALSE),
                source = p, source_type = "local_path", bytes = as.numeric(sz),
                sha256 = local_sha, fetched_utc = NULL,
                fetched_utc_source = NULL))
  }
  if (!is.null(u)) {
    fname_in <- cust_chr(filename)
    if (is.null(fname_in)) {
      cache_base <- sub("\\.[A-Za-z0-9]+$", "", default_filename)
      ub <- sanitize_filename(u, default_filename)
      fname <- paste0(cache_base, "_", ub)
    } else {
      fname <- fname_in
    }
    dest <- file.path(raw_dir, fname)
    fetched <- tryCatch(
      download_cached(u, dest, min_bytes = min_bytes, timeout = as.integer(timeout),
                      expected_sha256 = expected_sha256,
                      label = paste0(src_label, " (", u, ")")),
      error = function(e) {
        if (is_annotation_pin_error(e)) stop(e)
        NULL
      }
    )
    if (is.null(fetched) || !file.exists(fetched)) {
      return(list(ok = FALSE, status = sprintf("download failed: %s", u),
                  path = NULL, source = u, source_type = "url",
                  bytes = NA_real_, sha256 = NA_character_))
    }
    sz <- file.info(fetched)$size
    meta <- ann_read_download_meta(fetched)
    return(list(ok = TRUE, status = "ok",
                path = normalizePath(fetched, winslash = "/", mustWork = FALSE),
                source = u, source_type = "url", bytes = as.numeric(sz),
                sha256 = ann_or(ann_sha256_file(fetched), cust_sha256(fetched)),
                cache_file = fetched,
                fetched_utc = if (!is.null(meta)) ann_scalar_chr(meta$fetched_utc) else NULL,
                fetched_utc_source = if (!is.null(meta)) ann_scalar_chr(meta$fetched_utc_source) else NULL))
  }
  list(ok = FALSE, status = "no path or url configured", path = NULL, source = NULL,
       source_type = NULL, bytes = NA_real_, sha256 = NA_character_)
}

cust_resolve_ref <- function(root, raw_dir, value, filename = NULL,
                             default_filename = "custom_input.dat", min_bytes = 10,
                             timeout = 1800, expected_sha256 = NULL, label = NULL) {
  v <- cust_chr(value)
  if (is.null(v)) {
    return(list(ok = FALSE, status = "source reference is missing", path = NULL,
                source = NULL, source_type = NULL, bytes = NA_real_, sha256 = NA_character_))
  }
  if (grepl("^https?://", v, ignore.case = TRUE)) {
    fname <- cust_chr(filename, sanitize_filename(v, default_filename))
    return(cust_resolve_source(root, raw_dir, NULL, v, fname, default_filename,
                               min_bytes = min_bytes, timeout = timeout,
                               expected_sha256 = expected_sha256, label = label))
  }
  cust_resolve_source(root, raw_dir, v, NULL, filename, default_filename,
                      min_bytes = min_bytes, timeout = timeout,
                      expected_sha256 = expected_sha256, label = label)
}

cust_parse_gmt_rows <- function(path, namespace, entry) {
  lines <- cust_read_lines(path)
  invalid <- 0L
  term_ids <- character(); term_names <- character(); genes <- character()
  for (line in lines) {
    line <- sub("\r$", "", line)
    if (!nzchar(trimws(line)) || startsWith(trimws(line), "#")) next
    f <- strsplit(line, "\t", fixed = TRUE)[[1]]
    if (length(f) < 3L) { invalid <- invalid + 1L; next }
    tid <- cust_clean_token(f[1])
    if (is.na(tid)) { invalid <- invalid + 1L; next }
    tname <- tid
    if (length(f) >= 2L) {
      cand <- cust_clean_token(f[2])
      if (!is.na(cand) && !identical(tolower(cand), "na") && identical(tolower(cust_chr(entry$use_description_as_name, "false")), "true")) {
        tname <- cand
      }
    }
    gl <- cust_clean_token(f[3:length(f)])
    gl <- gl[!is.na(gl)]
    if (!length(gl)) { invalid <- invalid + 1L; next }
    term_ids <- c(term_ids, rep(tid, length(gl)))
    term_names <- c(term_names, rep(tname, length(gl)))
    genes <- c(genes, gl)
  }
  rows <- data.table::data.table(
    term_id = term_ids, term_name = term_names,
    namespace = rep(namespace, length(term_ids)), gene_raw = genes
  )
  if (nrow(rows)) rows <- unique(rows)
  list(rows = rows, n_rows = length(term_ids), n_invalid = as.integer(invalid),
       n_filter_dropped = 0L)
}

cust_parse_term2gene_rows <- function(path, namespace, entry, id) {
  sep <- cust_chr(entry$sep, "\t")
  if (sep %in% c("tab", "\\t")) sep <- "\t"
  if (sep %in% c("comma", "\\,")) sep <- ","
  header_val <- tolower(cust_chr(entry$header, "true"))
  if (identical(header_val, "false")) stop("term2gene format requires header: true (column names are required)")
  dt <- tryCatch(
    data.table::fread(path, sep = sep, header = TRUE, data.table = TRUE,
                      showProgress = FALSE, colClasses = "character",
                      check.names = FALSE, fill = TRUE),
    error = function(e) stop(sprintf("cannot read custom term2gene table: %s", conditionMessage(e)))
  )
  if (!nrow(dt)) {
    return(list(rows = data.table::data.table(term_id = character(), term_name = character(),
                                              namespace = character(), gene_raw = character()),
                n_rows = 0L, n_invalid = 0L, n_filter_dropped = 0L))
  }
  nms <- names(dt)
  gene_col <- cust_chr(entry$gene_id_column, "gene_id")
  term_col <- cust_chr(entry$term_id_column, "term_id")
  name_col <- cust_chr(entry$term_name_column)
  ns_col <- cust_chr(entry$namespace_column)
  if (!(gene_col %in% nms)) stop(sprintf("missing gene_id_column '%s' (available: %s)", gene_col, paste(nms, collapse = ", ")))
  if (!(term_col %in% nms)) stop(sprintf("missing term_id_column '%s' (available: %s)", term_col, paste(nms, collapse = ", ")))
  if (!is.null(name_col) && !(name_col %in% nms)) stop(sprintf("missing term_name_column '%s'", name_col))
  if (!is.null(ns_col) && !(ns_col %in% nms)) stop(sprintf("missing namespace_column '%s'", ns_col))
  n_raw <- nrow(dt)
  n_filter_dropped <- 0L
  fcol <- cust_chr(entry$filter_column)
  if (!is.null(fcol)) {
    if (!(fcol %in% nms)) stop(sprintf("missing filter_column '%s'", fcol))
    fvals <- as.character(unlist(entry$filter_values))
    fvals <- fvals[!is.na(fvals) & nzchar(fvals)]
    if (!length(fvals)) stop("filter_column requires non-empty filter_values")
    fval_chr <- trimws(as.character(dt[[fcol]]))
    if (tolower(cust_chr(entry$filter_mode, "include")) == "exclude") {
      keep <- !(fval_chr %in% fvals)
    } else {
      keep <- fval_chr %in% fvals
    }
    n_filter_dropped <- as.integer(sum(!keep))
    dt <- dt[keep, , drop = FALSE]
  }
  if (!nrow(dt)) {
    return(list(rows = data.table::data.table(term_id = character(), term_name = character(),
                                              namespace = character(), gene_raw = character()),
                n_rows = 0L, n_invalid = 0L, n_filter_dropped = n_filter_dropped))
  }
  gene <- cust_clean_token(dt[[gene_col]])
  term <- cust_clean_token(dt[[term_col]])
  term_name <- if (!is.null(name_col)) cust_clean_token(dt[[name_col]]) else term
  ns <- if (!is.null(ns_col)) cust_clean_token(dt[[ns_col]]) else rep(namespace, nrow(dt))
  miss_name <- is.na(term_name)
  term_name[miss_name] <- term[miss_name]
  miss_ns <- is.na(ns)
  ns[miss_ns] <- namespace
  ok <- !is.na(gene) & !is.na(term)
  rows <- data.table::data.table(
    term_id = term[ok], term_name = term_name[ok],
    namespace = ns[ok], gene_raw = gene[ok]
  )
  if (nrow(rows)) rows <- unique(rows)
  list(rows = rows, n_rows = n_raw, n_invalid = as.integer(sum(!ok)),
       n_filter_dropped = n_filter_dropped)
}

cust_parse_custom_set_rows <- function(entry, path, id) {
  format <- tolower(cust_chr(entry$format, "term2gene"))
  namespace <- cust_chr(entry$namespace, id)
  if (identical(format, "gmt")) {
    return(cust_parse_gmt_rows(path, namespace, entry))
  }
  if (format %in% c("term2gene", "tsv")) {
    return(cust_parse_term2gene_rows(path, namespace, entry, id))
  }
  stop(sprintf(paste0(
    "unsupported custom gene set format '%s' ",
    "(expected gmt, term2gene or go_annotation)"), format))
}

# ---- George-compatible gene-to-GO annotation tables (issue #83) -----------
# Canonical input:
#   annotation:   gene<TAB>GO:0000001,GO:0000002     (optional header)
#   descriptions: GO:0000001<TAB>term description    (optional, optional header)
# Parsing is deliberately explicit: malformed rows, empty genes/terms and
# invalid GO identifiers are skipped with row-level warnings (line numbers) and
# recorded as counts in annotation.manifest.json; nothing is silently imputed.
GO_CUSTOM_ID_REGEX <- "^GO:[0-9]{7}$"

cust_clean_text_lines <- function(path) {
  lines <- cust_read_lines(path)
  if (!length(lines)) return(character())
  bom <- intToUtf8(0xFEFF)
  if (startsWith(lines[1], bom)) {
    lines[1] <- substring(lines[1], nchar(bom) + 1L)
  }
  # Raw UTF-8 BOM when readLines did not decode it to U+FEFF.
  lines[1] <- sub("^\\xEF\\xBB\\xBF", "", lines[1], perl = TRUE, useBytes = TRUE)
  lines <- sub("\r+$", "", lines)
  lines
}

cust_split_fields <- function(line, sep) {
  if (!nzchar(sep)) return(line)
  sentinel <- "\u0001"
  parts <- strsplit(paste0(line, sentinel), sep, fixed = TRUE)[[1]]
  if (!length(parts)) return(character())
  last <- length(parts)
  if (endsWith(parts[last], sentinel)) {
    parts[last] <- substr(parts[last], 1L, nchar(parts[last]) - 1L)
  }
  parts
}

cust_norm_sep_opt <- function(x, default = "\t") {
  if (is.null(x) || !length(x) || is.na(x)) return(default)
  v <- trimws(as.character(x)[1])
  if (!nzchar(v)) return(default)
  low <- tolower(v)
  if (low %in% c("tab", "\\t")) return("\t")
  if (low %in% c("comma", "\\,")) return(",")
  if (low %in% c("semicolon", ";")) return(";")
  if (low %in% c("pipe", "\\|")) return("|")
  if (low %in% c("space", "whitespace")) return(" ")
  v
}

cust_bool_opt <- function(x, default = NULL) {
  if (is.null(x) || !length(x)) return(default)
  if (is.logical(x)) return(isTRUE(x[1]))
  v <- tolower(trimws(as.character(x)[1]))
  if (v %in% c("true", "t", "yes", "1")) return(TRUE)
  if (v %in% c("false", "f", "no", "0")) return(FALSE)
  default
}

cust_lower_trim <- function(x) tolower(trimws(as.character(x)))

cust_is_go_term <- function(x) grepl(GO_CUSTOM_ID_REGEX, x)

cust_norm_go_term <- function(x) {
  v <- trimws(as.character(x))
  v <- sub("^go:", "GO:", v, ignore.case = TRUE)
  v
}

cust_pick_header_col <- function(header, name, default_idx, label) {
  if (is.null(name)) return(as.integer(default_idx))
  idx <- match(cust_lower_trim(name), cust_lower_trim(header))
  if (is.na(idx)) {
    stop(sprintf("%s column '%s' not found in header (available: %s)",
                 label, name, paste(trimws(header), collapse = ", ")))
  }
  as.integer(idx)
}

cust_is_go_annotation_header <- function(fields, entry) {
  if (length(fields) < 2L) return(FALSE)
  a <- cust_lower_trim(fields[1])
  b <- cust_lower_trim(fields[2])
  gene_hits <- c("gene", "gene_id", "geneid", "gene_name", "symbol",
                 "id", "gene_symbol", "locus", "locus_tag")
  go_hits <- c("go", "go_id", "goid", "go_terms", "go_term", "terms",
               "go_ids", "go_annotations", "go_annotation", "term",
               "term_id", "term_ids", "go_list")
  if (a %in% gene_hits && b %in% go_hits) return(TRUE)
  gc <- cust_chr(entry$gene_id_column)
  tc <- cust_chr(entry$term_id_column)
  if (!is.null(gc) && !is.null(tc)) {
    return(identical(a, cust_lower_trim(gc)) && identical(b, cust_lower_trim(tc)))
  }
  FALSE
}

cust_is_go_description_header <- function(fields) {
  if (length(fields) < 2L) return(FALSE)
  a <- cust_lower_trim(fields[1])
  b <- cust_lower_trim(fields[2])
  term_hits <- c("term", "go", "go_id", "goid", "term_id", "id", "go_term")
  desc_hits <- c("description", "desc", "term_name", "name", "go_name",
                 "term_description", "description_text", "full_description")
  a %in% term_hits && b %in% desc_hits
}

cust_parse_go_descriptions <- function(path, entry, id) {
  sep <- cust_norm_sep_opt(entry$descriptions_sep, default = "\t")
  lines <- cust_clean_text_lines(path)
  warnings_list <- character()
  warn_add <- function(msg) {
    warnings_list[[length(warnings_list) + 1L]] <<- msg
    warning(msg, call. = FALSE)
  }
  map <- character()
  n_rows <- 0L
  n_invalid_rows <- 0L
  n_invalid_go_ids <- 0L
  n_empty_terms <- 0L
  n_empty_descriptions <- 0L
  n_duplicate_terms <- 0L
  n_conflicting_descriptions <- 0L
  header_opt <- cust_bool_opt(entry$descriptions_header, default = NULL)
  header_done <- FALSE
  skip_header <- FALSE
  for (li in seq_along(lines)) {
    line <- lines[[li]]
    trimmed <- trimws(line)
    if (!nzchar(trimmed) || startsWith(trimmed, "#")) next
    fields <- cust_split_fields(line, sep)
    if (!header_done) {
      header_done <- TRUE
      if (isTRUE(header_opt) || (is.null(header_opt) && cust_is_go_description_header(fields))) {
        skip_header <- TRUE
      }
    }
    if (skip_header) {
      skip_header <- FALSE
      next
    }
    n_rows <- n_rows + 1L
    if (length(fields) < 2L) {
      n_invalid_rows <- n_invalid_rows + 1L
      warn_add(sprintf("GO descriptions '%s' line %d: malformed row (expected term<TAB>description; got %d field(s))",
                       id, li, length(fields)))
      next
    }
    term_raw <- trimws(fields[1])
    desc_raw <- trimws(paste(fields[-1L], collapse = " "))
    if (!nzchar(term_raw)) {
      n_empty_terms <- n_empty_terms + 1L
      n_invalid_rows <- n_invalid_rows + 1L
      warn_add(sprintf("GO descriptions '%s' line %d: empty GO term; row skipped", id, li))
      next
    }
    term <- cust_norm_go_term(term_raw)
    if (!cust_is_go_term(term)) {
      n_invalid_go_ids <- n_invalid_go_ids + 1L
      n_invalid_rows <- n_invalid_rows + 1L
      warn_add(sprintf("GO descriptions '%s' line %d: invalid GO identifier '%s' (expected GO:0000000); row skipped",
                       id, li, term_raw))
      next
    }
    if (!nzchar(desc_raw) || tolower(desc_raw) %in% c("na", "null", "none")) {
      n_empty_descriptions <- n_empty_descriptions + 1L
      n_invalid_rows <- n_invalid_rows + 1L
      warn_add(sprintf("GO descriptions '%s' line %d: empty description for %s; term will fall back to its GO ID",
                       id, li, term))
      next
    }
    if (term %in% names(map)) {
      n_duplicate_terms <- n_duplicate_terms + 1L
      if (!identical(unname(map[[term]]), desc_raw)) {
        n_conflicting_descriptions <- n_conflicting_descriptions + 1L
        warn_add(sprintf("GO descriptions '%s' line %d: duplicate description for %s differs from earlier row; keeping first",
                         id, li, term))
      }
      next
    }
    map[[term]] <- desc_raw
  }
  list(map = map, n_rows = as.integer(n_rows),
       n_invalid_rows = as.integer(n_invalid_rows),
       n_invalid_go_ids = as.integer(n_invalid_go_ids),
       n_empty_terms = as.integer(n_empty_terms),
       n_empty_descriptions = as.integer(n_empty_descriptions),
       n_duplicate_terms = as.integer(n_duplicate_terms),
       n_conflicting_descriptions = as.integer(n_conflicting_descriptions),
       n_terms = as.integer(length(map)),
       warnings = warnings_list)
}

cust_parse_go_annotation_rows <- function(path, entry, id,
                                          descriptions_map = NULL) {
  namespace <- cust_chr(entry$namespace, "GO")
  sep <- cust_norm_sep_opt(entry$sep, default = "\t")
  term_sep <- cust_norm_sep_opt(entry$term_sep, default = ",")
  lines <- cust_clean_text_lines(path)
  warnings_list <- character()
  warn_add <- function(msg) {
    warnings_list[[length(warnings_list) + 1L]] <<- msg
    warning(msg, call. = FALSE)
  }
  if (is.null(descriptions_map)) descriptions_map <- character()
  term_list <- character()
  gene_list <- character()
  name_list <- character()
  n_rows <- 0L
  n_invalid_rows <- 0L
  n_invalid_go_ids <- 0L
  n_empty_genes <- 0L
  n_empty_terms <- 0L
  n_empty_term_tokens <- 0L
  n_duplicate_terms <- 0L
  header_opt <- cust_bool_opt(entry$header, default = NULL)
  header_done <- FALSE
  header_fields <- NULL
  skip_header <- FALSE
  gene_idx <- 1L
  term_idx <- 2L
  for (li in seq_along(lines)) {
    line <- lines[[li]]
    trimmed <- trimws(line)
    if (!nzchar(trimmed) || startsWith(trimmed, "#")) next
    fields <- cust_split_fields(line, sep)
    if (!header_done) {
      header_done <- TRUE
      is_header <- isTRUE(header_opt) ||
        (is.null(header_opt) && cust_is_go_annotation_header(fields, entry))
      if (is_header) {
        if (length(fields) < 2L) {
          stop(sprintf("GO annotation '%s' line %d: header row has fewer than 2 columns", id, li))
        }
        header_fields <- fields
        gene_idx <- cust_pick_header_col(header_fields, cust_chr(entry$gene_id_column),
                                         1L, paste0("GO annotation '", id, "' gene"))
        term_idx <- cust_pick_header_col(header_fields, cust_chr(entry$term_id_column),
                                         2L, paste0("GO annotation '", id, "' term"))
        skip_header <- TRUE
      }
    }
    if (skip_header) {
      skip_header <- FALSE
      next
    }
    n_rows <- n_rows + 1L
    if (length(fields) < 2L || length(fields) < max(gene_idx, term_idx)) {
      n_invalid_rows <- n_invalid_rows + 1L
      warn_add(sprintf("GO annotation '%s' line %d: malformed row (expected gene<TAB>GO terms; got %d field(s))",
                       id, li, length(fields)))
      next
    }
    gene <- trimws(fields[gene_idx])
    if (!nzchar(gene) || tolower(gene) %in% c("na", "null", "none")) {
      n_empty_genes <- n_empty_genes + 1L
      n_invalid_rows <- n_invalid_rows + 1L
      warn_add(sprintf("GO annotation '%s' line %d: empty gene identifier; row skipped", id, li))
      next
    }
    terms_field <- trimws(fields[term_idx])
    if (!nzchar(terms_field)) {
      n_empty_terms <- n_empty_terms + 1L
      n_invalid_rows <- n_invalid_rows + 1L
      warn_add(sprintf("GO annotation '%s' line %d (%s): empty GO term list; row skipped",
                       id, li, gene))
      next
    }
    raw_tokens <- cust_split_fields(terms_field, term_sep)
    tokens <- trimws(raw_tokens)
    empty_tokens <- is.na(tokens) | !nzchar(tokens)
    n_empty_term_tokens <- n_empty_term_tokens + sum(empty_tokens)
    tokens <- tokens[!empty_tokens]
    if (!length(tokens)) {
      n_empty_terms <- n_empty_terms + 1L
      n_invalid_rows <- n_invalid_rows + 1L
      warn_add(sprintf("GO annotation '%s' line %d (%s): empty GO term list; row skipped",
                       id, li, gene))
      next
    }
    valid_terms <- character()
    for (tok in tokens) {
      term <- cust_norm_go_term(tok)
      if (!cust_is_go_term(term)) {
        n_invalid_go_ids <- n_invalid_go_ids + 1L
        warn_add(sprintf("GO annotation '%s' line %d (%s): invalid GO identifier '%s' (expected GO:0000000); term skipped",
                         id, li, gene, tok))
        next
      }
      valid_terms <- c(valid_terms, term)
    }
    if (!length(valid_terms)) {
      n_invalid_rows <- n_invalid_rows + 1L
      next
    }
    n_dup <- length(valid_terms) - length(unique(valid_terms))
    if (n_dup > 0L) n_duplicate_terms <- n_duplicate_terms + n_dup
    for (term in unique(valid_terms)) {
      tname <- if (length(descriptions_map) && term %in% names(descriptions_map)) {
        unname(descriptions_map[[term]])
      } else {
        NA_character_
      }
      if (is.na(tname) || !nzchar(tname)) tname <- term
      term_list <- c(term_list, term)
      name_list <- c(name_list, tname)
      gene_list <- c(gene_list, gene)
    }
  }
  rows <- data.table::data.table(
    term_id = as.character(term_list),
    term_name = as.character(name_list),
    namespace = rep(namespace, length(term_list)),
    gene_raw = as.character(gene_list)
  )
  if (nrow(rows)) {
    before <- nrow(rows)
    rows <- unique(rows)
    n_cross_dups <- before - nrow(rows)
    n_duplicate_terms <- n_duplicate_terms + n_cross_dups
  } else {
    n_cross_dups <- 0L
  }
  terms_used <- unique(rows$term_id)
  described <- if (length(descriptions_map)) terms_used[terms_used %in% names(descriptions_map)] else character()
  missing_desc <- setdiff(terms_used, described)
  list(rows = rows, n_rows = as.integer(n_rows),
       n_invalid = as.integer(n_invalid_rows),
       n_invalid_rows = as.integer(n_invalid_rows),
       n_invalid_go_ids = as.integer(n_invalid_go_ids),
       n_empty_genes = as.integer(n_empty_genes),
       n_empty_terms = as.integer(n_empty_terms),
       n_empty_term_tokens = as.integer(n_empty_term_tokens),
       n_duplicate_terms = as.integer(n_duplicate_terms),
       n_cross_row_duplicates = as.integer(n_cross_dups),
       n_terms_with_description = as.integer(length(described)),
       n_terms_missing_description = as.integer(length(missing_desc)),
       missing_description_examples = as.list(utils::head(sort(missing_desc), 10)),
       warnings = warnings_list,
       header = header_fields)
}

cust_go_ref_spec <- function(value, label) {
  if (is.null(value) || !length(value)) return(NULL)
  if (is.list(value)) {
    p <- cust_chr(value$path)
    u <- cust_chr(value$url)
    fn <- cust_chr(value$filename)
    sh <- cust_chr(value$sha256)
    if (!is.null(p) && !is.null(u)) {
      stop(sprintf("%s: use only one of path or url", label))
    }
    if (is.null(p) && is.null(u)) {
      stop(sprintf("%s: mapping must define path or url", label))
    }
    if (!is.null(u) && !grepl("^https?://", u, ignore.case = TRUE)) {
      stop(sprintf("%s: url must use http(s): %s", label, u))
    }
    return(list(path = p, url = u, filename = fn, sha256 = sh))
  }
  v <- cust_chr(value)
  if (is.null(v)) return(NULL)
  if (grepl("^https?://", v, ignore.case = TRUE)) {
    return(list(path = NULL, url = v, filename = NULL, sha256 = NULL))
  }
  if (grepl("^[A-Za-z][A-Za-z0-9+.-]*://", v)) {
    stop(sprintf("%s: unsupported URL scheme in '%s' (only http/https)", label, v))
  }
  list(path = v, url = NULL, filename = NULL, sha256 = NULL)
}

cust_merge_sha_pins <- function(values, label) {
  found <- character()
  for (v in values) {
    if (is.null(v)) next
    x <- ann_norm_sha256(v, label)
    if (!is.null(x)) found <- c(found, x)
  }
  found <- unique(found)
  if (length(found) > 1L) {
    ann_pin_abort(sprintf("Conflicting SHA-256 pins for %s: %s",
                          label, paste(found, collapse = ", ")))
  }
  if (length(found)) found[[1]] else NULL
}

cust_resolve_url_pin_optional <- function(org, keys, configured = character(),
                                          label = "source") {
  p <- ann_pins_map(org)
  vals <- character()
  if (is.list(p$urls)) {
    for (k in unique(as.character(keys))) {
      if (nzchar(k) && k %in% names(p$urls)) {
        v <- ann_scalar_chr(p$urls[[k]])
        if (!is.null(v)) vals <- c(vals, v)
      }
    }
  }
  vals <- unique(vals)
  if (length(vals) > 1L) {
    ann_pin_abort(sprintf("Conflicting URL pins for %s: %s",
                          label, paste(vals, collapse = ", ")))
  }
  pin <- if (length(vals)) vals[[1]] else NULL
  conf <- trimws(as.character(configured))
  conf <- unique(conf[!is.na(conf) & nzchar(conf)])
  if (is.null(pin)) return(NULL)
  if (length(conf) > 1L) {
    ann_pin_abort(sprintf("URL pin for %s conflicts with %d configured URLs; pin individual entries instead",
                          label, length(conf)))
  }
  if (length(conf) == 1L && !identical(conf, pin)) {
    ann_pin_abort(sprintf("URL pin mismatch for %s: pinned %s but profile configures %s",
                          label, pin, conf))
  }
  pin
}

cust_go_file_mtime_utc <- function(path) {
  if (is.null(path) || !length(path) || is.na(path) || !file.exists(path)) return(NULL)
  tryCatch(format(file.info(path)$mtime, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
           error = function(e) NULL)
}

# Local custom annotation sources included in the profile fingerprint so
# content changes invalidate cached annotation/collection outputs even when a
# profile is reused outside Snakemake (Snakemake also tracks them as inputs).
custom_annotation_source_fingerprint <- function(root, org) {
  out <- list()
  if (!is.list(org)) return(out)
  files <- character()
  add_ref <- function(v) {
    if (is.null(v) || !length(v)) return(invisible(NULL))
    if (is.list(v)) {
      p <- cust_chr(v$path)
      if (!is.null(p)) files <<- c(files, p)
    } else if (is.character(v)) {
      s <- trimws(as.character(v)[1])
      if (nzchar(s) && !grepl("^https?://", s, ignore.case = TRUE)) files <<- c(files, s)
    }
    invisible(NULL)
  }
  for (ent in cust_list(org$custom_gene_sets)) {
    if (!is.list(ent)) next
    add_ref(ent$path)
    add_ref(ent$annotation)
    add_ref(ent$descriptions)
    add_ref(ent$description)
  }
  maps <- cust_list(if (is.null(org$id_mappings)) org$id_mapping else org$id_mappings)
  for (ent in maps) {
    if (!is.list(ent)) next
    add_ref(ent$path)
    add_ref(ent$query_fasta)
    add_ref(ent$subject_fasta)
  }
  files <- unique(files)
  for (f in files) {
    pp <- f
    if (!grepl("^(/|[A-Za-z]:)", pp)) pp <- file.path(root, pp)
    if (!file.exists(pp) || dir.exists(pp)) {
      out[[length(out) + 1L]] <- list(path = f, exists = FALSE)
      next
    }
    info <- file.info(pp)
    out[[length(out) + 1L]] <- list(
      path = normalizePath(pp, winslash = "/", mustWork = FALSE),
      exists = TRUE,
      bytes = as.numeric(info$size),
      mtime = as.numeric(info$mtime),
      sha256 = tryCatch(ann_sha256_file(pp), error = function(e) NA_character_)
    )
  }
  out
}

cust_fasta_ids <- function(path, strip_pattern = NULL) {
  lines <- cust_read_lines(path)
  headers <- lines[startsWith(lines, ">")]
  if (!length(headers)) stop(sprintf("no FASTA headers found in %s", path))
  ids <- trimws(sub("^>", "", headers))
  ids <- sub("[[:space:]].*$", "", ids)
  if (!is.null(strip_pattern) && nzchar(strip_pattern)) {
    ids <- tryCatch(sub(strip_pattern, "", ids), error = function(e) stop(sprintf("invalid id strip regex '%s': %s", strip_pattern, conditionMessage(e))))
  }
  ids <- trimws(ids)
  ids <- ids[nzchar(ids) & !is.na(ids)]
  unique(ids)
}

cust_tool_version <- function(cmd) {
  res <- tryCatch(suppressWarnings(system2(cmd, args = "version", stdout = TRUE, stderr = TRUE)),
                  error = function(e) character())
  if (!length(res)) return("unknown")
  v <- trimws(res[1])
  if (!nzchar(v)) "unknown" else v
}

cust_log_tail <- function(path) {
  if (is.null(path) || !file.exists(path)) return("")
  lines <- tryCatch(readLines(path, warn = FALSE), error = function(e) character())
  lines <- lines[nzchar(trimws(lines))]
  if (!length(lines)) return("")
  tail(lines, 1)
}

cust_write_mapping_file <- function(map_dt, map_file) {
  tmp <- paste0(map_file, ".tmp")
  data.table::fwrite(map_dt, tmp, sep = "\t")
  if (!file.rename(tmp, map_file)) {
    file.copy(tmp, map_file, overwrite = TRUE)
    unlink(tmp)
  }
  invisible(map_file)
}

cust_mapping_empty <- function() {
  data.table::data.table(from_id = character(), to_id = character())
}

cust_run_table_mapping <- function(ent, id, root, raw_dir, cache_dir, mapping_dir) {
  map_file <- file.path(mapping_dir, paste0(id, ".tsv"))
  file_rel <- file.path("id_mappings", paste0(id, ".tsv"))
  meta <- list(id = id, method = "table", status = "failed (not run)", file = file_rel)
  expected_sha <- ann_scalar_chr(ent$sha256)
  if (!is.null(expected_sha)) {
    expected_sha <- ann_norm_sha256(expected_sha, paste0("id_mapping '", id, "' source"))
  }
  release <- ann_scalar_chr(ent$.resolved_release)
  source <- cust_resolve_source(
    root, raw_dir, ent$path, ent$url, ent$filename,
    paste0("id_map_", id, ".tsv"), min_bytes = 5,
    timeout = cust_num(ent$timeout, 1800),
    expected_sha256 = expected_sha,
    label = paste0("id_mapping '", id, "' source")
  )
  meta$source_file <- source$source
  meta$source_type <- source$source_type
  meta$source_sha256 <- source$sha256
  meta$source_bytes <- source$bytes
  meta$source_release <- release
  meta$source_fetched_utc <- source$fetched_utc
  meta$tool_version <- ann_tool_version_full()
  if (isTRUE(source$ok)) {
    ann_prov_add(paste0("id_map:", id), ann_source_record(
      path = if (identical(source$source_type, "url")) source$path else source$path,
      url = if (identical(source$source_type, "url")) source$source else NULL,
      release = release,
      release_source = if (!is.null(release)) "configured" else NULL,
      source_api = if (identical(source$source_type, "url")) "HTTP mapping table" else "local mapping table",
      role = "id_mapping_source",
      sha256 = source$sha256
    ))
  }
  if (!isTRUE(source$ok)) {
    meta$status <- paste0("failed (", source$status, ")")
    if (file.exists(map_file)) unlink(map_file)
    return(list(map = cust_mapping_empty(), meta = meta))
  }
  sep <- cust_chr(ent$sep, "\t")
  if (sep %in% c("tab", "\\t")) sep <- "\t"
  if (sep %in% c("comma", "\\,")) sep <- ","
  dt <- tryCatch(
    data.table::fread(source$path, sep = sep, header = TRUE, data.table = TRUE,
                      colClasses = "character", showProgress = FALSE,
                      check.names = FALSE, fill = TRUE, quote = ""),
    error = function(e) stop(sprintf("cannot read mapping table: %s", conditionMessage(e)))
  )
  if (!nrow(dt)) {
    meta$status <- "skipped (empty mapping table: 0 pairs)"
    meta$n_raw_pairs <- 0L; meta$n_pairs <- 0L; meta$n_source_ids <- 0L
    meta$n_mapped_source_ids <- 0L; meta$n_unmapped_source_ids <- 0L
    if (file.exists(map_file)) unlink(map_file)
    return(list(map = cust_mapping_empty(), meta = meta))
  }
  from_col <- cust_chr(ent$from_column, "from_id")
  to_col <- cust_chr(ent$to_column, "to_id")
  if (!(from_col %in% names(dt))) stop(sprintf("missing from_column '%s' (available: %s)", from_col, paste(names(dt), collapse = ", ")))
  if (!(to_col %in% names(dt))) stop(sprintf("missing to_column '%s'", to_col))
  score_col <- cust_chr(ent$score_column)
  evalue_col <- cust_chr(ent$evalue_column)
  if (!is.null(score_col) && !(score_col %in% names(dt))) stop(sprintf("missing score_column '%s'", score_col))
  if (!is.null(evalue_col) && !(evalue_col %in% names(dt))) stop(sprintf("missing evalue_column '%s'", evalue_col))
  max_targets <- suppressWarnings(as.integer(cust_num(ent$max_targets, 1)))
  if (is.na(max_targets) || max_targets < 1L) stop("max_targets must be a positive integer")
  max_evalue <- cust_num(ent$max_evalue, NA_real_)
  score_dir <- tolower(cust_chr(ent$score_direction, if (!is.null(evalue_col)) "min" else "max"))
  if (!(score_dir %in% c("min", "max"))) stop("score_direction must be 'min' or 'max'")
  from <- cust_clean_token(dt[[from_col]])
  to <- cust_clean_token(dt[[to_col]])
  keep <- !is.na(from) & !is.na(to)
  n_raw <- nrow(dt)
  raw_from_ids <- unique(from[!is.na(from)])
  base_idx <- which(keep)
  map_dt <- data.table::data.table(
    from_id = from[base_idx], to_id = to[base_idx], .orig = base_idx
  )
  if (nrow(map_dt) && !is.null(evalue_col)) {
    map_dt[, .evalue := suppressWarnings(as.numeric(dt[[evalue_col]][base_idx]))]
  }
  if (nrow(map_dt) && !is.null(score_col)) {
    map_dt[, .score := suppressWarnings(as.numeric(dt[[score_col]][base_idx]))]
  }
  if (nrow(map_dt) && !is.null(evalue_col) && !is.na(max_evalue)) {
    ok_ev <- is.na(map_dt$.evalue) | map_dt$.evalue <= max_evalue
    map_dt <- map_dt[ok_ev]
  }
  if (!nrow(map_dt)) {
    meta$status <- "skipped (no valid mapping rows after filtering)"
    meta$n_raw_pairs <- as.integer(n_raw); meta$n_pairs <- 0L
    meta$n_source_ids <- as.integer(length(raw_from_ids))
    meta$n_mapped_source_ids <- 0L
    meta$n_unmapped_source_ids <- as.integer(length(raw_from_ids))
    if (file.exists(map_file)) unlink(map_file)
    return(list(map = cust_mapping_empty(), meta = meta))
  }
  if (!is.null(evalue_col)) {
    data.table::setorderv(map_dt, c("from_id", ".evalue", ".orig"), c(1L, 1L, 1L), na.last = TRUE)
  } else if (!is.null(score_col)) {
    ord <- if (identical(score_dir, "min")) 1L else -1L
    data.table::setorderv(map_dt, c("from_id", ".score", ".orig"), c(1L, ord, 1L), na.last = TRUE)
  } else {
    data.table::setorderv(map_dt, c("from_id", ".orig"), c(1L, 1L))
  }
  map_dt <- map_dt[!duplicated(map_dt[, c("from_id", "to_id"), with = FALSE])]
  map_dt[, .rank := seq_len(.N), by = "from_id"]
  map_dt <- map_dt[.rank <= max_targets]
  out_dt <- unique(map_dt[, .(from_id, to_id)])
  data.table::setorder(out_dt, from_id, to_id)
  cust_write_mapping_file(out_dt, map_file)
  meta$status <- sprintf("ok (table mapping; %d pairs)", nrow(out_dt))
  meta$n_raw_pairs <- as.integer(n_raw)
  meta$n_pairs <- as.integer(nrow(out_dt))
  meta$n_source_ids <- as.integer(length(raw_from_ids))
  meta$n_mapped_source_ids <- as.integer(length(unique(map_dt$from_id)))
  meta$n_unmapped_source_ids <- as.integer(length(setdiff(raw_from_ids, unique(map_dt$from_id))))
  meta$n_target_ids <- as.integer(length(unique(out_dt$to_id)))
  meta$max_targets <- as.integer(max_targets)
  meta$score_column <- score_col
  meta$evalue_column <- evalue_col
  meta$score_direction <- if (!is.null(evalue_col) || !is.null(score_col)) score_dir else NULL
  meta$max_evalue <- if (is.na(max_evalue)) NULL else max_evalue
  meta$mapping_sha256 <- ann_or(ann_sha256_file(map_file), cust_sha256(map_file))
  meta$tool_version <- ann_tool_version_full()
  list(map = out_dt, meta = meta)
}

cust_run_diamond_mapping <- function(ent, id, root, raw_dir, cache_dir, mapping_dir) {
  map_file <- file.path(mapping_dir, paste0(id, ".tsv"))
  meta_file <- file.path(mapping_dir, paste0(id, ".meta.json"))
  file_rel <- file.path("id_mappings", paste0(id, ".tsv"))
  meta <- list(id = id, method = "diamond", file = file_rel, status = "failed (not run)")
  q_val <- cust_chr(ent$query_fasta)
  s_val <- cust_chr(ent$subject_fasta)
  if (is.null(q_val) || is.null(s_val)) {
    meta$status <- "failed (query_fasta and subject_fasta are required)"
    if (file.exists(map_file)) unlink(map_file)
    if (file.exists(meta_file)) unlink(meta_file)
    return(list(map = cust_mapping_empty(), meta = meta))
  }
  q_expected <- ann_scalar_chr(ent$query_sha256)
  if (!is.null(q_expected)) q_expected <- ann_norm_sha256(q_expected, paste0("id_mapping '", id, "' query_fasta"))
  s_expected <- ann_scalar_chr(ent$subject_sha256)
  if (!is.null(s_expected)) s_expected <- ann_norm_sha256(s_expected, paste0("id_mapping '", id, "' subject_fasta"))
  q_src <- cust_resolve_ref(root, raw_dir, q_val, ent$query_filename,
                            paste0("diamond_", id, "_query.faa"), min_bytes = 20,
                            timeout = cust_num(ent$timeout, 1800),
                            expected_sha256 = q_expected,
                            label = paste0("id_mapping '", id, "' query_fasta"))
  s_src <- cust_resolve_ref(root, raw_dir, s_val, ent$subject_filename,
                            paste0("diamond_", id, "_subject.faa"), min_bytes = 20,
                            timeout = cust_num(ent$timeout, 1800),
                            expected_sha256 = s_expected,
                            label = paste0("id_mapping '", id, "' subject_fasta"))
  release <- ann_scalar_chr(ent$.resolved_release)
  meta$query_fasta <- q_src$source
  meta$query_sha256 <- q_src$sha256
  meta$subject_fasta <- s_src$source
  meta$subject_sha256 <- s_src$sha256
  meta$source_release <- release
  if (isTRUE(q_src$ok)) {
    ann_prov_add(paste0("id_map:", id), ann_source_record(
      path = q_src$path,
      url = if (identical(q_src$source_type, "url")) q_src$source else NULL,
      release = release, release_source = if (!is.null(release)) "configured" else NULL,
      source_api = if (identical(q_src$source_type, "url")) "HTTP query FASTA" else "local query FASTA",
      role = "id_mapping_query_fasta", sha256 = q_src$sha256
    ))
  }
  if (isTRUE(s_src$ok)) {
    ann_prov_add(paste0("id_map:", id), ann_source_record(
      path = s_src$path,
      url = if (identical(s_src$source_type, "url")) s_src$source else NULL,
      release = release, release_source = if (!is.null(release)) "configured" else NULL,
      source_api = if (identical(s_src$source_type, "url")) "HTTP subject FASTA" else "local subject FASTA",
      role = "id_mapping_subject_fasta", sha256 = s_src$sha256
    ))
  }
  if (!isTRUE(q_src$ok) || !isTRUE(s_src$ok)) {
    meta$status <- sprintf("failed (query: %s; subject: %s)", q_src$status, s_src$status)
    if (file.exists(map_file)) unlink(map_file)
    if (file.exists(meta_file)) unlink(meta_file)
    return(list(map = cust_mapping_empty(), meta = meta))
  }
  cmd_name <- cust_chr(ent$executable, "diamond")
  cmd_path <- if (grepl("^(/|[A-Za-z]:)", cmd_name) || grepl("[/\\\\]", cmd_name)) cmd_name else Sys.which(cmd_name)
  if (is.null(cmd_path) || !nzchar(cmd_path) || !file.exists(cmd_path)) {
    meta$status <- sprintf("skipped (diamond executable not found: %s)", cmd_name)
    meta$tool <- cmd_name
    meta$tool_version <- NA_character_
    if (file.exists(map_file)) unlink(map_file)
    if (file.exists(meta_file)) unlink(meta_file)
    return(list(map = cust_mapping_empty(), meta = meta))
  }
  params <- list(
    evalue = cust_num(ent$evalue, 1e-5),
    max_targets = suppressWarnings(as.integer(cust_num(ent$max_targets, 1))),
    threads = suppressWarnings(as.integer(cust_num(ent$threads, 1))),
    mode = tolower(cust_chr(ent$mode, "fast")),
    query_id_strip = cust_chr(ent$query_id_strip, ""),
    subject_id_strip = cust_chr(ent$subject_id_strip, ""),
    extra_args = if (is.null(ent$extra_args)) character() else as.character(unlist(ent$extra_args))
  )
  if (is.na(params$max_targets) || params$max_targets < 1L) stop("max_targets must be a positive integer")
  if (is.na(params$threads) || params$threads < 1L) params$threads <- 1L
  if (!(params$mode %in% c("fast", "mid-sensitive", "sensitive", "more-sensitive", "very-sensitive"))) {
    stop(sprintf("unsupported diamond mode '%s'", params$mode))
  }
  tool_version <- NULL
  cmd_sha <- cust_sha256(cmd_path)
  sig_payload <- list(query_sha256 = q_src$sha256, subject_sha256 = s_src$sha256,
                      executable_sha256 = cmd_sha, params = params)
  signature <- cust_sha256_text(jsonlite::toJSON(sig_payload, auto_unbox = TRUE,
                                                 null = "null", na = "null"))
  meta$tool <- cmd_name
  meta$signature <- signature
  meta$params <- params
  if (file.exists(map_file) && file.exists(meta_file)) {
    cached_meta <- tryCatch(jsonlite::fromJSON(meta_file, simplifyVector = FALSE),
                            error = function(e) NULL)
    if (is.list(cached_meta) && identical(cached_meta$signature, signature) &&
        identical(cached_meta$status, "ok (diamond)")) {
      cached_map <- tryCatch(
        data.table::fread(map_file, sep = "\t", header = TRUE, colClasses = "character",
                          data.table = TRUE, showProgress = FALSE),
        error = function(e) NULL
      )
      if (!is.null(cached_map) && all(c("from_id", "to_id") %in% names(cached_map))) {
        cached_meta$file <- file_rel
        cached_meta$cache_hit <- TRUE
        cached_map <- unique(data.table::data.table(from_id = as.character(cached_map$from_id),
                                                    to_id = as.character(cached_map$to_id)))
        return(list(map = cached_map, meta = cached_meta))
      }
    }
  }
  tool_version <- cust_tool_version(cmd_path)
  meta$tool_version <- tool_version
  # Remove stale outputs before a fresh DIAMOND run.
  if (file.exists(map_file)) unlink(map_file)
  if (file.exists(meta_file)) unlink(meta_file)

  query_ids <- tryCatch(cust_fasta_ids(q_src$path, params$query_id_strip),
                        error = function(e) stop(sprintf("cannot parse query FASTA: %s", conditionMessage(e))))
  work_dir <- file.path(raw_dir, paste0("diamond_", gsub("[^A-Za-z0-9_.-]+", "_", id)))
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  db_prefix <- file.path(work_dir, "db")
  raw_out <- file.path(work_dir, "hits.tsv")
  makedb_log <- file.path(work_dir, "makedb.log")
  blast_log <- file.path(work_dir, "blastp.log")
  unlink(paste0(db_prefix, c(".dmnd", ".log", "")))
  unlink(raw_out)

  makedb_args <- c("makedb", "--in", shQuote(s_src$path), "-d", shQuote(db_prefix),
                   "--threads", as.character(params$threads), "--quiet")
  st <- suppressWarnings(system2(cmd_path, args = makedb_args, stdout = makedb_log, stderr = makedb_log))
  db_ready <- file.exists(paste0(db_prefix, ".dmnd")) || file.exists(db_prefix)
  if (!identical(as.integer(st), 0L) || !db_ready) {
    tail_msg <- cust_log_tail(makedb_log)
    meta$status <- sprintf("failed (diamond makedb exit %s%s)", as.character(st),
                           if (nzchar(tail_msg)) paste0(": ", tail_msg) else "")
    return(list(map = cust_mapping_empty(), meta = meta))
  }
  mode_flag <- switch(params$mode,
                      "fast" = "--fast", "mid-sensitive" = "--mid-sensitive",
                      "sensitive" = "--sensitive", "more-sensitive" = "--more-sensitive",
                      "very-sensitive" = "--very-sensitive", "--fast")
  blast_args <- c(
    "blastp", "--query", shQuote(q_src$path), "--db", shQuote(db_prefix),
    "--out", shQuote(raw_out), "--outfmt", "6", "qseqid", "sseqid", "pident",
    "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send",
    "evalue", "bitscore", "--evalue", format(params$evalue, scientific = FALSE),
    "--max-target-seqs", as.character(params$max_targets),
    "--threads", as.character(params$threads), "--quiet", mode_flag,
    params$extra_args
  )
  st2 <- suppressWarnings(system2(cmd_path, args = blast_args, stdout = blast_log, stderr = blast_log))
  if (!identical(as.integer(st2), 0L)) {
    tail_msg <- cust_log_tail(blast_log)
    meta$status <- sprintf("failed (diamond blastp exit %s%s)", as.character(st2),
                           if (nzchar(tail_msg)) paste0(": ", tail_msg) else "")
    return(list(map = cust_mapping_empty(), meta = meta))
  }
  if (!file.exists(raw_out)) writeLines(character(), raw_out)
  hit_cols <- c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
                "qstart", "qend", "sstart", "send", "evalue", "bitscore")
  hits <- tryCatch(
    data.table::fread(raw_out, sep = "\t", header = FALSE, col.names = hit_cols,
                      colClasses = "character", data.table = TRUE,
                      showProgress = FALSE, fill = TRUE),
    error = function(e) stop(sprintf("cannot parse diamond hits: %s", conditionMessage(e)))
  )
  if (!nrow(hits)) {
    out_dt <- cust_mapping_empty()
  } else {
    from_id <- trimws(as.character(hits$qseqid))
    to_id <- trimws(as.character(hits$sseqid))
    if (nzchar(params$query_id_strip)) {
      from_id <- tryCatch(sub(params$query_id_strip, "", from_id),
                          error = function(e) stop(sprintf("invalid query_id_strip regex: %s", conditionMessage(e))))
    }
    if (nzchar(params$subject_id_strip)) {
      to_id <- tryCatch(sub(params$subject_id_strip, "", to_id),
                        error = function(e) stop(sprintf("invalid subject_id_strip regex: %s", conditionMessage(e))))
    }
    hits[, from_id := from_id]
    hits[, to_id := to_id]
    hits[, .evalue := suppressWarnings(as.numeric(evalue))]
    hits[, .bitscore := suppressWarnings(as.numeric(bitscore))]
    hits[, .orig := seq_len(.N)]
    keep <- nzchar(hits$from_id) & nzchar(hits$to_id)
    hits <- hits[keep]
    if (nrow(hits)) {
      data.table::setorderv(hits, c("from_id", ".evalue", ".bitscore", ".orig"),
                            c(1L, 1L, -1L, 1L), na.last = TRUE)
      hits <- hits[!duplicated(hits[, c("from_id", "to_id"), with = FALSE])]
      hits[, .rank := seq_len(.N), by = "from_id"]
      hits <- hits[.rank <= params$max_targets]
      out_dt <- unique(hits[, .(from_id, to_id)])
      data.table::setorder(out_dt, from_id, to_id)
    } else {
      out_dt <- cust_mapping_empty()
    }
  }
  cust_write_mapping_file(out_dt, map_file)
  meta$status <- "ok (diamond)"
  meta$file_sha256 <- ann_or(ann_sha256_file(map_file), cust_sha256(map_file))
  meta$tool_version_full <- ann_tool_version_full(extra = paste0(ann_or(meta$tool, "diamond"), " ", ann_or(meta$tool_version, "")))
  meta$n_pairs <- as.integer(nrow(out_dt))
  meta$n_query_genes <- as.integer(length(unique(query_ids)))
  meta$n_source_ids <- as.integer(length(unique(out_dt$from_id)))
  meta$n_mapped_query_genes <- as.integer(length(intersect(unique(query_ids), unique(out_dt$from_id))))
  meta$n_unmapped_query_genes <- as.integer(length(setdiff(unique(query_ids), unique(out_dt$from_id))))
  meta$n_target_ids <- as.integer(length(unique(out_dt$to_id)))
  meta$max_targets <- as.integer(params$max_targets)
  write_json_file(meta, meta_file)
  list(map = out_dt, meta = meta)
}

cust_build_id_mappings <- function(root, org, raw_dir, cache_dir) {
  entries <- cust_list(if (is.null(org$id_mappings)) org$id_mapping else org$id_mappings)
  mapping_dir <- file.path(cache_dir, "id_mappings")
  results <- list(); statuses <- list()
  if (!length(entries)) return(list(results = results, statuses = statuses))
  dir.create(mapping_dir, recursive = TRUE, showWarnings = FALSE)
  seen <- character()
  for (idx in seq_along(entries)) {
    ent <- entries[[idx]]
    if (!is.list(ent)) {
      warning(sprintf("id_mappings[%d] is not a mapping; skipped", idx))
      next
    }
    id <- cust_chr(ent$id)
    if (is.null(id)) {
      warning(sprintf("id_mappings[%d] has no id; skipped", idx))
      next
    }
    if (id %in% seen) {
      warning(sprintf("duplicate id mapping id '%s'; keeping first", id))
      next
    }
    seen <- c(seen, id)
    method <- tolower(cust_chr(ent$method, "table"))
    file_rel <- file.path("id_mappings", paste0(id, ".tsv"))
    ent_pinned <- ent
    # Resolve profile-level release/checksum pins for this mapping id.
    ent_pinned$.resolved_release <- ann_pin_release(org, id, explicit = ent$release,
                                                    numeric_only = FALSE)
    if (identical(method, "table")) {
      configured_urls <- unique(Filter(Negate(is.null), list(
        ann_scalar_chr(ent$url), ann_scalar_chr(ent$path)
      )))
      pins_sha <- ann_pin_sha256(
        org, keys = c(id, paste0("id_mapping:", id), "id_mapping"),
        urls = unique(c(ann_scalar_chr(ent$url), basename(ann_scalar_chr(ent$url) %||% ""))),
        explicit = ent$sha256, label = paste0("id_mapping '", id, "' source")
      )
      ent_pinned$sha256 <- pins_sha
      p <- ann_pins_map(org)
      if (is.list(p$urls) && id %in% names(p$urls)) {
        pin_u <- ann_pin_url(org, id, configured = configured_urls)
        ent_pinned$url <- pin_u
        ent_pinned$path <- NULL
      }
    } else if (identical(method, "diamond")) {
      ent_pinned$query_sha256 <- ann_pin_sha256(
        org, keys = c(paste0(id, ":query"), id, "id_mapping_query"),
        urls = unique(c(ann_scalar_chr(ent$query_fasta) %||% "",
                        basename(ann_scalar_chr(ent$query_fasta) %||% ""))),
        explicit = ent$query_sha256,
        label = paste0("id_mapping '", id, "' query_fasta")
      ) %||% ann_scalar_chr(ent$query_sha256)
      ent_pinned$subject_sha256 <- ann_pin_sha256(
        org, keys = c(paste0(id, ":subject"), id, "id_mapping_subject"),
        urls = unique(c(ann_scalar_chr(ent$subject_fasta) %||% "",
                        basename(ann_scalar_chr(ent$subject_fasta) %||% ""))),
        explicit = ent$subject_sha256,
        label = paste0("id_mapping '", id, "' subject_fasta")
      ) %||% ann_scalar_chr(ent$subject_sha256)
    }
    res <- tryCatch({
      if (identical(method, "table")) {
        cust_run_table_mapping(ent_pinned, id, root, raw_dir, cache_dir, mapping_dir)
      } else if (identical(method, "diamond")) {
        cust_run_diamond_mapping(ent_pinned, id, root, raw_dir, cache_dir, mapping_dir)
      } else {
        if (file.exists(file.path(mapping_dir, paste0(id, ".tsv")))) {
          unlink(file.path(mapping_dir, paste0(id, ".tsv")))
        }
        if (file.exists(file.path(mapping_dir, paste0(id, ".meta.json")))) {
          unlink(file.path(mapping_dir, paste0(id, ".meta.json")))
        }
        list(map = cust_mapping_empty(),
             meta = list(id = id, method = method, file = file_rel,
                         status = sprintf("failed (unsupported id mapping method '%s')", method)))
      }
    }, error = function(e) {
      if (is_annotation_pin_error(e)) stop(e)
      if (file.exists(file.path(mapping_dir, paste0(id, ".tsv")))) {
        unlink(file.path(mapping_dir, paste0(id, ".tsv")))
      }
      if (file.exists(file.path(mapping_dir, paste0(id, ".meta.json")))) {
        unlink(file.path(mapping_dir, paste0(id, ".meta.json")))
      }
      list(map = cust_mapping_empty(),
           meta = list(id = id, method = method, file = file_rel,
                       status = sprintf("failed (%s)", conditionMessage(e))))
    })
    res$meta$id <- id
    res$meta$method <- method
    res$meta$file <- file_rel
    if (is.null(res$meta$tool_version_full)) res$meta$tool_version_full <- ann_tool_version_full()
    res$meta$provenance <- ann_prov_summary(
      paste0("id_map:", id), res$meta,
      collection_rel = if (file.exists(file.path(cache_dir, file_rel))) file_rel else NULL,
      collection_path = file.path(cache_dir, file_rel)
    )
    results[[id]] <- res
    statuses[[id]] <- res$meta
    annotation_log(sprintf("ID mapping '%s' (%s): %s", id, method, res$meta$status))
  }
  list(results = results, statuses = statuses)
}

cust_build_custom_gene_sets <- function(root, org, lookup, raw_dir, cache_dir, id_map_results) {
  entries <- cust_list(org$custom_gene_sets)
  sets_dir <- file.path(cache_dir, "sets")
  statuses <- list()
  if (!length(entries)) return(list(statuses = statuses))
  dir.create(sets_dir, recursive = TRUE, showWarnings = FALSE)
  seen <- character()
  for (idx in seq_along(entries)) {
    ent <- entries[[idx]]
    if (!is.list(ent)) {
      warning(sprintf("custom_gene_sets[%d] is not a mapping; skipped", idx))
      next
    }
    id <- cust_chr(ent$id)
    if (is.null(id)) {
      warning(sprintf("custom_gene_sets[%d] has no id; skipped", idx))
      next
    }
    target_file <- file.path(sets_dir, paste0(id, ".tsv.gz"))
    fmt_raw <- tolower(cust_chr(ent$format, "term2gene"))
    fmt <- if (fmt_raw %in% c("go_annotation", "gene_go")) "go_annotation" else fmt_raw
    is_go <- identical(fmt, "go_annotation")
    safe_id <- gsub("[^A-Za-z0-9_.-]+", "_", id)
    base_meta <- list(id = id, label = cust_chr(ent$label, id),
                      format = fmt,
                      namespace = cust_chr(ent$namespace, if (is_go) "GO" else id))
    if (id %in% seen) {
      warning(sprintf("duplicate custom gene set id '%s'; keeping first", id))
      next
    }
    seen <- c(seen, id)
    if (id %in% CUSTOM_RESERVED_COLLECTIONS) {
      statuses[[id]] <- c(base_meta, list(
        status = sprintf("failed (custom gene set id '%s' collides with a built-in collection)", id),
        n_terms = 0L, n_genes = 0L, n_pairs = 0L))
      if (file.exists(target_file)) unlink(target_file)
      annotation_log(sprintf("Custom gene set '%s': %s", id, statuses[[id]]$status))
      next
    }
    p_map <- ann_pins_map(org)
    release <- ann_pin_release(org, id, explicit = ent$release, numeric_only = FALSE)
    desc_source <- NULL
    desc_meta <- list()
    parsed_desc <- NULL
    if (is_go) {
      if (!is.null(cust_chr(ent$annotation)) &&
          (!is.null(cust_chr(ent$path)) || !is.null(cust_chr(ent$url)))) {
        stop(sprintf("GO annotation collection '%s': use annotation or path/url, not both", id))
      }
      ann_ref <- cust_go_ref_spec(ent$annotation,
                                  paste0("GO annotation collection '", id, "' annotation"))
      if (is.null(ann_ref)) {
        if (!is.null(cust_chr(ent$path)) && !is.null(cust_chr(ent$url))) {
          stop(sprintf("GO annotation collection '%s': use only one of path or url", id))
        }
        ann_ref <- list(path = cust_chr(ent$path), url = cust_chr(ent$url),
                        filename = cust_chr(ent$filename), sha256 = NULL)
      }
      if (is.null(ann_ref) || (is.null(ann_ref$path) && is.null(ann_ref$url))) {
        stop(sprintf("GO annotation collection '%s': annotation file path or URL is required", id))
      }
      if (is.null(ann_ref$filename)) ann_ref$filename <- cust_chr(ent$filename)
      ann_configured <- unique(Filter(Negate(is.null), list(
        ann_scalar_chr(ann_ref$url), ann_scalar_chr(ann_ref$path)
      )))
      pin_u <- cust_resolve_url_pin_optional(
        org, c(id, paste0(id, ":annotation")), configured = ann_configured,
        label = paste0("custom gene set '", id, "' annotation"))
      s_path <- ann_ref$path
      s_url <- ann_ref$url
      if (!is.null(pin_u)) {
        s_url <- pin_u
        s_path <- NULL
      }
      explicit_ann <- cust_merge_sha_pins(
        list(ent$annotation_sha256, ent$sha256, ann_ref$sha256),
        paste0("GO annotation collection '", id, "' annotation"))
      expected_sha <- ann_pin_sha256(
        org,
        keys = c(id, paste0("custom:", id), paste0("custom_gene_set:", id),
                 paste0(id, ":annotation"), "custom_gene_sets"),
        urls = unique(c(ann_scalar_chr(s_url) %||% "",
                        ann_scalar_chr(ann_ref$url) %||% "",
                        basename(ann_scalar_chr(ann_ref$url) %||% ""))),
        explicit = explicit_ann,
        label = paste0("GO annotation collection '", id, "' annotation")
      )
      if (!is.null(ent$descriptions) && !is.null(ent$description)) {
        d1 <- cust_go_ref_spec(ent$descriptions, paste0("GO annotation collection '", id, "' descriptions"))
        d2 <- cust_go_ref_spec(ent$description, paste0("GO annotation collection '", id, "' description"))
        if (!identical(d1, d2)) {
          stop(sprintf("GO annotation collection '%s': use only one of descriptions or description", id))
        }
      }
      desc_ref <- cust_go_ref_spec(ann_or(ent$descriptions, ent$description),
                                   paste0("GO annotation collection '", id, "' descriptions"))
      if (!is.null(desc_ref)) {
        if (is.null(desc_ref$filename)) {
          desc_ref$filename <- cust_chr(ent$descriptions_filename)
        }
        desc_configured <- unique(Filter(Negate(is.null), list(
          ann_scalar_chr(desc_ref$url), ann_scalar_chr(desc_ref$path)
        )))
        pin_d <- cust_resolve_url_pin_optional(
          org,
          c(paste0(id, ":descriptions"), paste0(id, ":description")),
          configured = desc_configured,
          label = paste0("custom gene set '", id, "' descriptions"))
        d_path <- desc_ref$path
        d_url <- desc_ref$url
        if (!is.null(pin_d)) {
          d_url <- pin_d
          d_path <- NULL
        }
        explicit_desc <- cust_merge_sha_pins(
          list(ent$descriptions_sha256, ent$description_sha256, desc_ref$sha256),
          paste0("GO annotation collection '", id, "' descriptions"))
        expected_desc <- ann_pin_sha256(
          org,
          keys = c(paste0(id, ":descriptions"), paste0(id, ":description")),
          urls = unique(c(ann_scalar_chr(d_url) %||% "",
                          ann_scalar_chr(desc_ref$url) %||% "",
                          basename(ann_scalar_chr(desc_ref$url) %||% ""))),
          explicit = explicit_desc,
          label = paste0("GO annotation collection '", id, "' descriptions")
        )
        desc_source <- cust_resolve_source(
          root, raw_dir, d_path, d_url, desc_ref$filename,
          paste0("go_descriptions_", safe_id, ".tsv"), min_bytes = 5,
          timeout = cust_num(ent$timeout, 1800),
          expected_sha256 = expected_desc,
          label = paste0("GO descriptions for '", id, "'")
        )
        desc_meta <- list(
          descriptions_file = desc_source$source,
          descriptions_type = desc_source$source_type,
          descriptions_url = if (identical(desc_source$source_type, "url")) desc_source$source else NULL,
          descriptions_sha256 = desc_source$sha256,
          descriptions_bytes = desc_source$bytes,
          descriptions_release = release,
          descriptions_fetched_utc = desc_source$fetched_utc,
          descriptions_mtime_utc = cust_go_file_mtime_utc(desc_source$path)
        )
        if (isTRUE(desc_source$ok)) {
          ann_prov_add(id, ann_source_record(
            path = desc_source$path,
            url = if (identical(desc_source$source_type, "url")) desc_source$source else NULL,
            release = release,
            release_source = if (!is.null(release)) "configured" else NULL,
            source_api = if (identical(desc_source$source_type, "url")) "HTTP GO term descriptions" else "local GO term descriptions",
            role = "go_descriptions_source",
            label = "GO descriptions",
            sha256 = desc_source$sha256
          ))
        }
      }
      source <- cust_resolve_source(
        root, raw_dir, s_path, s_url, ann_ref$filename,
        paste0("go_annotation_", safe_id, ".tsv"), min_bytes = 10,
        timeout = cust_num(ent$timeout, 1800),
        expected_sha256 = expected_sha,
        label = paste0("GO annotation collection '", id, "' annotation")
      )
    } else {
      expected_sha <- ann_pin_sha256(
        org, keys = c(id, paste0("custom:", id), paste0("custom_gene_set:", id),
                      "custom_gene_sets"),
        urls = unique(c(ann_scalar_chr(ent$url) %||% "", basename(ann_scalar_chr(ent$url) %||% ""))),
        explicit = ent$sha256, label = paste0("custom gene set '", id, "'")
      )
      s_path <- ent$path
      s_url <- ent$url
      if (is.list(p_map$urls) && id %in% names(p_map$urls)) {
        configured_urls <- unique(Filter(Negate(is.null), list(
          ann_scalar_chr(ent$url), ann_scalar_chr(ent$path)
        )))
        pin_u <- ann_pin_url(org, id, configured = configured_urls)
        s_url <- pin_u
        s_path <- NULL
      }
      source <- cust_resolve_source(
        root, raw_dir, s_path, s_url, ent$filename,
        paste0("custom_set_", id, ".tsv"), min_bytes = 10,
        timeout = cust_num(ent$timeout, 1800),
        expected_sha256 = expected_sha,
        label = paste0("custom gene set '", id, "'")
      )
    }
    meta <- c(base_meta, list(
      source_file = source$source,
      source_type = source$source_type,
      source_url = if (identical(source$source_type, "url")) source$source else NULL,
      source_sha256 = source$sha256,
      source_bytes = source$bytes,
      source_release = release,
      source_fetched_utc = source$fetched_utc,
      source_mtime_utc = cust_go_file_mtime_utc(source$path),
      tool_version = ann_tool_version_full(),
      id_map = cust_chr(if (is.null(ent$id_map)) ent$id_mapping else ent$id_map),
      status = "failed (not run)"
    ))
    if (length(desc_meta)) meta <- c(meta, desc_meta)
    if (isTRUE(source$ok)) {
      ann_prov_add(id, ann_source_record(
        path = source$path,
        url = if (identical(source$source_type, "url")) source$source else NULL,
        release = release,
        release_source = if (!is.null(release)) "configured" else NULL,
        source_api = if (identical(source$source_type, "url")) {
          if (is_go) "HTTP GO annotation table" else "HTTP custom collection"
        } else {
          if (is_go) "local GO annotation table" else "local custom collection"
        },
        role = if (is_go) "go_annotation_source" else "custom_gene_set_source",
        sha256 = source$sha256
      ))
    }
    if (!isTRUE(source$ok)) {
      meta$status <- paste0("failed (", source$status, ")")
      meta$n_terms <- 0L; meta$n_genes <- 0L; meta$n_pairs <- 0L
      statuses[[id]] <- meta
      if (file.exists(target_file)) unlink(target_file)
      annotation_log(sprintf("Custom gene set '%s': %s", id, meta$status))
      next
    }
    if (!is.null(desc_source) && !isTRUE(desc_source$ok)) {
      meta$status <- paste0("failed (GO descriptions: ", desc_source$status, ")")
      meta$n_terms <- 0L; meta$n_genes <- 0L; meta$n_pairs <- 0L
      statuses[[id]] <- meta
      if (file.exists(target_file)) unlink(target_file)
      annotation_log(sprintf("Custom gene set '%s': %s", id, meta$status))
      next
    }
    parsed <- tryCatch({
      if (is_go) {
        if (!is.null(desc_source)) {
          parsed_desc <- cust_parse_go_descriptions(desc_source$path, ent, id)
          meta$n_descriptions_rows <- as.integer(parsed_desc$n_rows)
          meta$n_descriptions_invalid_rows <- as.integer(parsed_desc$n_invalid_rows)
          meta$n_descriptions_invalid_go_ids <- as.integer(parsed_desc$n_invalid_go_ids)
          meta$n_descriptions_empty <- as.integer(parsed_desc$n_empty_descriptions)
          meta$n_descriptions_duplicates <- as.integer(parsed_desc$n_duplicate_terms)
          meta$n_descriptions_conflicts <- as.integer(parsed_desc$n_conflicting_descriptions)
          meta$n_descriptions_terms <- as.integer(parsed_desc$n_terms)
          if (length(parsed_desc$warnings)) {
            meta$descriptions_warnings <- as.list(utils::head(parsed_desc$warnings, 20))
          }
        }
        cust_parse_go_annotation_rows(
          source$path, ent, id,
          descriptions_map = if (!is.null(parsed_desc)) parsed_desc$map else NULL
        )
      } else {
        cust_parse_custom_set_rows(ent, source$path, id)
      }
    }, error = function(e) list(.error = conditionMessage(e)))
    if (!is.null(parsed$.error)) {
      meta$status <- paste0("failed (", parsed$.error, ")")
      meta$n_terms <- 0L; meta$n_genes <- 0L; meta$n_pairs <- 0L
      statuses[[id]] <- meta
      if (file.exists(target_file)) unlink(target_file)
      annotation_log(sprintf("Custom gene set '%s': %s", id, meta$status))
      next
    }
    if (!is.null(parsed$n_invalid)) meta$n_invalid_rows <- as.integer(parsed$n_invalid)
    if (!is.null(parsed$n_filter_dropped)) meta$n_filter_dropped <- as.integer(parsed$n_filter_dropped)
    if (!is.null(ent$filter_column)) meta$filter_column <- cust_chr(ent$filter_column)
    if (is_go) {
      for (k in c("n_invalid_go_ids", "n_empty_genes", "n_empty_terms",
                  "n_empty_term_tokens", "n_duplicate_terms",
                  "n_cross_row_duplicates", "n_terms_with_description",
                  "n_terms_missing_description")) {
        if (!is.null(parsed[[k]])) meta[[k]] <- as.integer(parsed[[k]])
      }
      if (!is.null(parsed$missing_description_examples)) {
        meta$missing_description_examples <- parsed$missing_description_examples
      }
      if (length(parsed$warnings)) {
        meta$parse_warnings <- as.list(utils::head(parsed$warnings, 20))
      }
      if (!is.null(parsed$n_rows)) meta$n_source_rows <- as.integer(parsed$n_rows)
    }
    rows <- parsed$rows
    if (is_go && !is.null(parsed_desc)) {
      ann_terms <- unique(as.character(rows$term_id))
      desc_terms <- names(parsed_desc$map)
      meta$n_descriptions_unused <- as.integer(length(setdiff(desc_terms, ann_terms)))
    }
    if (!nrow(rows)) {
      # Check whether this is an empty source/filter result or parse-level failure.
      if (is_go) {
        if (!is.null(parsed$n_rows) && parsed$n_rows == 0L) {
          meta$status <- "skipped (empty GO annotation table: 0 rows)"
        } else {
          meta$status <- sprintf(paste0(
            "skipped (no valid gene-GO rows: rows=%d, invalid rows=%d, ",
            "empty genes=%d, empty terms=%d, invalid GO ids=%d)"),
            as.integer(parsed$n_rows %||% 0L),
            as.integer(parsed$n_invalid_rows %||% 0L),
            as.integer(parsed$n_empty_genes %||% 0L),
            as.integer(parsed$n_empty_terms %||% 0L),
            as.integer(parsed$n_invalid_go_ids %||% 0L))
        }
      } else if (!is.null(parsed$n_rows) && parsed$n_rows == 0L) {
        meta$status <- "skipped (empty source table: 0 rows)"
      } else if (!is.null(parsed$n_filter_dropped) && parsed$n_filter_dropped > 0L) {
        meta$status <- sprintf("skipped (filter matched 0 rows: column=%s)", cust_chr(ent$filter_column, "?"))
      } else {
        meta$status <- "skipped (no valid term-gene rows)"
      }
      meta$n_terms <- 0L; meta$n_genes <- 0L; meta$n_pairs <- 0L
      meta$n_source_genes <- 0L; meta$n_mapped_source_genes <- 0L
      meta$n_unmapped_source_genes <- 0L
      statuses[[id]] <- meta
      if (file.exists(target_file)) unlink(target_file)
      annotation_log(sprintf("Custom gene set '%s': %s", id, meta$status))
      next
    }
    map_id <- meta$id_map
    map_dt <- NULL
    if (!is.null(map_id)) {
      mr <- id_map_results[[map_id]]
      if (is.null(mr) || !is.list(mr) || !startsWith(tolower(cust_chr(mr$meta$status, "")), "ok")) {
        why <- if (is.null(mr)) "mapping not configured" else cust_chr(mr$meta$status, "not available")
        meta$status <- sprintf("failed (id mapping '%s' unavailable: %s)", map_id, why)
        meta$n_terms <- 0L; meta$n_genes <- 0L; meta$n_pairs <- 0L
        statuses[[id]] <- meta
        if (file.exists(target_file)) unlink(target_file)
        annotation_log(sprintf("Custom gene set '%s': %s", id, meta$status))
        next
      }
      map_dt <- mr$map
      if (is.null(map_dt) || !nrow(map_dt)) {
        meta$status <- sprintf("skipped (id mapping '%s' produced 0 pairs)", map_id)
        meta$n_terms <- 0L; meta$n_genes <- 0L; meta$n_pairs <- 0L
        statuses[[id]] <- meta
        if (file.exists(target_file)) unlink(target_file)
        annotation_log(sprintf("Custom gene set '%s': %s", id, meta$status))
        next
      }
    }
    source_genes <- unique(rows$gene_raw)
    if (!is.null(map_dt)) {
      map_use <- data.table::as.data.table(map_dt)[, .(from_id = as.character(from_id), to_id = as.character(to_id))]
      joined <- merge(rows, map_use, by.x = "gene_raw", by.y = "from_id",
                      all.x = FALSE, allow.cartesian = TRUE, sort = FALSE)
      target_ids <- as.character(joined$to_id)
    } else {
      joined <- data.table::copy(rows)
      joined[, to_id := gene_raw]
      target_ids <- as.character(joined$gene_raw)
    }
    if (!nrow(joined)) {
      meta$status <- if (!is.null(map_id)) sprintf("skipped (no source genes matched id mapping '%s')", map_id) else "skipped (no rows after mapping)"
      meta$n_terms <- 0L; meta$n_genes <- 0L; meta$n_pairs <- 0L
      meta$n_source_genes <- as.integer(length(source_genes))
      meta$n_mapped_source_genes <- 0L
      meta$n_unmapped_source_genes <- as.integer(length(source_genes))
      meta$unmapped_examples <- as.list(utils::head(sort(source_genes), 10))
      statuses[[id]] <- meta
      if (file.exists(target_file)) unlink(target_file)
      annotation_log(sprintf("Custom gene set '%s': %s", id, meta$status))
      next
    }
    joined[, gene_id := lookup_ids(lookup, target_ids)]
    mapped_source_genes <- unique(joined$gene_raw[!is.na(joined$gene_id) & nzchar(joined$gene_id)])
    unmapped_source <- setdiff(source_genes, mapped_source_genes)
    meta$n_source_genes <- as.integer(length(source_genes))
    meta$n_mapped_source_genes <- as.integer(length(mapped_source_genes))
    meta$n_unmapped_source_genes <- as.integer(length(unmapped_source))
    meta$mapping_fraction <- if (length(source_genes)) length(mapped_source_genes) / length(source_genes) else NA_real_
    if (length(unmapped_source)) meta$unmapped_examples <- as.list(utils::head(sort(unmapped_source), 10))
    final <- joined[!is.na(gene_id) & nzchar(gene_id) & !is.na(term_id) & nzchar(term_id),
                    .(term_id = as.character(term_id),
                      term_name = as.character(term_name),
                      namespace = as.character(namespace),
                      gene_id = as.character(gene_id))]
    if (!nrow(final)) {
      meta$status <- if (!is.null(map_id)) sprintf("skipped (0 source genes matched annotation after id mapping '%s')", map_id) else "skipped (0 source genes matched annotation)"
      meta$n_terms <- 0L; meta$n_genes <- 0L; meta$n_pairs <- 0L
      statuses[[id]] <- meta
      if (file.exists(target_file)) unlink(target_file)
      annotation_log(sprintf("Custom gene set '%s': %s", id, meta$status))
      next
    }
    st <- write_sets_tsv(as.data.frame(final), target_file)
    meta$status <- if (!is.null(map_id)) sprintf("ok (custom %s; projected via %s)", meta$format, map_id) else sprintf("ok (custom %s)", meta$format)
    meta$n_terms <- as.integer(st$n_terms)
    meta$n_genes <- as.integer(st$n_genes)
    meta$n_pairs <- as.integer(st$n_pairs)
    meta$n_target_genes <- as.integer(length(unique(final$gene_id)))
    if (!is.null(map_id)) {
      map_meta <- id_map_results[[map_id]]$meta
      map_tool <- ann_or(ann_scalar_chr(map_meta$tool_version_full),
                         ann_scalar_chr(map_meta$tool_version))
      ann_prov_add(id, ann_source_record(
        path = NULL,
        source_api = paste0("ID mapping projection via '", map_id, "'"),
        role = "id_mapping_projection",
        release = ann_scalar_chr(map_meta$source_release),
        release_source = if (!is.null(ann_scalar_chr(map_meta$source_release))) "projection_mapping" else NULL,
        sha256 = ann_scalar_chr(map_meta$mapping_sha256),
        tool_version = ann_tool_version_full(extra = map_tool),
        extra = list(mapping_id = map_id, mapping_file = map_meta$file,
                     mapping_status = map_meta$status)
      ))
      if (!is.null(map_tool) && nzchar(map_tool)) {
        meta$tool_version <- paste(meta$tool_version, map_tool, sep = "; ")
      }
    }
    statuses[[id]] <- meta
    annotation_log(sprintf("Custom gene set '%s' (%s): %d terms, %d genes, %d pairs; source genes mapped %d/%d",
                           id, meta$format, st$n_terms, st$n_genes, st$n_pairs,
                           length(mapped_source_genes), length(source_genes)))
  }
  list(statuses = statuses)
}

# ---------------------------------------------------------------------------
# Top-level builder
# ---------------------------------------------------------------------------
build_annotation_resources <- function(root, org, gmt_path = NULL, force = FALSE) {
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  ann_prov_reset(root)
  cache_dir <- organism_cache_dir(root, org)
  raw_dir <- raw_cache_dir(root)
  sets_dir <- file.path(cache_dir, "sets")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(sets_dir, recursive = TRUE, showWarnings = FALSE)
  annotation_log(sprintf("Organism profile '%s' (code=%s, kingdom=%s, legacy=%s)",
                         if (is.null(org$profile_key)) org$code else org$profile_key,
                         org$code, if (is.null(org$kingdom)) "unknown" else org$kingdom,
                         if (isTRUE(org$legacy)) "true" else "false"))

  ann <- build_generic_annotation(root, org, raw_dir, cache_dir, force = force)
  lookup <- build_id_lookup(ann)
  gs <- as.character(unlist(org$gene_sets))
  collection_status <- list()
  id_mapping_res <- tryCatch(
    cust_build_id_mappings(root, org, raw_dir, cache_dir),
    error = function(e) {
      if (is_annotation_pin_error(e)) stop(e)
      warning("ID mapping block failed: ", conditionMessage(e))
      list(results = list(), statuses = list())
    }
  )

  func_res <- tryCatch(load_amaranth_functional_sources(org, ann, lookup, raw_dir, sets_dir),
                       error = function(e) {
                         if (is_annotation_pin_error(e)) stop(e)
                         warning("Functional annotation block failed: ", conditionMessage(e))
                         list(go = NULL, mapman_status = NULL, kegg_status = NULL)
                       })

  # ---- InterPro-domain description sets (custom genomes with local annotation) ----
  if ("interpro" %in% gs) {
    desc <- if (!is.null(ann$description)) as.character(ann$description) else character()
    okg <- !is.na(desc) & nzchar(trimws(desc))
    if (any(okg)) {
      sp <- strsplit(desc[okg], ";", fixed = TRUE)
      genes_exp <- rep(ann$gene_id[okg], lengths(sp))
      terms <- trimws(unlist(sp, use.names = FALSE))
      keep <- !is.na(terms) & nzchar(terms) & terms != "NA"
      df <- data.frame(term_id = terms[keep], term_name = terms[keep],
                       namespace = "interpro", gene_id = genes_exp[keep],
                       stringsAsFactors = FALSE)
      ann_table_path <- file.path(cache_dir, "annotation.tsv")
      ann_prov_add("interpro", ann_source_record(
        path = if (file.exists(ann_table_path)) ann_table_path else NULL,
        source_api = "derived from annotation.tsv descriptions",
        role = "annotation_description_terms"
      ))
      st <- write_sets_tsv(df, file.path(sets_dir, "interpro.tsv.gz"))
      collection_status$interpro <- list(
        status = if (st$n_terms > 0) "ok (InterPro descriptions)" else "skipped (no InterPro descriptions)",
        n_terms = st$n_terms, n_genes = st$n_genes)
      annotation_log(sprintf("InterPro description sets: %d terms, %d genes", st$n_terms, st$n_genes))
    } else {
      collection_status$interpro <- list(status = "skipped (no descriptions)", n_terms = 0L, n_genes = 0L)
    }
  }

  # ---- GO sources ------------------------------------------------------------
  go_sources <- list()
  go_labels <- character()
  p_map <- ann_pins_map(org)
  # EBI QuickGO download by NCBI taxid (fast mirror-friendly GAF 2.2)
  quickgo_tid <- org$go_quickgo_taxid
  if (!is.null(quickgo_tid) && nzchar(as.character(quickgo_tid))) {
    qurl <- sprintf("https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch?taxonId=%s&format=gaf",
                    as.character(quickgo_tid))
    qfname <- sprintf("quickgo_%s.gaf", as.character(quickgo_tid))
    q_expected <- ann_pin_sha256(
      org, keys = c("go_quickgo", "quickgo", "go"), urls = qurl,
      explicit = ann_or(org$go_quickgo_sha256, NULL),
      label = "QuickGO GAF"
    )
    q_release <- ann_pin_release(org, "go", numeric_only = FALSE)
    qpath <- tryCatch(
      download_cached(qurl, file.path(raw_dir, qfname), min_bytes = 100,
                      timeout = 300L, accept = "text/gaf",
                      expected_sha256 = q_expected, label = "QuickGO GAF"),
      error = function(e) {
        if (is_annotation_pin_error(e)) stop(e)
        warning(sprintf("QuickGO download failed (%s): %s", qurl, conditionMessage(e))); NULL
      }
    )
    if (!is.null(qpath)) {
      ann_prov_add("go", ann_source_record(
        path = qpath, url = qurl, release = q_release,
        release_source = if (!is.null(q_release)) "pinned" else NULL,
        source_api = "EBI QuickGO API", role = "quickgo_gaf"
      ))
      rec <- tryCatch(parse_gaf_go(qpath, lookup, label = qfname), error = function(e) { warning("QuickGO GAF parse failed: ", conditionMessage(e)); NULL })
      if (!is.null(rec) && nrow(rec)) { go_sources[[length(go_sources) + 1L]] <- rec; go_labels <- c(go_labels, paste0("QuickGO taxid:", quickgo_tid)) }
    }
  }
  go_gaf_entries <- org$go_gaf
  if (is.null(go_gaf_entries)) go_gaf_entries <- list()
  if (!is.list(go_gaf_entries)) go_gaf_entries <- as.list(as.character(go_gaf_entries))
  if (is.list(go_gaf_entries) && !is.null(go_gaf_entries$url)) go_gaf_entries <- list(go_gaf_entries)
  go_gaf_urls <- vapply(go_gaf_entries, function(ent) {
    if (is.list(ent)) ann_or(ann_scalar_chr(ent$url), "") else ann_or(ann_scalar_chr(ent), "")
  }, character(1))
  if (is.list(p_map$urls) && "go_gaf" %in% names(p_map$urls)) {
    pinned_go_gaf <- ann_pin_url(org, "go_gaf", configured = go_gaf_urls[nzchar(go_gaf_urls)])
    if (!any(nzchar(go_gaf_urls))) {
      go_gaf_entries <- list(list(url = pinned_go_gaf))
      go_gaf_urls <- pinned_go_gaf
    }
  }
  if (length(go_gaf_entries)) {
    for (idx in seq_along(go_gaf_entries)) {
      ent <- go_gaf_entries[[idx]]
      u <- if (is.list(ent)) ann_scalar_chr(ent$url) else ann_scalar_chr(ent)
      if (is.null(u) || !nzchar(u)) next
      ent <- if (is.list(ent)) ent else list()
      fname <- if (!is.null(ent$filename) && nzchar(as.character(ent$filename))) as.character(ent$filename) else sanitize_filename(u, "annotations.gaf.gz")
      rel <- ann_pin_release(org, "go", explicit = ent$release, numeric_only = FALSE)
      expected <- ann_pin_sha256(
        org, keys = c("go_gaf", "go"),
        urls = unique(c(u, basename(u))),
        explicit = ent$sha256,
        label = paste0("GO GAF ", u)
      )
      path <- tryCatch(
        download_cached(u, file.path(raw_dir, fname), min_bytes = 100, timeout = 1800L,
                        expected_sha256 = expected, label = paste0("GO GAF ", u)),
        error = function(e) {
          if (is_annotation_pin_error(e)) stop(e)
          warning(sprintf("GO GAF download failed (%s): %s", u, conditionMessage(e))); NULL
        }
      )
      if (!is.null(path)) {
        ann_prov_add("go", ann_source_record(
          path = path, url = u, release = rel,
          release_source = if (!is.null(rel)) "pinned" else NULL,
          source_api = "GO GAF 2.x", role = "gaf"
        ))
        rec <- tryCatch(parse_gaf_go(path, lookup, label = fname), error = function(e) { warning("GAF parse failed: ", conditionMessage(e)); NULL })
        if (!is.null(rec) && nrow(rec)) { go_sources[[length(go_sources) + 1L]] <- rec; go_labels <- c(go_labels, fname) }
      }
    }
  }
  go_tsvs <- org$go_tsv
  if (!is.null(go_tsvs) && length(go_tsvs)) {
    if (is.list(go_tsvs) && !is.null(go_tsvs$url)) go_tsvs <- list(go_tsvs)
    go_tsv_urls <- vapply(go_tsvs, function(ent) {
      if (is.list(ent)) ann_or(ann_scalar_chr(ent$url), "") else ann_or(ann_scalar_chr(ent), "")
    }, character(1))
    if (is.list(p_map$urls) && "go_tsv" %in% names(p_map$urls)) {
      pinned_go_tsv <- ann_pin_url(org, "go_tsv", configured = go_tsv_urls[nzchar(go_tsv_urls)])
      if (length(go_tsvs) == 1L && is.list(go_tsvs[[1]])) go_tsvs[[1]]$url <- pinned_go_tsv
    }
    for (ent in go_tsvs) {
      ent <- if (is.list(ent)) ent else list(url = ent)
      u <- ann_scalar_chr(ent$url)
      if (is.null(u)) next
      fname <- if (!is.null(ent$filename) && nzchar(as.character(ent$filename))) as.character(ent$filename) else sanitize_filename(u, "go_table.tsv")
      rel <- ann_pin_release(org, "go", explicit = ent$release, numeric_only = FALSE)
      expected <- ann_pin_sha256(
        org, keys = c("go_tsv", "go"),
        urls = unique(c(u, basename(u))),
        explicit = ent$sha256,
        label = paste0("GO TSV ", u)
      )
      path <- tryCatch(
        download_cached(u, file.path(raw_dir, fname), min_bytes = 100, timeout = 1800L,
                        expected_sha256 = expected, label = paste0("GO TSV ", u)),
        error = function(e) {
          if (is_annotation_pin_error(e)) stop(e)
          warning(sprintf("GO TSV download failed (%s): %s", u, conditionMessage(e))); NULL
        }
      )
      if (is.null(path)) next
      ann_prov_add("go", ann_source_record(
        path = path, url = u, release = rel,
        release_source = if (!is.null(rel)) "pinned" else NULL,
        source_api = "custom GO TSV", role = "go_tsv"
      ))
      fmt <- if (!is.null(ent$format)) as.character(ent$format) else "linum_go"
      rec <- tryCatch(if (identical(fmt, "linum_go")) parse_go_tsv_linum(path, lookup) else parse_go_tsv_linum(path, lookup),
                      error = function(e) { warning("GO TSV parse failed: ", conditionMessage(e)); NULL })
      if (!is.null(rec) && nrow(rec)) { go_sources[[length(go_sources) + 1L]] <- rec; go_labels <- c(go_labels, fname) }
    }
  }
  if (!is.null(func_res$go) && nrow(func_res$go)) {
    go_sources[[length(go_sources) + 1L]] <- func_res$go
    go_labels <- c(go_labels, "AmaranthusGDB readable GO")
  }
  # PLAZA GO (also gives MapMan)
  plaza_res <- tryCatch(fetch_plaza_sources(org, lookup, raw_dir, sets_dir),
                        error = function(e) {
                          if (is_annotation_pin_error(e)) stop(e)
                          warning("PLAZA block failed: ", conditionMessage(e)); list(go = NULL, mapman = NULL)
                        })
  if (!is.null(plaza_res$go) && nrow(plaza_res$go)) {
    go_sources[[length(go_sources) + 1L]] <- plaza_res$go
    go_labels <- c(go_labels, "PLAZA GO")
  }
  # OrgDb GO (GOALL) is combined with explicit sources when the package is
  # installed; set go_orgdb: false in the profile to disable it.
  if (!identical(org$go_orgdb, FALSE)) {
    rec <- tryCatch(orgdb_go_records(org, ann), error = function(e) { warning("OrgDb GO failed: ", conditionMessage(e)); NULL })
    if (!is.null(rec) && nrow(rec)) {
      go_sources[[length(go_sources) + 1L]] <- rec
      go_labels <- c(go_labels, paste0(org$orgdb$package, " GOALL"))
      go_pkg <- ann_orgdb_source_record(org$orgdb$package, role = "orgdb_goall",
                                        api = "Bioconductor OrgDb GOALL")
      if (!is.null(go_pkg)) ann_prov_add("go", go_pkg)
    }
  }
  if (length(go_sources)) {
    go_all <- data.table::rbindlist(lapply(go_sources, function(x) data.table::as.data.table(x)), fill = TRUE)
    for (cn in c("aspect", "term_name")) {
      if (!(cn %in% names(go_all))) go_all[, (cn) := NA_character_]
    }
    go_all <- unique(go_all[, .(gene_id, go_id, aspect, term_name)])
    # term_name per GO: prefer non-NA names
    use_cols <- c("gene_id", "go_id", "aspect", "term_name")
    go_out <- as.data.frame(go_all[, ..use_cols])
    st_go <- write_go_collections(go_out, sets_dir, source_label = paste(go_labels, collapse = "; "))
    # Remove aggregate keys, keep individual go_bp/go_cc/go_mf entries plus summary status
    for (k in c("go_bp", "go_cc", "go_mf")) collection_status[[k]] <- st_go[[k]]
    collection_status$go <- list(status = st_go$status, n_terms = st_go$n_terms,
                                 n_genes = st_go$n_genes, sources = go_labels)
  } else {
    # write empty/absent collections statuses
    st_go <- list(status = "skipped (no GO source configured/available)", n_terms = 0L, n_genes = 0L)
    for (k in c("go_bp", "go_cc", "go_mf")) {
      collection_status[[k]] <- list(status = st_go$status, n_terms = 0L, n_genes = 0L)
      f <- file.path(sets_dir, paste0(k, ".tsv.gz")); if (file.exists(f)) unlink(f)
    }
    collection_status$go <- st_go
  }

  # ---- KEGG ------------------------------------------------------------------
  if (!is.null(func_res$kegg_status)) {
    st_kegg <- func_res$kegg_status
  } else if (length(org$ko_tsv)) {
    st_kegg <- tryCatch(parse_ko_tsv_sets(org, lookup, raw_dir, sets_dir),
                        error = function(e) {
                          if (is_annotation_pin_error(e)) stop(e)
                          warning("KO table block failed: ", conditionMessage(e)); list(status = paste0("failed (", conditionMessage(e), ")"), n_terms = 0L, n_genes = 0L)
                        })
    if (is.null(st_kegg)) st_kegg <- list(status = "skipped (empty KO table)", n_terms = 0L, n_genes = 0L)
  } else {
    mode <- tolower(as.character(if (is.null(org$kegg$mode)) "rest" else org$kegg$mode))
    if (identical(mode, "none")) {
      st_kegg <- list(status = "skipped (no KEGG source for organism)", n_terms = 0L, n_genes = 0L)
    } else if (identical(mode, "ko")) {
      st_kegg <- list(status = "skipped (no KO table/annotation for organism)", n_terms = 0L, n_genes = 0L)
    } else {
      st_kegg <- tryCatch(build_kegg_rest_sets(org, ann, lookup, raw_dir, sets_dir),
                          error = function(e) {
                            if (is_annotation_pin_error(e)) stop(e)
                            warning("KEGG REST block failed: ", conditionMessage(e)); list(status = paste0("failed (", conditionMessage(e), ")"), n_terms = 0L, n_genes = 0L)
                          })
    }
  }
  collection_status$kegg <- st_kegg
  f_kegg <- file.path(sets_dir, "kegg.tsv.gz")
  if (is.list(st_kegg) && is.numeric(st_kegg$n_terms) && st_kegg$n_terms == 0) {
    if (file.exists(f_kegg)) unlink(f_kegg)
  }

  # ---- Plant Reactome --------------------------------------------------------
  if (!is.null(org$plant_reactome)) {
    st_pr <- tryCatch(build_plant_reactome_sets(org, lookup, raw_dir, sets_dir),
                      error = function(e) {
                        if (is_annotation_pin_error(e)) stop(e)
                        warning("Plant Reactome failed: ", conditionMessage(e)); list(status = paste0("failed (", conditionMessage(e), ")"), n_terms = 0L, n_genes = 0L)
                      })
    if (is.null(st_pr)) st_pr <- list(status = "skipped (not configured)", n_terms = 0L, n_genes = 0L)
    collection_status$plant_reactome <- st_pr
  } else {
    collection_status$plant_reactome <- list(status = "skipped (not applicable for organism)", n_terms = 0L, n_genes = 0L)
  }

  # ---- MapMan (from PLAZA or AmaranthusGDB Mercator4) --------------------------
  if (!is.null(func_res$mapman_status)) {
    collection_status$mapman <- func_res$mapman_status
  } else if (!is.null(plaza_res$mapman)) {
    st_mm <- write_sets_tsv(plaza_res$mapman, file.path(sets_dir, "mapman.tsv.gz"))
    collection_status$mapman <- list(status = "ok (PLAZA MapMan)", n_terms = st_mm$n_terms, n_genes = st_mm$n_genes)
  } else if ("mapman" %in% gs) {
    collection_status$mapman <- list(status = "skipped (no MapMan source for organism)", n_terms = 0L, n_genes = 0L)
  }

  # ---- WikiPathways ------------------------------------------------------------
  st_wp <- tryCatch(build_wikipathways_sets(org, lookup, gmt_path, sets_dir),
                    error = function(e) {
                      if (is_annotation_pin_error(e)) stop(e)
                      warning("WikiPathways sets failed: ", conditionMessage(e)); list(status = paste0("failed (", conditionMessage(e), ")"), n_terms = 0L, n_genes = 0L)
                    })
  if (is.null(st_wp)) st_wp <- list(status = "skipped (not applicable for organism)", n_terms = 0L, n_genes = 0L)
  collection_status$wikipathways <- st_wp

  # ---- Custom declarative gene sets (issue #28) --------------------------------
  custom_res <- tryCatch(
    cust_build_custom_gene_sets(root, org, lookup, raw_dir, cache_dir, id_mapping_res$results),
    error = function(e) {
      if (is_annotation_pin_error(e)) stop(e)
      warning("Custom gene sets block failed: ", conditionMessage(e))
      list(statuses = list())
    }
  )
  if (length(custom_res$statuses)) {
    for (nm in names(custom_res$statuses)) collection_status[[nm]] <- custom_res$statuses[[nm]]
  }

  # ---- provenance enrichment ---------------------------------------------------
  for (nm in names(collection_status)) {
    st <- collection_status[[nm]]
    if (!is.list(st)) st <- list(status = st)
    src_key <- if (grepl("^go_(bp|cc|mf)$", nm)) "go" else nm
    if (!length(ann_prov_records(src_key)) &&
        (!is.null(st$source_file) || !is.null(st$source_url) ||
         !is.null(st$source_sha256) || !is.null(st$source_type))) {
      sf <- ann_scalar_chr(st$source_file)
      url <- ann_scalar_chr(st$source_url)
      path <- NULL
      if (!is.null(sf) && !grepl("^https?://", sf)) {
        cand <- sf
        if (!grepl("^(/|[A-Za-z]:)", cand)) cand <- file.path(root, cand)
        if (file.exists(cand)) path <- cand
      }
      srel <- ann_scalar_chr(st$source_release)
      ann_prov_add(src_key, ann_source_record(
        path = path, url = url, release = srel,
        release_source = if (!is.null(srel)) "configured" else NULL,
        source_api = if (!is.null(url)) "HTTP custom collection" else "local custom collection",
        role = "custom_gene_set_source",
        sha256 = ann_scalar_chr(st$source_sha256),
        tool_version = ann_scalar_chr(st$tool_version),
        extra = list(source_file = sf, source_type = st$source_type)
      ))
    }
    coll_rel <- NULL
    coll_path <- NULL
    if (!identical(nm, "go")) {
      cand_rel <- paste0("sets/", nm, ".tsv.gz")
      cand_path <- file.path(cache_dir, cand_rel)
      if (file.exists(cand_path)) {
        coll_rel <- cand_rel
        coll_path <- cand_path
      }
    }
    prov <- ann_prov_summary(src_key, st, collection_rel = coll_rel,
                             collection_path = coll_path)
    if (is.null(ann_scalar_chr(st$source_url))) {
      pu <- ann_scalar_chr(prov$source_url)
      if (!is.null(pu)) st$source_url <- pu
    }
    if (is.null(ann_scalar_chr(st$release)) && !is.null(prov$release)) {
      st$release <- prov$release
    }
    st$provenance <- prov
    collection_status[[nm]] <- st
  }

  pins_cfg <- tryCatch(ann_pins_map(org), error = function(e) list())
  pins_effective <- list(
    configured = pins_cfg,
    ensembl_release = tryCatch(ann_pin_release(org, "ensembl"), error = function(e) NULL),
    ensembl_url = tryCatch({
      ens <- org$ensembl
      configured <- if (is.list(ens) && identical(tolower(ann_or(ann_scalar_chr(ens$source), "")), "custom") &&
                        !is.null(ann_scalar_chr(ens$url))) ann_scalar_chr(ens$url) else character()
      v <- ann_pin_url(org, "ensembl", configured = configured)
      if (length(v)) v[[1]] else NULL
    }, error = function(e) NULL)
  )
  ann_table_path <- file.path(cache_dir, "annotation.tsv")
  ann_sources <- ann_prov_dedup(ann_prov_records("annotation"))

  # ---- manifest ----------------------------------------------------------------
  manifest <- list(
    step = "annotation_resources",
    organism = if (is.null(org$profile_key)) org$code else org$profile_key,
    code = org$code,
    name = if (is.null(org$name)) "" else org$name,
    taxid = if (is.null(org$taxid)) NULL else org$taxid,
    kingdom = if (is.null(org$kingdom)) NULL else org$kingdom,
    legacy = isTRUE(org$legacy),
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    n_genes = nrow(ann),
    n_genes_with_symbol = sum(!is.na(ann$symbol) & nzchar(ann$symbol)),
    n_genes_with_entrez = sum(!is.na(ann$entrez) & nzchar(ann$entrez)),
    gene_sets = as.list(gs),
    pins = pins_effective,
    annotation = list(
      table = "annotation.tsv",
      sha256 = if (file.exists(ann_table_path)) ann_sha256_file(ann_table_path) else NULL,
      bytes = if (file.exists(ann_table_path)) as.numeric(file.info(ann_table_path)$size) else NULL,
      sources = ann_sources,
      tool = ann_tool_version_full()
    ),
    collections = collection_status,
    id_mappings = id_mapping_res$statuses,
    tool_versions = ann_tool_versions(),
    provenance_policy = list(
      checksum_algorithm = "sha256",
      checksum_mismatch = "fatal (rtrans_pin_error)",
      release_mismatch = "fatal (rtrans_pin_error)",
      fetched_utc = "UTC ISO-8601 from _raw/<file>.meta.json sidecar or file mtime",
      unpinned_sources = "recorded with observed values; drift is visible in this manifest"
    )
  )
  write_json_file(manifest, file.path(cache_dir, "annotation.manifest.json"))
  annotation_log(sprintf("Done: %d genes; collections: %s", nrow(ann),
                         paste(vapply(names(collection_status), function(k) {
                           st <- collection_status[[k]]
                           sprintf("%s=%s", k, if (is.list(st) && !is.null(st$status)) st$status else "n/a")
                         }, character(1)), collapse = "; ")))
  invisible(manifest)
}

# ---------------------------------------------------------------------------
# miRNA annotation mode (issue #91)
# ---------------------------------------------------------------------------
# Builds the minimal cache contract (annotation.tsv + annotation.manifest.json)
# from a configured miRBase-style/custom miRNA table without touching biomaRt,
# Ensembl, OrgDb, GO, KEGG or orthology resources.  Mature, pre-miRNA and
# pri-miRNA identifiers are preserved verbatim as separate identifiers/types.
mirna_classify_ids <- function(ids) {
  ids <- as.character(ids)
  cls <- rep("other", length(ids))
  ok <- !is.na(ids) & nzchar(ids)
  cls[ok] <- "other"
  rx_pri <- "^(?:[a-z]{2,5}-)?pri-(?:miR|mir|let)-[0-9]+"
  rx_pre <- "^(?:[a-z]{2,5}-)?(?:pre-mi(?:R|r)|mir)-[0-9]+"
  rx_mat <- "^(?:[a-z]{2,5}-)?(?:miR|let)-[0-9]+"
  is_pre <- ok & grepl(rx_pre, ids, perl = TRUE)
  is_mat <- ok & grepl(rx_mat, ids, perl = TRUE)
  is_pri <- ok & grepl(rx_pri, ids, perl = TRUE)
  cls[is_mat] <- "mature"
  cls[is_pre] <- "precursor"
  cls[is_pri] <- "primary"
  cls
}

mirna_normalize_type <- function(x) {
  v <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(v))
  out[!is.na(v) & v %in% c("mature", "mature_mirna", "mature mirna", "mirna",
                           "mirna_mature")] <- "mature"
  out[!is.na(v) & v %in% c("precursor", "pre_mirna", "pre-mirna", "premirna",
                           "pre_mirna", "precursor_mirna")] <- "precursor"
  out[!is.na(v) & v %in% c("primary", "pri_mirna", "pri-mirna", "primirna",
                           "primary_transcript")] <- "primary"
  out[!is.na(v) & v %in% c("other", "unclassified", "unknown")] <- "other"
  out
}

mirna_cfg_ref <- function(entry) {
  if (is.null(entry) || length(entry) == 0) return(list(path = NULL, url = NULL, sha256 = NULL, release = NULL))
  if (is.character(entry)) {
    s <- trimws(as.character(entry)[1])
    if (!nzchar(s)) return(list(path = NULL, url = NULL, sha256 = NULL, release = NULL))
    if (grepl("^https?://", s, ignore.case = TRUE)) {
      return(list(path = NULL, url = s, sha256 = NULL, release = NULL))
    }
    return(list(path = s, url = NULL, sha256 = NULL, release = NULL))
  }
  if (is.list(entry)) {
    g <- function(k) if (is.null(entry[[k]]) || length(entry[[k]]) == 0) NULL else as.character(entry[[k]])[1]
    return(list(path = g("path"), url = g("url"), sha256 = g("sha256"), release = g("release")))
  }
  list(path = NULL, url = NULL, sha256 = NULL, release = NULL)
}

mirna_resolve_local <- function(root, ref, raw_dir, label) {
  if (!is.null(ref$path) && nzchar(ref$path)) {
    p <- ref$path
    if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
    if (!file.exists(p)) stop(sprintf("miRNA annotation %s not found: %s", label, p), call. = FALSE)
    if (!is.null(ref$sha256) && nzchar(ref$sha256)) {
      ann_verify_sha256(p, ref$sha256, label = label)
    }
    return(normalizePath(p, winslash = "/", mustWork = TRUE))
  }
  if (!is.null(ref$url) && nzchar(ref$url)) {
    dest <- file.path(raw_dir, "mirna", basename(sub("[?#].*$", "", ref$url)))
    download_cached(ref$url, dest, expected_sha256 = ref$sha256, label = label)
    return(normalizePath(dest, winslash = "/", mustWork = TRUE))
  }
  stop(sprintf("miRNA annotation %s: no path/url configured", label), call. = FALSE)
}

mirna_read_table <- function(path, label) {
  df <- tryCatch(
    as.data.frame(data.table::fread(path, sep = "\t", header = TRUE,
                                    data.table = FALSE, check.names = FALSE,
                                    showProgress = FALSE)),
    error = function(e) stop(sprintf("Cannot read miRNA %s table %s: %s", label, path, conditionMessage(e)), call. = FALSE)
  )
  if (!nrow(df)) stop(sprintf("miRNA %s table is empty: %s", label, path), call. = FALSE)
  df
}

mirna_source_record <- function(path, url = NULL, release = NULL, label = NULL) {
  rec <- list(
    label = label,
    path = ann_rel_path(path),
    url = url,
    release = release,
    sha256 = if (!is.null(path) && file.exists(path)) ann_sha256_file(path) else NULL,
    bytes = if (!is.null(path) && file.exists(path)) as.numeric(file.info(path)$size) else NULL
  )
  rec
}

build_mirna_annotation_resources <- function(root, org, mirna_cfg = NULL, force = FALSE) {
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  cache_dir <- organism_cache_dir(root, org)
  raw_dir <- raw_cache_dir(root)
  sets_dir <- file.path(cache_dir, "sets")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(sets_dir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(mirna_cfg) || !is.list(mirna_cfg)) mirna_cfg <- list()
  # Optional custom annotation configured on the organism profile is accepted
  # as a fallback source when mirna_annotation.table is absent.
  table_ref <- mirna_cfg$table
  if (is.null(table_ref) || length(table_ref) == 0) table_ref <- org$annotation_tsv
  ref <- mirna_cfg_ref(table_ref)
  table_path <- mirna_resolve_local(root, ref, raw_dir, "table")
  tab <- mirna_read_table(table_path, "annotation")

  id_col <- if (!is.null(mirna_cfg$id_column) && nzchar(as.character(mirna_cfg$id_column)[1])) {
    as.character(mirna_cfg$id_column)[1]
  } else {
    cand <- c("mirna_id", "mature_id", "precursor_id", "mirna", "id", "gene_id", "feature_id")
    hit <- cand[cand %in% names(tab)]
    if (!length(hit)) cand[1] else hit[1]
  }
  if (!(id_col %in% names(tab))) {
    stop(sprintf("miRNA annotation table %s lacks ID column '%s' (columns: %s)",
                 table_path, id_col, paste(names(tab), collapse = ", ")), call. = FALSE)
  }
  ids <- trimws(as.character(tab[[id_col]]))
  if (any(is.na(ids) | !nzchar(ids))) {
    stop("miRNA annotation table contains empty identifier(s)", call. = FALSE)
  }
  type_col <- if (!is.null(mirna_cfg$type_column) && nzchar(as.character(mirna_cfg$type_column)[1])) {
    as.character(mirna_cfg$type_column)[1]
  } else {
    tc <- c("mirna_type", "type", "id_type", "molecule_type")
    hit <- tc[tc %in% names(tab)]
    if (length(hit)) hit[1] else NULL
  }
  if (!is.null(type_col) && !(type_col %in% names(tab))) {
    stop(sprintf("miRNA annotation table %s lacks type_column '%s'", table_path, type_col), call. = FALSE)
  }
  inferred <- mirna_classify_ids(ids)
  classes <- rep(NA_character_, length(ids))
  if (!is.null(type_col)) {
    raw_types <- as.character(tab[[type_col]])
    has_type <- !is.na(raw_types) & nzchar(trimws(raw_types))
    if (any(has_type)) {
      norm <- mirna_normalize_type(raw_types[has_type])
      bad <- has_type
      bad[has_type] <- is.na(norm)
      if (any(bad)) {
        stop(sprintf("miRNA annotation table %s has unknown identifier type(s): %s",
                     table_path, paste(unique(raw_types[bad]), collapse = ", ")), call. = FALSE)
      }
      classes[has_type] <- norm
    }
  }
  missing_type <- is.na(classes)
  classes[missing_type] <- inferred[missing_type]
  # Preserve identifiers: duplicate rows must not conflict on type.
  dup <- duplicated(ids) | duplicated(ids, fromLast = TRUE)
  n_duplicate_ids <- length(unique(ids[dup]))
  if (any(dup)) {
    first_cls <- tapply(classes, ids, function(z) unique(z)[1])
    conflict <- vapply(seq_along(ids), function(i) {
      length(unique(classes[ids == ids[i]])) > 1L
    }, logical(1))
    if (any(conflict)) {
      stop("miRNA annotation table has conflicting types for duplicate identifiers; ",
           "pre-miRNA/mature identifiers must remain separate", call. = FALSE)
    }
  }
  sym_col <- if (!is.null(mirna_cfg$symbol_column) && nzchar(as.character(mirna_cfg$symbol_column)[1])) {
    as.character(mirna_cfg$symbol_column)[1]
  } else NULL
  if (!is.null(sym_col) && !(sym_col %in% names(tab))) {
    stop(sprintf("miRNA annotation table %s lacks symbol_column '%s'", table_path, sym_col), call. = FALSE)
  }
  seq_col <- if (!is.null(mirna_cfg$sequence_column) && nzchar(as.character(mirna_cfg$sequence_column)[1])) {
    as.character(mirna_cfg$sequence_column)[1]
  } else NULL
  if (!is.null(seq_col) && !(seq_col %in% names(tab))) {
    stop(sprintf("miRNA annotation table %s lacks sequence_column '%s'", table_path, seq_col), call. = FALSE)
  }
  symbols <- if (!is.null(sym_col)) as.character(tab[[sym_col]]) else rep(NA_character_, length(ids))
  symbols[!nzchar(symbols)] <- NA_character_
  sequences <- if (!is.null(seq_col)) as.character(tab[[seq_col]]) else rep(NA_character_, length(ids))
  # Normalized cache annotation contract expected by modern_de: annotation.tsv
  # with gene_id/symbol/description/biotype/entrez.  Missing values stay NA
  # (never fabricated).  `biotype` records the preserved miRNA identifier class.
  ann <- data.frame(
    gene_id = ids,
    symbol = symbols,
    description = NA_character_,
    biotype = paste0("mirna_", classes),
    entrez = NA_character_,
    stringsAsFactors = FALSE
  )
  # Keep one row per unique identifier (duplicates already confirmed same type).
  ann <- ann[!duplicated(ann$gene_id), , drop = FALSE]
  ann_path <- file.path(cache_dir, "annotation.tsv")
  data.table::fwrite(ann, ann_path, sep = "\t")
  mirna_detail <- data.frame(
    mirna_id = ids,
    mirna_type = classes,
    symbol = symbols,
    sequence = sequences,
    stringsAsFactors = FALSE
  )
  mirna_detail <- mirna_detail[!duplicated(mirna_detail$mirna_id), , drop = FALSE]
  mirna_table_path <- file.path(cache_dir, "mirna_annotation.tsv")
  data.table::fwrite(mirna_detail, mirna_table_path, sep = "\t")

  class_counts <- as.list(vapply(c("mature", "precursor", "primary", "other"), function(cl) {
    as.integer(sum(classes == cl))
  }, integer(1)))
  names(class_counts) <- c("mature", "precursor", "primary", "other")

  # Optional target-gene mapping (target gene -> miRNA; label 'gene -> miRNA').
  tg_out <- list(configured = FALSE, status = "not_configured",
                 direction = "gene_to_mirna", label = "gene -> miRNA")
  if (!is.null(mirna_cfg$target_genes) && length(mirna_cfg$target_genes)) {
    tg <- mirna_cfg$target_genes
    if (is.character(tg)) tg <- list(path = tg[1])
    tg_ref <- mirna_cfg_ref(list(path = tg$path, url = tg$url,
                                 sha256 = tg$sha256, release = tg$release))
    tg_path <- mirna_resolve_local(root, tg_ref, raw_dir, "target_genes")
    tg_tab <- mirna_read_table(tg_path, "target_genes")
    gene_col <- if (!is.null(tg$gene_column) && nzchar(as.character(tg$gene_column)[1])) as.character(tg$gene_column)[1] else "gene"
    mirna_col <- if (!is.null(tg$mirna_column) && nzchar(as.character(tg$mirna_column)[1])) as.character(tg$mirna_column)[1] else "mirna"
    if (!(gene_col %in% names(tg_tab)) || !(mirna_col %in% names(tg_tab))) {
      stop(sprintf("miRNA target_genes table %s must contain '%s' and '%s' columns",
                   tg_path, gene_col, mirna_col), call. = FALSE)
    }
    tg_out <- list(
      configured = TRUE,
      status = "configured_not_evaluated",
      direction = "gene_to_mirna",
      label = "gene -> miRNA",
      gene_column = gene_col,
      mirna_column = mirna_col,
      n_rows = as.integer(nrow(tg_tab)),
      n_genes = as.integer(length(unique(as.character(tg_tab[[gene_col]])))),
      n_mirnas = as.integer(length(unique(as.character(tg_tab[[mirna_col]])))),
      source = mirna_source_record(tg_path, url = tg_ref$url, release = tg_ref$release,
                                   label = "target_genes")
    )
  }
  da_out <- list(configured = FALSE, status = "not_configured")
  if (!is.null(mirna_cfg$direct_annotation) && length(mirna_cfg$direct_annotation)) {
    da <- mirna_cfg$direct_annotation
    if (is.character(da)) da <- list(path = da[1])
    da_ref <- mirna_cfg_ref(list(path = da$path, url = da$url,
                                 sha256 = da$sha256, release = da$release))
    da_path <- mirna_resolve_local(root, da_ref, raw_dir, "direct_annotation")
    da_tab <- mirna_read_table(da_path, "direct_annotation")
    mirna_col <- if (!is.null(da$mirna_column) && nzchar(as.character(da$mirna_column)[1])) as.character(da$mirna_column)[1] else "mirna_id"
    term_col <- if (!is.null(da$term_column) && nzchar(as.character(da$term_column)[1])) as.character(da$term_column)[1] else "term_id"
    if (!(mirna_col %in% names(da_tab)) || !(term_col %in% names(da_tab))) {
      stop(sprintf("miRNA direct_annotation table %s must contain '%s' and '%s' columns",
                   da_path, mirna_col, term_col), call. = FALSE)
    }
    da_out <- list(
      configured = TRUE,
      status = "configured_not_evaluated",
      mirna_column = mirna_col,
      term_column = term_col,
      n_rows = as.integer(nrow(da_tab)),
      source = mirna_source_record(da_path, url = da_ref$url, release = da_ref$release,
                                   label = "direct_annotation")
    )
  }
  skipped_status <- list(
    status = "skipped (not applicable in miRNA mode: mRNA gene sets/GO/KEGG/wikipathways bypassed)",
    n_terms = 0L, n_genes = 0L
  )
  collection_status <- list(
    go = skipped_status, go_bp = skipped_status, go_cc = skipped_status,
    go_mf = skipped_status, kegg = skipped_status, reactome = skipped_status,
    wikipathways = skipped_status, plant_reactome = skipped_status,
    interpro = skipped_status, mapman = skipped_status
  )
  org_out <- org
  org_out$input_mode <- "mirna"
  org_out$mirna_annotation <- mirna_cfg
  write_json_file(org_out, file.path(cache_dir, "organism_profile.json"))

  source_cfg <- mirna_source_record(table_path, url = ref$url, release = ref$release,
                                    label = "miRNA annotation table")
  manifest <- list(
    step = "annotation_resources",
    input_mode = "mirna",
    organism = if (is.null(org$profile_key)) org$code else org$profile_key,
    code = org$code,
    name = if (is.null(org$name)) "" else org$name,
    taxid = if (is.null(org$taxid)) NULL else org$taxid,
    kingdom = if (is.null(org$kingdom)) NULL else org$kingdom,
    legacy = isTRUE(org$legacy),
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    n_genes = nrow(ann),
    n_mirnas = nrow(ann),
    n_genes_with_symbol = sum(!is.na(ann$symbol) & nzchar(ann$symbol)),
    n_genes_with_entrez = 0L,
    gene_sets = list(),
    pins = list(configured = list()),
    annotation = list(
      table = "annotation.tsv",
      sha256 = ann_sha256_file(ann_path),
      bytes = as.numeric(file.info(ann_path)$size),
      sources = list(source_cfg),
      tool = ann_tool_version_full(),
      mrna_annotation_bypassed = TRUE
    ),
    mirna = list(
      format = if (!is.null(mirna_cfg$format)) as.character(mirna_cfg$format)[1] else "mirbase_tsv",
      id_column = id_col,
      type_column = type_col,
      identifier_classes = class_counts,
      n_duplicate_ids = as.integer(n_duplicate_ids),
      annotation_table = "mirna_annotation.tsv",
      annotation_table_sha256 = ann_sha256_file(mirna_table_path),
      target_genes = tg_out,
      direct_annotation = da_out,
      enrichment_policy = list(
        direct_mirna_go_enrichment = if (isTRUE(da_out$configured)) "configured_not_evaluated" else "unavailable_no_direct_mirna_annotation",
        target_gene_enrichment = if (isTRUE(tg_out$configured)) "not_computed_out_of_scope_target_table_configured" else "not_computed_out_of_scope",
        target_relation_label = "gene -> miRNA",
        note = paste0("miRNA mode never treats target genes as direct miRNA GO annotation; ",
                      "target-gene enrichment/target prediction is out of scope unless explicitly configured and labeled gene -> miRNA")
      ),
      reference = list(
        table = source_cfg,
        release = ref$release
      )
    ),
    collections = collection_status,
    id_mappings = list(status = "skipped (not applicable in miRNA mode: orthology/ID mapping bypassed)"),
    tool_versions = ann_tool_versions(),
    provenance_policy = list(
      checksum_algorithm = "sha256",
      checksum_mismatch = "fatal (rtrans_pin_error)",
      release_mismatch = "fatal (rtrans_pin_error)",
      fetched_utc = "UTC ISO-8601 from _raw/<file>.meta.json sidecar or file mtime",
      unpinned_sources = "recorded with observed values; drift is visible in this manifest"
    )
  )
  write_json_file(manifest, file.path(cache_dir, "annotation.manifest.json"))
  annotation_log(sprintf("miRNA annotation cache built: %d identifiers (mature=%d, precursor=%d, primary=%d, other=%d)",
                         nrow(ann), as.integer(class_counts$mature),
                         as.integer(class_counts$precursor),
                         as.integer(class_counts$primary),
                         as.integer(class_counts$other)))
  invisible(manifest)
}
