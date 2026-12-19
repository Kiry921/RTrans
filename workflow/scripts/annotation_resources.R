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
                            probe_max_seconds = NULL) {
  if (!force && file.exists(dest) && file.info(dest)$size >= min_bytes) return(dest)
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
    m <- stringr::str_match(lines, pattern)
    m[, 2]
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
  local_gtf <- ens$local_path
  if (!is.null(local_gtf) && nzchar(as.character(local_gtf))) {
    lp <- as.character(local_gtf)
    if (!grepl("^(/|[A-Za-z]:)", lp)) lp <- file.path(root, lp)
    if (!file.exists(lp)) stop("GTF local_path not found: ", lp)
    return(normalizePath(lp, winslash = "/", mustWork = TRUE))
  }
  source <- tolower(as.character(if (is.null(ens$source)) "none" else ens$source))
  if (identical(source, "none") || !nzchar(source)) return(NULL)
  if (identical(source, "custom")) {
    if (is.null(ens$url) || !nzchar(as.character(ens$url))) stop("Custom Ensembl source requires ensembl.url")
    url <- as.character(ens$url)
    fname <- if (!is.null(ens$filename) && nzchar(as.character(ens$filename))) as.character(ens$filename) else sanitize_filename(url)
    dest <- file.path(raw_dir, fname)
    if (isTRUE(ens$archive_gtf)) {
      dest <- download_cached(url, dest, min_bytes = 1000, timeout = 7200L,
                              referer = ens$referer, accept = ens$accept)
      return(extract_archive_gtf(dest, raw_dir, member = ens$archive_member, pattern = ens$archive_pattern))
    }
    dest <- download_cached(url, dest, min_bytes = 1000, timeout = 7200L,
                            referer = ens$referer, accept = ens$accept)
    return(dest)
  }
  base <- switch(source,
                 ensembl = "https://ftp.ensembl.org/pub/current/gtf",
                 plants = "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/gtf",
                 fungi = "https://ftp.ensemblgenomes.ebi.ac.uk/pub/fungi/current/gtf",
                 stop("Unknown ensembl.source: ", source))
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
  if (is.null(listing)) stop("Cannot list Ensembl GTF directory: ", base_url)
  files <- unlist(regmatches(listing, gregexpr('href="[^"]+\\.gtf\\.gz"', listing)))
  files <- unique(sub('^href="', "", sub('"$', "", files)))
  files <- files[!grepl("(chr_patch|abinitio|chromosome|\\.chr\\.|_chr\\.)", files)]
  if (!length(files)) stop("No GTF files found at ", base_url)
  gtf_file <- files[which.min(nchar(files))]
  # Reuse a previously cached Ensembl GTF from the legacy layout if present.
  legacy_cached <- file.path(root, "resources", "annotation_cache", sp_dir, gtf_file)
  if (file.exists(legacy_cached) && file.info(legacy_cached)$size > 50000) {
    dest <- file.path(raw_dir, gtf_file)
    if (!file.exists(dest)) link_or_copy_file(legacy_cached, dest)
    return(dest)
  }
  dest <- file.path(raw_dir, gtf_file)
  download_cached(paste0(base_url, gtf_file), dest, min_bytes = 50000, timeout = 3600L)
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

orgdb_annotation_fill <- function(org, ann) {
  od <- org$orgdb
  if (is.null(od) || is.null(od$package)) return(ann)
  pkg <- as.character(od$package)
  obj <- orgdb_get(pkg)
  if (is.null(obj)) {
    warning(sprintf("OrgDb package %s is not installed; annotation relies on GTF/GAF only", pkg))
    return(ann)
  }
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
  ap <- org$annotation_tsv
  if (is.null(ap) || !length(ap) || !nzchar(as.character(ap))) return(NULL)
  ap <- as.character(ap)[1]
  if (!grepl("^(/|[A-Za-z]:|https?://)", ap)) ap <- file.path(root, ap)
  path <- ap
  if (grepl("^https?://", ap)) {
    path <- tryCatch(download_cached(ap, file.path(raw_cache_dir(root), sanitize_filename(ap, "annotation_table.tsv")),
                                     min_bytes = 20, timeout = 600L),
                     error = function(e) { warning("annotation_tsv download failed: ", conditionMessage(e)); NULL })
    if (is.null(path)) return(NULL)
  }
  if (!file.exists(path)) {
    warning("annotation_tsv not found: ", path)
    return(NULL)
  }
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
  link_url <- sprintf("https://rest.kegg.jp/link/pathway/%s", code)
  list_url <- sprintf("https://rest.kegg.jp/list/pathway/%s", code)
  link_file <- download_cached(link_url, file.path(raw_dir, sprintf("kegg_link_pathway_%s.tsv", code)),
                               min_bytes = 20, timeout = 300L)
  list_file <- tryCatch(download_cached(list_url, file.path(raw_dir, sprintf("kegg_list_pathway_%s.tsv", code)),
                                        min_bytes = 20, timeout = 300L), error = function(e) NULL)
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
       source_url = link_url, n_genes_matched = length(unique(gids[keep])))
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
    url <- as.character(ent$url)
    fname <- if (!is.null(ent$filename) && nzchar(as.character(ent$filename))) as.character(ent$filename) else sanitize_filename(url, "ko_table.tsv")
    path <- download_cached(url, file.path(raw_dir, fname), min_bytes = 20, timeout = 1800L)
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
    link_file <- tryCatch(download_cached(link_url, file.path(raw_dir, "kegg_link_pathway_ko.tsv"),
                                          min_bytes = 20, timeout = 300L), error = function(e) NULL)
    if (!is.null(link_file)) {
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
       source_url = paste(source_urls, collapse = "; "))
}

build_plant_reactome_sets <- function(org, lookup, raw_dir, sets_dir) {
  pr <- org$plant_reactome
  if (is.null(pr) || is.null(pr$species) || !nzchar(as.character(pr$species))) return(NULL)
  sp <- as.character(pr$species)
  url <- if (!is.null(pr$url) && nzchar(as.character(pr$url))) as.character(pr$url) else
    "https://plantreactome.gramene.org/download/current/Ensembl2PlantReactome.txt"
  max_sec <- if (!is.null(pr$max_seconds)) as.numeric(pr$max_seconds) else 900
  to <- if (!is.null(pr$timeout)) as.numeric(pr$timeout) else 3600
  rt <- if (!is.null(pr$retries)) as.integer(pr$retries) else 2L
  path <- download_cached(url, file.path(raw_dir, "Ensembl2PlantReactome.txt"),
                          min_bytes = 1000, timeout = to, retries = rt,
                          probe_max_seconds = max_sec)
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
  list(status = "ok (Plant Reactome)", n_terms = st$n_terms, n_genes = st$n_genes, source_url = url)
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
  gs <- as.character(unlist(org$gene_sets))
  # --- PLAZA GO (only when no faster/species-specific GO source is configured) ---
  no_other_go <- is.null(org$go_quickgo_taxid) && is.null(org$go_gaf) && is.null(org$go_tsv) &&
    !identical(tolower(as.character(org$functional_source$type)), "amaranth_gdb_v3")
  if (no_other_go || isTRUE(pz$use_go)) {
    url <- sprintf("%s/GO/go.%s.csv.gz", base, sp)
    ok <- tryCatch({
      path <- download_cached(url, file.path(raw_dir, sprintf("plaza_go_%s.csv.gz", sp)), min_bytes = 100, timeout = 600L)
      cmd <- sprintf("gzip -dc %s | grep -v '^#' | cut -f1,3,8", shQuote(path))
      dt <- data.table::fread(cmd = cmd, sep = "\t", header = FALSE, quote = "", fill = TRUE,
                              showProgress = FALSE, data.table = FALSE,
                              col.names = c("gene_raw", "go_id", "term_name"))
      TRUE
    }, error = function(e) { warning("PLAZA GO failed: ", conditionMessage(e)); FALSE })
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
    ok <- tryCatch({
      path <- download_cached(url, file.path(raw_dir, sprintf("plaza_mapman_%s.csv.gz", sp)), min_bytes = 100, timeout = 300L)
      cmd <- sprintf("gzip -dc %s | grep -v '^#'", shQuote(path))
      raw <- data.table::fread(cmd = cmd, sep = "\t", header = FALSE, quote = "", fill = TRUE,
                               showProgress = FALSE, data.table = FALSE, colClasses = "character")
      if (nrow(raw) && any(grepl("gene_id", as.character(unlist(raw[1, ]))))) raw <- raw[-1, , drop = FALSE]
      if (ncol(raw) < 5) stop("unexpected MapMan column count")
      raw <- raw[, 1:5]
      names(raw) <- c("id", "sp", "gene_raw", "mapman_id", "mapman_description")
      TRUE
    }, error = function(e) { warning("PLAZA MapMan failed: ", conditionMessage(e)); FALSE })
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

  # --- GO from readable CSV ---
  rd_path <- unname(paths[[member_readable]])
  if (!is.na(rd_path) && file.exists(rd_path)) {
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
            tryCatch({
              lf <- download_cached("https://rest.kegg.jp/list/pathway/map",
                                    file.path(raw_dir, "kegg_list_pathway_map.tsv"),
                                    min_bytes = 20, timeout = 120L)
              lt <- data.table::fread(lf, sep = "\t", header = FALSE, quote = "",
                                      showProgress = FALSE, data.table = FALSE, fill = TRUE)
              if (nrow(lt) && ncol(lt) >= 2) {
                ids <- sub("^path:", "", as.character(lt[[1]]))
                ids <- sub("^map", "map", ids)
                map_names <- setNames(clean_kegg_pathway_name(lt[[2]]), ids)
              }
            }, error = function(e) warning("KEGG map pathway names failed: ", conditionMessage(e)))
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
                                min_bytes = 10, timeout = 1800) {
  p <- cust_chr(s_path)
  u <- cust_chr(s_url)
  if (!is.null(p)) {
    pp <- p
    if (!grepl("^(/|[A-Za-z]:)", pp)) pp <- file.path(root, pp)
    if (!file.exists(pp) || dir.exists(pp)) {
      return(list(ok = FALSE, status = sprintf("missing source file: %s", p),
                  path = NULL, source = p, source_type = "local_path",
                  bytes = NA_real_, sha256 = NA_character_))
    }
    sz <- file.info(pp)$size
    if (is.na(sz) || sz < min_bytes) {
      return(list(ok = FALSE, status = sprintf("source file is empty/too small: %s", p),
                  path = normalizePath(pp, winslash = "/", mustWork = FALSE),
                  source = p, source_type = "local_path",
                  bytes = as.numeric(sz), sha256 = cust_sha256(pp)))
    }
    return(list(ok = TRUE, status = "ok", path = normalizePath(pp, winslash = "/", mustWork = FALSE),
                source = p, source_type = "local_path", bytes = as.numeric(sz),
                sha256 = cust_sha256(pp)))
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
      download_cached(u, dest, min_bytes = min_bytes, timeout = as.integer(timeout)),
      error = function(e) NULL
    )
    if (is.null(fetched) || !file.exists(fetched)) {
      return(list(ok = FALSE, status = sprintf("download failed: %s", u),
                  path = NULL, source = u, source_type = "url",
                  bytes = NA_real_, sha256 = NA_character_))
    }
    sz <- file.info(fetched)$size
    return(list(ok = TRUE, status = "ok",
                path = normalizePath(fetched, winslash = "/", mustWork = FALSE),
                source = u, source_type = "url", bytes = as.numeric(sz),
                sha256 = cust_sha256(fetched), cache_file = fetched))
  }
  list(ok = FALSE, status = "no path or url configured", path = NULL, source = NULL,
       source_type = NULL, bytes = NA_real_, sha256 = NA_character_)
}

cust_resolve_ref <- function(root, raw_dir, value, filename = NULL,
                             default_filename = "custom_input.dat", min_bytes = 10,
                             timeout = 1800) {
  v <- cust_chr(value)
  if (is.null(v)) {
    return(list(ok = FALSE, status = "source reference is missing", path = NULL,
                source = NULL, source_type = NULL, bytes = NA_real_, sha256 = NA_character_))
  }
  if (grepl("^https?://", v, ignore.case = TRUE)) {
    fname <- cust_chr(filename, sanitize_filename(v, default_filename))
    return(cust_resolve_source(root, raw_dir, NULL, v, fname, default_filename,
                               min_bytes = min_bytes, timeout = timeout))
  }
  cust_resolve_source(root, raw_dir, v, NULL, filename, default_filename,
                      min_bytes = min_bytes, timeout = timeout)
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
  stop(sprintf("unsupported custom gene set format '%s' (expected gmt or term2gene)", format))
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
  source <- cust_resolve_source(
    root, raw_dir, ent$path, ent$url, ent$filename,
    paste0("id_map_", id, ".tsv"), min_bytes = 5,
    timeout = cust_num(ent$timeout, 1800)
  )
  meta$source_file <- source$source
  meta$source_type <- source$source_type
  meta$source_sha256 <- source$sha256
  meta$source_bytes <- source$bytes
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
  meta$mapping_sha256 <- cust_sha256(map_file)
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
  q_src <- cust_resolve_ref(root, raw_dir, q_val, ent$query_filename,
                            paste0("diamond_", id, "_query.faa"), min_bytes = 20,
                            timeout = cust_num(ent$timeout, 1800))
  s_src <- cust_resolve_ref(root, raw_dir, s_val, ent$subject_filename,
                            paste0("diamond_", id, "_subject.faa"), min_bytes = 20,
                            timeout = cust_num(ent$timeout, 1800))
  meta$query_fasta <- q_src$source
  meta$query_sha256 <- q_src$sha256
  meta$subject_fasta <- s_src$source
  meta$subject_sha256 <- s_src$sha256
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
  meta$file_sha256 <- cust_sha256(map_file)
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
    res <- tryCatch({
      if (identical(method, "table")) {
        cust_run_table_mapping(ent, id, root, raw_dir, cache_dir, mapping_dir)
      } else if (identical(method, "diamond")) {
        cust_run_diamond_mapping(ent, id, root, raw_dir, cache_dir, mapping_dir)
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
    base_meta <- list(id = id, label = cust_chr(ent$label, id),
                      format = tolower(cust_chr(ent$format, "term2gene")),
                      namespace = cust_chr(ent$namespace, id))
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
    source <- cust_resolve_source(
      root, raw_dir, ent$path, ent$url, ent$filename,
      paste0("custom_set_", id, ".tsv"), min_bytes = 10,
      timeout = cust_num(ent$timeout, 1800)
    )
    meta <- c(base_meta, list(
      source_file = source$source,
      source_type = source$source_type,
      source_url = if (identical(source$source_type, "url")) source$source else NULL,
      source_sha256 = source$sha256,
      source_bytes = source$bytes,
      id_map = cust_chr(if (is.null(ent$id_map)) ent$id_mapping else ent$id_map),
      status = "failed (not run)"
    ))
    if (!isTRUE(source$ok)) {
      meta$status <- paste0("failed (", source$status, ")")
      meta$n_terms <- 0L; meta$n_genes <- 0L; meta$n_pairs <- 0L
      statuses[[id]] <- meta
      if (file.exists(target_file)) unlink(target_file)
      annotation_log(sprintf("Custom gene set '%s': %s", id, meta$status))
      next
    }
    parsed <- tryCatch(
      cust_parse_custom_set_rows(ent, source$path, id),
      error = function(e) list(.error = conditionMessage(e))
    )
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
    rows <- parsed$rows
    if (!nrow(rows)) {
      # Check whether this is an empty source/filter result or parse-level failure.
      if (!is.null(parsed$n_rows) && parsed$n_rows == 0L) {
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
      warning("ID mapping block failed: ", conditionMessage(e))
      list(results = list(), statuses = list())
    }
  )

  func_res <- tryCatch(load_amaranth_functional_sources(org, ann, lookup, raw_dir, sets_dir),
                       error = function(e) {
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
  # EBI QuickGO download by NCBI taxid (fast mirror-friendly GAF 2.2)
  quickgo_tid <- org$go_quickgo_taxid
  if (!is.null(quickgo_tid) && nzchar(as.character(quickgo_tid))) {
    qurl <- sprintf("https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch?taxonId=%s&format=gaf",
                    as.character(quickgo_tid))
    qfname <- sprintf("quickgo_%s.gaf", as.character(quickgo_tid))
    qpath <- tryCatch(download_cached(qurl, file.path(raw_dir, qfname), min_bytes = 100,
                                      timeout = 300L, accept = "text/gaf"),
                      error = function(e) { warning(sprintf("QuickGO download failed (%s): %s", qurl, conditionMessage(e))); NULL })
    if (!is.null(qpath)) {
      rec <- tryCatch(parse_gaf_go(qpath, lookup, label = qfname), error = function(e) { warning("QuickGO GAF parse failed: ", conditionMessage(e)); NULL })
      if (!is.null(rec) && nrow(rec)) { go_sources[[length(go_sources) + 1L]] <- rec; go_labels <- c(go_labels, paste0("QuickGO taxid:", quickgo_tid)) }
    }
  }
  go_gafs <- as.character(unlist(org$go_gaf))
  if (length(go_gafs)) {
    for (u in go_gafs[nzchar(go_gafs)]) {
      fname <- sanitize_filename(u, "annotations.gaf.gz")
      path <- tryCatch(download_cached(u, file.path(raw_dir, fname), min_bytes = 100, timeout = 1800L),
                       error = function(e) { warning(sprintf("GO GAF download failed (%s): %s", u, conditionMessage(e))); NULL })
      if (!is.null(path)) {
        rec <- tryCatch(parse_gaf_go(path, lookup, label = fname), error = function(e) { warning("GAF parse failed: ", conditionMessage(e)); NULL })
        if (!is.null(rec) && nrow(rec)) { go_sources[[length(go_sources) + 1L]] <- rec; go_labels <- c(go_labels, fname) }
      }
    }
  }
  go_tsvs <- org$go_tsv
  if (!is.null(go_tsvs) && length(go_tsvs)) {
    if (is.list(go_tsvs) && !is.null(go_tsvs$url)) go_tsvs <- list(go_tsvs)
    for (ent in go_tsvs) {
      u <- as.character(ent$url)
      fname <- if (!is.null(ent$filename) && nzchar(as.character(ent$filename))) as.character(ent$filename) else sanitize_filename(u, "go_table.tsv")
      path <- tryCatch(download_cached(u, file.path(raw_dir, fname), min_bytes = 100, timeout = 1800L),
                       error = function(e) { warning(sprintf("GO TSV download failed (%s): %s", u, conditionMessage(e))); NULL })
      if (is.null(path)) next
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
  plaza_res <- tryCatch(fetch_plaza_sources(org, lookup, raw_dir, sets_dir), error = function(e) { warning("PLAZA block failed: ", conditionMessage(e)); list(go = NULL, mapman = NULL) })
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
                        error = function(e) { warning("KO table block failed: ", conditionMessage(e)); list(status = paste0("failed (", conditionMessage(e), ")"), n_terms = 0L, n_genes = 0L) })
    if (is.null(st_kegg)) st_kegg <- list(status = "skipped (empty KO table)", n_terms = 0L, n_genes = 0L)
  } else {
    mode <- tolower(as.character(if (is.null(org$kegg$mode)) "rest" else org$kegg$mode))
    if (identical(mode, "none")) {
      st_kegg <- list(status = "skipped (no KEGG source for organism)", n_terms = 0L, n_genes = 0L)
    } else if (identical(mode, "ko")) {
      st_kegg <- list(status = "skipped (no KO table/annotation for organism)", n_terms = 0L, n_genes = 0L)
    } else {
      st_kegg <- tryCatch(build_kegg_rest_sets(org, ann, lookup, raw_dir, sets_dir),
                          error = function(e) { warning("KEGG REST block failed: ", conditionMessage(e)); list(status = paste0("failed (", conditionMessage(e), ")"), n_terms = 0L, n_genes = 0L) })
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
                      error = function(e) { warning("Plant Reactome failed: ", conditionMessage(e)); list(status = paste0("failed (", conditionMessage(e), ")"), n_terms = 0L, n_genes = 0L) })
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
                    error = function(e) { warning("WikiPathways sets failed: ", conditionMessage(e)); list(status = paste0("failed (", conditionMessage(e), ")"), n_terms = 0L, n_genes = 0L) })
  if (is.null(st_wp)) st_wp <- list(status = "skipped (not applicable for organism)", n_terms = 0L, n_genes = 0L)
  collection_status$wikipathways <- st_wp

  # ---- Custom declarative gene sets (issue #28) --------------------------------
  custom_res <- tryCatch(
    cust_build_custom_gene_sets(root, org, lookup, raw_dir, cache_dir, id_mapping_res$results),
    error = function(e) {
      warning("Custom gene sets block failed: ", conditionMessage(e))
      list(statuses = list())
    }
  )
  if (length(custom_res$statuses)) {
    for (nm in names(custom_res$statuses)) collection_status[[nm]] <- custom_res$statuses[[nm]]
  }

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
    collections = collection_status,
    id_mappings = id_mapping_res$statuses
  )
  write_json_file(manifest, file.path(cache_dir, "annotation.manifest.json"))
  annotation_log(sprintf("Done: %d genes; collections: %s", nrow(ann),
                         paste(vapply(names(collection_status), function(k) {
                           st <- collection_status[[k]]
                           sprintf("%s=%s", k, if (is.list(st) && !is.null(st$status)) st$status else "n/a")
                         }, character(1)), collapse = "; ")))
  invisible(manifest)
}
