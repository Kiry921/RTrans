# Central localization helper for R report scripts (#50).
#
# Reads the shared JSON catalogs in workflow/scripts/locales/ (English is the
# default; Russian is selectable).  Report scripts resolve the locale from an
# explicit argument, `ui.locale`, `reports.locale` or top-level `locale`, and
# record locale/locale_version/locale_catalog in their manifests.

if (!exists("rtrans_i18n_env", envir = .GlobalEnv)) {
  rtrans_i18n_env <- new.env(parent = emptyenv())
  rtrans_i18n_env$catalogs <- list()
}
if (!exists("rtrans_supported_locales", envir = .GlobalEnv)) {
  rtrans_supported_locales <- c("en", "ru")
}
if (!exists("rtrans_default_locale", envir = .GlobalEnv)) {
  rtrans_default_locale <- "en"
}

rtrans_scripts_dir <- function() {
  # Resolve relative to the project root when available.
  if (exists("root", inherits = TRUE)) {
    r <- get("root", inherits = TRUE)
    if (is.character(r) && length(r) == 1L && nzchar(r)) {
      return(file.path(r, "workflow", "scripts"))
    }
  }
  if (exists("WORKFLOW_SCRIPT_DIR", inherits = TRUE)) {
    return(get("WORKFLOW_SCRIPT_DIR", inherits = TRUE))
  }
  "workflow/scripts"
}

rtrans_normalize_locale <- function(locale = NULL) {
  if (is.null(locale) || !length(locale)) return(rtrans_default_locale)
  if (is.logical(locale) || (length(locale) != 1L && !is.character(locale))) {
    stop("Invalid locale value: expected a single string")
  }
  value <- trimws(as.character(locale)[1])
  if (!nzchar(value)) return(rtrans_default_locale)
  if (grepl("^[A-Za-z]{2,8}([_-][A-Za-z0-9]{1,8})*$", value) == FALSE) {
    stop("Invalid locale '", value, "'; supported: ", paste(rtrans_supported_locales, collapse = ", "),
         call. = FALSE)
  }
  base <- tolower(strsplit(gsub("_", "-", value, fixed = TRUE), "-", fixed = TRUE)[[1]][1])
  if (!(base %in% rtrans_supported_locales)) {
    stop("Unsupported locale '", value, "'; supported: ",
         paste(rtrans_supported_locales, collapse = ", "), call. = FALSE)
  }
  base
}

rtrans_resolve_locale <- function(config = NULL, explicit = NULL) {
  if (!is.null(explicit) && length(explicit) && nzchar(as.character(explicit)[1])) {
    return(rtrans_normalize_locale(explicit))
  }
  if (is.list(config)) {
    if (is.list(config$ui) && !is.null(config$ui$locale)) {
      return(rtrans_normalize_locale(config$ui$locale))
    }
    if (is.list(config$reports) && !is.null(config$reports$locale)) {
      return(rtrans_normalize_locale(config$reports$locale))
    }
    if (!is.null(config$locale)) {
      return(rtrans_normalize_locale(config$locale))
    }
  }
  rtrans_default_locale
}

rtrans_catalog_relpath <- function(locale = NULL) {
  loc <- rtrans_normalize_locale(locale)
  paste0("workflow/scripts/locales/", loc, ".json")
}

rtrans_load_catalog <- function(locale = NULL) {
  loc <- rtrans_normalize_locale(locale)
  if (!is.null(rtrans_i18n_env$catalogs[[loc]])) {
    return(rtrans_i18n_env$catalogs[[loc]])
  }
  path <- file.path(rtrans_scripts_dir(), "locales", paste0(loc, ".json"))
  if (!file.exists(path)) stop("Locale catalog is missing: ", path, call. = FALSE)
  payload <- tryCatch(
    jsonlite::fromJSON(path, simplifyVector = TRUE),
    error = function(e) stop("Cannot parse locale catalog ", path, ": ", conditionMessage(e),
                             call. = FALSE)
  )
  if (!is.list(payload) || is.null(payload$messages)) {
    stop("Invalid locale catalog format: ", path, call. = FALSE)
  }
  if (!identical(as.character(payload$locale), loc)) {
    stop("Locale catalog ", path, " declares locale '", payload$locale,
         "', expected '", loc, "'", call. = FALSE)
  }
  rtrans_i18n_env$catalogs[[loc]] <- payload
  payload
}

rtrans_catalog_version <- function(locale = NULL) {
  payload <- rtrans_load_catalog(locale)
  as.character(payload$version)[1]
}

rtrans_locale_metadata <- function(locale = NULL) {
  loc <- rtrans_normalize_locale(locale)
  list(
    locale = loc,
    locale_version = rtrans_catalog_version(loc),
    locale_catalog = rtrans_catalog_relpath(loc),
    localization = list(
      locale = loc,
      locale_version = rtrans_catalog_version(loc),
      locale_catalog = rtrans_catalog_relpath(loc)
    )
  )
}

rtrans_t <- function(key, locale = NULL, ...) {
  loc <- rtrans_normalize_locale(locale)
  payload <- rtrans_load_catalog(loc)
  msg <- payload$messages[[key]]
  if (is.null(msg) || !length(msg) || is.na(msg)) {
    if (loc != rtrans_default_locale) {
      en <- rtrans_load_catalog(rtrans_default_locale)
      msg <- en$messages[[key]]
    }
  }
  if (is.null(msg) || !length(msg) || is.na(msg)) {
    stop("Unknown localization key: ", key, call. = FALSE)
  }
  text <- as.character(msg)[1]
  args <- list(...)
  if (length(args)) {
    nms <- names(args)
    for (i in seq_along(args)) {
      if (!is.null(nms) && nzchar(nms[i])) {
        token <- paste0("{", nms[i], "}")
        text <- gsub(token, as.character(args[[i]])[1], text, fixed = TRUE)
      }
    }
  }
  text
}

# Locale-safe display formatting (machine TSVs/JSON keep raw values).
rtrans_format_number <- function(x, locale = NULL, digits = NULL) {
  loc <- rtrans_normalize_locale(locale)
  if (length(x) != 1L || is.na(x) || !is.numeric(x) || !is.finite(x)) return("NA")
  if (!is.null(digits)) {
    s <- formatC(x, format = "f", digits = as.integer(digits))
  } else if (x == round(x) && abs(x) < 1e15) {
    s <- format(as.integer(round(x)), scientific = FALSE, trim = TRUE)
  } else {
    s <- format(signif(x, 12), scientific = FALSE, trim = TRUE)
  }
  sign_prefix <- ""
  if (startsWith(s, "-")) {
    sign_prefix <- "-"
    s <- substring(s, 2L)
  }
  if (grepl("\\.", s)) {
    parts <- strsplit(s, ".", fixed = TRUE)[[1]]
    int_part <- parts[1]
    frac_part <- paste(parts[-1], collapse = "")
  } else {
    int_part <- s
    frac_part <- ""
  }
  if (nchar(int_part) > 3L && grepl("^[0-9]+$", int_part)) {
    rev_digits <- rev(strsplit(int_part, "", fixed = TRUE)[[1]])
    groups <- rev(split(rev_digits, ceiling(seq_along(rev_digits) / 3L)))
    sep <- if (loc == "ru") "\u00a0" else ","
    int_part <- paste(vapply(groups, function(g) paste(rev(g), collapse = ""), character(1)),
                      collapse = sep)
  }
  dec <- if (loc == "ru") "," else "."
  paste0(sign_prefix, int_part, if (nzchar(frac_part)) paste0(dec, frac_part) else "")
}

rtrans_format_date <- function(x, locale = NULL) {
  loc <- rtrans_normalize_locale(locale)
  if (length(x) != 1L || is.na(x) || !nzchar(as.character(x)[1])) return("NA")
  text <- as.character(x)[1]
  # Strip timezone suffix and extract YYYY-MM-DD date part when ISO-like.
  if (grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}", text)) {
    parts <- strsplit(substr(text, 1L, 10L), "-", fixed = TRUE)[[1]]
    if (loc == "ru") return(paste(parts[3], parts[2], parts[1], sep = "."))
    return(paste(parts[1], parts[2], parts[3], sep = "-"))
  }
  text
}
