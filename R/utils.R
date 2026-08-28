project_root <- function() {
  root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (!file.exists(file.path(root, "config", "cohorts.yaml"))) {
    stop("Run from the repository root; config/cohorts.yaml was not found.")
  }
  root
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

read_yaml_file <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package 'yaml' is required. Run scripts/bootstrap_project.R.")
  }
  yaml::read_yaml(path)
}

write_csv_atomic <- function(x, path, na = "") {
  ensure_dir(dirname(path))
  tmp <- tempfile(pattern = basename(path), tmpdir = dirname(path))
  utils::write.csv(x, tmp, row.names = FALSE, na = na, fileEncoding = "UTF-8")
  if (file.exists(path)) unlink(path)
  if (!file.rename(tmp, path)) stop("Could not atomically write: ", path)
  invisible(path)
}

save_rds_atomic <- function(x, path, compress = "xz") {
  ensure_dir(dirname(path))
  tmp <- tempfile(pattern = basename(path), tmpdir = dirname(path))
  saveRDS(x, tmp, compress = compress)
  if (file.exists(path)) unlink(path)
  if (!file.rename(tmp, path)) stop("Could not atomically write: ", path)
  invisible(path)
}

sha256_file <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  if (!requireNamespace("digest", quietly = TRUE)) return(NA_character_)
  unname(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

md5_file <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  unname(tools::md5sum(path))
}

git_commit <- function() {
  out <- suppressWarnings(system2("git", c("rev-parse", "HEAD"), stdout = TRUE,
                                  stderr = FALSE))
  if (!length(out) || !nzchar(out[[1]])) return("UNCOMMITTED")
  out[[1]]
}

normalize_missing <- function(x) {
  x <- trimws(as.character(x))
  x[tolower(x) %in% c("", "na", "n/a", "not available", "unknown", "none") ] <- NA_character_
  x
}

as_numeric_na <- function(x) suppressWarnings(as.numeric(normalize_missing(x)))

software_versions <- function(packages) {
  data.frame(
    software = c("R", packages),
    version = c(as.character(getRversion()), vapply(packages, function(p) {
      if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
    }, character(1))),
    stringsAsFactors = FALSE
  )
}
