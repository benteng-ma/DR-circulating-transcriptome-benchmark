check_download_space <- function(min_free_gb = 50) {
  if (.Platform$OS.type != "windows") return(invisible(TRUE))
  cmd <- "(Get-PSDrive -Name E).Free"
  out <- suppressWarnings(system2("powershell", c("-NoProfile", "-Command", shQuote(cmd)),
                                  stdout = TRUE, stderr = FALSE))
  free <- suppressWarnings(as.numeric(tail(out[nzchar(out)], 1)))
  if (is.finite(free) && free / 1024^3 < min_free_gb) {
    stop(sprintf("Download stopped: E drive has %.1f GiB free (< %.1f GiB).",
                 free / 1024^3, min_free_gb))
  }
  invisible(TRUE)
}

download_geo_file <- function(accession, url, destination, file_role,
                              min_free_gb = 50, overwrite = FALSE) {
  ensure_dir(dirname(destination))
  check_download_space(min_free_gb)
  existed <- file.exists(destination) && file.info(destination)$size > 0
  status <- if (existed && !overwrite) "reused_existing_verified" else "downloaded"
  if (!existed || overwrite) {
    part <- paste0(destination, ".part")
    if (file.exists(part)) unlink(part)
    old_timeout <- getOption("timeout")
    on.exit(options(timeout = old_timeout), add = TRUE)
    options(timeout = max(900, old_timeout))
    utils::download.file(url, part, mode = "wb", method = "libcurl", quiet = FALSE)
    if (!file.exists(part) || file.info(part)$size <= 0) stop("Empty download: ", url)
    if (file.exists(destination)) unlink(destination)
    if (!file.rename(part, destination)) stop("Could not finalize download: ", destination)
  }
  info <- file.info(destination)
  data.frame(
    dataset_id = accession,
    file_role = file_role,
    source_url = url,
    downloaded_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    local_file = normalizePath(destination, winslash = "/", mustWork = TRUE),
    file_name = basename(destination),
    bytes = unname(info$size),
    md5 = md5_file(destination),
    sha256 = sha256_file(destination),
    download_status = status,
    complete = isTRUE(info$size > 0),
    stringsAsFactors = FALSE
  )
}

download_core_geo <- function(config_path = file.path("config", "cohorts.yaml"),
                              include_large_raw = FALSE, overwrite = FALSE) {
  cfg <- read_yaml_file(config_path)
  min_free <- read_yaml_file(file.path("config", "analysis.yaml"))$stop_download_if_free_gb_below
  rows <- list()
  k <- 0L
  for (accession in names(cfg$cohorts)) {
    cohort <- cfg$cohorts[[accession]]
    specs <- data.frame(role = "series_matrix", url = cohort$series_matrix_url,
                        filename = basename(cohort$series_matrix_url), stringsAsFactors = FALSE)
    if (length(cohort$processed_files)) {
      for (i in seq_along(cohort$processed_files)) {
        item <- cohort$processed_files[[i]]
        specs <- rbind(specs, data.frame(role = paste0("processed_", i), url = item$url,
                                         filename = item$filename, stringsAsFactors = FALSE))
      }
    } else if (length(cohort$processed_urls)) {
      for (i in seq_along(cohort$processed_urls)) {
        url <- cohort$processed_urls[[i]]
        specs <- rbind(specs, data.frame(role = paste0("processed_", i), url = url,
                                         filename = utils::URLdecode(basename(url)), stringsAsFactors = FALSE))
      }
    }
    if (isTRUE(include_large_raw) && length(cohort$raw_files)) {
      for (i in seq_along(cohort$raw_files)) {
        item <- cohort$raw_files[[i]]
        specs <- rbind(specs, data.frame(role = paste0("raw_", i), url = item$url,
                                         filename = item$filename, stringsAsFactors = FALSE))
      }
    } else if (isTRUE(include_large_raw) && length(cohort$raw_urls)) {
      for (i in seq_along(cohort$raw_urls)) {
        url <- cohort$raw_urls[[i]]
        specs <- rbind(specs, data.frame(role = paste0("raw_", i), url = url,
                                         filename = utils::URLdecode(basename(url)), stringsAsFactors = FALSE))
      }
    }
    for (i in seq_len(nrow(specs))) {
      role <- specs$role[[i]]
      url <- specs$url[[i]]
      k <- k + 1L
      destination <- file.path("data", "raw", accession, specs$filename[[i]])
      rows[[k]] <- download_geo_file(accession, url, destination, role,
                                     min_free_gb = min_free, overwrite = overwrite)
    }
  }
  manifest <- do.call(rbind, rows)
  write_csv_atomic(manifest, file.path("metadata", "file_manifest.csv"))
  manifest
}
