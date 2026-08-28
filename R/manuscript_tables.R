register_result <- function(result_id, manuscript_section, source_table, source_script,
                            target_name = NA_character_, verified = FALSE,
                            registry = file.path("results", "results_registry.csv")) {
  row <- data.frame(result_id, manuscript_section, source_table, source_script,
                    target_name, git_commit = git_commit(), verified,
                    registered_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                    stringsAsFactors = FALSE)
  old <- if (file.exists(registry)) utils::read.csv(registry, stringsAsFactors = FALSE) else row[0, ]
  old <- old[old$result_id != result_id, , drop = FALSE]
  write_csv_atomic(rbind(old, row), registry)
}

format_estimate_ci <- function(estimate, ci_low, ci_high, digits = 3) {
  fmt <- paste0("%.", digits, "f")
  sprintf(
    paste0(fmt, " (", fmt, " to ", fmt, ")"),
    as.numeric(estimate), as.numeric(ci_low), as.numeric(ci_high)
  )
}

format_p_value <- function(x, digits = 3) {
  x <- as.numeric(x)
  threshold <- 10^(-digits)
  ifelse(
    is.na(x), NA_character_,
    ifelse(x < threshold, paste0("<", format(threshold, scientific = FALSE)),
           formatC(x, format = "f", digits = digits))
  )
}

write_manuscript_table <- function(x, file_name,
                                   output_dir = file.path("results", "tables")) {
  if (!is.data.frame(x) || !ncol(x)) stop("A nonempty data frame is required.")
  path <- file.path(output_dir, file_name)
  write_csv_atomic(x, path)
  data.frame(
    file_name = file_name,
    row_count = nrow(x),
    column_count = ncol(x),
    sha256 = sha256_file(path),
    stringsAsFactors = FALSE
  )
}
