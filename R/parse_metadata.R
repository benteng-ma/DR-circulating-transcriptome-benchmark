split_geo_header_line <- function(line) {
  fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
  fields <- sub('^"', "", fields)
  fields <- sub('"$', "", fields)
  fields
}

read_geo_sample_header <- function(path) {
  if (!file.exists(path)) stop("Missing series matrix: ", path)
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  lines <- character()
  repeat {
    line <- readLines(con, n = 1L, warn = FALSE)
    if (!length(line) || identical(line, "!series_matrix_table_begin")) break
    if (grepl("^!Sample_", line)) lines <- c(lines, line)
  }
  if (!length(lines)) stop("No !Sample_ metadata rows found in: ", path)
  lapply(lines, split_geo_header_line)
}

get_first_header_row <- function(rows, key) {
  hits <- rows[vapply(rows, function(x) identical(x[[1]], key), logical(1))]
  if (!length(hits)) return(NULL)
  hits[[1]][-1]
}

parse_characteristics <- function(rows, n_samples) {
  out <- replicate(n_samples, list(), simplify = FALSE)
  hits <- rows[vapply(rows, function(x) identical(x[[1]], "!Sample_characteristics_ch1"), logical(1))]
  for (row in hits) {
    values <- row[-1]
    length(values) <- n_samples
    for (i in seq_len(n_samples)) {
      value <- normalize_missing(values[[i]])
      if (is.na(value)) next
      match <- regexec("^([^:]+):\\s*(.*)$", value)
      parts <- regmatches(value, match)[[1]]
      if (length(parts) != 3L) next
      key <- tolower(trimws(parts[[2]]))
      key <- gsub("[^a-z0-9]+", "_", key)
      out[[i]][[key]] <- trimws(parts[[3]])
    }
  }
  out
}

char_get <- function(x, keys) {
  for (key in keys) {
    value <- x[[key]]
    if (!is.null(value) && !is.na(normalize_missing(value))) return(normalize_missing(value))
  }
  NA_character_
}

harmonize_geo_group <- function(accession, title, chars) {
  clinical <- char_get(chars, c("disease_group_detailed", "disease_group_dme", "disease_group",
                                "group", "disease", "phenotype"))
  raw <- paste(na.omit(c(clinical, title)), collapse = " | ")
  low <- tolower(raw)
  group <- "OTHER"
  if (accession == "GSE221521") {
    if (grepl("dr group", low)) group <- "DR"
    else if (grepl("dm group", low)) group <- "DM_NO_DR"
    else if (grepl("control group", low)) group <- "HC"
  } else if (accession == "GSE189005") {
    if (grepl("retinopathy", low)) group <- "DR"
    else if (grepl("nephropathy", low)) group <- "DN"
    else if (grepl("without complications", low)) group <- "DM_NO_DR"
    else if (grepl("control", low)) group <- "HC"
  } else if (accession == "GSE185011") {
    short <- toupper(trimws(title))
    if (grepl("(^|_)DPN(_REP[0-9]+)?$", short)) group <- "DPN"
    else if (grepl("(^|_)DN(_REP[0-9]+)?$", short)) group <- "DN"
    else if (grepl("(^|_)DR(_REP[0-9]+)?$", short)) group <- "DR"
    else if (grepl("(^|_)(T2DM|DM)(_REP[0-9]+)?$", short)) group <- "DM_NO_DR"
    else if (grepl("(^|_)(HC|CONTROL)(_REP[0-9]+)?$", short)) group <- "HC"
  } else if (accession == "GSE160306") {
    if (grepl("npdr|pdr", low)) group <- "DR"
    else if (grepl("diabetic", low)) group <- "DM_NO_DR"
    else if (grepl("control", low)) group <- "HC"
  }
  list(original = ifelse(is.na(clinical), title, clinical), harmonized = group)
}

retina_stage <- function(chars, group) {
  detailed <- char_get(chars, c("disease_group_detailed", "disease_group_dme", "disease_group"))
  if (is.na(detailed)) return(ifelse(group == "HC", "CONTROL", NA_character_))
  low <- tolower(detailed)
  dme <- tolower(char_get(chars, c("dme"))) == "true"
  if (grepl("control", low)) return("CONTROL")
  if (grepl("diabetic", low) && !grepl("npdr|pdr", low)) return("DIABETES_NO_DR")
  if (grepl("pdr", low) && !grepl("npdr", low)) return(ifelse(isTRUE(dme) || grepl("dme", low), "PDR_DME", "PDR"))
  if (grepl("npdr", low)) return(ifelse(isTRUE(dme) || grepl("dme", low), "NPDR_DME", "NPDR"))
  NA_character_
}

parse_geo_series_metadata <- function(accession, path, cohort_cfg) {
  rows <- read_geo_sample_header(path)
  sample_id <- get_first_header_row(rows, "!Sample_geo_accession")
  title <- get_first_header_row(rows, "!Sample_title")
  source <- get_first_header_row(rows, "!Sample_source_name_ch1")
  platform <- get_first_header_row(rows, "!Sample_platform_id")
  if (is.null(sample_id) || is.null(title)) stop("Missing sample accessions or titles in ", accession)
  n <- length(sample_id)
  length(title) <- n
  length(source) <- n
  length(platform) <- n
  chars <- parse_characteristics(rows, n)
  group_info <- lapply(seq_len(n), function(i) harmonize_geo_group(accession, title[[i]], chars[[i]]))
  groups <- vapply(group_info, `[[`, character(1), "harmonized")
  original <- vapply(group_info, `[[`, character(1), "original")
  donor <- vapply(chars, char_get, character(1), keys = c("donor", "donor_id", "patient_id"))
  if (accession != "GSE160306") donor[is.na(donor)] <- sample_id[is.na(donor)]
  stages <- if (accession == "GSE160306") {
    vapply(seq_len(n), function(i) retina_stage(chars[[i]], groups[[i]]), character(1))
  } else rep(NA_character_, n)
  complication <- ifelse(groups %in% c("DR", "DN", "DPN"), groups,
                         ifelse(groups == "DM_NO_DR", "NONE", NA_character_))
  diabetes_type <- vapply(chars, char_get, character(1), keys = c("diabetes_type", "type_of_diabetes"))
  diabetes_duration <- vapply(chars, char_get, character(1), keys = c("duration_diabetis", "diabetes_duration", "duration"))
  author_cluster <- rep(NA_character_, n)
  if (accession == "GSE189005") {
    diabetes_type[groups != "HC"] <- ifelse(is.na(diabetes_type[groups != "HC"]), "T2D", diabetes_type[groups != "HC"])
    diabetes_duration[is.na(diabetes_duration) & grepl("within 5 years", title, ignore.case = TRUE)] <- "within 5 years"
    diabetes_duration[is.na(diabetes_duration) & grepl("above 15 years", title, ignore.case = TRUE)] <- "above 15 years"
    author_cluster[grepl("Clustering group A", title, ignore.case = TRUE)] <- "A"
    author_cluster[grepl("Clustering group B", title, ignore.case = TRUE)] <- "B"
    author_cluster[grepl("Clustering group C", title, ignore.case = TRUE)] <- "C"
  }
  data.frame(
    dataset_id = accession,
    sample_id = sample_id,
    donor_id = donor,
    group_original = original,
    group_harmonized = groups,
    disease_status = ifelse(groups == "HC", "HEALTHY", ifelse(groups == "OTHER", NA, "DIABETES")),
    dr_status = ifelse(groups == "DR", "YES", ifelse(groups %in% c("HC", "DM_NO_DR", "DN", "DPN"), "NO", NA)),
    complication = complication,
    sample_source = ifelse(is.na(normalize_missing(source)), cohort_cfg$sample_source, source),
    platform = ifelse(is.na(normalize_missing(platform)), cohort_cfg$platform, platform),
    sex = vapply(chars, char_get, character(1), keys = c("gender", "sex")),
    age = vapply(chars, char_get, character(1), keys = c("age")),
    diabetes_type = diabetes_type,
    diabetes_duration = diabetes_duration,
    hba1c = vapply(chars, char_get, character(1), keys = c("hba1c", "hba_1c")),
    bmi = vapply(chars, char_get, character(1), keys = c("bmi", "body_mass_index")),
    retinal_region = vapply(chars, char_get, character(1), keys = c("sample_site", "retinal_region")),
    dr_stage = stages,
    dme_status = vapply(chars, char_get, character(1), keys = c("dme", "dme_status")),
    author_cluster = author_cluster,
    batch = vapply(chars, char_get, character(1), keys = c("batch", "sequencing_batch")),
    rin = vapply(chars, char_get, character(1), keys = c("rin")),
    post_mortem_interval = vapply(chars, char_get, character(1), keys = c("post_mortem_interval")),
    included = groups != "OTHER" & !is.na(sample_id),
    exclusion_reason = ifelse(groups == "OTHER", "Unresolved clinical group", NA_character_),
    sample_title = title,
    stringsAsFactors = FALSE
  )
}

write_cohort_manifest <- function(metadata, expression_audit,
                                  config_path = file.path("config", "cohorts.yaml"),
                                  path = file.path("metadata", "cohort_manifest.csv")) {
  cfg <- read_yaml_file(config_path)
  rows <- lapply(names(cfg$cohorts), function(accession) {
    cohort <- cfg$cohorts[[accession]]
    block <- metadata[metadata$dataset_id == accession, , drop = FALSE]
    groups <- sort(table(block$group_harmonized))
    expr <- expression_audit$audit[expression_audit$audit$dataset_id == accession &
      expression_audit$audit$primary_preprocessing_input %in% TRUE, , drop = FALSE]
    data.frame(
      dataset_id = accession,
      organism = cohort$organism,
      sample_type = cohort$sample_source,
      platform = cohort$platform,
      assay = cohort$assay,
      locked_role = cohort$role,
      expected_n = cohort$expected_n,
      observed_n = nrow(block),
      observed_donors = length(unique(na.omit(block$donor_id))),
      observed_groups = paste(paste0(names(groups), "=", as.integer(groups)), collapse = ";"),
      primary_expression_input = paste(unique(paste(expr$file_name, expr$assay_scale, sep = "::")), collapse = ";"),
      audit_status = if (nrow(block) == cohort$expected_n && all(block$group_harmonized != "OTHER")) "PASS" else "REVIEW",
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  write_csv_atomic(out, path)
  out
}

build_sample_metadata <- function(config_path = file.path("config", "cohorts.yaml")) {
  cfg <- read_yaml_file(config_path)
  blocks <- lapply(names(cfg$cohorts), function(accession) {
    cohort <- cfg$cohorts[[accession]]
    path <- file.path("data", "raw", accession, basename(cohort$series_matrix_url))
    parse_geo_series_metadata(accession, path, cohort)
  })
  metadata <- do.call(rbind, blocks)
  rownames(metadata) <- NULL
  write_csv_atomic(metadata, file.path("metadata", "sample_metadata.csv"))
  metadata
}

audit_sample_metadata <- function(metadata, config_path = file.path("config", "cohorts.yaml")) {
  cfg <- read_yaml_file(config_path)
  counts <- as.data.frame(table(metadata$dataset_id, metadata$group_harmonized), stringsAsFactors = FALSE)
  names(counts) <- c("dataset_id", "group_harmonized", "observed_n")
  counts <- counts[counts$observed_n > 0, , drop = FALSE]
  issues <- list()
  add_issue <- function(dataset_id, severity, check, observed, expected, detail) {
    issues[[length(issues) + 1L]] <<- data.frame(dataset_id, severity, check,
      observed = as.character(observed), expected = as.character(expected), detail,
      stringsAsFactors = FALSE)
  }
  if (anyDuplicated(metadata$sample_id)) add_issue("ALL", "ERROR", "unique_sample_id",
    sum(duplicated(metadata$sample_id)), 0, "Duplicate GEO sample identifiers detected")
  for (accession in names(cfg$cohorts)) {
    cohort <- cfg$cohorts[[accession]]
    observed <- sum(metadata$dataset_id == accession)
    if (!identical(as.integer(observed), as.integer(cohort$expected_n))) {
      add_issue(accession, "ERROR", "expected_sample_count", observed, cohort$expected_n,
                "Observed series-matrix sample count differs from preregistered expectation")
    }
    if (!is.null(cohort$expected_groups)) {
      for (group in names(cohort$expected_groups)) {
        expected <- cohort$expected_groups[[group]]
        if (is.null(expected)) next
        observed_group <- sum(metadata$dataset_id == accession & metadata$group_harmonized == group)
        if (!identical(as.integer(observed_group), as.integer(expected))) {
          add_issue(accession, "ERROR", paste0("group_count_", group), observed_group, expected,
                    "Observed harmonized group count differs; labels were not forced")
        }
      }
    }
    if (!is.null(cohort$expected_donors)) {
      observed_donors <- length(unique(na.omit(metadata$donor_id[metadata$dataset_id == accession])))
      if (!identical(as.integer(observed_donors), as.integer(cohort$expected_donors))) {
        add_issue(accession, "ERROR", "expected_donor_count", observed_donors, cohort$expected_donors,
                  "Donor count differs from expectation")
      }
    }
  }
  issues_df <- if (length(issues)) do.call(rbind, issues) else data.frame(
    dataset_id = character(), severity = character(), check = character(), observed = character(),
    expected = character(), detail = character(), stringsAsFactors = FALSE)
  write_csv_atomic(counts, file.path("results", "qc", "observed_group_counts.csv"))
  write_csv_atomic(issues_df, file.path("results", "qc", "metadata_audit_issues.csv"))
  list(counts = counts, issues = issues_df)
}

html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x
}

data_frame_html <- function(x) {
  head <- paste0("<tr>", paste0("<th>", html_escape(names(x)), "</th>", collapse = ""), "</tr>")
  body <- apply(x, 1, function(row) paste0("<tr>", paste0("<td>", html_escape(ifelse(is.na(row), "NA", row)), "</td>", collapse = ""), "</tr>"))
  paste0("<table>", head, paste(body, collapse = "\n"), "</table>")
}

write_data_audit_html <- function(metadata, audit, expression_audit,
                                  path = file.path("reports", "data_audit.html")) {
  missing <- data.frame(variable = names(metadata),
                        missing_n = vapply(metadata, function(x) sum(is.na(x) | x == ""), integer(1)),
                        stringsAsFactors = FALSE)
  donor <- metadata[metadata$dataset_id == "GSE160306", c("sample_id", "donor_id", "retinal_region", "dr_stage")]
  cohort_summary <- do.call(rbind, lapply(split(metadata, metadata$dataset_id), function(block) data.frame(
    dataset_id = block$dataset_id[[1]], samples = nrow(block),
    donors = length(unique(na.omit(block$donor_id))),
    sample_source = paste(unique(block$sample_source), collapse = "; "),
    platform = paste(unique(block$platform), collapse = "; "), stringsAsFactors = FALSE)))
  manifest <- if (file.exists(file.path("metadata", "file_manifest.csv"))) {
    utils::read.csv(file.path("metadata", "file_manifest.csv"), stringsAsFactors = FALSE)[, c("dataset_id", "file_role", "file_name", "bytes", "sha256", "complete")]
  } else data.frame(note = "File manifest not generated")
  content <- c(
    "<!doctype html><html><head><meta charset='utf-8'><title>DR benchmark data audit</title>",
    "<style>body{font-family:Arial,sans-serif;max-width:1200px;margin:2rem auto;line-height:1.45}table{border-collapse:collapse;margin:1rem 0}th,td{border:1px solid #bbb;padding:.35rem .55rem;text-align:left}th{background:#eef2f5}.error{color:#a40000}</style></head><body>",
    "<h1>Core-cohort metadata audit</h1>",
    paste0("<p>Generated: ", html_escape(format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")), ". Labels are parsed conservatively from GEO metadata; expected counts were not used to force labels.</p>"),
    "<h2>Data flow</h2><p>NCBI GEO series metadata and public expression files were downloaded independently for each cohort. Labels were parsed from titles/characteristics, expression columns were reconciled to metadata, and no cohort was jointly normalized.</p>",
    "<h2>Cohort summary</h2>", data_frame_html(cohort_summary),
    "<h2>Observed groups</h2>", data_frame_html(audit$counts),
    "<h2>Audit issues</h2>", if (nrow(audit$issues)) data_frame_html(audit$issues) else "<p>No count or identity errors detected.</p>",
    "<h2>Expression inputs</h2>", data_frame_html(expression_audit$audit),
    "<h2>Expression–metadata alignment</h2>", data_frame_html(expression_audit$alignment),
    "<h2>Downloaded-file integrity</h2>", data_frame_html(manifest),
    "<h2>Missingness</h2>", data_frame_html(missing),
    "<h2>GSE160306 donor-region structure</h2>", data_frame_html(donor),
    "<h2>Interpretation boundary</h2><p>GSE160306 samples are retinal regions nested within donors. They are not independent participants and are not used as a diagnostic validation cohort.</p>",
    "</body></html>"
  )
  ensure_dir(dirname(path))
  writeLines(content, path, useBytes = TRUE)
  normalizePath(path, winslash = "/", mustWork = TRUE)
}
