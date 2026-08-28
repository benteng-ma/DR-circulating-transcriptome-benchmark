#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
root <- project_root()

bib_path <- file.path(root, "literature", "library.bib")
matrix_path <- file.path(root, "literature", "manuscript_claim_matrix.csv")
document_paths <- c(
  file.path(root, "manuscript", "manuscript.qmd"),
  file.path(root, "manuscript", "supplementary_methods.qmd")
)

bib_lines <- readLines(bib_path, encoding = "UTF-8", warn = FALSE)
entry_lines <- grep("^@[[:alpha:]]+\\{[^,]+,", bib_lines, value = TRUE)
bib_keys <- sub("^@[[:alpha:]]+\\{([^,]+),.*$", "\\1", entry_lines)
if (!length(bib_keys)) stop("No BibTeX entries were detected.")
if (anyDuplicated(bib_keys)) stop("Duplicate BibTeX key(s): ", paste(unique(bib_keys[duplicated(bib_keys)]), collapse = ", "))

extract_keys <- function(text) {
  # Prevent correspondence e-mail addresses from being parsed as Pandoc
  # citation keys while retaining the address in the manuscript itself.
  text <- gsub(
    "[[:alnum:]._%+-]+@[[:alnum:].-]+\\.[[:alpha:]]{2,}",
    "",
    text,
    perl = TRUE
  )
  hits <- regmatches(text, gregexpr("@[[:alpha:]][[:alnum:]_:-]*", text, perl = TRUE))[[1]]
  if (identical(hits, character(0)) || identical(hits, "")) return(character())
  sort(unique(sub("^@", "", hits)))
}

audit_rows <- lapply(document_paths, function(path) {
  if (!file.exists(path)) stop("Missing manuscript document: ", path)
  text <- paste(readLines(path, encoding = "UTF-8", warn = FALSE), collapse = "\n")
  keys <- extract_keys(text)
  missing <- setdiff(keys, bib_keys)
  data.frame(
    artifact = basename(path),
    citation_key_n = length(keys),
    missing_key_n = length(missing),
    missing_keys = paste(missing, collapse = ";"),
    verified = length(missing) == 0L,
    stringsAsFactors = FALSE
  )
})

claim_matrix <- utils::read.csv(matrix_path, stringsAsFactors = FALSE, check.names = FALSE)
required_columns <- c(
  "claim_id", "manuscript_section", "claim_text", "citation_key",
  "evidence_type", "support_location", "verified_on", "allowed_wording",
  "prohibited_inference"
)
missing_columns <- setdiff(required_columns, names(claim_matrix))
if (length(missing_columns)) stop("Claim matrix lacks columns: ", paste(missing_columns, collapse = ", "))
if (anyDuplicated(claim_matrix$claim_id)) stop("Claim matrix contains duplicate claim IDs.")
if (any(!nzchar(claim_matrix$support_location)) ||
    any(!nzchar(claim_matrix$allowed_wording)) ||
    any(!nzchar(claim_matrix$prohibited_inference))) {
  stop("Every literature claim requires a support location and wording boundary.")
}
matrix_keys <- sort(unique(unlist(strsplit(claim_matrix$citation_key, ";", fixed = TRUE))))
matrix_keys <- trimws(matrix_keys[nzchar(matrix_keys)])
matrix_missing <- setdiff(matrix_keys, bib_keys)
audit_rows[[length(audit_rows) + 1L]] <- data.frame(
  artifact = basename(matrix_path),
  citation_key_n = length(matrix_keys),
  missing_key_n = length(matrix_missing),
  missing_keys = paste(matrix_missing, collapse = ";"),
  verified = length(matrix_missing) == 0L,
  stringsAsFactors = FALSE
)

audit <- do.call(rbind, audit_rows)
output_path <- file.path(root, "results", "tables", "manuscript_citation_audit.csv")
write_csv_atomic(audit, output_path)
if (!all(audit$verified)) stop("Unresolved manuscript citation key(s) remain.")

cat(sprintf(
  "Citation audit complete: %d BibTeX entries, %d bounded literature claims, no unresolved keys.\n",
  length(bib_keys), nrow(claim_matrix)
))
