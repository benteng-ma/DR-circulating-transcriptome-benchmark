#!/usr/bin/env Rscript

# Reproducible PubMed query skeleton. It writes raw identifiers only; article
# inclusion, signature extraction, and data-lineage classification require
# source verification and are not automated evidence.
queries <- c(
  '"GSE221521"', '"GSE189005"', '"GSE185011"',
  '"diabetic retinopathy" AND blood AND transcriptome',
  '"diabetic retinopathy" AND PBMC AND biomarker',
  '"diabetic retinopathy" AND gene signature',
  '"diabetic retinopathy" AND machine learning AND GEO'
)
cutoff <- "2026/08/27"
if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Package 'jsonlite' is required.")
rows <- lapply(seq_along(queries), function(i) {
  Sys.sleep(0.4)
  term <- paste0("(", queries[[i]], ") AND (\"1900/01/01\"[Date - Publication] : \"", cutoff, "\"[Date - Publication])")
  url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&retmax=10000&term=",
                utils::URLencode(term, reserved = TRUE))
  hit <- jsonlite::fromJSON(url)
  ids <- as.character(hit$esearchresult$idlist)
  data.frame(query_id = sprintf("Q%02d", i), query = queries[[i]], pmid = ids,
             retrieved_on = "2026-08-27", stringsAsFactors = FALSE)
})
out <- if (length(rows)) do.call(rbind, rows) else data.frame()
seed_path <- file.path("literature", "geo_citation_seeds.csv")
if (file.exists(seed_path)) {
  seeds <- utils::read.csv(seed_path, stringsAsFactors = FALSE)
  seeds <- seeds[!is.na(seeds$pmid) & nzchar(seeds$pmid), , drop = FALSE]
  if (nrow(seeds)) {
    out <- rbind(out, data.frame(query_id = "Q00_GEO_CITATION", query = paste0("GEO citation: ", seeds$dataset_id),
      pmid = as.character(seeds$pmid), retrieved_on = "2026-08-27", stringsAsFactors = FALSE))
  }
}
write.csv(out, file.path("literature", "pubmed_query_results.csv"), row.names = FALSE, na = "")

unique_ids <- sort(unique(out$pmid))
batches <- split(unique_ids, ceiling(seq_along(unique_ids) / 100))
records <- list()
k <- 0L
for (batch in batches) {
  Sys.sleep(0.4)
  url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=",
                paste(batch, collapse = ","))
  response <- jsonlite::fromJSON(url, simplifyVector = FALSE)
  for (pmid in batch) {
    doc <- response$result[[pmid]]
    if (is.null(doc)) next
    ids <- doc$articleids
    id_value <- function(type) {
      hit <- vapply(ids, function(x) identical(x$idtype, type), logical(1))
      if (any(hit)) as.character(ids[[which(hit)[1]]]$value) else NA_character_
    }
    authors <- if (length(doc$authors)) paste(vapply(doc$authors, `[[`, character(1), "name"), collapse = "; ") else NA_character_
    k <- k + 1L
    records[[k]] <- data.frame(
      pmid = pmid,
      title = as.character(doc$title),
      pubdate = as.character(doc$pubdate),
      journal = as.character(doc$fulljournalname),
      doi = id_value("doi"),
      pmcid = id_value("pmc"),
      authors = authors,
      publication_types = paste(unlist(doc$pubtype), collapse = "; "),
      source = "NCBI PubMed ESummary",
      retrieved_on = "2026-08-27",
      stringsAsFactors = FALSE
    )
  }
}
metadata <- if (length(records)) do.call(rbind, records) else data.frame()
write.csv(metadata, file.path("literature", "pubmed_candidate_metadata.csv"), row.names = FALSE, na = "")
