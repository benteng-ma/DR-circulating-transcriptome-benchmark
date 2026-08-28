#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
root <- project_root()
core <- c("renv", "yaml", "digest", "targets", "testthat")
advanced <- c("GEOquery", "Biobase", "limma", "edgeR", "oligo", "AnnotationDbi",
              "org.Hs.eg.db", "pd.clariom.d.human",
              "clariomdhumantranscriptcluster.db", "HGNChelper", "msigdbr",
              "singscore", "GSVA", "progeny", "decoupleR",
              "glmnet", "rsample", "yardstick", "pROC", "PRROC", "lme4",
              "lmerTest", "broom", "broom.mixed", "ggplot2", "patchwork",
              "ComplexHeatmap", "igraph", "ggraph")
pkgs <- unique(c(core, advanced))
status <- data.frame(
  component = pkgs,
  required_phase = ifelse(pkgs %in% core, "Phase 0-1", "Phase 3-6"),
  installed = vapply(pkgs, requireNamespace, logical(1), quietly = TRUE),
  version = vapply(pkgs, function(p) if (requireNamespace(p, quietly = TRUE)) {
    as.character(utils::packageVersion(p))
  } else NA_character_, character(1)),
  stringsAsFactors = FALSE
)
write_csv_atomic(status, file.path("results", "logs", "environment_packages.csv"))
capture.output(sessionInfo(), file = file.path("results", "logs", "sessionInfo.txt"))

disk_ok <- TRUE
if (.Platform$OS.type == "windows") {
  free <- suppressWarnings(as.numeric(tail(system2("powershell", c("-NoProfile", "-Command", shQuote("(Get-PSDrive -Name E).Free")), stdout = TRUE), 1)))
  disk_ok <- is.finite(free) && free / 1024^3 >= 50
  cat(sprintf("E drive free: %.1f GiB\n", free / 1024^3))
}
cat(sprintf("R version: %s\n", getRversion()))
cat(sprintf("Phase 0-1 packages available: %d/%d\n", sum(status$installed[status$required_phase == "Phase 0-1"]), sum(status$required_phase == "Phase 0-1")))
if (!all(status$installed[status$required_phase == "Phase 0-1"]) || !disk_ok) quit(status = 1)
