#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("targets", quietly = TRUE)) stop("Run scripts/bootstrap_project.R first.")
workers <- min(4L, max(1L, parallel::detectCores(logical = FALSE)))
cat(sprintf("Running targets pipeline with a maximum of %d workers.\n", workers))
targets::tar_make()

if (!requireNamespace("testthat", quietly = TRUE)) stop("Package testthat is unavailable.")
result <- testthat::test_dir(file.path("tests", "testthat"), reporter = "summary", stop_on_failure = TRUE)
cat("Pipeline and automated tests completed.\n")
