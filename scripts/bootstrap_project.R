#!/usr/bin/env Rscript

options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = min(4L, max(1L, parallel::detectCores(logical = FALSE))))
Sys.setenv(RENV_CONFIG_PPM_ENABLED = "FALSE")

if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
if (!file.exists("renv/activate.R")) renv::init(bare = TRUE, restart = FALSE)

core_packages <- c("yaml", "digest", "targets", "testthat", "data.table", "BiocManager")
missing <- core_packages[!vapply(core_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) renv::install(missing)

if (identical(Sys.getenv("INSTALL_ANALYSIS_STACK"), "true")) {
  analysis <- c("ggplot2", "pROC", "PRROC", "boot", "glmnet", "rsample",
                "yardstick", "lme4", "lmerTest", "broom", "broom.mixed",
                "patchwork", "igraph", "ggraph", "HGNChelper", "msigdbr")
  renv::install(analysis)
}

if (identical(Sys.getenv("INSTALL_BIOCONDUCTOR_STACK"), "true")) {
  bioc_core <- c("GEOquery", "Biobase", "limma", "edgeR", "oligo",
                 "AnnotationDbi", "org.Hs.eg.db", "singscore",
                 "ComplexHeatmap", "progeny", "decoupleR", "pd.clariom.d.human",
                 "clariomdhumantranscriptcluster.db")
  renv::install(paste0("bioc::", bioc_core))
  tryCatch(
    renv::install("bioc::GSVA"),
    error = function(e) message(
      "Optional GSVA installation failed; core preprocessing remains usable: ",
      conditionMessage(e)
    )
  )
}

renv::snapshot(type = "all", prompt = FALSE)
cat("Bootstrap complete. Later-phase packages are installed only when\n",
    "INSTALL_ANALYSIS_STACK=true and/or INSTALL_BIOCONDUCTOR_STACK=true are set.\n", sep = "")
