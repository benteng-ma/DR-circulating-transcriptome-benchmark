library(targets)

tar_option_set(packages = c("yaml", "digest"), format = "rds", memory = "transient")

invisible(lapply(list.files("R", pattern = "\\.R$", full.names = TRUE), source))

list(
  tar_target(file_manifest, download_core_geo(include_large_raw = TRUE)),
  tar_target(sample_metadata, build_sample_metadata()),
  tar_target(metadata_audit, audit_sample_metadata(sample_metadata)),
  tar_target(expression_audit, audit_expression_files(sample_metadata)),
  tar_target(cohort_manifest, write_cohort_manifest(sample_metadata, expression_audit)),
  tar_target(data_audit_html, write_data_audit_html(sample_metadata, metadata_audit, expression_audit), format = "file")
)
