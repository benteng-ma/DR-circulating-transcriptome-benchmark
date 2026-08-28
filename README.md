# DR circulating transcriptome benchmark

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22148483.svg)](https://doi.org/10.5281/zenodo.22148483)

This repository contains a leakage-aware, cross-cohort benchmark of circulating
transcriptomic signatures for diabetic retinopathy (DR). The primary clinical
contrast is **DR versus diabetes without DR**. Healthy controls are secondary,
and diabetic nephropathy (DN) and diabetic peripheral neuropathy (DPN) are used
to stress-test complication specificity.

## Core cohorts

| GEO accession | Material / platform | Locked role |
|---|---|---|
| GSE221521 | Peripheral blood leukocyte RNA-seq | Discovery and nested cross-validation |
| GSE189005 | Whole-blood Clariom D array | Cross-platform external validation and DN specificity |
| GSE185011 | PBMC RNA-seq | Small-sample DN/DPN specificity stress test |
| GSE160306 | Post-mortem human retina total RNA-seq | Donor-aware pathway concordance only |

The project never merges cohorts for normalization, never uses an external
cohort to select features or cutoffs, and never treats retinal samples from the
same donor as independent observations.

## Reproduction

From the repository root with R 4.6.1 or a compatible version:

```bash
Rscript scripts/bootstrap_project.R
Rscript scripts/verify_environment.R
Rscript scripts/run_pipeline.R
```

The first complete analysis is governed by
[`reports/analysis_plan.md`](reports/analysis_plan.md). Later changes must be
entered in `reports/deviations.md`; the preregistration file is not silently
rewritten.

## Data policy

Public raw and patient-level expression data are excluded from Git. Every
downloaded file is recorded with URL, access date, byte size, and hashes in
`metadata/file_manifest.csv`. No FASTQ files are downloaded.

## Current state

The frozen public software release is
[v1.0.0](https://github.com/benteng-ma/DR-circulating-transcriptome-benchmark/releases/tag/v1.0.0),
archived in Zenodo at
[https://doi.org/10.5281/zenodo.22148484](https://doi.org/10.5281/zenodo.22148484).
The version-independent concept DOI is
[https://doi.org/10.5281/zenodo.22148483](https://doi.org/10.5281/zenodo.22148483).

## Citation

Please cite the archived version used in an analysis:

> Ma B, Chen B. Cross-cohort transportability and complication specificity of
> circulating transcriptomic signatures for diabetic retinopathy: a
> leakage-aware benchmark. Zenodo. 2026. Version 1.0.0.
> https://doi.org/10.5281/zenodo.22148484
