# Preregistration-style analysis plan

**Frozen before inspection of benchmark performance results:** 2026-08-27  
**Protocol version:** 0.1.0  
**Primary manuscript:** *Cross-cohort transportability and complication specificity of circulating transcriptomic signatures for diabetic retinopathy: a leakage-aware benchmark*

This file defines the first complete analysis. Once committed, substantive
changes are recorded in `reports/deviations.md` and do not silently replace
this version.

## Questions and estimands

The primary question is whether published circulating transcriptomic scores
discriminate DR from diabetes without DR in genuinely independent cohorts and
across RNA-seq/microarray platforms. Secondary questions are whether scores
misclassify DN or DPN as DR, how performance depends on data-lineage
independence, and whether a small pathway-based model has more stable external
transportability. Retinal data address directional pathway concordance, not
diagnostic performance or causality.

The primary endpoint for each eligible signed or coefficient-based signature is
AUROC for DR versus DM_NO_DR in an independent cohort. AUPRC, 95% bootstrap
confidence intervals, Cliff's delta, score direction, and gene coverage are
co-primary reporting components but not independent claims of mechanism.

Secondary endpoints include DR versus HC, DM_NO_DR versus HC, DR versus DN,
DR versus DPN, DR versus all non-DR diabetic samples, and DN/DPN false-positive
rates only when a cutoff can be locked without using the target cohort.

## Locked cohort roles

- **GSE221521:** peripheral blood leukocyte RNA-seq discovery cohort; DR versus
  DM_NO_DR is used for nested cross-validation and final model locking. Healthy
  controls are secondary and never replace diabetic controls in the primary task.
- **GSE189005:** whole-blood Clariom D external cohort; cross-platform validation,
  DN specificity, duration-stratified sensitivity analysis, and confounding audit.
  Original clinical diagnosis is primary; author clustering groups B/C are only
  sensitivity strata.
- **GSE185011:** PBMC RNA-seq DN/DPN stress-test cohort. It is never used for
  training or model modification. Emphasis is on effect sizes, intervals, exact
  or permutation inference, and raw points because each group is expected to be
  small.
- **GSE160306:** post-mortem human retina total RNA-seq; donor-aware pathway
  stage/region concordance only. Samples are not treated as independent donors.

Expected counts are assertions to audit, not inputs to label assignment.

## Eligibility and exclusions

Samples must be human, publicly accessible, have an unambiguous source sample,
and have a clinical group that can be conservatively harmonized. Ambiguous DR,
DN, or DPN labels are excluded from the relevant contrast and retained in the
metadata with a reason. Healthy controls are never relabeled as diabetes without
DR. No FASTQ reprocessing is planned. A finite additional-cohort search is
limited to human blood/leukocyte/PBMC datasets with DR and diabetes-without-DR
donors and accessible donor-level expression; unclear labels, DR-versus-healthy
only cohorts, or cohorts requiring extensive FASTQ processing are excluded.

## Preprocessing

Each cohort is processed independently. Cohorts are never jointly normalized or
ComBat-corrected. External outcomes do not determine filtering, transformation,
feature coverage, probe choice, or score direction.

- Integer count matrices: filter within the relevant training cohort using
  edgeR `filterByExpr`, TMM normalize, and derive log2 CPM/voom values.
- Non-integer RNA-seq matrices: document the supplied scale, avoid duplicate
  normalization, and use rank-based scores. GSE185011 FPKM values are transformed
  as log2(FPKM + 1).
- GSE189005: raw CEL/RMA with `oligo` is primary if technically reproducible.
  The GEO processed matrix is a fallback recorded as a deviation. Multiple probes
  are collapsed using annotation confidence and then the median; highest IQR is
  sensitivity-only and never uses disease labels.
- GSE160306: public counts are TMM/log2 CPM or voom transformed without breaking
  donor-region pairing.

QC outliers are defined by pre-specified technical criteria and sample identity
checks. Results with and without flagged outliers are retained; outcome-driven
deletion is prohibited.

## Gene mapping and coverage

Identifiers map to HGNC-approved symbols using a recorded annotation version.
Ensembl version suffixes are removed. Legacy symbols may be corrected with
HGNChelper. Ambiguous one-to-many mappings are excluded and logged. Missing
signature genes are not imputed. Coverage >=80% is primary, 70-79% is primary
but flagged, 60-69% is sensitivity-only, and <60% receives no formal performance
estimate.

## Literature signatures and data lineage

The literature cutoff is 2026-08-27. PubMed, PubMed Central, Europe PMC,
Crossref, journal pages, and supplements are used. A primary signature requires
a finite verifiable gene list plus directions or complete coefficients. Unsigned
lists are exploratory only. Automatic extraction creates a verification queue
and is not accepted as evidence until checked against the cited location.

Validation lineage is **independent** only when the validation cohort contributed
nothing to discovery, direction, feature ranking, tuning, or cutoff selection;
**partially contaminated** when it informed any such step; **reused** when
performance is reported on discovery data; and **unclear** when source material
is insufficient.

## Scoring and metrics

Published complete formulas are reproduced literally when all required inputs
are available. Otherwise signed gene lists use direction-aware singscore.
Unsigned scores are exploratory. No published signature is retrained in a
benchmark cohort. AUROC and AUPRC are primary continuous-score metrics with
2,000 stratified bootstrap replicates; Cliff's delta and direction are reported.
Cutoff metrics are reported only from a training-locked cutoff. No external
Youden optimization is allowed. Case-control prevalence is not treated as
clinical prevalence, and PPV/NPV are not generalized to clinical populations.

For each primary signature, at least 500 size-matched random gene sets are drawn
from the shared measurable universe, expression-stratified when feasible. The
empirical tail probability is a technical negative-control result, not biological
significance.

## Specificity categories

Categories are assigned without changing numerical thresholds after results are
seen:

- **DR-specific candidate:** directionally concordant DR-versus-DM effect in an
  independent external cohort, lower scores in DN and DPN than DR, and no clear
  excess DN/DPN false positives under a valid locked cutoff.
- **General diabetes signal:** separates diabetes/DR from HC but does not
  reproducibly separate DR from DM_NO_DR.
- **Shared microvascular-complication signal:** separates DR from DM_NO_DR but
  similarly elevates DN and/or DPN, or yields high complication false positives.
- **Unstable/non-transportable:** material direction reversal or loss of effect
  across independent cohorts with adequate coverage.
- **Insufficient evidence:** inadequate coverage, missing direction/formula, or
  intervals too wide for the above classifications.

Classification remains conservative when confidence intervals are wide; a small
cohort cannot alone confer DR specificity.

## Pathway model and leakage controls

Hallmark and PROGENy rank-based pathway scores are primary; filtered Reactome is
exploratory. Gene sets contain 15-200 genes, require adequate discovery coverage
and >=70% external coverage, and redundant pathways are removed without external
outcomes. Only ridge logistic regression, elastic net logistic regression, and a
simple unpenalized pathway score are compared.

GSE221521 uses repeated stratified nested cross-validation: 5 outer folds x 10
repeats and 5 inner folds. All feature filtering, redundancy removal,
standardization, alpha/lambda selection, and cutoff selection occur inside
training data. Out-of-fold predictions, selected features, coefficients, seeds,
and fold membership are stored. Samples and donors cannot cross folds. External
cohorts enter only after the feature set, hyperparameters, directions, and cutoff
rule are locked. The final label is `consensus score` only if pre-specified
stability, external discrimination/specificity, retinal concordance, and scoring
method robustness gates pass; otherwise it is `pathway-based benchmark model`.

## Retinal model

For a small pre-defined pathway set, the primary model is
`score ~ disease_stage + retinal_region + available age/sex/RIN/PMI + (1|donor)`.
Covariates with severe missingness are omitted and logged; simplified and
complete-case models are separated. Stage, ordinal trend, region, disease-region
interaction, and paired region contrasts are reported. If the mixed model is
unstable, duplicateCorrelation/dream or donor fixed effects are sensitivity
analyses. Pathway tests use Benjamini-Hochberg FDR. Results are described as
cross-tissue directional concordance, never proof that blood reveals retinal
mechanism.

## Sensitivity analyses

Pre-defined analyses cover 60/70/80% coverage thresholds, singscore versus
ssGSEA, DR-versus-DM versus DR-versus-HC, duration and available covariate strata
in GSE189005, donor/region/technical-variable variants in GSE160306, pre-defined
outlier inclusion/exclusion, training-label permutations, matched random gene
sets, and literature-lineage restrictions.

## Multiplicity, missingness, and interpretation

Pathway and high-dimensional exploratory tests use Benjamini-Hochberg FDR within
their declared families. Signature benchmark estimates emphasize effects and
confidence intervals; multiplicity is disclosed and no isolated nominal P value
defines success. Missing values remain missing and are summarized by cohort and
variable. Complete-case adjustment is secondary unless missingness is low.

This cross-sectional benchmark evaluates discrimination, not future risk. Blood
signals are not retinal causal mechanisms; enrichment, machine-learning
contribution, and cross-tissue concordance generate or support hypotheses only.

## Deviations and reproducibility

Every material change is timestamped in `reports/deviations.md` with rationale,
impact, and whether it was made before or after viewing the affected outcome.
Primary artifacts record source script, input hashes, Git commit, software
versions, timestamp, and seed in `results/results_registry.csv`.
