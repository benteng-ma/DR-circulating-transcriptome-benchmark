# Analysis deviations

No deviations have been recorded. This file is append-only after the analysis
plan is first committed.

## 2026-08-28 — Random-gene-set matching implementation detail

- **Timing:** locked after the first published-signature performance table was
  inspected, but before any random-gene-set result was generated.
- **Protocol basis:** the frozen plan already requires at least 500 size-matched
  random sets from a shared measurable universe, expression-stratified when
  feasible. It did not specify the number of expression strata or treatment of
  signed versus coefficient slots.
- **Implementation:** use the intersection of HGNC genes in the three circulating
  blood expression objects, excluding every published-signature gene. Within
  each target cohort, match every measured signature slot to the same mean-
  expression decile. Preserve up/down slot counts for signed panels and preserve
  the coefficient assigned to each slot for the published linear formula.
  Generate exactly 500 sets per released primary signature-cohort row.
- **Impact:** this is a technical negative control only. The empirical upper-tail
  probability cannot redefine eligibility, reverse a score, select a signature,
  or upgrade a biological claim. The choice was not made to optimize any
  observed AUROC.

## 2026-08-28 — Operational specificity classification

- **Timing:** implemented after the main and secondary numeric performance
  tables were inspected.
- **Protocol basis:** the five specificity categories and their clinical meaning
  were frozen in the original analysis plan, but the exact operational order
  for mixed evidence was not machine-readable.
- **Implementation:** use no new AUROC magnitude threshold. Statistical support
  means a bootstrap lower bound above 0.5; instability requires eligible cohort
  estimates on opposite sides of 0.5 plus at least one interval excluding 0.5.
  A general diabetes signal requires supported DR-versus-HC separation without
  supported DR-versus-diabetic-control separation. A DR-specific candidate also
  requires matched-random support, complication separation, and a valid locked
  cutoff; the last requirement is unavailable for every current signature.
- **Impact:** categories summarize already reported results and cannot alter the
  performance table. The post-result timing is explicit and the classification
  is conservative: uncertainty resolves to “insufficient evidence,” not success.

## 2026-08-28 — Signature-level retinal analysis and interval reporting

- **Timing:** the signature-level retinal models were released after the blood
  benchmark but before the optional pathway model. Frozen technical-flag rules
  were specified after the all-sample retinal models and before inspecting the
  flag-exclusion results.
- **Protocol basis:** the original plan prioritized pathway concordance in
  retina but also required retinal stage, region, repeated-measures, and
  technical-variable sensitivity analyses. Applying the nine already frozen
  published scores first was a bounded cross-tissue extension and did not use
  retinal outcomes to change any score.
- **Implementation:** all nine scores were fitted non-selectively with the same
  donor-aware covariate models. The prespecified duplicateCorrelation fallback
  was applied to every score. Frozen technical flags were then excluded as a
  sensitivity analysis while retaining the original 79-sample z scale.
- **Reporting enhancement:** 95% confidence intervals were added mechanically
  after initial result inspection using the already reported coefficient,
  standard error, and model degrees of freedom. Estimates, P values, Q values,
  model selection, and interpretation rules were not changed.
- **Impact:** these analyses are exploratory cross-tissue association evidence,
  not diagnostic validation, pathway causality, or a substitute for the still
  pending leakage-safe pathway model.

## 2026-08-28 — External fixed-cutoff non-degeneracy gate

- **Timing:** added after the first complete pathway-model output was inspected.
- **Trigger:** the discovery OOF cutoff classified every GSE189005 and
  GSE185011 sample as non-DR. Its zero complication false-positive rates would
  otherwise satisfy the frozen relative-FPR gate despite zero DR sensitivity.
- **Implementation:** the complication cutoff gate is now evaluable as passing
  only when the same fixed cutoff identifies at least one true-positive DR case
  in each external primary comparison. No cutoff is reselected, rescaled, or
  calibrated in either external cohort.
- **Impact:** this is a conservative validity correction, not a performance
  optimization. The model already failed the frozen GSE189005 interval,
  parsimony, coefficient-sign, and retinal gates, so its final label remains
  “pathway-based benchmark model.”

## 2026-08-28 — Unexecuted ssGSEA scoring sensitivity

- **Timing:** documented at Phase 7 closeout after all executable frozen
  sensitivity families and figures were complete.
- **Protocol basis:** the original analysis plan listed singscore-versus-ssGSEA
  among sensitivity analyses. The optional GSVA package remained unavailable
  because its HDF5 dependency did not compile under the locked R 4.6.1 Windows
  toolchain.
- **Implementation:** no ad hoc ssGSEA substitute was written after seeing the
  results. Literal published formulas and direction-aware singscore remain the
  primary methods. Random-gene controls, duplicate-collapse, technical-flag,
  duration, lineage, repeated-measures, pathway-variant, and label-permutation
  sensitivities were completed independently.
- **Impact:** one scoring-method sensitivity is unavailable. This does not alter
  the primary estimates or support an upgrade of any signature or pathway
  model. The limitation will be disclosed in the manuscript.

## 2026-08-28 — GSE189005 covariate-stratum boundary

- **Timing:** operationalized with the duration sensitivity after primary
  benchmark inspection.
- **Protocol basis:** the plan allowed duration and available covariate strata
  but did not predefine post-result cutpoints for continuous age or BMI.
- **Implementation:** only the two source-reported diabetes-duration categories
  were evaluated. No median, tertile, or optimized age/BMI threshold was
  created. Sex-, age-, and BMI-stratified signature searches were not run in the
  28-sample DR-versus-diabetic-control endpoint because they would create very
  small cells and undeclared cutpoints.
- **Impact:** this prevents exploratory subgroup searching. The available
  continuous covariates can still enter a clearly labelled adjusted descriptive
  model during manuscript revision if scientifically required, but cannot
  rescue or replace the locked primary benchmark.
