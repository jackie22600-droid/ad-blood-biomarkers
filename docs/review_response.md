# Response to review

**Date:** 2026-11-30  
**Scope:** corrections requested after the first full read of the manuscript, figures, and code.

## 1. Internal AUC and feature-selection leakage

**Issue raised:** the 0.83 internal AUC was obtained with the top-20 panel and cohort-wise
z-scoring fixed before cross-validation, so held-out samples contributed to feature
selection and standardization.

**What was changed:**

- `src/scripts/08_ml.py` now contains `_nested_cv_with_selection`: within each outer
  training fold, it re-estimates cohort-specific mean/SD and re-selects the top 20 genes by
  Welch t-statistic using training samples only; C is tuned by inner five-fold CV; the
  held-out fold is predicted once.
- The apparent fixed-panel CV is retained only as an **optimistic comparator**.
- External standardization is explicitly control mean/SD from GSE140829; an all-sample
  standardization sensitivity is reported.

**Result:**

| Estimate | AUC |
|---|---:|
| Apparent fixed-panel CV (optimistic comparator) | 0.830 |
| Internal sensitivity: nested feature-selection CV (5 repeats) | **0.828 ± 0.006** |
| External AD (GSE140829, control mean/SD) | 0.573 (95% CI 0.520–0.625) |
| External MCI (GSE140829, control mean/SD) | 0.584 (0.521–0.644) |
| External AD, all-sample standardization | 0.579 |
| External MCI, all-sample standardization | 0.588 |

The estimate is almost identical because the same genes were selected in every fold: 15
genes were selected in all 25 outer folds. We report 0.828 ± 0.006 as an **internal
sensitivity analysis** of the nested pipeline, not as a leakage-corrected estimate of
external performance: some probe preprocessing choices were fixed before splitting, and the
external evaluation uses a different, frozen panel. The external AUC is the relevant
translation test.

**Files updated:** `src/scripts/08_ml.py`, `results/tables/ml_internal_cv.csv`,
`results/tables/ml_standardization_sensitivity.csv`, `results/tables/ml_performance.csv`,
`results/tables/table5_ml.md`, `manuscript/main.md`, `docs/analysis_decisions.md`,
`docs/reporting_checklists.md`.

## 2. Figure 4 and the number 156

**Issue raised:** 156 is the number of replication-passing genes among **all common genes**,
not the number of the 482 discovery DEGs that passed replication; the actual count from
482 is 142, and those 142 also passed meta-analysis. Figure 4 should show the 133
measurable step so the denominator of 105 is visible.

**What was changed:**

- Figure 4B now shows the flow:
  **482 discovery DEGs → 142 replicated (replication + meta) → 133 measurable in
  GSE140829 → two alternative validation models: 105 nominal and 85 batch-adjusted
  (overlap 75).** The 85 is not a subset of the 105.
- The Results text now states: "Across the 12,018 genes common to the two cohorts, 156
  passed the replication criterion. Restricting to the 482 discovery effect-filtered genes,
  142 passed replication and also passed the two-cohort meta-analysis."
- The Figure 4 legend states that 156 is not the numerator of the 142 shown.

**Files updated:** `src/scripts/10_figures.py`, `results/figures/fig4_concordance.pdf/png`,
`manuscript/main.md`, `README.md`.

## 3. Conclusion, title, and MCI framing

**Issue raised:** the conclusion should focus on cross-cohort reproducibility; the MCI
result is a cross-sectional association, not prediction of progression; use the manuscript
title publicly; the 131 early candidates should be reported with 123 measurable and 105
validated.

**What was changed:**

- Public-facing title is now **"Blood transcriptomic signatures of Alzheimer's disease and
  mild cognitive impairment"** with the subtitle "A multi-cohort reanalysis with
  pre-specified independent validation" (README, one-pager, slides, manuscript).
- The abstract, discussion, and conclusion now state explicitly that the MCI findings are
  cross-sectional associations and do not predict progression.
- The early-candidate flow is reported as **131 early candidates → 123 measurable → 105
  nominally validated**.
- The conclusion is framed around reproducibility: the frozen direction survives across
  platforms, whereas the classifier does not transfer.

**Files updated:** `manuscript/main.md`, `docs/professor_one_pager.md`,
`docs/professor_slides.md`, `src/scripts/13_build_slides.py`, `README.md`,
`docs/abstract_zh.md`, `docs/pitch_script.md`.

## 4. Novelty relative to Qian et al.

**Issue raised:** Qian et al. used the same three GEO cohorts to study an MCI immune
expression signature and validated it in GSE140829; the novelty should be stated more
specifically.

**What was changed:**

- The Introduction now cites Qian et al. (2022) and states the narrower question: after
  freezing a candidate list in two AddNeuroMed batches, how much of the effect direction
  survives on a different platform, and how much does that reproducible signal contribute
  to sample-level classification?
- The Discussion explicitly contrasts the two questions and notes that the first answer is
  positive while the second is negative.
- Ambroise & McLachlan (2002) is cited in the Methods for the feature-selection leakage
  correction.

**New references:**

- Qian X, Liu X, Chen S, Tang H, et al. Integrating peripheral blood and brain
  transcriptomics to identify immunological features associated with Alzheimer's disease in
  mild cognitive impairment patients. Front Immunol. 2022;13:986346.
  doi:10.3389/fimmu.2022.986346.
- Ambroise C, McLachlan GJ. Selection bias in gene extraction on the basis of microarray
  gene-expression data. Proc Natl Acad Sci U S A. 2002;99(10):6562-6566.
  doi:10.1073/pnas.102102699.

**Files updated:** `manuscript/main.md`, `docs/novelty_assessment.md`.

## 5. Meta-analysis correction (MCI standard errors and p-values)

**Issue raised:** the MCI contrast inherited the AD contrast's standard errors, and the
two-sided meta-analysis p-value was multiplied by 2.

**What was changed:**

- `run_limma` now computes `se_raw` from the matching `stdev_unscaled` column for each
  contrast, instead of always using column 0 (the AD contrast).
- `meta.py` now uses `chi2.sf(z^2, df=1)` directly; the extra factor of 2 was removed.
- Regression tests were added in `tests/test_meta.py`: one checks the two-sided p-value,
  one checks that AD and MCI use their own standard errors.
- The affected stages were rerun: `03_dea.py`, `04_ordinal_trend.py`,
  `05_freeze_candidates.py`, and `06_validate_candidates.py`.

**Impact after correction:**

- The 142 replicated candidates are unchanged.
- The 131 early candidates are unchanged.
- 141 of 142 AD candidates remain significant in MCI meta-analysis.
- The number of MCI meta-analysis genes at FDR < 0.05 changed from 5,734 to **5,693**.
- Validation remains 105 nominal, 85 batch-adjusted, with **75 overlap**.
- The candidate-table SHA256 changed to
  `9fe95a77cd68bf2dfeb492d86c2312210b42f1be8be8f5866bccde30ad152ec0`.
- MCI-related FDR values in Table 3, the qPCR panel document, and the manuscript were
  regenerated.

**Files updated:** `src/adbm/dea.py`, `src/adbm/meta.py`, `tests/test_meta.py`,
`results/tables/*`, `manuscript/main.md`.

## 6. Final submission wording (manuscript only)

Two wording refinements were applied to the English manuscript; the professor one-pager,
slides, and email drafts were intentionally left unchanged.

- **ssGSEA:** the Results and Discussion now state that marker scores differ by diagnosis
  and that the analysis does **not** test whether leukocyte composition explains the
  candidate-gene signal. A gene-level model with measured cell composition is required for
  that question.
- **AUC:** the Results and Discussion now state that external performance was limited
  (fixed-panel AUC 0.573 for AD; 0.584 for MCI) and that the design cannot separate the
  contributions of platform, cohort, and model-development choices to the
  internal-to-external gap.

**Files updated:** `manuscript/main.md`, `manuscript/main.pdf`, `manuscript/main.docx`.

## Presentation focus

Use the corrected **Figure 4** and **Figure 6** as the main visuals:

1. Figure 4 shows that the frozen direction survives from discovery to an independent
   cohort (482 → 142 → 133 → 105 nominal / 85 batch-adjusted; overlap 75).
2. Figure 6 shows the internal sensitivity estimate and the weak external classifier, with
   the APOE + age + sex benchmark.

This gives the professor a clear narrative: the expression signal is reproducible, but the
sample-level classifier is not ready for clinical use.
