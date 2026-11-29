# Analysis decisions (pre-specified)

**Project start:** 2026-11-29  
**Design revision:** 2026-11-29, before any differential-expression analysis.  
**Rule:** decisions below are fixed before looking at DEA results. Any later deviation is
recorded in the "Deviations" section with the reason and date.

## Cohort roles and independence

| Role | Dataset | Use |
|---|---|---|
| Discovery | GSE63060 | Candidate discovery |
| Replication | GSE63061 | Same-consortium technical/platform replication; candidate freeze |
| Independent validation | GSE140829 | Held out from all candidate selection; opened once after freeze |

GSE63060 and GSE63061 have no GSM overlap, but they belong to the same AddNeuroMed
consortium; subject-level overlap cannot be excluded. They are therefore treated as
same-consortium replication, not as two independent epidemiological cohorts.

**Critical rule:** GSE140829 is **not** used to rank, select, or refine candidate genes or
the ML panel. Candidate selection uses GSE63060 + GSE63061 only. GSE140829 is used once,
after the candidate list is frozen, to estimate effects and validate the panel. An
all-three-cohort meta-analysis may be reported descriptively, clearly labelled as not used
for selection.

## Primary and secondary analyses

- **Primary endpoint:** AD vs cognitively normal controls (CTL).
- **Secondary endpoint:** MCI vs CTL.
- **Exploratory:** classifier, signature score, leukocyte composition, APOE-stratified
  analyses, ordinal trend, and descriptive all-cohort meta-analysis.

## Exclusions and QC

- GSE63061: exclude `borderline MCI` (n=3), `OTHER` (n=1), `CTL to AD` (n=1), and
  `MCI to CTL` (n=1) from the primary analysis. Include them only in a sensitivity analysis.
- GSE63060/61: do **not** filter on `included in case-control study = yes` in the primary
  analysis. That flag is a prior-study inclusion flag and is associated with diagnosis;
  use the yes-only subset as a sensitivity analysis only.
- GSE140829: do **not** exclude samples solely because connectivity z < -3. Flag these
  samples (n=12) and run an exclude-versus-include sensitivity analysis.
- Exclude samples only for extreme technical outliers: robust PCA (PC1/PC2 z > 5) or
  array-array correlation < 0.9.
- GSE140829 APOE is missing for 12 samples; exclude them only from APOE-specific analyses.
- GSE140829 has **19 distinct batch labels** (values 20-39), not 39 separate batches.

## Preprocessing

- Do not re-normalize globally. GSE63060/61 are LUMI-normalized log2 values;
  GSE140829 is VST + robust-spline normalized.
- Probe filter (all cohorts): mean log2 expression > 5 and keep the top 75% of probes
  by variance within each cohort. Sensitivity: top 90% and top 50%.
- Collapse multiple probes per gene by highest mean expression.
  Sensitivity: highest variance probe.
- Map gene symbols to current HGNC symbols; if a platform field contains `///`,
  take the first symbol and record it. Sensitivity: drop all such probes.
- Use Entrez ID as the cross-platform key where available (GPL6947/GPL10558 annotations;
  HGNC mapping for GPL15988), with HGNC symbol for display. If Entrez is unavailable,
  fall back to uppercase symbol.
- Exclude hemoglobin genes (HBB, HBA1, HBA2, HBD, HBG1, HBG2, HBM, HBQ1, HBZ) from the
  primary analysis if they dominate expression; retain them in a sensitivity analysis.
- Verify sex labels with XIST and RPS4Y1: predict female when XIST > RPS4Y1; flag
  discordant samples, use metadata sex in the primary analysis, and exclude discordant
  samples in a sensitivity analysis.

## Differential expression

- Engine: `pylimma` 0.3.0 (R limma port): `lm_fit` -> `contrasts_fit` -> `e_bayes` ->
  `top_table`. `top_table` must be called with `number` equal to the number of genes;
  the default returns only 10.
- Models:
  - GSE63060/61: `~ diagnosis + age + sex`.
  - GSE140829: `~ diagnosis + age + sex`; batch is a sensitivity covariate.
- `e_bayes(trend=True)` for the primary analysis; `robust=True` as sensitivity.
- Multiple testing: Benjamini-Hochberg FDR within each contrast.
- Report genomic inflation lambda and QQ plots for each cohort/contrast; expect lambda
  1.0-1.3. Lambda > 1.5 triggers a confounder review before interpreting results.
- Sensitivity analyses: alternative probe collapse, outlier exclusion, APOE adjustment
  (GSE140829), inclusion of atypical GSE63061 labels, and batch-restricted analyses.

## Candidate freeze (GSE63060 + GSE63061 only)

- Discovery DEG: FDR < 0.05 and |logFC| >= 0.2 (about 1.15-fold). Sensitivity: |logFC|
  >= 0.1 and >= 0.5. Rationale: blood AD effects are usually small; a 0.5 threshold would
  discard most biologically plausible candidates.
- Replication: same direction in GSE63061, **one-sided p < 0.05**, and |logFC| >= 0.2.
  Two-sided p is also reported.
- Meta-analysis (GSE63060 + GSE63061, logFC): fixed-effect inverse-variance; FDR < 0.05.
  DerSimonian-Laird random effects as sensitivity (two studies; unstable, interpret cautiously).
- Selection stability: 100 bootstrap resamples of the discovery cohort; retain genes
  selected in >= 70% of resamples where computationally feasible.
- **Freeze** the candidate list and record the git commit hash in this file before opening
  GSE140829 for validation.
- Tier 1 (replicated) = discovery + replication + two-cohort meta criteria.
- Tier 2 (early) = Tier 1 genes with MCI signal (see below).
- GSE140829 validation (after freeze): same direction as discovery and one-sided p < 0.05;
  report effect size and 95% CI. Do not re-rank or re-select based on GSE140829.
- **Final validated** = replicated candidates that also pass GSE140829 validation.
  Report all candidates with pass/fail, not only the successes.

## MCI and early-stage signal

- Primary MCI contrast: MCI vs CTL in GSE63060 and GSE63061, with the same covariates.
- MCI meta-analysis across GSE63060 + GSE63061 (MCI n=189 vs CTL n=238 in the primary
  analysis); GSE140829 MCI analysis is descriptive validation after freeze.
- Ordinal trend test across CTL (0) -> MCI (1) -> AD (2) in GSE63060 and GSE63061,
  adjusted for age and sex; use a linear trend contrast and report nominal p and FDR.
- Early-change candidate: validated AD candidate with MCI same direction, p < 0.05 in
  discovery or MCI meta FDR < 0.05, and trend p < 0.05.
- Do not claim prediction of MCI-to-AD conversion; the series matrices do not contain
  analyzable conversion labels. Timebox two days to check supplementary files; if absent,
  state the cross-sectional limitation explicitly.

## Enrichment

- Primary input: discovery DEGs (FDR < 0.05), up and down separately.
- Secondary input: Tier 1/2 genes; if fewer than 10 genes, describe only, without formal
  enrichment inference.
- Libraries: GO BP/CC/MF, KEGG, Reactome; FDR < 0.05.
- GSEA prerank on the limma t-statistic using all genes.
- Cache GMT files and record their versions for reproducibility.

## Leukocyte composition

- Marker-based ssGSEA (Bindea 2013 / LM22-style markers), stored in
  `data/metadata/cell_markers.gmt` with citations.
- Only report cell types with sufficient markers and interpretable biology (CD8 T, CD4 T,
  NK, B, monocytes, neutrophils, dendritic cells, platelets).
- Cell scores as covariates are a sensitivity analysis, not the primary model, because
  over-adjustment is possible.

## Machine learning

- **Training set:** GSE63060 + GSE63061. GSE63061 is part of training/replication, not an
  independent external cohort.
- **External validation:** GSE140829 only, opened once after the panel is frozen.
- **Feature selection:** for the internal sensitivity analysis, re-selected inside every
  outer training fold; no use of validation labels. The external model uses the frozen
  top-20 panel selected from GSE63060 + GSE63061 only.
- **Primary model:** L2 logistic regression with a C grid. Elastic-net, linear SVM, and
  random forest were planned comparisons but were not used in the final analysis.
- **Internal estimate:** repeated stratified 5-fold CV (5 repeats) with feature selection
  and cohort-specific standardization re-estimated inside each outer fold. An apparent
  fixed-panel CV is reported only as an optimistic comparator.
- **External standardization:** control mean/SD from GSE140829 as primary; all-sample
  standardization as sensitivity. Rank transform was not run.
- Metrics: AUC with bootstrap 95% CI (2,000 resamples), sensitivity, specificity,
  PPV/NPV at cohort prevalence and 20% prevalence, calibration, Brier score.
- Permutation test: 1,000 label shuffles of the external cohort with fixed predictions.
- Benchmarks inside GSE140829: age + sex only; APOE4 carrier only; APOE4 + age + sex;
  panel; panel + APOE; panel + APOE + age + sex. Report paired AUC differences.
- Exploratory: apply the AD-trained model to MCI vs CTL in GSE140829; this is not a
  conversion prediction.
- If Tier 1/2 has fewer than 5 genes, use the top 100 discovery DEGs as the feature pool
  and label the analysis exploratory.

## Reporting

- All primary results reported as effect size + 95% CI, with p/FDR supporting.
- STROBE and TRIPOD checklists completed in `docs/reporting_checklists.md`.
- Candidate biomarkers are described as candidates; no clinical-utility claim.

## Candidate freeze record

- **Frozen at:** 2026-11-29T14:29:47Z (UTC)
- **Selection cohorts:** GSE63060 (discovery) + GSE63061 (replication) only.
- **GSE140829 status at freeze:** expression matrix parsed and QC/PCA inspected, but **no
  differential-expression analysis was run** and it was not used for ranking or selection.
- **Replicated candidates:** 142
- **Early candidates:** 131
- **Candidate table SHA256 (post-correction):** `9fe95a77cd68bf2dfeb492d86c2312210b42f1be8be8f5866bccde30ad152ec0`
- **Original freeze commit:** `5221b2cdb546c13376ab1cc3641e82f2cac01870`
- **Original freeze tag:** `freeze-2026-11-29`
- **Post-freeze correction (2026-11-30):** MCI contrast `se_raw` and the two-sided
  meta-analysis p-value were corrected. The 142-AD-candidate list and 131 early candidates
  were unchanged; 141/142 remained significant in MCI meta-analysis; MCI meta FDR < 0.05
  changed from 5,734 to 5,693 genes; independent validation remained 105 nominal and 85
  batch-adjusted (75 overlap). Details in `docs/review_response.md` and
  `tests/test_meta.py`.
- **Corrected analysis commit:** `e2f60654703f78dd1d4f1570a128c29049ee41ae`
- **Corrected analysis tag:** `freeze-2026-11-30-corrected`
- **Manifest:** `data/metadata/candidate_freeze_manifest.json`

## Deviations

| Date | Planned | Actual | Reason |
|---|---|---|---|
| 2026-11-29 | Use GSE140829 in replication/meta for Tier 1 | Hold GSE140829 out; freeze candidates on GSE63060 + GSE63061 only; validate once in GSE140829 | Avoid circularity: using the validation cohort for selection would invalidate the independence claim |
| 2026-11-29 | Discovery |logFC| >= 0.5 | Discovery |logFC| >= 0.2, with 0.1 and 0.5 sensitivity | Blood AD transcript effects are typically 1.1-1.3-fold; 0.5 would discard most plausible candidates |
| 2026-11-29 | Probe variance > 0.1 | Keep top 75% of probes by variance | A 0.1 variance cutoff retained only 1,000-2,900 genes; top 75% retains ~13,000-18,000 genes and is data-adaptive |
| 2026-11-30 | Internal nested CV with fixed panel (0.83) | Honest nested feature selection: 0.828 ± 0.006; apparent fixed-panel 0.830 retained as optimistic comparator | Feature selection and cohort standardization were previously done before splitting; the corrected pipeline re-estimates both inside each outer fold |
| 2026-11-30 | Primary model elastic-net logistic regression | L2 logistic regression with C grid | Small fixed panel; L2 gives stable coefficients and the external comparison is the main endpoint |
| 2026-11-30 | Fig. 4 "replication pass = 156" | Flow from 482 discovery DEGs → 142 replicated → 133 measurable, then two alternative validation models: 105 nominal and 85 batch-adjusted (overlap 75); 156 is the count among all 12,018 common genes | 156 was not the numerator from 482; 85 is not a subset of 105, so the two validation models are shown as branches |
