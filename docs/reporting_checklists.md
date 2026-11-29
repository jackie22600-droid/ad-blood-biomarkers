# Reporting checklists

## STROBE (observational study)

| Item | Status | Note |
|---|---|---|
| 1. Title/abstract | Done | Indicates multi-cohort reanalysis and candidate biomarkers |
| 2. Background/rationale | Done | Introduction |
| 3. Objectives | Done | Three pre-specified questions |
| 4. Study design | Done | Discovery–replication–validation |
| 5. Setting | Done | Public GEO cohorts; dates/accessions |
| 6. Participants | Done | AD/MCI/CTL definitions from GEO metadata |
| 7. Variables | Done | Diagnosis, age, sex, APOE (validation), batch |
| 8. Data sources/measurement | Done | Illumina arrays; GEO series matrices |
| 9. Bias | Partly | Discussed: batch, cell composition, RNA quality, medication |
| 10. Study size | Done | All available samples; no sample-size calculation |
| 11. Quantitative variables | Done | log2 expression, age continuous, sex binary |
| 12. Statistical methods | Done | limma, meta-analysis, BH FDR, SVA sensitivity |
| 13. Participants/flow | Done | Sample counts; exclusions documented |
| 14. Descriptive data | Done | Table 1 |
| 15. Outcome data | Done | DEG counts and validation counts |
| 16. Main results | Done | Effect sizes, CIs, FDR, validation |
| 17. Other analyses | Done | SVA, batch, APOE, cell composition, ML |
| 18. Key results | Done | Abstract/Discussion |
| 19. Limitations | Done | Explicit section |
| 20. Interpretation | Done | Cautious; no clinical-utility claim |
| 21. Generalisability | Done | Discussed |
| 22. Funding | N/A | Independent student project; no funding |

## TRIPOD (prediction model, exploratory)

| Item | Status | Note |
|---|---|---|
| 1. Title | Done | Classifier described as exploratory |
| 2. Abstract | Done | External AUC reported |
| 3. Background | Done | Rationale for panel vs APOE |
| 4. Objectives | Done | External validation and benchmark |
| 5. Data sources | Done | GSE63060/61 training; GSE140829 validation |
| 6. Participants | Done | AD/CTL for training; AD/MCI/CTL validation |
| 7. Outcome | Done | Diagnosis |
| 8. Predictors | Done | Top-20 frozen candidates for external validation; internal sensitivity CV re-selects within outer folds |
| 9. Sample size | Partly | All available; no formal power calculation |
| 10. Missing data | Done | Complete-case; APOE missing 12 |
| 11. Model development | Done | Internal sensitivity: nested feature selection + C grid; apparent fixed-panel comparator |
| 12. Model specification | Done | L2 logistic regression |
| 13. Performance | Done | Internal sensitivity AUC 0.828 ± 0.006; external AUC 0.573 (AD), 0.584 (MCI); CI, sensitivity, specificity, Brier |
| 14. Calibration | Partly | Brier reported; calibration curve not in main figure |
| 15. Model update | N/A | No updating |
| 16. Validation | Done | Independent cohort; control standardization; all-sample sensitivity |
| 17. Results | Done | Table 5; Figure 6 |
| 18. Interpretation | Done | Weak external performance acknowledged |
| 19. Limitations | Done | Cross-platform transfer, no clinical use |
| 20. Implications | Done | Targeted assay/prospective validation needed |
| 21. Supplementary | Done | Code and tables |
| 22. Funding | N/A | Independent project |

## Notes

- The classifier is **exploratory**, not a clinical prediction model. TRIPOD items are reported for transparency, not to claim clinical readiness.
- The candidate list was frozen before GSE140829 differential expression; see `docs/analysis_decisions.md` and `data/metadata/candidate_freeze_manifest.json`.
