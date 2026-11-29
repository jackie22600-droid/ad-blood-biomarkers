# Novelty and publication assessment (honest version)

## What is genuinely incremental

1. **Pre-specified discovery–replication–validation with a frozen candidate list.** GSE63060 + GSE63061 were used for selection; GSE140829 was held out until after the freeze. This avoids the circularity common in public-data reanalyses.
2. **A distinct question from Qian et al. (2022), who used the same three GEO cohorts to describe an MCI immune signature and validated it in GSE140829.** Our question is narrower: after freezing a candidate list in two AddNeuroMed batches, how much of the effect direction survives on a different platform, and how much does that reproducible signal contribute to sample-level classification? The first answer is positive; the second is negative.
3. **APOE and leukocyte-composition sensitivity analyses**, including an APOE benchmark for the classifier.
4. **A fully reproducible Python pipeline** using a pure-Python limma port, SHA256-frozen candidates, version-locked environment, and automated tables/figures.
5. **A negative ML translation result**: internal sensitivity AUC 0.83 ± 0.01 with feature re-selection in outer folds (apparent fixed-panel 0.83), external 0.57–0.58; APOE + age + sex outperforms the panel for AD. The internal estimate is reported as a sensitivity analysis; external AUC is the translation test.

## What is not novel

- The three cohorts have been analyzed before (AddNeuroMed and GSE140829 publications).
- Mitochondrial/ribosomal and innate-immune signals in AD blood are not new.
- A descriptive DEG + GO/KEGG paper would be incremental and unlikely to be competitive for a specialist journal.
- There is no wet-lab validation, no prospective cohort, and no conversion outcome.

## Realistic venues

| Venue type | Examples | Fit |
|---|---|---|
| Undergraduate research journal | URNCST Journal; university undergraduate research journals | Good fit if framed as a reproducibility/benchmark study |
| Local/regional student conference | University research days; Hong Kong/Asia-Pacific student symposia | Good fit; poster or 10-minute talk |
| Preprint | medRxiv or bioRxiv (with supervisor approval) | Reasonable after polishing; not a peer-reviewed publication |
| Specialist AD journal | Alzheimer's Research & Therapy, Journal of Alzheimer's Disease | Unlikely without targeted validation or a novel method |
| Top-tier journal | Nature Aging, Lancet Neurology, Alzheimer's & Dementia | Not realistic for this design |

## What would materially raise the novelty

1. **Targeted validation** of 10–20 candidates by qPCR or a multiplex assay in an independent, prospectively collected blood cohort.
2. **MCI conversion outcome**: does the signature predict progression to AD? This requires follow-up labels not present in the GEO series matrices.
3. **Cell-type-resolved validation** (e.g., sorted monocytes/lymphocytes) to determine whether the signal is cell-intrinsic or compositional.
4. **Protein-level validation** in plasma (e.g., Olink/SomaScan) for the top candidates.
5. **A methods contribution**: a benchmark of cross-platform transfer and calibration for blood transcriptomic classifiers, using this pipeline as a case study.

## Suggested framing

> "A pre-specified multi-cohort reanalysis identifies a reproducible mitochondrial/ribosomal and innate-immune blood signature in AD and MCI, but the candidate panel does not transfer as a cross-platform classifier and does not outperform APOE plus age and sex."

This framing is defensible, honest, and still demonstrates competence in study design, statistics, reproducible computing, and biological interpretation. It is stronger than overclaiming a diagnostic biomarker.

## Bottom line

This is a solid **student research project** and a credible **CV/professor-facing portfolio piece**. It is not, by itself, a specialist-journal publication. With targeted wet-lab validation or a prospective conversion cohort, the project could become a genuine contribution.
