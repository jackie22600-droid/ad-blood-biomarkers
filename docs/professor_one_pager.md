# Blood transcriptomic signatures of Alzheimer's disease and mild cognitive impairment

**A multi-cohort reanalysis with pre-specified independent validation**

## The question

Can we find blood transcripts that are reproducibly altered in Alzheimer's disease (AD), and are those changes already present in mild cognitive impairment (MCI)?

## Why it matters

Blood is accessible, but blood transcriptomic biomarkers have a reproducibility problem. Many published candidates are selected and tested in the same cohort, or are confounded by age, sex, leukocyte composition, or APOE. A clean discovery–replication–validation design is needed before any candidate is taken seriously.

## What I did

- **Discovery:** GSE63060 (AD 145, MCI 80, controls 104).
- **Replication:** GSE63061 (AD 139, MCI 109, controls 134).
- **Independent validation:** GSE140829 (AD 204, MCI 134, controls 249).
- **Total:** 1,304 available; 1,298 included in the primary analysis (6 atypical GSE63061 labels excluded).
- Froze the candidate list after GSE63060 + GSE63061; GSE140829 was not analyzed until after the freeze.
- limma-style models adjusted for age and sex; fixed-effect meta-analysis; ordinal CTL→MCI→AD trend.
- GO/KEGG/Reactome enrichment; ssGSEA marker-score analysis; nested cross-validated ML; APOE benchmark.
- Sensitivity analyses: SVA, batch, probe collapse, outliers, sex discordance.

## Key findings

1. **142 replicated candidates**; 482 discovery DEGs (FDR < 0.05, |log2FC| ≥ 0.2), 96.8% direction concordance, effect-size Spearman ρ = 0.94 among DEGs.
2. **105 of 133 measured candidates validated** in GSE140829 (same direction, one-sided p < 0.05); 85 met the threshold in a separate batch-adjusted model (75 overlap with the nominal set).
3. **131 early candidates**; 123 measurable in GSE140829 and 105 nominally validated. 141/142 AD candidates were also significant in MCI meta-analysis. This is a cross-sectional MCI association, not prediction of progression.
4. **Biology:** down-regulated ribosome/translation/RNA metabolism and mitochondrial OXPHOS genes; up-regulated neutrophil degranulation, innate immune, TNF, and IL-4/IL-13 pathways. M2 macrophage marker scores were higher in AD in all three cohorts; these are enrichment scores, not measured cell proportions.
5. **ML reality check:** internal sensitivity AUC 0.83 ± 0.01 with feature re-selection inside outer folds (apparent fixed-panel 0.83), but external AUC only 0.57 (AD) and 0.58 (MCI). APOE + age + sex reached 0.67 for AD; the transcript panel added essentially nothing. For MCI, the panel added ~0.04 AUC.

## Limitations

Cross-sectional; no MCI conversion labels; blood not brain; microarray and VST scale differences; high genomic inflation (λ 3.0–5.6); no medication/comorbidity/RNA-quality data; APOE unavailable in discovery; no wet-lab validation. The candidate panel is **not** a clinical diagnostic test.

## What I would like to learn / next steps

- Which of the 142 candidates are robust at the protein level in plasma?
- Can a small qPCR or targeted panel be measured in a prospective MCI cohort with conversion outcomes?
- How do cell composition, medication, and RNA quality affect the signal?
- I would value guidance on assay design, prospective cohort access, and whether this is suitable for a student journal/conference or a preprint.

**Code and full manuscript:** https://github.com/jackie22600-droid/ad-blood-biomarkers
