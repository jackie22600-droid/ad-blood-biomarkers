---
title: "Blood transcriptomic signatures of Alzheimer's disease and mild cognitive impairment: a multi-cohort reanalysis with independent validation"
subtitle: "A reproducible reanalysis of GSE63060, GSE63061, and GSE140829"
date: "2026-11-29"
---

# Abstract

**Background.** Blood-based biomarkers could make Alzheimer's disease (AD) assessment more accessible, but blood transcriptomic signatures have been difficult to reproduce across cohorts. We asked which blood transcripts are reproducibly altered in AD, which changes are already present in mild cognitive impairment (MCI), and whether a multi-gene panel transfers to an independent cohort.

**Methods.** We reanalyzed three public whole-blood microarray cohorts: GSE63060 (discovery; AD 145, MCI 80, controls 104), GSE63061 (same-consortium replication; AD 139, MCI 109, controls 134), and GSE140829 (independent validation; AD 204, MCI 134, controls 249). A total of 1,304 samples were available; 1,298 were included in the primary analysis after excluding six atypical GSE63061 labels. Differential expression was estimated with limma-style linear models adjusted for age and sex. Candidate genes were frozen using GSE63060 and GSE63061 only; GSE140829 was held out until after the freeze. We performed fixed-effect meta-analysis, ordinal trend testing across control-MCI-AD, GO/KEGG/Reactome enrichment, marker-based ssGSEA leukocyte composition analysis, and nested cross-validated machine learning.

**Results.** In discovery, 482 genes passed FDR < 0.05 and |log2 fold change| >= 0.2. Of these, 142 replicated in GSE63061 under a pre-specified one-sided criterion and two-cohort meta-analysis. After freezing, 133 of the 142 candidates were measured in GSE140829; 127 (95.5%) changed in the same direction and 105 (78.9%) showed one-sided p < 0.05; 85 met the threshold in a separate batch-adjusted model (75 overlap with the nominal set). The signal was dominated by down-regulation of ribosomal, translation, and mitochondrial genes and up-regulation of neutrophil degranulation and innate immune pathways. M2 macrophage ssGSEA scores were higher in AD across all three cohorts, while B-cell and dendritic-cell scores were lower in subsets. A 20-gene transcript classifier trained on GSE63060 and GSE63061 achieved an internal sensitivity AUC of 0.83 ± 0.01 with feature re-selection inside outer training folds (apparent fixed-panel estimate 0.83; both are internal estimates, not clinical performance claims) but external AUCs of only 0.57 for AD and 0.58 for MCI. In GSE140829, APOE plus age and sex reached an internal AUC of 0.67 for AD, and adding the transcript panel did not materially improve discrimination (0.67).

**Conclusions.** In a pre-specified reproducibility analysis, a blood transcriptomic signature characterized by ribosomal/translational suppression and innate immune activation is detectable in AD and largely already present in MCI. These data support a cross-sectional MCI association, not prediction of progression. However, the candidate panel does not transfer well as a cross-platform classifier, and it does not outperform APOE plus age and sex for AD discrimination. These findings support the biology but argue against clinical use of the current panel without targeted assay development and prospective validation.

**Keywords:** Alzheimer's disease; mild cognitive impairment; blood transcriptomics; biomarkers; reproducibility; machine learning; APOE

# Introduction

Alzheimer's disease is the most common cause of dementia and a growing public-health burden [1]. The NIA-AA research framework defines AD biologically using amyloid, tau, and neurodegeneration biomarkers [2], but cerebrospinal fluid and positron emission tomography are invasive or expensive. Blood-based markers are attractive because they are accessible and scalable [3]. Blood transcriptomics offers a complementary readout of systemic immune and metabolic states, and several studies have reported AD-associated gene-expression changes in whole blood [4,5].

Two problems limit translation. First, blood transcriptomic effects are small and sensitive to age, sex, medication, RNA quality, and leukocyte composition. Second, candidate lists often fail to replicate across cohorts, platforms, and preprocessing choices. The AddNeuroMed consortium generated two widely used whole-blood microarray batches, GSE63060 and GSE63061 [5], and GSE140829 provides a larger, independent dementia cohort with APOE genotype, age, sex, and batch information [6]. These resources make a pre-specified discovery-replication-validation design feasible.

MCI is the clinically important early stage [18]. Cross-sectional MCI-versus-control contrasts cannot establish conversion risk, but they can identify changes that are already present before dementia. We therefore treated AD versus control as the primary endpoint and MCI versus control as a secondary, early-stage analysis.

A recent study used the same three GEO cohorts to describe an MCI immune signature that validated in GSE140829 [19]. Our question is deliberately narrower: once a candidate list is frozen after two AddNeuroMed batches, how much of the effect direction survives on a different platform, and how much does that reproducible signal contribute to sample-level classification? This separates reproducibility from classification performance, which is the main contribution of the present analysis.

We asked three questions. First, which blood transcripts are reproducibly altered in AD across two AddNeuroMed batches? Second, which of these changes are already present in MCI, and do they show a monotonic control-MCI-AD trend? Third, does a frozen multi-gene panel discriminate AD or MCI in an independent cohort, and how does it compare with APOE and age/sex?

The analysis was pre-specified in `docs/analysis_decisions.md`. Candidate selection used only GSE63060 and GSE63061. GSE140829 was not analyzed for differential expression until the candidate list had been frozen, avoiding the circularity of selecting genes in a cohort and then calling that cohort an independent validation.

# Methods

## Data sources and cohort roles

We used three public whole-blood expression datasets downloaded from the NCBI Gene Expression Omnibus (GEO) [8] via FTP. GSE63060 (Illumina HumanHT-12 v3, GPL6947) was the discovery cohort (AD 145, MCI 80, controls 104). GSE63061 (Illumina HumanHT-12 v4, GPL10558) was the same-consortium replication cohort (AD 139, MCI 109, controls 134; three borderline MCI, one OTHER, one control-to-AD, and one MCI-to-control sample were excluded from the primary analysis). GSE140829 (Illumina HumanHT-12 v4, GPL15988, nuID probes) was the independent validation cohort (AD 204, MCI 134, controls 249). The three cohorts had no overlapping GSM identifiers. GSE63060 and GSE63061 belong to the same AddNeuroMed consortium and are therefore treated as technical/platform replication rather than as independent epidemiological cohorts. GSE140829 contributed 19 distinct batch labels (values 20-39), which were examined as a sensitivity covariate. A total of 1,304 samples were available; 1,298 were included in the primary analysis after excluding six atypical GSE63061 labels.

The study used de-identified public data and required no institutional review board approval. We followed STROBE reporting principles for observational research [16] and TRIPOD principles for prediction-model reporting [15].

## Preprocessing and quality control

GSE63060 and GSE63061 were already LUMI-normalized log2 expression matrices; GSE140829 was variance-stabilized and robust-spline normalized. We did not re-normalize globally. Probes were filtered to mean log2 expression > 5 and the top 75% of variance within each cohort. Multiple probes per gene were collapsed to the probe with the highest mean expression. Gene symbols were mapped to current HGNC symbols; probes with ambiguous `///` symbols were assigned the first symbol in the primary analysis, with a sensitivity analysis dropping them. Entrez identifiers were retained where available. Hemoglobin genes were inspected but were not dominant among differential results. Sex labels were checked using XIST and RPS4Y1: a sample was predicted female when XIST exceeded RPS4Y1; discordant samples were flagged, metadata sex was used in the primary model, and discordant samples were excluded in a sensitivity analysis. Extreme outliers were defined by robust PCA (PC1/PC2 z > 5) or array-array correlation < 0.9. For GSE140829, connectivity z < -3 was flagged but not used for primary exclusion; an exclude-versus-include sensitivity analysis was performed.

## Differential expression

Differential expression was estimated with the Python limma port `pylimma` 0.3.0 [7], using `lm_fit`, `contrasts_fit`, `e_bayes`, and `top_table`. The primary model was `~ diagnosis + age + sex`, with control as the reference. GSE140829 batch was examined as a sensitivity covariate; batches with fewer than 10 samples were merged. Empirical Bayes moderation used `trend=True`; `robust=True` and `trend=False` were sensitivity analyses. Multiple testing used Benjamini-Hochberg FDR within each contrast. We report the genomic inflation factor lambda, calculated from the median chi-square statistic. As a sensitivity analysis for hidden technical structure, we added one to five weighted surrogate variables estimated by `wsva` with the biological design protected [9].

## Candidate freeze

Discovery DEGs were defined as FDR < 0.05 and |log2 fold change| >= 0.2. Replication required the same direction in GSE63061, one-sided p < 0.05, and |log2 fold change| >= 0.2. A fixed-effect inverse-variance meta-analysis of GSE63060 and GSE63061 required FDR < 0.05. The candidate list was then frozen and its SHA256 recorded before GSE140829 differential expression was run. GSE140829 was used once, for validation: same direction and one-sided p < 0.05; no re-ranking or re-selection was permitted. A descriptive all-three-cohort meta-analysis was not used for selection.

## MCI and ordinal trend

MCI-versus-control analyses used the same covariates. We performed a two-cohort MCI meta-analysis and an ordinal linear trend test across control (0), MCI (1), and AD (2), adjusted for age and sex. Early candidates were defined as validated AD candidates with a same-direction MCI effect, MCI meta FDR < 0.05, and ordinal trend p < 0.05 in both discovery and replication.

## Enrichment and leukocyte composition

Over-representation analysis used Enrichr [12] with GO Biological Process, GO Cellular Component, GO Molecular Function, KEGG 2021 Human, and Reactome 2022 libraries; up- and down-regulated genes were analyzed separately at FDR < 0.05. Marker-based ssGSEA [13] used a curated GMT of neutrophil, monocyte, M2 macrophage, CD4 T, CD8 T, B-cell, NK-cell, dendritic-cell, platelet, and erythrocyte markers derived from LM22/Bindea-style signatures [10,11]. Cell scores were compared across diagnoses with linear models adjusted for age and sex, with Benjamini-Hochberg correction across cell types.

## Machine learning

External validation used the top 20 frozen candidates present in all cohorts. Training used GSE63060 and GSE63061 AD and control samples only. For the internal sensitivity analysis, we re-selected the top 20 genes and re-estimated cohort-specific mean/SD inside each outer training fold: both were estimated from training samples only; C was tuned by inner five-fold cross-validation; and the held-out fold was predicted once. We report the mean AUC across five repeats. An apparent fixed-panel CV, in which the panel was fixed before splitting, is reported only as an optimistic comparator. This follows the selection-bias caution of Ambroise and McLachlan [20]. External features were standardized using GSE140829 control mean/SD; all-sample standardization was a sensitivity analysis. We report AUC with 2,000-sample bootstrap 95% confidence intervals, sensitivity, specificity, PPV/NPV at observed and 20% prevalence, Brier score, and a 1,000-permutation label test. A weighted signature score was also evaluated. Inside GSE140829, we benchmarked age/sex, APOE4 carrier status, APOE plus age/sex, the panel, and panel plus APOE/age/sex using five-fold cross-validation.

## Reproducibility

All analyses used fixed random seeds (42). Package versions are recorded in `requirements-lock.txt`; processed matrices, tables, figures, and the candidate-freeze manifest are retained in the repository. Raw GEO files are not committed. The pipeline is implemented in numbered scripts under `src/scripts/`.

# Results

## Cohort characteristics

| Cohort    | Platform   |   N |   AD |   MCI |   CTL | Age, mean (SD)   |   Female, % | APOE available   |
|:----------|:-----------|----:|-----:|------:|------:|:-----------------|------------:|:-----------------|
| GSE63060  | GPL6947    | 329 |  145 |    80 |   104 | 74.2 (6.5)       |        60.8 | No               |
| GSE63061  | GPL10558   | 388 |  139 |   109 |   134 | 77.2 (6.8)       |        60.3 | No               |
| GSE140829 | GPL15988   | 587 |  204 |   134 |   249 | 73.3 (6.7)       |        52   | Yes              |

The three cohorts differed in size, platform, and age distribution (Table 1). GSE140829 was larger and had APOE genotype for 575 of 587 samples; APOE was not available in the AddNeuroMed cohorts.

## Discovery differential expression

In GSE63060, 15,374 genes passed preprocessing. At FDR < 0.05, 3,081 genes differed between AD and controls; 482 also met |log2 fold change| >= 0.2 (130 up, 352 down). The MCI-versus-control contrast was broader (5,272 genes at FDR < 0.05; 1,128 with the effect-size filter). Genomic inflation was high (lambda 3.01 for AD and 5.61 for MCI), and the top genes were dominated by mitochondrial ribosomal, oxidative phosphorylation, and ribosomal proteins, all lower in AD (Figure 3). Surrogate-variable sensitivity analysis reduced lambda to 1.85-2.36 and the number of FDR-significant genes to 1,141-1,773, but the same top genes remained, suggesting that the signal was not solely a global technical artifact.

| Cohort    | Contrast   |   N |   Genes tested |   FDR < 0.05 |   FDR < 0.05 and abs(logFC) >= 0.2 |   Up |   Down |   Genomic inflation lambda |
|:----------|:-----------|----:|---------------:|-------------:|-----------------------------------:|-----:|-------:|---------------------------:|
| GSE63060  | AD_vs_CTL  | 329 |          15374 |         3081 |                                482 |  130 |    352 |                       3.01 |
| GSE63060  | MCI_vs_CTL | 329 |          15374 |         5272 |                               1128 |  436 |    692 |                       5.61 |
| GSE63061  | AD_vs_CTL  | 382 |          13198 |         2113 |                                158 |   24 |    134 |                       3.02 |
| GSE63061  | MCI_vs_CTL | 382 |          13198 |         2360 |                                151 |   34 |    117 |                       3.82 |
| GSE140829 | AD_vs_CTL  | 587 |                |              |                                    |      |        |                       3.22 |

![Figure 3. Volcano plots for AD and MCI versus controls in the discovery cohort.](../results/figures/fig3_volcano.png)

## Replication and candidate freeze

In GSE63061, 2,113 genes differed at FDR < 0.05 in AD versus controls, and 158 met the effect-size filter. Across the 12,018 genes common to the two cohorts, 156 passed the replication criterion (same direction, one-sided p < 0.05, |log2 fold change| >= 0.2). Restricting to the 482 discovery effect-filtered genes, 142 passed replication and also passed the two-cohort meta-analysis at FDR < 0.05. Direction concordance among discovery DEGs was 96.8%, and effect-size Spearman correlation was 0.94 among DEGs (0.75 across all genes) (Figure 4). The 142 replicated candidates were frozen; 131 met the early-candidate criteria. The candidate table SHA256 was recorded before GSE140829 was analyzed.

![Figure 4. Effect-size concordance between discovery and replication, and candidate attrition.](../results/figures/fig4_concordance.png)

## Independent validation in GSE140829

Of the 142 frozen candidates, 133 were measured in GSE140829. A total of 127 (95.5%) changed in the same direction as discovery, and 105 (78.9%) met one-sided p < 0.05. Direction concordance was far beyond chance in an unadjusted binomial test (p = 6.6 x 10^-31), and the number of nominally validated genes exceeded the 5% expectation (p = 2.7 x 10^-109); these tests do not account for gene-gene correlation and should be read descriptively. In a separate batch-adjusted model, 85 met the threshold; 75 of these overlapped with the 105 nominal set, so the two models are related but not nested. This is consistent with partial batch-diagnosis confounding. Only 14 candidates met an additional |log2 fold change| >= 0.2 in the VST-normalized validation data, reflecting the smaller effect scale on that platform. The top replicated genes included RPL36AL, MRPL51, NDUFA1, RPS25, NDUFS5, RPA3, COX17, UQCRH, RPS27A, and ATP6V1E1 (Table 3). Among candidates with the smallest validation p-values were EIF3E, DYSF, ZMAT2, DNAJA1, and TAX1BP1. The strong direction concordance, rather than effect-size magnitude, was the main validation signal.

## MCI and early-stage signature

MCI-versus-control meta-analysis identified 5,693 genes at FDR < 0.05, and 141 of the 142 replicated AD candidates were also significant in MCI. Of the 131 early candidates, 123 were measured in GSE140829; 120 changed in the same direction and 105 met one-sided p < 0.05 (34 with |log2 fold change| >= 0.2). Ordinal trend testing showed the same mitochondrial/ribosomal genes ranking at the top. These results indicate that the blood signature is largely present in MCI, but the cross-sectional design cannot determine whether it predicts progression.

## Biological interpretation

Enrichment separated the signature into two coherent arms (Table 4; Figure S1). Up-regulated genes were enriched for neutrophil degranulation, innate immune system, IL-4/IL-13 signaling, leukocyte transendothelial migration, and TNF signaling. Down-regulated genes were overwhelmingly enriched for ribosome, translation, RNA metabolism, cytoplasmic translation, and SRP-dependent cotranslational protein targeting. This pattern is consistent with an innate-immune activation plus a translational/mitochondrial suppression state in AD blood.

| Contrast   | Direction   | Database                   | Term                                                                      |   Adjusted P | Overlap   |
|:-----------|:------------|:---------------------------|:--------------------------------------------------------------------------|-------------:|:----------|
| AD         | up          | GO_Cellular_Component_2023 | Tertiary Granule (GO:0070820)                                             |     8.43e-08 | 12/162    |
| AD         | up          | GO_Cellular_Component_2023 | Ficolin-1-Rich Granule (GO:0101002)                                       |     1.47e-05 | 10/184    |
| AD         | up          | GO_Cellular_Component_2023 | Secretory Granule Membrane (GO:0030667)                                   |     1.47e-05 | 12/279    |
| AD         | up          | Reactome_2022              | Neutrophil Degranulation R-HSA-6798695                                    |     0.000135 | 15/468    |
| AD         | up          | GO_Cellular_Component_2023 | Cytoplasmic Vesicle Membrane (GO:0030659)                                 |     0.00102  | 11/389    |
| AD         | up          | GO_Cellular_Component_2023 | Phagocytic Vesicle (GO:0045335)                                           |     0.00102  | 6/100     |
| AD         | up          | GO_Cellular_Component_2023 | Ficolin-1-Rich Granule Membrane (GO:0101003)                              |     0.00102  | 5/60      |
| AD         | up          | GO_Cellular_Component_2023 | Specific Granule (GO:0042581)                                             |     0.00148  | 7/159     |
| AD         | down        | KEGG_2021_Human            | Ribosome                                                                  |     2.17e-35 | 42/158    |
| AD         | down        | GO_Biological_Process_2023 | Translation (GO:0006412)                                                  |     2.7e-35  | 49/234    |
| AD         | down        | Reactome_2022              | Translation R-HSA-72766                                                   |     5.48e-35 | 52/281    |
| AD         | down        | Reactome_2022              | Metabolism Of RNA R-HSA-8953854                                           |     1.19e-33 | 72/666    |
| AD         | down        | GO_Biological_Process_2023 | Cytoplasmic Translation (GO:0002181)                                      |     1.23e-31 | 33/93     |
| AD         | down        | GO_Biological_Process_2023 | Gene Expression (GO:0010467)                                              |     1.18e-30 | 49/296    |
| AD         | down        | Reactome_2022              | Regulation Of Expression Of SLITs And ROBOs R-HSA-9010553                 |     3.17e-30 | 39/167    |
| AD         | down        | GO_Molecular_Function_2023 | RNA Binding (GO:0003723)                                                  |     3.4e-30  | 97/1411   |
| MCI        | up          | GO_Cellular_Component_2023 | Ficolin-1-Rich Granule (GO:0101002)                                       |     3.56e-09 | 23/184    |
| MCI        | up          | Reactome_2022              | Neutrophil Degranulation R-HSA-6798695                                    |     1.4e-08  | 37/468    |
| MCI        | up          | GO_Cellular_Component_2023 | Tertiary Granule (GO:0070820)                                             |     4.81e-08 | 20/162    |
| MCI        | up          | GO_Cellular_Component_2023 | Cytoplasmic Vesicle Membrane (GO:0030659)                                 |     1.53e-07 | 30/389    |
| MCI        | up          | GO_Cellular_Component_2023 | Secretory Granule Membrane (GO:0030667)                                   |     1.53e-07 | 25/279    |
| MCI        | up          | GO_Cellular_Component_2023 | Bounding Membrane Of Organelle (GO:0098588)                               |     2.08e-07 | 46/819    |
| MCI        | up          | GO_Cellular_Component_2023 | Endosome Membrane (GO:0010008)                                            |     1.14e-06 | 27/361    |
| MCI        | up          | GO_Cellular_Component_2023 | Lysosome (GO:0005764)                                                     |     2.33e-06 | 32/503    |
| MCI        | down        | Reactome_2022              | Metabolism Of RNA R-HSA-8953854                                           |     6.27e-35 | 102/666   |
| MCI        | down        | Reactome_2022              | Translation R-HSA-72766                                                   |     2.05e-34 | 67/281    |
| MCI        | down        | Reactome_2022              | SRP-dependent Cotranslational Protein Targeting To Membrane R-HSA-1799339 |     2.44e-33 | 44/108    |
| MCI        | down        | KEGG_2021_Human            | Ribosome                                                                  |     4.15e-33 | 51/158    |
| MCI        | down        | GO_Molecular_Function_2023 | RNA Binding (GO:0003723)                                                  |     8.32e-33 | 148/1411  |
| MCI        | down        | Reactome_2022              | Viral mRNA Translation R-HSA-192823                                       |     3.86e-32 | 40/90     |
| MCI        | down        | Reactome_2022              | Eukaryotic Translation Elongation R-HSA-156842                            |     5.97e-31 | 39/90     |
| MCI        | down        | Reactome_2022              | Eukaryotic Translation Termination R-HSA-72764                            |     5.97e-31 | 39/90     |

![Figure S1. Top enriched terms in discovery AD DEGs.](../results/figures/figS1_enrichment.png)

## Leukocyte composition

Marker-based ssGSEA scores differed modestly. M2 macrophage marker scores were higher in AD in all three cohorts (GSE63060 beta 0.020, FDR 0.005; GSE63061 beta 0.020, FDR 0.014; GSE140829 beta 0.018, FDR 0.002). B-cell marker scores were lower in AD in GSE63061 (beta -0.030, FDR 0.014) and GSE140829 (beta -0.029, FDR 0.002). Dendritic-cell marker scores were lower in the AddNeuroMed cohorts. Monocyte marker scores were higher in GSE140829 (beta 0.009, FDR 0.009). These are marker-score differences, not measured cell proportions. The present analysis does not test whether leukocyte composition explains the candidate-gene signal; that requires a gene-level model with cell-composition covariates (Figure S3).

![Figure S3. Leukocyte marker-score differences estimated by marker-based ssGSEA.](../results/figures/figS3_cell_composition.png)

## Machine learning and APOE benchmark

The frozen 20-gene panel had an apparent fixed-panel CV AUC of 0.830; an internal sensitivity analysis with feature re-selection inside outer training folds gave 0.828 ± 0.006 (mean ± SD across five repeats). Both are internal estimates and not clinical performance claims. The estimate was almost identical because the selected gene set was highly stable across folds. External performance was much lower: AUC 0.573 (95% CI 0.520-0.625) for AD and 0.584 (0.521-0.644) for MCI. All-sample standardization gave similar external AUCs (0.579 for AD; 0.588 for MCI). The weighted signature score performed similarly (AD 0.569; MCI 0.594). In GSE140829, APOE4 carrier status alone reached an internal AUC of 0.644 for AD; APOE plus age and sex reached 0.671. Adding the transcript panel did not improve AD discrimination (0.672). For MCI, APOE plus age and sex reached 0.563, and adding the panel increased AUC to 0.602. External performance was limited. Because platform, cohort, and model-development choices differ together in this design, their contributions to the internal-to-external gap cannot be separated (Table 5; Figure 6).

| Model                                                  | Contrast   | AUC           | 95% CI                |   Sensitivity |   Specificity |   Brier |
|:-------------------------------------------------------|:-----------|:--------------|:----------------------|--------------:|--------------:|--------:|
| 20-gene classifier (internal, honest nested selection) | AD_vs_CTL  | 0.828 ± 0.006 | 5 repeats             |               |               |         |
| 20-gene classifier (internal, apparent fixed panel)    | AD_vs_CTL  | 0.830         | optimistic comparator |               |               |         |
| frozen top-20 panel (external)                         | AD_vs_CTL  | 0.573         | 0.520-0.625           |         0.363 |         0.795 |   0.281 |
| frozen top-20 panel (external)                         | MCI_vs_CTL | 0.584         | 0.521-0.644           |         0.366 |         0.799 |   0.286 |
| signature score (external)                             | AD_vs_CTL  | 0.569         | 0.515-0.621           |         0.309 |         0.847 |         |
| signature score (external)                             | MCI_vs_CTL | 0.594         | 0.535-0.650           |         0.463 |         0.727 |         |
| age_sex (internal CV)                                  | AD_vs_CTL  | 0.534         |                       |         0.211 |         0.863 |   0.249 |
| age_sex (internal CV)                                  | MCI_vs_CTL | 0.526         |                       |         0.545 |         0.538 |   0.249 |
| APOE (internal CV)                                     | AD_vs_CTL  | 0.644         |                       |         0.561 |         0.76  |   0.223 |
| APOE (internal CV)                                     | MCI_vs_CTL | 0.538         |                       |         0.344 |         0.76  |   0.247 |
| APOE_age_sex (internal CV)                             | AD_vs_CTL  | 0.671         |                       |         0.596 |         0.752 |   0.224 |
| APOE_age_sex (internal CV)                             | MCI_vs_CTL | 0.563         |                       |         0.733 |         0.423 |   0.247 |
| panel20_APOE_age_sex (internal CV)                     | AD_vs_CTL  | 0.672         |                       |         0.596 |         0.711 |   0.232 |
| panel20_APOE_age_sex (internal CV)                     | MCI_vs_CTL | 0.602         |                       |         0.435 |         0.74  |   0.252 |

![Figure 6. External validation of the transcriptomic classifier and signature score.](../results/figures/fig6_roc.png)

## Candidate overview

The leading replicated and validated candidates were mitochondrial ribosomal and oxidative-phosphorylation genes (RPL36AL, MRPL51, NDUFA1, NDUFS5, RPS25, COX17, UQCRH, ATP5I), together with immune and stress genes such as GIMAP7, AIF1, DNAJA1, and SORL1 (Table 3; Figure 5). The consistency of the mitochondrial/ribosomal direction across cohorts, despite different platforms and normalization, is the strongest feature of the dataset.

| Gene     |   Discovery logFC |   Discovery FDR |   Replication logFC |   Replication one-sided P |   Meta logFC |   Meta FDR |   MCI meta FDR |   Validation logFC |   Validation one-sided P | Validated   | Early candidate   |
|:---------|------------------:|----------------:|--------------------:|--------------------------:|-------------:|-----------:|---------------:|-------------------:|-------------------------:|:------------|:------------------|
| RPL36AL  |            -0.687 |        1.91e-19 |              -0.444 |                  5.18e-20 |       -0.526 |   6.59e-40 |       1.09e-14 |             -0.067 |                 0.00788  | True        | True              |
| MRPL51   |            -0.558 |        3.02e-24 |              -0.287 |                  1.83e-15 |       -0.387 |   1.12e-39 |       5.98e-18 |             -0.051 |                 0.0258   | True        | True              |
| NDUFA1   |            -1.081 |        6.96e-24 |              -0.5   |                  5.54e-17 |       -0.668 |   8.05e-39 |       4.42e-18 |             -0.114 |                 0.000482 | True        | True              |
| RPS25    |            -0.655 |        1.24e-18 |              -0.454 |                  1.03e-16 |       -0.536 |   7.29e-36 |       5.98e-18 |             -0.081 |                 0.000231 | True        | True              |
| NDUFS5   |            -0.903 |        1.09e-20 |              -0.423 |                  2.17e-16 |       -0.553 |   1.26e-34 |       1.99e-16 |             -0.142 |                 0.000708 | True        | True              |
| RPA3     |            -0.427 |        1.87e-18 |              -0.253 |                  6.22e-13 |       -0.323 |   1.48e-30 |       8.1e-19  |             -0.093 |                 0.000673 | True        | True              |
| COX17    |            -0.518 |        1.72e-18 |              -0.252 |                  2.67e-14 |       -0.329 |   2.38e-30 |       1.04e-16 |             -0.078 |                 0.00738  | True        | True              |
| UQCRH    |            -0.749 |        2.96e-17 |              -0.404 |                  7.76e-14 |       -0.515 |   5.38e-29 |       1.41e-14 |             -0.077 |                 0.044    | True        | True              |
| RPS27A   |            -0.472 |        4.34e-16 |              -0.341 |                  4.97e-13 |       -0.401 |   6.51e-29 |       1.47e-12 |             -0.085 |                 0.000441 | True        | True              |
| ATP6V1E1 |            -0.412 |        2.17e-17 |              -0.222 |                  2.43e-12 |       -0.291 |   2.51e-28 |       7.95e-15 |             -0.017 |                 0.198    | False       | True              |
| SHFM1    |            -0.953 |        3.1e-20  |              -0.364 |                  6.78e-13 |       -0.506 |   2.96e-28 |       1.19e-14 |             -0.067 |                 0.0271   | True        | True              |
| ATP5I    |            -0.724 |        2.14e-18 |              -0.327 |                  3.05e-12 |       -0.445 |   2.26e-27 |       2.28e-13 |             -0.129 |                 7.6e-05  | True        | True              |
| UFC1     |            -0.376 |        2.05e-14 |              -0.216 |                  1.83e-14 |       -0.263 |   3.71e-27 |       1.51e-10 |             -0.028 |                 0.119    | False       | False             |
| ATP5O    |            -0.674 |        2.72e-15 |              -0.39  |                  2.42e-12 |       -0.491 |   8.74e-26 |       1.18e-16 |             -0.11  |                 0.00244  | True        | True              |
| ATP5EP2  |            -0.535 |        2.76e-14 |              -0.321 |                  1.07e-11 |       -0.399 |   3.8e-24  |       3.92e-11 |             -0.07  |                 0.00265  | True        | True              |
| UQCRBP1  |            -0.747 |        4.62e-15 |              -0.498 |                  2.89e-09 |       -0.624 |   3.63e-23 |       3.85e-13 |                    |                          | False       | True              |
| ENY2     |            -0.67  |        2.96e-17 |              -0.292 |                  1.3e-09  |       -0.417 |   3.63e-23 |       3.33e-16 |             -0.07  |                 0.0324   | True        | True              |
| MRPS21   |            -0.49  |        2e-15    |              -0.252 |                  2.83e-10 |       -0.337 |   3.69e-23 |       1.2e-15  |             -0.103 |                 0.00701  | True        | True              |
| ATP6V1D  |            -0.444 |        9.82e-15 |              -0.226 |                  5.42e-11 |       -0.295 |   5.16e-23 |       1.36e-13 |             -0.01  |                 0.344    | False       | True              |
| PSMA3    |            -0.393 |        4.62e-15 |              -0.234 |                  5.8e-09  |       -0.307 |   1.72e-22 |       1.2e-15  |             -0.02  |                 0.275    | False       | True              |

![Figure 5. Top replicated candidates across cohorts.](../results/figures/fig5_candidates.png)

# Discussion

This multi-cohort reanalysis produced three main findings. First, a blood transcriptomic signature of AD is reproducible across two AddNeuroMed batches at the level of direction and rank, with 142 candidates surviving a pre-specified replication and meta-analysis filter. Second, the same signature is largely present in MCI, with 131 early candidates and strong ordinal trends. Third, the signature does not transfer well as a cross-platform classifier: external AUCs were only 0.57-0.58, and the panel did not outperform APOE plus age and sex for AD. The results are therefore more informative about biology and reproducibility than about clinical diagnostic performance.

The down-regulated arm was dominated by ribosomal, translation, RNA-metabolism, and mitochondrial oxidative-phosphorylation genes. Reduced expression of mitochondrial and ribosomal genes in AD blood has been reported previously and may reflect systemic bioenergetic stress, altered leukocyte composition, or RNA-quality differences [4]. The up-regulated arm was enriched for neutrophil degranulation, innate immune signaling, and TNF/IL-4/IL-13 pathways, consistent with the innate immune response reported in GSE140829 [6] and with the broader neuroinflammation literature [17]. The coexistence of innate immune activation and translational suppression is biologically plausible, but the current data cannot distinguish causality, medication effects, or cell-composition effects.

Qian et al. used the same three cohorts to describe an MCI immune signature [19]. Our results agree with an innate-immune component, but our framing separates two questions that are often conflated: whether the frozen direction survives across platforms, and whether the same signal supports sample-level classification. The first was reproducibly positive; the second was not.

Marker-based leukocyte scores differed modestly. M2 macrophage marker scores were higher in AD in all three cohorts, and B-cell marker scores were lower in two cohorts. These are enrichment scores, not measured cell proportions, so they should not be interpreted as direct evidence of macrophage activation or lymphopenia. Whether these marker-score differences explain the candidate-gene signal was not tested here; a gene-level model with measured cell composition is needed. Cell composition remains a confounder that targeted assays should measure directly.

The machine-learning result is deliberately reported as a negative translation finding. An internal sensitivity analysis that repeated feature selection and standardization inside each outer training fold reached 0.83 ± 0.01, almost identical to the apparent fixed-panel estimate; the selected gene set was highly stable across folds. We report this as an internal sensitivity analysis, not as a leakage-corrected estimate of external performance: some probe preprocessing choices were fixed before splitting, and the external evaluation uses a different, frozen panel. External AUC fell to 0.57-0.58. Because platform, cohort, and model-development choices differ together, the present design cannot attribute this gap to a specific source. APOE plus age and sex reached 0.67 for AD, and the panel added essentially nothing; for MCI, the panel added a modest 0.04 AUC. A clinically useful blood transcript panel would need a targeted, platform-stable assay, external calibration, and prospective testing, none of which is provided by a public microarray reanalysis.

The high genomic inflation factors (lambda 3.0-5.6) are a limitation and a warning. They may reflect widespread polygenic signal, but they may also reflect unmeasured batch, center, medication, or RNA-quality effects. Surrogate-variable analysis attenuated but did not eliminate the signal, and the top genes persisted. We therefore emphasize the replicated direction and pathway pattern rather than individual p-values.

This study has several strengths. Candidate selection was frozen before the independent cohort was touched. The validation used a pre-specified one-sided criterion and reported batch sensitivity. We performed SVA, APOE, cell-composition, probe-collapse, outlier, and sex-discordance sensitivity analyses. The pipeline is fully scripted and reproducible.

The limitations are equally important. The design is cross-sectional; MCI status is heterogeneous and conversion labels are not available, so the early signature cannot be interpreted as prediction of progression. Blood is not brain, and the candidates may reflect systemic rather than central disease processes. The AddNeuroMed cohorts share a consortium, and subject-level overlap cannot be excluded despite the absence of GSM overlap. APOE genotype was unavailable in discovery and replication, and APOE was not represented on the GPL6947 annotation. Medication, comorbidity, smoking, and RNA-quality metrics were unavailable. GSE140829 uses VST-normalized nuID data, so effect sizes are not directly comparable to log2 microarray effects. Finally, the classifier was weak externally, and no wet-lab validation was performed.

In conclusion, this reproducibility-focused reanalysis identifies a blood signature characterized by ribosomal/translational and mitochondrial suppression with innate immune activation, already present in MCI, and validates its direction in an independent cohort. These data support a cross-sectional MCI association, not prediction of progression. The candidate panel is not a validated diagnostic test and does not outperform APOE plus age and sex for AD discrimination. The most defensible next step is targeted measurement of a small candidate panel in prospectively collected, clinically annotated blood samples, with cell-composition and medication data, rather than further re-tuning of public microarray classifiers.

# Data and code availability

All data are public GEO accessions GSE63060, GSE63061, and GSE140829. Analysis code, configuration, tables, figures, and the candidate-freeze manifest are available at https://github.com/jackie22600-droid/ad-blood-biomarkers. Raw GEO files and large expression matrices are not committed.

# References

1. Alzheimer's Association. 2024 Alzheimer's disease facts and figures. Alzheimers Dement. 2024;20(5):3708-3821. doi:10.1002/alz.13809.
2. Jack CR Jr, Bennett DA, Blennow K, et al. NIA-AA Research Framework: toward a biological definition of Alzheimer's disease. Alzheimers Dement. 2018;14(4):535-562. doi:10.1016/j.jalz.2018.02.018.
3. Hampel H, O'Bryant SE, Molinuevo JL, et al. Blood-based biomarkers for Alzheimer's disease: towards clinical implementation. Lancet Neurol. 2022;21(1):66-77. doi:10.1016/S1474-4422(21)00361-6.
4. Lunnon K, Ibrahim Z, Proitsi P, et al. A blood gene expression marker of early Alzheimer's disease. J Alzheimers Dis. 2013;33(3):737-753. doi:10.3233/JAD-2012-121363.
5. Lovestone S, Francis P, Kloszewska I, et al. AddNeuroMed—the European collaboration for the discovery of novel biomarkers for Alzheimer's disease. Ann N Y Acad Sci. 2009;1180:36-46. doi:10.1111/j.1749-6632.2009.05064.x.
6. Nachun D, Chung J, Verdier J, et al. Systems-level analysis of peripheral blood gene expression in dementia patients reveals an innate immune response shared across multiple disorders. bioRxiv. 2019. doi:10.1101/2019.12.13.875112.
7. Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43(7):e47. doi:10.1093/nar/gkv007.
8. Barrett T, Wilhite SE, Ledoux P, et al. NCBI GEO: archive for functional genomics data sets—update. Nucleic Acids Res. 2013;41(Database issue):D991-D995. doi:10.1093/nar/gks1193.
9. Leek JT, Storey JD. Capturing heterogeneity in gene expression studies by surrogate variable analysis. PLoS Genet. 2007;3(9):e161. doi:10.1371/journal.pgen.0030161.
10. Newman AM, Liu CL, Green MR, et al. Robust enumeration of cell subsets from tissue expression profiles. Nat Methods. 2015;12(5):453-457. doi:10.1038/nmeth.3337.
11. Bindea G, Mlecnik B, Tosolini M, et al. Spatiotemporal dynamics of intratumoral immune cells reveal the immune landscape in human cancer. Immunity. 2013;39(4):782-795. doi:10.1016/j.immuni.2013.10.003.
12. Kuleshov MV, Jones MR, Rouillard AD, et al. Enrichr: a comprehensive gene set enrichment analysis web server 2016 update. Nucleic Acids Res. 2016;44(W1):W90-W97. doi:10.1093/nar/gkw377.
13. Barbie DA, Tamayo P, Boehm JS, et al. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. Nature. 2009;462(7269):108-112. doi:10.1038/nature08617.
14. Pedregosa F, Varoquaux G, Gramfort A, et al. Scikit-learn: machine learning in Python. J Mach Learn Res. 2011;12:2825-2830.
15. Collins GS, Reitsma JB, Altman DG, Moons KG. Transparent Reporting of a multivariable prediction model for Individual Prognosis Or Diagnosis (TRIPOD): the TRIPOD statement. Ann Intern Med. 2015;162(1):55-63. doi:10.7326/M14-0697.
16. von Elm E, Altman DG, Egger M, et al. The Strengthening the Reporting of Observational Studies in Epidemiology (STROBE) statement: guidelines for reporting observational studies. Lancet. 2007;370(9596):1453-1457. doi:10.1016/S0140-6736(07)61602-X.
17. Heneka MT, Carson MJ, El Khoury J, et al. Neuroinflammation in Alzheimer's disease. Lancet Neurol. 2015;14(4):388-405. doi:10.1016/S1474-4422(15)70016-5.
18. Petersen RC, Smith GE, Waring SC, et al. Mild cognitive impairment: clinical characterization and outcome. Arch Neurol. 1999;56(3):303-308. doi:10.1001/archneur.56.3.303.
19. Qian X, Liu X, Chen S, Tang H, et al. Integrating peripheral blood and brain transcriptomics to identify immunological features associated with Alzheimer's disease in mild cognitive impairment patients. Front Immunol. 2022;13:986346. doi:10.3389/fimmu.2022.986346.
20. Ambroise C, McLachlan GJ. Selection bias in gene extraction on the basis of microarray gene-expression data. Proc Natl Acad Sci U S A. 2002;99(10):6562-6566. doi:10.1073/pnas.102102699.

# Figure and table legends

**Table 1.** Cohort characteristics.

**Table 2.** Differential-expression summary and genomic inflation.

**Table 3.** Top replicated candidates with discovery, replication, meta-analysis, MCI, and independent-validation statistics.

**Table 4.** Top enriched terms in discovery AD DEGs.

**Table 5.** Machine-learning performance and APOE benchmarks. Internal rows use repeated nested CV; external rows use GSE140829. The apparent fixed-panel row is an optimistic comparator.

**Figure 1.** Study design and analysis flow.

**Figure 2.** PCA of global expression by diagnosis.

**Figure 3.** Volcano plots for AD and MCI versus controls in GSE63060.

**Figure 4.** Effect-size concordance and candidate attrition from the 482 discovery DEGs. The 156 replication-passing genes across all 12,018 common genes are not the numerator of the 142 shown here. The 105 nominal and 85 batch-adjusted validation results are alternative models, not a nested sequence; 75 genes overlap.

**Figure 5.** Heatmap and forest plot of top replicated candidates.

**Figure 6.** External ROC curves and signature score by diagnosis.

**Figure S1.** Enrichment dot plot.

**Figure S2.** Candidate gene boxplots across cohorts.

**Figure S3.** Leukocyte composition heatmap.
