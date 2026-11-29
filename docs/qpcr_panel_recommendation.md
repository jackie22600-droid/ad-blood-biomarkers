# qPCR / targeted panel recommendation

**Purpose:** convert the 142 replicated blood transcripts into a practical first-pass
qPCR panel for independent laboratory validation.

**Recommendation:** a **16-gene core panel** plus **8 replacement/backup genes**. All 16
core genes passed the pre-specified discovery/replication/meta-analysis filter, had a
same-direction GSE140829 validation one-sided p < 0.05, and remained significant after
batch adjustment (p < 0.05). Reference genes are proposed separately.

> These are candidate markers for research validation, not a clinical diagnostic panel.
> The microarray classifier was weak externally (AUC 0.57–0.58); qPCR may improve
> technical precision but will not by itself establish clinical utility.

## Selection criteria

1. **Frozen discovery/replication evidence:** member of the 142 replicated candidates
   (GSE63060 + GSE63061 only; GSE140829 held out).
2. **Independent validation:** same direction in GSE140829, one-sided p < 0.05.
3. **Batch robustness:** GSE140829 batch-adjusted one-sided p < 0.05 for core genes.
4. **Early signal:** significant MCI meta-analysis and/or ordinal trend.
5. **Biological interpretability:** balance mitochondrial, ribosomal/translation,
   innate/myeloid, lymphoid/dendritic, and proteostasis axes.
6. **Assay feasibility:** adequate expression, current HGNC symbol, low pseudogene/paralog
   risk, and primer-designable sequence.

## Core 16-gene panel

| Gene | Direction | Biological axis | Meta log2FC | Validation one-sided P | Batch-adjusted P | MCI meta FDR |
|---|---|---|---:|---:|---:|---:|
| SORL1 | Up | AD risk / endosomal trafficking | 0.231 | 1.04e-02 | 3.94e-02 | 2.67e-09 |
| ITGAX | Up | Myeloid / dendritic | 0.251 | 1.27e-03 | 1.99e-02 | 3.48e-09 |
| SLC11A1 | Up | Macrophage activation | 0.240 | 5.02e-03 | 5.26e-03 | 2.72e-04 |
| TCIRG1 | Up | Lysosomal V-ATPase / immune | 0.271 | 1.12e-04 | 3.32e-03 | 2.94e-13 |
| DYSF | Up | Monocyte membrane repair | 0.239 | 4.64e-07 | 2.12e-04 | 7.43e-05 |
| CRISPLD2 | Up | Inflammatory secreted protein | 0.223 | 3.91e-05 | 2.40e-04 | 5.33e-03 |
| NDUFA1 | Down | Mitochondrial complex I | -0.668 | 4.82e-04 | 1.05e-02 | 4.42e-18 |
| NDUFS5 | Down | Mitochondrial complex I | -0.553 | 7.08e-04 | 2.03e-03 | 1.99e-16 |
| ATP5ME | Down | Mitochondrial complex V | -0.445 | 7.60e-05 | 1.23e-02 | 2.28e-13 |
| TOMM7 | Down | Mitochondrial import | -0.684 | 1.19e-04 | 3.69e-03 | 5.79e-13 |
| RPS25 | Down | 40S ribosome | -0.536 | 2.31e-04 | 2.67e-04 | 5.98e-18 |
| RPL35 | Down | 60S ribosome | -0.306 | 1.25e-04 | 1.06e-03 | 4.31e-12 |
| EIF3E | Down | Translation initiation | -0.463 | 3.62e-07 | 1.02e-03 | 9.51e-13 |
| ZMAT2 | Down | Spliceosome / RNA metabolism | -0.314 | 5.98e-06 | 4.70e-03 | 3.48e-06 |
| GIMAP7 | Down | Lymphocyte GTPase | -0.439 | 8.08e-05 | 2.68e-02 | 3.31e-11 |
| FCER1A | Down | Dendritic cell marker | -0.350 | 5.94e-05 | 1.16e-02 | 1.71e-07 |

**Note on symbols:** `ATP5ME` was annotated as `ATP5I` on the microarray platform; use the
current HGNC symbol **ATP5ME** for primer ordering.

## Backups / replacements (8 genes)

| Gene | Direction | Axis | Validation one-sided P | Batch-adjusted P |
|---|---|---|---:|---:|
| COX6C | Down | Mitochondrial complex IV | 1.57e-03 | 2.22e-02 |
| UQCRH | Down | Mitochondrial complex III | 4.40e-02 | 8.65e-04 |
| PFDN5 | Down | Chaperone / proteostasis | 9.18e-05 | 6.63e-04 |
| DNAJA1 | Down | Heat-shock / proteostasis | 1.10e-05 | 1.07e-02 |
| RPL4 | Down | 60S ribosome | 1.53e-04 | 1.40e-03 |
| MYADM | Up | Myeloid | 1.63e-03 | 6.53e-03 |
| LPAR2 | Up | Lysophosphatidic acid receptor | 5.05e-03 | 2.61e-02 |
| NBEAL2 | Up | Platelet / megakaryocyte | 3.25e-03 | 5.73e-03 |

Full rankings and all 142 candidates are in
`results/tables/panel_recommendation.csv` and `results/tables/replicated_candidates.csv`.

## Genes to deprioritize for qPCR

| Gene | Reason |
|---|---|
| ATP5EP2 | Pseudogene (ATP5F1EP2); poor specificity. |
| UQCRBP1 | Pseudogene-like; unstable HGNC protein-coding symbol. |
| PPIAL4A | Pseudogene-like; poor specificity. |
| RPL36AL | Many processed pseudogenes; use only with exon-junction primers and BLAST. |
| RPS27A | Ubiquitin-ribosomal fusion with many pseudogenes; primer-design risk. |
| HSP90AA1 | Multiple pseudogenes/paralogs; primer-design risk. |
| RPS4X | X-linked; sex effects complicate interpretation. |
| CFLAR | Validation one-sided p = 0.46; not robust in GSE140829. |
| CYP4F3 | Validation p = 0.10; MCI meta FDR = 0.85. |
| ATP6V1D / ATP6V1E1 | Validation p = 0.34 / 0.20; batch p = 0.49 / 0.38. |
| NDUFB3 | Validation p = 0.12; batch p = 0.26. |
| CLC / ANXA1 / GZMA / MYL6 | Validation p > 0.05 or batch p > 0.25. |

## Reference genes

Use the geometric mean of **TBP + PPIA + YWHAZ** as the primary normalization set.
These had low across-sample CV (1.5–3.0%) and were not strongly associated with diagnosis
in the discovery/replication cohorts. Alternatives: ACTB or RPLP0, but validate with
geNorm/NormFinder in your own samples.

Avoid using **GAPDH, B2M, HPRT1, or RPS18 as the sole reference**: they showed
diagnosis-associated differences in at least one cohort (ANOVA p < 0.05), which can bias
delta-delta Ct.

## Assay design checklist

- **Primers:** exon-spanning where possible; BLAST against pseudogenes/paralogs; amplicon
  70–150 bp; efficiency 90–110%; R² > 0.99; single melt peak; no-template controls.
- **RNA:** whole blood in PAXgene or equivalent; DNase treatment; record RIN/RNA integrity.
- **RT/qPCR:** consistent RT kit and input; technical triplicates; inter-plate calibrator;
  randomized plate layout with AD/MCI/CTL balanced across plates.
- **Cell composition:** add CD14, FCGR3B, CD3D, and MS4A1 (or complete blood count) as
  covariates/interpretation markers. ITGAX, FCER1A, and GIMAP7 already index myeloid,
  dendritic, and lymphoid compartments, but direct cell counts are better.
- **Batch:** record collection site, date, RNA batch, and plate; include batch in models.
- **Analysis:** delta-delta Ct against the reference geometric mean; pathway scores
  (mitochondrial, ribosomal/translation, innate/myeloid, lymphoid/dendritic); logistic
  model with age, sex, and APOE where available; AUC with 95% CI; calibration; compare
  with APOE + age + sex.
- **Pre-register** the panel and analysis before measuring the validation samples.

## Suggested pilot

- **Discovery/pilot:** 40–60 per group (AD, MCI, CTL) with age/sex/APOE and cell counts.
- **Primary readout:** qPCR panel vs APOE + age + sex for AD and MCI discrimination.
- **Secondary:** pathway scores and correlation with cell composition.
- **Go/no-go:** require the prespecified genes to retain direction and nominal significance;
  do not re-select genes after looking at the qPCR data.

## What would change the recommendation

If your lab has a **prospective MCI cohort with conversion outcomes**, prioritize SORL1,
DYSF, CRISPLD2, NDUFA1/NDUFS5, TOMM7, RPS25, EIF3E, and GIMAP7/FCER1A, and test whether
the baseline panel predicts progression. If the goal is a **mechanistic study**, add the
mitochondrial/ribosomal pathway genes and measure cell-type-specific transcripts from
sorted monocytes/lymphocytes.
