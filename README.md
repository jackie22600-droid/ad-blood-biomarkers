# Blood transcriptomic signatures of Alzheimer's disease and mild cognitive impairment

**A multi-cohort reanalysis with pre-specified independent validation**

**Status:** analysis complete, manuscript draft available.  
**Repository:** https://github.com/jackie22600-droid/ad-blood-biomarkers

A pre-specified, reproducible reanalysis of three public whole-blood microarray cohorts to
identify candidate biomarkers for Alzheimer's disease (AD) and mild cognitive impairment
(MCI).

> **Caveat.** These are candidate biomarkers from public, cross-sectional data. They are
> **not clinically validated** and must not be used as a diagnostic test. The transcript
> panel did not outperform APOE + age + sex for AD discrimination.

## Key results

- **Discovery (GSE63060):** 482 genes at FDR < 0.05 and |log2FC| >= 0.2 (130 up, 352 down).
- **Replication (GSE63061):** 142 candidates survived same-direction replication
  (one-sided p < 0.05) and two-cohort meta-analysis; 96.8% direction concordance and
  Spearman rho = 0.94 among discovery DEGs.
- **Independent validation (GSE140829):** 133 of 142 candidates measured; 127 (95.5%)
  same direction; **105 (78.9%) one-sided p < 0.05**; 85 met the threshold in a
  separate batch-adjusted model (75 overlap with the nominal set).
- **Early signature:** 131 early candidates; 123 measurable in GSE140829; 105 nominally
  validated. This is a cross-sectional MCI association, not prediction of progression.
- **Biology:** down-regulated ribosome/translation/RNA metabolism and mitochondrial
  OXPHOS genes; up-regulated neutrophil degranulation, innate immune, TNF, and
  IL-4/IL-13 pathways. M2 macrophage marker scores were higher in AD in all three
  cohorts; these are enrichment scores, not measured cell proportions.
- **ML reality check:** internal sensitivity AUC 0.83 ± 0.01 with feature re-selection
  inside outer training folds (apparent fixed-panel 0.83); external AUC 0.57 (AD) and
  0.58 (MCI). APOE + age + sex reached 0.67 for AD; the panel added essentially nothing.

The candidate list was frozen with GSE63060 + GSE63061 only; GSE140829 was not analyzed
for differential expression until after the freeze. The freeze manifest is
`data/metadata/candidate_freeze_manifest.json`.

- **Original freeze (2026-11-29):** `46e8b4c6b5fe4129f40c4dfecc79bd7bbe09d62cbea31b21351f6df0de5c5b4a`
- **Corrected analysis (2026-11-30; current candidate table):** `9fe95a77cd68bf2dfeb492d86c2312210b42f1be8be8f5866bccde30ad152ec0`

## Data

| Role | Dataset | Platform | AD | MCI | CTL | Key covariates |
|---|---|---|---|---|---|---|
| Discovery | GSE63060 | Illumina HT-12 v3 (GPL6947) | 145 | 80 | 104 | age, sex |
| Replication | GSE63061 | Illumina HT-12 v4 (GPL10558) | 139 | 109 | 134 | age, sex |
| Independent validation | GSE140829 | Illumina HT-12 v4 (GPL15988, nuID) | 204 | 134 | 249 | age, sex, APOE, batch |

**A total of 1,304 samples were available; 1,298 were included in the primary analysis**
after excluding six atypical GSE63061 labels (3 borderline MCI, 1 OTHER, 1 CTL-to-AD,
1 MCI-to-CTL).

All data are downloaded from NCBI GEO FTP. Raw and large processed matrices are not
committed.

## Figures

- [Study design](results/figures/fig1_study_design.png)
- [PCA by diagnosis](results/figures/fig2_pca.png)
- [Volcano plots](results/figures/fig3_volcano.png)
- [Concordance and candidate attrition](results/figures/fig4_concordance.png)
- [Candidate heatmap and forest plot](results/figures/fig5_candidates.png)
- [External ROC and signature score](results/figures/fig6_roc.png)
- [Enrichment](results/figures/figS1_enrichment.png)
- [Candidate boxplots](results/figures/figS2_candidate_boxplots.png)
- [Leukocyte composition](results/figures/figS3_cell_composition.png)

## Manuscript and documents

- `manuscript/main.md` — English IMRaD manuscript source
- `manuscript/main.pdf` — formatted PDF
- `manuscript/main.docx` — editable Word version
- `docs/analysis_decisions.md` — pre-specified analysis decisions and deviations
- `docs/cv_bullet.md` — CV entries (English/Chinese)
- `docs/abstract_zh.md` — Chinese abstract
- `docs/professor_one_pager.md` — one-page professor summary
- `docs/professor_slides.pptx` / `.pdf` — 10-slide presentation
- `docs/professor_meeting_request.md` / `.eml` / `_zh.eml` — email drafts (English/Chinese) + meeting agenda (attachments embedded)
- `docs/pitch_script.md` — 3-minute oral script
- `docs/novelty_assessment.md` — honest publication/novelty assessment
- `docs/review_response.md` — point-by-point response to the first full review
- `docs/reporting_checklists.md` — STROBE/TRIPOD checklists
- `docs/qpcr_panel_recommendation.md` — 16-gene core qPCR panel, 8 backups, reference genes, and assay checklist
- `results/tables/panel_recommendation.csv` — panel ranking with meta/validation/batch/MCI statistics

## Reproduce

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\pip.exe install -r requirements-lock.txt

.\.venv\Scripts\python.exe src\scripts\00_download.py
.\.venv\Scripts\python.exe src\scripts\01_parse.py
.\.venv\Scripts\python.exe src\scripts\02_preprocess.py
.\.venv\Scripts\python.exe src\scripts\03_dea.py
.\.venv\Scripts\python.exe src\scripts\04_ordinal_trend.py
.\.venv\Scripts\python.exe src\scripts\05_freeze_candidates.py
.\.venv\Scripts\python.exe src\scripts\06_validate_candidates.py
.\.venv\Scripts\python.exe src\scripts\07_cell_composition.py
.\.venv\Scripts\python.exe src\scripts\08_ml.py
.\.venv\Scripts\python.exe src\scripts\09_enrichment.py
.\.venv\Scripts\python.exe src\scripts\10_figures.py
.\.venv\Scripts\python.exe src\scripts\11_tables.py
.\.venv\Scripts\python.exe src\scripts\12_build_manuscript.py
.\.venv\Scripts\python.exe src\scripts\13_build_slides.py
```

Note: `00_download.py` downloads ~350 MB from NCBI FTP. If the network is slow, download
the files with aria2 and place them in `data/raw/` before running `01_parse.py`.

## Reproducibility

- `requirements-lock.txt` — exact package versions (Python 3.12.10)
- `config/analysis.yaml` — thresholds and model parameters
- `data/metadata/candidate_freeze_manifest.json` — SHA256 and freeze record
- `data/metadata/download_manifest.json` — download checksums
- All random processes use seed 42.

## Limitations

Cross-sectional design; no MCI-to-AD conversion labels; blood is not brain; microarray
platform differences (log2 vs VST); high genomic inflation (lambda 3.0-5.6); no
medication, comorbidity, or RNA-quality data; APOE unavailable in discovery; same-consortium
replication; no wet-lab validation; weak cross-platform ML transfer.

## License

- Code: GPL-3.0 (see `LICENSE`), because `pylimma` is GPL-3.0.
- Manuscript and figures: CC-BY-4.0 (see `LICENSE-CC-BY`).

## Data and code availability

- Data: NCBI GEO accessions GSE63060, GSE63061, GSE140829.
- Code: https://github.com/jackie22600-droid/ad-blood-biomarkers
