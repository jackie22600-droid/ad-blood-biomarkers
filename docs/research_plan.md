# 阿茲海默症早期診斷血液生物標記 — 研究專案計畫

## Context（為什麼做、要達成什麼）

- **使用者**：生物醫學系大三學生，需要用一個「可寫入 CV、可向教授展示」的完整研究專案。
- **題目**：Identifying Potential Biomarkers for Early Diagnosis of Alzheimer's Disease.
- **已選定範圍**：血液轉錄體、完整驗證設計、Python、2–3 個月。
- **科學切入點**：多數 GEO 重分析只做單一世代 AD vs 對照的 DEG。本專案改為「**發現 → 同聯盟重複 → 獨立世代驗證 → MCI 早期訊號 → 外部分類器驗證**」，並處理血液檢體最容易出現的兩個混淆因素：**白血球組成**與 **APOE 基因型**。
- **最終產出**：英文研究論文、可重現的 GitHub 專案、CV 研究經歷段落、教授一頁式摘要、10 頁短講 deck 與 3 分鐘口頭講稿。
- **重要限制（會寫進論文）**：公開資料分析得到的候選 biomarker **不等於**已驗證的臨床診斷工具；本專案不做事後檢體驗證，也不宣稱臨床效用。

> **2026-11-29 設計修正（尚未看任何 DEA 結果）**：GSE140829 完全保留為獨立驗證；候選基因與 ML panel 只用 GSE63060 + GSE63061 凍結。若先用 GSE140829 挑基因、再用它宣稱獨立驗證，會構成循環論證。權威版本見 `docs/analysis_decisions.md`。

**對應原始需求的交付項目**

| 你的需求 | 本計畫對應 |
|---|---|
| 從 NCBI GEO 下載公開資料 | 階段 0（FTP 下載 + 平台註解） |
| 用 Python 分析組間差異 | 階段 1–2（QC + limma） |
| 找出 DEG | 階段 2–3（發現 + 重複 + 統合） |
| GO / Pathway enrichment | 階段 5 |
| 圖表展示 | 階段 8（6 主圖 + 4 補充圖） |
| 完整英文研究報告 | 階段 9（IMRaD + 補充） |
| GitHub 研究項目 | 專案結構 + 可重現 pipeline |
| CV 研究經歷 | `docs/cv_bullet.md` |
| 向教授展示 | 一頁式摘要 + 10 頁 deck + 3 分鐘講稿 |
| 投稿/會議評估 | `docs/novelty_assessment.md`（誠實版） |
| 這份計畫的 PDF | 核准後第一步產出 `docs/research_plan.pdf` |

---

## 研究問題與假設

**主要問題**：哪些血液轉錄本在 AD 與認知正常對照之間有可重現的差異？

**假設**
- **H1（主要）**：AD vs 對照的血液轉錄體簽名可在獨立世代中重現。
- **H2（早期診斷）**：此簽名中有一部分基因在 MCI vs 對照已出現同方向變化。
- **H3（混淆控制）**：訊號不能完全由年齡、性別、APOE 基因型或白血球組成解釋。
- **H4（探索性）**：以發現世代訓練的多基因分類器，在獨立世代仍優於隨機（外部 AUC > 0.5，並報告信賴區間）。

**預先指定的分析層級**（避免 p-hacking）
- 主要終點：AD vs CTL。
- 次要終點：MCI vs CTL。
- 探索性：分類器、細胞組成、APOE 分層、統合分析。

---

## 資料集（已驗證）

| 角色 | 資料集 | 平台 | AD | MCI | CTL | 其他 | 可用共變項 |
|---|---|---|---|---|---|---|---|
| 發現世代 | GSE63060（AddNeuroMed batch 1） | GPL6947 Illumina HT-12 v3 | 145 | 80 | 104 | — | 年齡、性別、族裔 |
| 重複世代 | GSE63061（AddNeuroMed batch 2） | GPL10558 Illumina HT-12 v4 | 139 | 109 | 134 | borderline MCI 3、OTHER 1、轉換 2 | 年齡、性別、族裔 |
| 獨立驗證 | GSE140829 | GPL15988 Illumina HT-12 v4（nuID） | 204 | 134 | 249 | — | 年齡、性別、**APOE**、批次、connectivity z-score |

- 三個世代 **GSM 樣本零重疊**；但 GSE63060/61 同屬 AddNeuroMed，仍可能有同一受試者跨批次，論文中列為限制，並以 GSE140829 作為主要獨立驗證。
- GSE63060/61 已用 LUMI 套件標準化（log2 值約 5–15）；GSE140829 已用 VST + robust spline normalization（值約 7–10），**不重新做全域標準化**。
- GSE140829 的批次與診斷部分混淆（例如 batch 20：CTL 39 / MCI 6 / AD 10；batch 39：CTL 52 / MCI 29 / AD 31），需以批次合併 + 批次共變項/`remove_batch_effect` 處理，並做敏感性分析。

---

## 環境設定

目前電腦只有 Python 3.9.1，沒有 R 與 Git；`pylimma` 需要 Python ≥ 3.10，新版 scikit-learn、statsmodels、matplotlib 需要 Python ≥ 3.11。因此先安裝 Python 3.12 與 Git（winget 已可用）：

```powershell
winget install --id Python.Python.3.12 -e --accept-package-agreements --accept-source-agreements
winget install --id Git.Git -e --accept-package-agreements --accept-source-agreements
```

專案位置：`C:\Users\ACER\projects\ad-blood-biomarkers`

> 若 `py -3.12` 在安裝後仍找不到，直接用 `C:\Users\ACER\AppData\Local\Programs\Python\Python312\python.exe`；Git 同理用 `C:\Program Files\Git\cmd\git.exe`。

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\pip.exe install numpy pandas pyarrow scipy statsmodels scikit-learn matplotlib seaborn gseapy GEOparse pylimma adjustText upsetplot matplotlib-venn pyyaml python-docx python-pptx openpyxl requests pytest tqdm
```

報告輸出另用 Pandoc + Typst（可選但建議）：

```powershell
winget install --id JohnMacFarlane.Pandoc -e --accept-package-agreements --accept-source-agreements
winget install --id Typst.Typst -e --accept-package-agreements --accept-source-agreements
```

- `pandoc manuscript/main.md -o manuscript/main.docx` 產生 Word 版。
- `pandoc manuscript/main.md -o manuscript/main.pdf --pdf-engine=typst` 產生 PDF 版。
- 若不想安裝 Pandoc/Typst，Markdown 原稿仍可直接閱讀，Word/PDF 之後再補。

- 用 `pip freeze > requirements.txt` 鎖定版本；所有隨機流程固定 `random_state=42`。
- **差異分析套件選擇（已驗證）**：
  - **主要：`pylimma` 0.3.0**。純 Python wheel（`py3-none-any`），API 對應 R limma：`lm_fit` → `contrasts_fit` → `e_bayes` → `top_table`，輸出欄位 `log_fc, ave_expr, t, p_value, adj_p_value, b`。套件宣稱與 R limma 3.66.0 高度一致（接近浮點精度），且含 `test_r_parity.py` 等大量測試；仍以我們的模擬資料與 statsmodels 交叉驗證。
  - **不採用 InMoose 作為必要依賴**：InMoose 0.9.1 只有 sdist、含 Cython 擴充，Windows 需安裝 Visual Studio C++ Build Tools 才能編譯；對本專案不划算。若日後想用，可再安裝。
  - **後備：statsmodels OLS**（每基因 ~ 診斷 + 年齡 + 性別 + 批次）搭配 BH FDR。若 pylimma 在 Windows/資料上出錯，立即切換，並在論文中註明方法差異。
- **授權**：`pylimma` 為 GPL-3.0，因此程式碼 repo 採用 **GPL-3.0**；論文/文件採 CC-BY-4.0。不要用 MIT。
- 安裝後先跑煙霧測試：以模擬資料執行 `lm_fit`/`e_bayes`/`top_table`，確認係數與 statsmodels OLS 一致（容差 1e-6）、輸出欄位正確。

---

## 專案結構

```
ad-blood-biomarkers/
├─ README.md                     # 專案簡介、主要圖表、重現步驟
├─ LICENSE                       # 程式 GPL-3.0（因 pylimma）
├─ LICENSE-CC-BY                 # 論文/圖表 CC-BY-4.0
├─ requirements.txt
├─ .gitignore                    # 忽略 data/raw、data/processed 大型矩陣、.venv、logs
├─ config/
│  └─ analysis.yaml              # 門檻、路徑、模型參數
├─ data/
│  ├─ raw/                       # GEO 原始檔（不進 Git）
│  ├─ processed/                 # 表達矩陣（大檔不進 Git）；sample sheet 可進 Git
│  └─ metadata/                  # 下載清單、checksums、HGNC/細胞標記
├─ src/
│  ├─ adbm/                      # 可重用的分析套件
│  │  ├─ config.py
│  │  ├─ io.py                   # GEO 下載、series matrix / annot 解析
│  │  ├─ preprocess.py           # QC、probe 過濾、probe→gene collapse
│  │  ├─ dea.py                  # limma 包裝、contrast、敏感度分析
│  │  ├─ meta.py                 # 效果量統合分析
│  │  ├─ enrichment.py           # GO/KEGG/Reactome、GSEA
│  │  ├─ cellcomp.py             # ssGSEA 細胞組成
│  │  ├─ ml.py                   # nested CV、外部驗證、ROC/AUC
│  │  └─ plots.py                # 所有圖表（統一風格）
│  └─ scripts/
│     ├─ 00_download.py
│     ├─ 01_preprocess.py
│     ├─ 02_dea.py
│     ├─ 03_replicate_meta.py
│     ├─ 04_enrichment.py
│     ├─ 05_cell_composition.py
│     ├─ 06_ml.py
│     ├─ 07_figures.py
│     └─ 08_build_report.py
├─ results/
│  ├─ tables/                    # CSV/TSV，論文數字唯一來源
│  └─ figures/                   # PDF + PNG（300 dpi）
├─ manuscript/
│  ├─ main.md                    # 英文 IMRaD 論文
│  ├─ supplementary.md
│  └─ references.bib
└─ docs/
   ├─ analysis_decisions.md      # 預先指定的分析決策與偏離紀錄
   ├─ reporting_checklists.md    # STROBE / TRIPOD 檢查表
   ├─ cv_bullet.md               # 中英文 CV 段落
   ├─ abstract_zh.md             # 中文摘要（給本地教授）
   ├─ professor_one_pager.md     # 一頁式研究摘要
   ├─ professor_slides.md        # 10 頁短講大綱
   ├─ professor_slides.pptx      # 由 python-pptx 產生的可編輯簡報
   ├─ pitch_script.md            # 3 分鐘口頭講稿（中/英）
   └─ novelty_assessment.md      # 新穎性與投稿評估
```

---

## 分析流程（依序執行）

### 0. 下載與資料整理
- **一律用 NCBI FTP 下載**；GEO 網頁版會觸發 reCAPTCHA，不要依賴網頁爬取。
- 實際路徑（已驗證可下載）：
  - `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63060/matrix/GSE63060_series_matrix.txt.gz`
  - `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63061/matrix/GSE63061_series_matrix.txt.gz`
  - `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE140nnn/GSE140829/matrix/GSE140829_series_matrix.txt.gz`
  - `https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6947/annot/GPL6947.annot.gz`
  - `https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz`
  - `https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL15nnn/GPL15988/soft/GPL15988_family.soft.gz`
- 從 NCBI FTP 下載三個 series matrix 與平台註解：
  - GPL6947 / GPL10558：`annot` 檔含 `Gene symbol`、`Gene ID`。
  - GPL15988：nuID 平台表含 `GENE SYMBOL`（已確認）；series matrix 的 `0.` 開頭 probe ID 可在平台表 ID 欄對應（例：`0..gjSdbqnr.rUSTBI` → OCIAD2），映射可行。
- 驗證檔案大小與 GSM 數（329 / 388 / 587），記錄 checksums。
- 解析 `!Sample_characteristics` 成 sample sheet。
  - GSE63061 的 borderline MCI（3）、OTHER（1）、CTL→AD（1）、MCI→CTL（1）不納入主要分析，另做敏感度分析。
  - GSE63060/61 另以 `included in case-control study = yes` 的子集做敏感度分析（GSE63060：AD 49 / CTL 67 / MCI 39；GSE63061：AD 40 / CTL 72 / MCI 30），確認主要結果不是由研究納入旗標驅動。
  - GSE140829 的 APOE 有 12 個缺失，僅在 APOE 相關分析中排除。
- 輸出：`data/processed/{cohort}_expr.parquet`、`{cohort}_samples.csv`。

### 1. QC 與前處理
- 檢查值域、樣本分佈、陣列間相關性；確認已為 log2 尺度，不再取 log。
- Probe 過濾（預先指定）：
  - GSE63060/61：保留平均 log2 表達 > 5 且變異數 > 0.1 的 probe；去除無 gene symbol 的 probe。敏感度分析改用「變異數前 50%」。
  - GSE140829：平台已去除 detection p > 0.01 **或**無 gene symbol 的 probe，直接使用；另檢查是否還有低變異 probe。
- Probe → gene：同基因多 probe 取**平均表達最高**者；敏感度分析改用「最大變異」probe。
- 基因符號統一為現行 HGNC symbol：下載 HGNC complete set / alias 對照表存到 `data/metadata/`，處理舊名與 alias；無法對應或對應到多個基因的 probe 剔除並記錄。
- Illumina 註解若以 `///` 分隔多個 symbol，取第一個並記錄；敏感度分析把這些 probe 全部剔除。
- 血液檢體特有檢查：
  - 檢查血紅素基因（HBB、HBA1、HBA2、HBD、HBG1、HBG2 等）是否主導表現；若是，主分析排除這些基因，敏感度分析保留。
  - 以 XIST / RPS4Y1 驗證 sex 標籤，標記不一致樣本；主要分析依 metadata 的 sex，敏感度分析排除不一致者。
- 離群樣本：PCA + 陣列間相關性 +（GSE140829）connectivity z-score。
  - 主要分析**不單憑 connectivity z 排除**；將 z < −3（12 人）標記為 flag，做「排除 vs 不排除」敏感度分析，避免與原研究已做的 QC 重複排除。
  - 只有 robust PCA（PC1/PC2 z > 5）或陣列間相關性 < 0.9 的極端離群者才在主要分析排除；所有排除都記錄理由與樣本數流程圖。
- 輸出：清理後表達矩陣、QC 圖、sample sheet（含納入/排除原因）。

### 2. 差異表達分析（limma）
- 以 `pylimma` 的 `lm_fit` → `contrasts_fit` → `e_bayes` → `top_table` 實作，等同 R limma 的工作流程。
- `top_table` 預設只回傳前 10 名，必須把 `number` 設為基因總數（或使用等價參數）才能拿到完整結果；`adjust_method` 用 `"BH"`。
- `e_bayes` 主要用 `trend=True`（microarray 表達量與變異數的趨勢），`robust=True` 作為敏感度。
- 安裝後先以模擬資料與 statsmodels OLS 對照係數；若 pylimma 出錯，改用 statsmodels OLS + BH，並記錄在方法與限制。
- 模型：
  - GSE63060/61：`~ diagnosis + age + sex`
  - GSE140829：`~ diagnosis + age + sex + batch_group`（將 <10 人的批次合併為 `other`；主要模型把批次當共變項，另以 `remove_batch_effect` 校正後做敏感度分析）。
  - 批次敏感性：另做「排除 batch 20 與 23（對照比例特別高）」以及「只保留 batch 32/34/36/37/39 等大型批次」兩種分析，確認診斷效果不被批次驅動。
- Contrasts：`AD - CTL`、`MCI - CTL`。
- 多重檢定：Benjamini–Hochberg FDR。
- 敏感度分析：
  - 不同 probe collapse 規則。
  - 排除離群樣本。
  - GSE140829 加入 APOE（`E4 carrier` vs `non-carrier`）或僅分析非 E4 攜帶者。
  - GSE63061 納入 borderline/轉換個案。
- 輸出：每世代、每 contrast 的完整結果表（gene, log_fc, ave_expr, t, p_value, adj_p_value, b），並另存 `se`、`df_residual` 供統合分析使用。

### 3. 重複驗證、候選凍結與獨立驗證
- **發現世代 DEG**：GSE63060，FDR < 0.05 且 |logFC| ≥ 0.2（約 1.15 倍）；敏感度以 0.1 與 0.5 重跑。血液 AD 效果通常只有 1.1–1.3 倍，0.5 會丟掉太多合理候選。
- **重複標準（只用 GSE63061）**：同方向、**one-sided p < 0.05**，且 |logFC| ≥ 0.2；同時報告 two-sided p。
- **統合分析（選拔用）**：只用 GSE63060 + GSE63061 的 logFC/SE 做固定效果 inverse-variance meta-analysis；GSE140829 不參與選拔。
  - 每基因：`beta_FE = Σ(w_k·beta_k)/Σw_k`，`w_k = 1/se_k²`，`se_FE = sqrt(1/Σw_k)`，`z = beta_FE/se_FE`，雙尾 p，BH FDR。
  - `se_k` 由 `log_fc / t` 取得（t=0 時以 fit 物件中的標準誤補值）。
  - DerSimonian–Laird 隨機效果僅作敏感度（只有 2 個世代，估計不穩定）。
  - 兩世代統合 FDR < 0.05。
- **候選凍結**：完成 discovery + GSE63061 + 兩世代統合後，凍結候選名單並記錄 git commit hash；**之後才打開 GSE140829**。
  - 候選只考慮 GSE63060 + GSE63061 都有測到的基因；GSE140829 驗證時再要求該基因有測到。
  - **Replicated（Tier 1）**：通過上述 discovery + 重複 + 兩世代統合標準。
  - **Independent validation**：凍結名單在 GSE140829 同方向、one-sided p < 0.05；報告效果量與 95% CI，**不重新排序或挑選**。
  - **Final validated**：replicated 且通過 GSE140829 驗證的基因；所有候選都列出 pass/fail，不只報成功者。
  - **Tier 2（早期）**：final validated 中，MCI vs CTL 同方向、p < 0.05、|logFC| ≥ 0.2，且 ordinal trend p < 0.05（CTL→MCI→AD）。
  - **Tier 3（分類器）**：以 elastic net / stability selection 選出的 10–20 基因 panel（僅在訓練摺內選基因）。
- **若 Tier 1 少於 5 個基因**：不事後放寬主要門檻；如實報告，並另列一個明確標示為 exploratory 的寬鬆層（發現 FDR < 0.1、GSE63061 one-sided p < 0.05、兩世代統合 p < 0.05）。這個 contingency 必須寫進 `analysis_decisions.md`。
- **描述性三世代統合**：可另做 GSE140829 加入的 SMD meta-analysis，僅供描述，明確標示「未用於選拔」；不可用它改動候選名單。
- 在結果表中標註已知 AD 風險基因（APOE、CLU、BIN1、PICALM、TREM2、ABCA7、SORL1），方便 Discussion 與文獻比較；不把它們當成預設一定會出現。
- 輸出：`results/tables/replicated_candidates.csv`、`validated_candidates.csv`、`tier2_early_candidates.csv`、`meta_selection.csv`、`meta_all3_descriptive.csv`、DEG 重疊 Venn/UpSet 數據。

### 4. MCI 早期訊號
- GSE63060 + GSE63061 各自做 MCI vs CTL（同樣共變項），並做兩世代 MCI 統合分析；GSE140829 的 MCI 分析在候選凍結後作描述性驗證。
- **Ordinal trend test**：在 GSE63060 + GSE63061 以 CTL=0、MCI=1、AD=2 做線性趨勢檢定（調整 age/sex），找出單調變化的基因；GSE140829 僅作描述性方向檢查。
- 比較 AD signature 與 MCI signature 的重疊與效果量相關性（scatter + Spearman ρ）。
- 明確區分「MCI 當下的變化」與「預測 MCI 轉 AD」：本資料沒有轉換追蹤，論文只能寫 association，不能寫 prediction of conversion。可花兩天檢查 GEO supplementary 是否有轉換標籤；若沒有，明確列為限制。

### 5. 富集分析
- **主要輸入**：發現世代 AD vs CTL 與 MCI vs CTL 的 DEG（FDR < 0.05），上調與下調分開。
- **次要輸入**：Tier 1/2 候選基因（若基因數 < 10，只做探索性描述，不做正式富集推論）。
- 以 gseapy `enrichr` 分析 GO BP/CC/MF、KEGG、Reactome。
- 以 limma t 統計量做 GSEA prerank（使用全部基因，不設 FDR 門檻）。
- 為避免 Enrichr API 變動，首次執行時下載 GMT 並存檔/記錄版本；圖表只使用 FDR < 0.05 的條目。
- 生物學解讀聚焦：先天免疫/單核球嗜中性球、T 細胞、粒線體、溶酶體、蛋白質折疊；避免過度推論。

### 6. 白血球組成（混淆控制）
- 以 Bindea 2013 / LM22 風格的標記基因集計算 ssGSEA 細胞分數（gseapy）；標記集存成 `data/metadata/cell_markers.gmt` 並附原始文獻引用。
- 只報告標記基因足夠且生物學上可解釋的細胞類型（如 CD8 T、CD4 T、NK、B、單核球、嗜中性球、樹突細胞、血小板）。
- 比較 AD/MCI/CTL 的細胞分數；與 Tier 1/2 基因表達做相關分析。
- 敏感度分析：把細胞分數作為共變項加入 limma，檢查候選基因訊號是否仍存在；明確標示這是「過度調整」風險下的敏感度分析，不是主要模型。
- 不使用 CIBERSORTx（需註冊/授權），以 marker-based ssGSEA 作為可重現替代。

### 7. 機器學習分類器
- **訓練集：GSE63060 + GSE63061**（以 within-cohort gene-wise z-score 協調）。GSE63061 是訓練/重複的一部分，**不是**獨立外部驗證。
- **外部驗證：只有 GSE140829**，在 panel 凍結後只打開一次。
- 特徵：凍結的 Tier 1/2 基因或高變異基因；**特徵選擇只在訓練摺內進行**。
- 若 Tier 1/2 少於 5 個基因：改用發現世代前 100 個 DEG（FDR 排序）作為特徵池，並明確標記為 exploratory。
- 模型：elastic-net logistic regression（主要）、linear SVM、random forest；比較後選定主要模型。
- 訓練集內部：**重複分層 5-fold nested CV（5×5）**（外層評估、內層調參）。
  - 訓練摺內：用該摺訓練樣本的 mean/SD 標準化。
  - 外部世代：優先用 GSE140829 **對照組**的 mean/SD 標準化（不使用病例分佈），另以全樣本 mean/SD 與 rank transform 作敏感度。
- 指標：ROC/AUC（bootstrap 2,000 次 95% CI）、敏感度、特異度、PPV/NPV（以世代實際盛行率與 20% 盛行率各報一次）、calibration curve、Brier score。
- 批次穩健性：GSE140829 另報告最大批次（batch 39）與排除 batch 20/23 後的 AUC，確認分類器不是靠批次特徵。
- 校準只在主要 logistic 模型報告；tree-based 模型只用於區辨力比較。
- 對照模型（GSE140829 內部）：age+sex only；APOE-only；APOE+age+sex；panel；panel+APOE；panel+APOE+age+sex。報告 paired AUC 差異，即使 APOE 模型勝出也如實報告。
- 探索性「早期」測試：把 AD vs CTL 訓練的分類器直接套用到 MCI vs CTL，報告 AUC；這只表示 MCI 的轉錄體「像 AD 的程度」，**不是** MCI 轉 AD 的預測。
- 置換檢定：固定預測、打亂 GSE140829 標籤 1,000 次，確認外部 AUC 高於隨機分佈。
- 類別不平衡：`class_weight='balanced'`；不以 accuracy 當主要指標。
- **探索性 composite score**：以 Tier 2 基因的 discovery logFC 為權重，計算每位受試者的 signature score；比較 AD/MCI/CTL，報告 AUC、APOE 調整後的組間差異，以及 score 與細胞組成的相關性。這個分數比 20 基因分類器更容易解釋，適合作為教授展示的主視覺。

### 8. 圖表（主圖 6 張 + 補充）
**主圖**
1. 研究設計與樣本流程圖（三個世代、主要/次要分析、排除人數）。
2. 各世代 PCA（依診斷著色）與 QC 前後分佈。
3. 發現世代 volcano plot（AD vs CTL、MCI vs CTL）。
4. 三世代 DEG 重疊 UpSet/Venn + 效果量 concordance scatter。
5. Tier 1/2 候選基因 heatmap（z-score）與 forest plot（三世代 logFC）。
6. 外部驗證 ROC（AD 與 MCI）、calibration curve 與 signature score 分組分佈。

**補充圖**
- S1：GO/KEGG/Reactome 富集 dot plot。
- S2：前 6 個候選基因在三世代的分組 boxplot。
- S3：白血球 ssGSEA 組成圖。
- S4：敏感度分析（probe collapse、批次、APOE、離群排除）。

**表格**
- Table 1：三個世代的臨床特徵與樣本數。
- Table 2：發現世代 DEG 數量與前 20 名基因。
- Table 3：Tier 1/2 候選基因（各世代 logFC、p、FDR、統合效果量）。
- Table 4：顯著富集條目（GO/KEGG/Reactome）。
- Table 5：分類器內部與外部驗證表現（AUC、95% CI、敏感度、特異度）。
- Supplementary tables：完整 DEG、統合分析、敏感度分析、ML 超參數、細胞分數。

- 圖表統一色盲友善調色盤、字體與尺寸；同時輸出 PDF（投稿）與 PNG（README）。

### 9. 論文與文件
- 英文 IMRaD 論文 3,000–4,000 字：Abstract、Introduction、Methods、Results、Discussion、Limitations、Conclusion、References（Vancouver）。
- Limitations 必寫：橫斷面設計、血液非腦組織、microarray、無藥物/共病資料、APOE 僅部分世代、GSE63060/61 同聯盟、MCI 異質性且無轉換追蹤、候選 biomarker 未經臨床驗證、跨平台效果量尺度（log2 vs VST）使統合分析只能視為近似。
- Supplementary：完整 DEG 表、統合分析、敏感度分析、ML 超參數、細胞分數。
- 依 STROBE（觀察性研究）與 TRIPOD（預測模型）檢查表逐項確認，存於 `docs/reporting_checklists.md`。
- README：研究問題、資料來源、主要發現、重現指令、引用。
- GitHub repo 預設 **public**（CV/教授展示用），只放程式、sample sheet、結果表、圖與論文原稿；**不放 raw/大型表達矩陣**。若你偏好 private，之後再改成 public 或給教授權限。
- `docs/cv_bullet.md`：中英文各 2–3 條 CV 描述（動詞開頭、含量化結果）。
- `docs/abstract_zh.md`：一頁中文摘要，方便向本地教授口頭說明。
- `docs/professor_one_pager.md`：1 頁研究摘要（背景、問題、方法、主要發現、下一步、想請教授指導的部分）。
- `docs/professor_slides.md` + `.pptx`：10 頁短講，包含研究設計、主要圖表、限制與下一步；用 python-pptx 產生可編輯簡報（不需 Node.js）。
- `docs/pitch_script.md`：3 分鐘口頭講稿（中文版給本地教授、英文版給國際教授），結尾明確提出想爭取的研究機會。
- `docs/novelty_assessment.md`：與現有文獻比較、可投稿的學生期刊/會議、以及「不建議投 top-tier」的誠實評估。

---

## 統計與判定標準（預先寫死）

所有主要結果以**效果量 + 95% 信賴區間**呈現，p 值與 FDR 為輔；不要只報 p 值。

| 項目 | 標準 |
|---|---|
| 發現世代 DEG | GSE63060：FDR < 0.05 且 \|logFC\| ≥ 0.2（敏感度 0.1 / 0.5） |
| 重複（凍結前） | GSE63061 同方向、one-sided p < 0.05、\|logFC\| ≥ 0.2 |
| 選拔統合 | GSE63060 + GSE63061 固定效果 FDR < 0.05 |
| 候選凍結 | 完成上述後凍結名單、記錄 commit hash；之後才打開 GSE140829 |
| 獨立驗證 | GSE140829 同方向、one-sided p < 0.05；只驗證，不重新排序 |
| Final validated | replicated + GSE140829 驗證通過 |
| 早期標記 | final validated 中 MCI 同方向、p < 0.05、\|logFC\| ≥ 0.2，且 ordinal trend p < 0.05 |
| 富集 | FDR < 0.05 |
| 細胞分數差異 | FDR < 0.05 |
| 分類器 | 外部 AUC 報告 95% CI；不以單一門檻判定成功，AUC 0.65–0.75 視為「中等」 |
| 敏感度分析 | 主要結論需在 ≥2 種前處理/共變項設定下方向一致 |

---

## 學習與協作方式

- 每個階段都按「**概念 → 程式 → 執行 → 解讀**」進行：先解釋統計/生物學原理，再給可執行的 Python，跑出結果後一起看圖與數字。
- 每 1–2 週一次檢查點：我用 5–10 分鐘摘要進度、限制與下一個決策；你可以隨時要求放慢或深入某個方法。
- 論文 Discussion 與生物學解讀由你主導：我提供初稿與文獻線索，但你要能用自己的話解釋每個主要結論，避免「寫得出但答不出」。
- 所有分析決策記在 `docs/analysis_decisions.md`；偏離預先計畫的地方要標記原因。

**CV 段落範本（數字待結果填入）**

> Conducted a multi-cohort reanalysis of public blood transcriptomes (GSE63060, GSE63061, GSE140829; n ≈ 1,300) to identify candidate biomarkers for early Alzheimer's disease. Performed limma-based differential expression with covariate adjustment, cross-cohort meta-analysis, GO/KEGG/Reactome enrichment, leukocyte composition analysis (ssGSEA), and nested cross-validated machine learning; validated the candidate panel in an independent cohort (AUC = __). Built a fully reproducible Python pipeline and documented all analysis decisions (GitHub: __).

---

## 時間表（10 週）

| 週次 | 工作 | 檢查點 |
|---|---|---|
| 1 | 安裝環境、下載資料、建立 sample sheet、QC；PubMed 文獻初掃（AD/MCI 血液轉錄體、APOE、細胞組成） | 確認樣本數與分組正確；列出 20–30 篇核心文獻 |
| 2 | 發現世代 AD/MCI DEA、敏感度分析 | 檢視 volcano/QC，確認 DEG 數量合理 |
| 3 | GSE63061 重複驗證、兩世代統合、凍結候選 | 凍結名單 + commit hash（此時不看 GSE140829 DEA） |
| 4 | 打開 GSE140829 做獨立驗證；MCI 早期訊號、ordinal trend、Tier 2 名單 | 驗證 pass/fail；早期簽名與 AD 簽名比較 |
| 5 | GO/KEGG/Reactome + GSEA | 富集圖與生物學解讀 |
| 6 | 白血球組成、共變項敏感度 | 訊號是否受細胞組成影響 |
| 7 | 分類器：GSE63060+61 訓練、nested CV、GSE140829 外部驗證 + calibration | 主要/對照模型比較（含 APOE benchmark） |
| 8 | 圖表定稿、補充表 | 所有數字可追溯 |
| 9 | 論文初稿、README、CV/一頁式文件 | 完整初稿 |
| 10 | 修訂、同儕/教授回饋、投稿評估 | 最終版 |

每個檢查點會給使用者一份簡短進度摘要與需要決策的地方。

---

## 風險與應對

| 風險 | 影響 | 應對 |
|---|---|---|
| GSE63060/61 同世代、可能有受試者重疊 | 重複驗證說服力下降 | 以 GSE140829 為主要獨立驗證；檢查 GSM 重疊（已確認 0）；論文列限制 |
| GSE140829 批次與診斷混淆 | 假陽性/假陰性 | 批次合併 + 批次共變項；`remove_batch_effect` 敏感度；限制在大型批次分析；報告批次平衡表 |
| 跨平台 ML 轉移差 | 外部 AUC 偏低 | 世代內 z-score/rank 轉換；同時報告效果量重現性，不把 ML 當唯一證據 |
| APOE 只在驗證世代有 | 無法在發現世代調整 | GSE140829 做 APOE 調整/分層；其餘世代列限制 |
| MCI 異質性、無轉換追蹤 | 不能宣稱預測轉 AD | 只寫「MCI 當下已出現的變化」；避免 conversion 語言 |
| 血液訊號反映白血球比例 | 生物學解讀錯誤 | ssGSEA 細胞分數 + 敏感度分析；必要時把細胞分數當共變項 |
| Probe 對應與多 probe | 結果不穩定 | 預先指定 collapse 規則；敏感度分析替代規則 |
| pylimma 套件太新/有 bug | 差異分析中斷或結果異常 | 安裝後先跑模擬資料煙霧測試；以 statsmodels OLS 對照係數；必要時切換 OLS + BH 並在論文註明 |
| InMoose 無法編譯（若日後想用） | 安裝失敗 | 不列為必要依賴；pylimma 為主要方案，無需 C++ 編譯器 |
| Enrichr API 變動 | 富集不可重現 | 下載 GMT 存檔、記錄版本 |
| Python 3.9 套件不相容 | 無法安裝 | 安裝 Python 3.12 + venv（已規劃） |
| 過度解讀公開資料 | 學術誠信風險 | 論文與 CV 明確寫「候選、未經臨床驗證」 |

---

## 驗證方式（如何確認做對）

1. **單元測試**（`pytest`）：
   - series matrix 解析後樣本數 = 329/388/587。
   - probe→gene collapse 後無重複基因、無 NaN。
   - 以模擬資料比較 `pylimma.lm_fit` 係數與 statsmodels OLS 係數（容差 1e-6）；若環境允許，再與 R limma 的 `lmFit` 對照。
   - ML pipeline 在打亂標籤後 AUC ≈ 0.5。
2. **階段驗收**：
   - 下載檔大小與 checksum 正確。
   - QC 排除樣本有書面理由，且不影響主要分組平衡。
   - DEA 的 top genes 與原始文獻/GEO2R 結果方向大致一致（至少前 20 名）。
   - 統合分析效果量與各世代 logFC 方向一致。
   - 外部 AUC 有 CI、有 permutation 對照。
   - GSE140829 的 APOE 基因型與 APOE 表達方向符合生物學預期（作為資料品質 sanity check）。
   - 候選凍結有 commit hash；GSE140829 的 DEA/validation 在凍結之後才執行，且未參與任何排序或特徵選擇。
3. **端到端重現**：
   - 從乾淨 clone 執行 `python src/scripts/00_download.py` 到 `08_build_report.py`，能重建所有表格與圖。
   - `results/tables/` 是論文所有數字的唯一來源；論文中每個數字可追溯到檔案與欄位。
4. **最終檢查清單**：
   - 論文含 Limitations、資料可用性、程式可用性、利益衝突。
   - README 含資料集連結、執行指令、主要結果圖。
   - CV 段落與一頁式摘要的每個數字都與結果表一致。

---

## 新穎性與投稿評估（誠實版）

- 公開 AD 血液轉錄體重分析文獻很多，**單純 DEG + GO 富集不具新穎性**。
- 本專案可主張的增量：
  1. 以 **MCI 早期訊號**為核心，而非只做 AD vs 對照。
  2. **同聯盟重複 + 凍結候選 + 真正獨立 GSE140829 驗證**（不是用驗證世代挑基因）。
  3. **白血球組成與 APOE** 的敏感度分析，降低常見混淆。
  4. 完整可重現的 open pipeline 與外部驗證分類器。
- 現實評估：較適合**學生研究期刊、校內/地區性研討會、海報**；要投國際同儕審查期刊，通常還需要新方法、獨立臨床世代或實驗驗證。會在 `novelty_assessment.md` 列出 3–5 個具體 venue 與所需補強。

---

## 資料倫理

- 只使用 GEO 公開、去識別化的資料；不嘗試重新識別個別受試者。
- 論文中引用原始 GEO accession 與原研究；遵循 GEO 使用條款。
- 本分析不需 IRB，但會在研究倫理/資料可用性段落說明。

---

## 不在範圍內（Out of scope）

- 濕實驗驗證（qPCR、ELISA、細胞實驗）。
- 前瞻性臨床世代或 MCI 轉 AD 的追蹤分析。
- 宣稱臨床診斷效用或取代現有 CSF/PET 生物標記。
- 單細胞、甲基化、蛋白質體、代謝體整合（可列為未來工作）。
- 額外獨立世代（如 GSE97760、ADNI blood）與死後腦組織跨組織驗證；若時間與資料申請允許，列為未來工作。

---

## 核准後立即執行

0. **先把這份計畫轉成 PDF**：安裝 Pandoc + Typst（或先用現有工具），輸出 `docs/research_plan.pdf`，供你存檔、列印或傳給教授。
1. 安裝 Python 3.12 與 Git，建立 venv，安裝套件並驗證 pylimma API。
2. 建立專案資料夾與 Git repo，寫入 `requirements.txt`、`.gitignore`、`config/analysis.yaml`、`docs/analysis_decisions.md`，做第一個 commit。
3. 下載三個資料集與平台註解，解析 sample sheet，輸出第一份 cohort 特徵表。
4. 執行 QC 與前處理，產生第一版 PCA/分佈圖，與使用者確認無誤後進入 DEA。
5. 建立 GitHub repo（public）並 push；若使用 GitHub CLI，先 `winget install --id GitHub.cli` 再 `gh auth login`。
