# 3-minute pitch script

## 中文版（約 3 分鐘）

教授您好，我想用三分鐘介紹我最近完成的獨立研究：用公開血液轉錄體資料找阿茲海默症早期生物標記。

**一句話開場**：外部資料中，133 個可測候選有 127 個方向一致，但 20 基因面板對 AD 的外部 AUC 只有 0.573。

**問題**：血液生物標記很容易取得，但文獻裡的候選基因常常無法重現。常見問題是：在同一世代挑基因、又在同一世代驗證；或者沒有處理年齡、性別、白血球組成與 APOE。

**設計**：我用了三個全血微陣列世代。GSE63060 是發現世代，AD 145、MCI 80、對照 104；GSE63061 是同聯盟重複世代；GSE140829 是獨立驗證，AD 204、MCI 134、對照 249。總共 1,304 筆可用，1,298 筆納入主要分析。我先把候選名單用前兩個世代凍結，GSE140829 在凍結前完全沒有跑差異分析，避免循環驗證。

**方法**：用 limma 線性模型調整年齡與性別；固定效果統合分析；CTL→MCI→AD 的 ordinal trend；GO/KEGG/Reactome 富集；ssGSEA marker-score 分析；nested cross-validation 機器學習；以及 APOE benchmark。也做了 SVA、批次、probe collapse、離群值與性別不一致的敏感度分析。

**結果**：發現世代有 482 個基因通過 FDR 與效果量門檻；142 個在 GSE63061 重複並通過統合分析。凍結後，133 個在 GSE140829 可測，其中 127 個同方向、105 個 one-sided p < 0.05；另一個批次調整模型中有 85 個達門檻（與 nominal 105 重疊 75 個）。131 個早期候選在 MCI 已出現，141/142 的 AD 候選也在 MCI 統合中顯著。

**生物學**：下調集中在核糖體、轉譯、RNA 代謝與粒線體 OXPHOS；上調集中在嗜中性球脫顆粒、先天免疫、TNF 與 IL-4/IL-13。M2 macrophage marker 分數在三個世代都較高（marker scores，不是實際細胞比例）。

**最關鍵的結果**：外層摺內重新選基因的內部敏感度分析 AUC 是 0.83 ± 0.01（apparent fixed-panel 0.83），但外部只有 0.57（AD）與 0.58（MCI）。外部固定 panel 的 AUC 才是最重要的轉移結果。APOE + 年齡 + 性別在 AD 達到 0.67，transcript panel 幾乎沒有增量；MCI 約增加 0.04。這告訴我：候選基因有生物學訊號，但目前的 microarray panel 不是可用的臨床分類器。

**限制**：橫斷面、沒有 MCI 轉 AD 的追蹤、血液不是腦、λ 偏高、沒有藥物/共病/RNA 品質資料、沒有濕實驗驗證。

**我想請教**：如果我要把這 142 個候選縮小成 10–20 個可以做 qPCR 或 targeted panel 的基因，您會建議從哪個方向切入？以及這樣的研究設計，是否適合先投學生期刊或本地研討會？謝謝。

## English version (about 3 minutes)

Professor, I would like to introduce a completed independent project on blood transcriptomic biomarkers for early Alzheimer's disease.

**One-sentence opener.** In external data, 127 of 133 measurable candidates changed in the same direction, but the 20-gene panel reached only AUC 0.573 for AD.

**The problem.** Blood biomarkers are accessible, but published transcriptomic candidates often fail to replicate. A common reason is selecting genes and validating them in the same cohort, or not accounting for age, sex, leukocyte composition, and APOE.

**Design.** I used three whole-blood microarray cohorts. GSE63060 was discovery (AD 145, MCI 80, controls 104). GSE63061 was same-consortium replication. GSE140829 was independent validation (AD 204, MCI 134, controls 249). A total of 1,304 samples were available; 1,298 were included in the primary analysis. I froze the candidate list using the first two cohorts; GSE140829 had no differential-expression analysis before the freeze, which avoids circular validation.

**Methods.** limma-style models adjusted for age and sex; fixed-effect meta-analysis; an ordinal CTL-to-MCI-to-AD trend; GO/KEGG/Reactome enrichment; ssGSEA marker-score analysis; nested cross-validated machine learning; and an APOE benchmark. I also ran SVA, batch, probe-collapse, outlier, and sex-discordance sensitivity analyses.

**Results.** Discovery yielded 482 genes at FDR < 0.05 and |log2FC| ≥ 0.2; 142 replicated in GSE63061 and passed two-cohort meta-analysis. After freezing, 133 were measured in GSE140829; 127 changed in the same direction and 105 met one-sided p < 0.05; in a separate batch-adjusted model, 85 met the threshold (75 overlap with the nominal set). 131 early candidates were already present in MCI, and 141 of 142 AD candidates were significant in MCI meta-analysis.

**Biology.** Down-regulated genes were dominated by ribosome, translation, RNA metabolism, and mitochondrial OXPHOS; up-regulated genes by neutrophil degranulation, innate immune, TNF, and IL-4/IL-13 pathways. M2 macrophage marker scores were higher in AD in all three cohorts; these are marker scores, not measured cell proportions.

**The key result.** An internal sensitivity analysis with feature re-selection inside outer training folds gave AUC 0.83 ± 0.01 (apparent fixed-panel 0.83). External AUC was only 0.57 for AD and 0.58 for MCI; the external fixed-panel AUC is the relevant translation result. APOE plus age and sex reached 0.67 for AD; the transcript panel added essentially nothing. For MCI, it added about 0.04. So the candidates carry biological signal, but the microarray panel is not a usable clinical classifier.

**Limitations.** Cross-sectional design, no MCI conversion follow-up, blood rather than brain, high genomic inflation, no medication/comorbidity/RNA-quality data, and no wet-lab validation.

**What I would like to learn.** If I were to narrow the 142 candidates to a 10–20 gene qPCR or targeted panel, where would you start? And would this design be suitable for a student journal or a local conference? Thank you.
