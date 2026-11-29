# 中文摘要

**背景**：血液生物標記可讓阿茲海默症（AD）的評估更可及，但血液轉錄體簽名在不同世代間難以重現。本研究探討哪些血液轉錄本在 AD 中可重複改變、哪些變化在輕度認知障礙（MCI）已出現，以及多基因 panel 能否轉移到獨立世代。

**方法**：重新分析三個公開全血微陣列世代：GSE63060（發現世代；AD 145、MCI 80、對照 104）、GSE63061（同聯盟重複世代；AD 139、MCI 109、對照 134）與 GSE140829（獨立驗證；AD 204、MCI 134、對照 249）。以 limma 線性模型調整年齡與性別。候選基因只用 GSE63060 與 GSE63061 凍結，GSE140829 在凍結後才進行驗證。另進行固定效果統合分析、CTL→MCI→AD ordinal trend、GO/KEGG/Reactome 富集、ssGSEA 白血球組成與 nested CV 機器學習。

**結果**：發現世代有 482 個基因通過 FDR < 0.05 且 |log2 fold change| ≥ 0.2；其中 142 個在 GSE63061 通過預先指定的 one-sided 重複標準與兩世代統合分析。凍結後，142 個候選中有 133 個在 GSE140829 可測；127 個（95.5%）同方向，105 個（78.9%）one-sided p < 0.05。131 個早期候選中，123 個可測、105 個名義顯著。訊號以核糖體/轉譯與粒線體基因下調、嗜中性球脫顆粒與先天免疫路徑上調為主。M2 macrophage ssGSEA 分數在三個世代皆較高，B cell 與 dendritic cell 分數在部分世代較低。20-gene transcript classifier 的 honest nested feature-selection CV AUC 為 0.83 ± 0.01（apparent fixed-panel AUC 0.83），但外部 AUC 僅 0.57（AD）與 0.58（MCI）。在 GSE140829 中，APOE + 年齡 + 性別對 AD 的內部 AUC 為 0.67，加入 transcript panel 幾乎沒有增量（0.67）。

**結論**：血液轉錄體中存在一個可重複的簽名，特徵是核糖體/轉譯抑制與先天免疫活化，且在 MCI 已大致出現。上述 MCI 結果屬橫斷面關聯，不能解讀為預測 MCI 轉 AD。候選 panel 的跨平台分類轉移有限，對 AD 的區辨力不如 APOE + 年齡 + 性別。現階段應視為候選生物標記與生物學線索，而非臨床診斷工具。
