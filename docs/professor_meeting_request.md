# Professor meeting request package

Use the one-pager as the pre-read and the 10-slide deck as the discussion backbone.
Do **not** claim clinical utility; frame the work as a reproducible candidate-biomarker
study with an honest negative classifier result.

## Attachments

1. `docs/professor_one_pager.pdf` — one-page summary (pre-read).
2. `docs/professor_slides.pdf` — 10-slide deck (discussion).
3. `manuscript/main.pdf` — full manuscript draft (optional; send only if the professor asks).
4. GitHub repository: https://github.com/jackie22600-droid/ad-blood-biomarkers

## Presentation focus

Lead with the corrected **Figure 4** (482 → 142 → 133 → 105 nominal / 85 batch-adjusted;
overlap 75) and **Figure 6** (internal sensitivity estimate, weak external AUC, APOE
benchmark). The narrative is: the expression direction reproduces across cohorts, but the
sample-level classifier does not transfer and does not beat APOE + age + sex.

**One-sentence opener:** In external data, 127 of 133 measurable candidates changed in the
same direction, but the fixed panel reached only AUC 0.573 for AD.

## Email — English

**Subject:** 30-minute meeting request: blood transcriptomic signatures of Alzheimer's disease and mild cognitive impairment

Dear Professor [Surname],

I am a third-year biomedical science student interested in Alzheimer's disease biomarkers
and reproducible bioinformatics. I recently completed an independent, pre-specified
reanalysis of three public whole-blood microarray cohorts (GSE63060, GSE63061, GSE140829;
1,304 available, 1,298 included in primary analysis) and would value your feedback.

In external data, 127 of 133 measurable candidates changed in the same direction, but the
fixed panel reached only AUC 0.573 for AD.

I used GSE63060 and GSE63061 to discover and replicate candidate transcripts, froze the
candidate list, and then validated it once in GSE140829. The analysis identified 142
replicated candidates; 105 of 133 measured candidates changed in the same direction with
one-sided p < 0.05 in the independent cohort; in a separate batch-adjusted model, 85 met
the threshold (75 overlap). The signal is dominated by ribosomal/
translational and mitochondrial suppression, with innate immune activation. I also tested
a transcript panel: an internal sensitivity analysis with nested feature selection gave AUC 0.83 ± 0.01 (apparent fixed-panel 0.83), but external AUC was only 0.57–0.58,
and APOE plus age and sex outperformed the panel for AD. I have reported this honestly
rather than overclaiming a diagnostic biomarker.

I would be grateful for 30 minutes to discuss (1) whether the candidate signature is
biologically plausible, (2) how to prioritize a 16-gene qPCR panel for independent
validation, and (3) whether this work is suitable for a student journal, conference, or
preprint. I have attached a one-page summary and a 10-slide deck; the full manuscript is
available on request.

Would any of the following times work: [option 1], [option 2], [option 3]? I am happy to
meet in person or online.

Thank you for your time.

Best regards,
[Full name]
[Student ID / programme]
[Email] · [Phone, optional]
https://github.com/jackie22600-droid/ad-blood-biomarkers

## Email — 中文

**主旨：** 請求 30 分鐘面談：阿茲海默症與輕度認知障礙的血液轉錄體簽名

[教授姓氏] 教授您好：

我是生物醫學系大三學生，對阿茲海默症生物標記與可重現的生物資訊分析有興趣。我最近完成了一個獨立、預先指定分析計畫的研究：重新分析三個公開全血微陣列世代（GSE63060、GSE63061、GSE140829；1,304 筆可用，1,298 筆納入主要分析），想請您指正。

外部資料中，133 個可測候選有 127 個方向一致，但固定 panel 對 AD 的 AUC 只有 0.573。

我用 GSE63060 與 GSE63061 做發現與重複，凍結候選名單後，才在 GSE140829 做一次獨立驗證。結果找到 142 個可重複候選；133 個可測基因中有 105 個在獨立世代同方向且 one-sided p < 0.05；另一個批次調整模型中有 85 個達門檻（與 nominal 105 重疊 75 個）。訊號主要是核糖體/轉譯與粒線體下調，加上先天免疫活化。我也測試了 transcript panel：nested feature selection 的內部敏感度分析 AUC 是 0.83 ± 0.01（apparent fixed-panel 0.83），但外部只有 0.57–0.58；APOE + 年齡 + 性別在 AD 的表現反而較好。我沒有把它包裝成臨床診斷工具，而是如實報告這個限制。

希望有 30 分鐘向您請教：(1) 這個候選簽名在生物學上是否合理；(2) 如何從中選出 16 個基因做 qPCR 獨立驗證；(3) 這份研究適合投學生期刊、研討會或 preprint 嗎？隨信附上一頁摘要與 10 頁簡報，完整論文可再提供。

[日期/時間選項 1]、[選項 2]、[選項 3] 不知是否方便？實體或線上都可以。

謝謝您。

[姓名]
[學號/系級]
[Email] · [電話，選填]
https://github.com/jackie22600-droid/ad-blood-biomarkers

## 30-minute meeting agenda

| Time | Topic | Desired outcome |
|---|---|---|
| 0–3 min | One-sentence question and why blood/MCI | Confirm framing |
| 3–10 min | Design: discovery → replication → freeze → independent validation | Feedback on independence and freeze |
| 10–17 min | Results: 142 replicated, 105/133 validated, biology | Whether the biology is credible |
| 17–23 min | ML/APOE reality check and limitations | Whether the negative result is framed correctly |
| 23–28 min | qPCR panel: 16 core + 8 backups + reference genes | Which genes to prioritize; assay advice |
| 28–30 min | Next steps: student journal/conference/preprint, lab opportunity | Agreed next action |

## Questions to ask

1. Is the mitochondrial/ribosomal plus innate-immune pattern biologically plausible in
   whole blood, or more likely a cell-composition/RNA-quality effect?
2. Would you prioritize the 16-gene core panel as proposed, or narrow it further?
3. Which reference genes and cell-composition markers would you use in whole blood qPCR?
4. Is a 40–60 per group pilot realistic, and should we include conversion outcomes?
5. Would this be suitable for a student journal, a local conference, or a preprint?
6. Is there a prospective cohort or lab assay I could join to validate the panel?

## Follow-up email (after the meeting)

**Subject:** Follow-up: blood transcriptomic biomarker project

Dear Professor [Surname],

Thank you for your time today. My main takeaways were: [1], [2], [3]. Based on your
advice, I will [next action] by [date]. I will send a short update once the qPCR panel
primers/reference genes are finalized.

Best regards,
[Name]

## Practical notes

- Attach PDFs, not the whole repository, in the first email.
- Keep the email under ~250 words; the one-pager carries the detail.
- If the professor asks for the full manuscript, send `manuscript/main.pdf` and the GitHub
  link, not raw data.
- Update the GitHub link and your name/student ID before sending.
- Do not send the same email to multiple professors in one thread; personalize each.
