"""Build a 10-slide professor presentation with python-pptx."""

from __future__ import annotations

import sys
from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.plots import PALETTE  # noqa: E402

FIGURES = PROJECT_ROOT / "results" / "figures"
OUTPUT = PROJECT_ROOT / "docs" / "professor_slides.pptx"

INK = RGBColor(0x19, 0x19, 0x19)
SECONDARY = RGBColor(0x66, 0x66, 0x66)
BLUE = RGBColor(0x25, 0x7D, 0xE0)
ORANGE = RGBColor(0xF4, 0x72, 0x30)
AQUA = RGBColor(0x00, 0xB8, 0x94)
LIGHT = RGBColor(0xF6, 0xF8, 0xFA)


def _add_slide(prs: Presentation):
    return prs.slides.add_slide(prs.slide_layouts[6])


def _title(slide, text: str, subtitle: str | None = None) -> None:
    box = slide.shapes.add_textbox(Inches(0.7), Inches(0.45), Inches(12), Inches(0.8))
    frame = box.text_frame
    frame.clear()
    paragraph = frame.paragraphs[0]
    paragraph.text = text
    paragraph.font.size = Pt(30)
    paragraph.font.bold = True
    paragraph.font.color.rgb = BLUE
    paragraph.font.name = "Arial"
    if subtitle:
        sub = slide.shapes.add_textbox(Inches(0.7), Inches(1.15), Inches(12), Inches(0.5))
        sub_frame = sub.text_frame
        sub_frame.clear()
        p = sub_frame.paragraphs[0]
        p.text = subtitle
        p.font.size = Pt(15)
        p.font.color.rgb = SECONDARY
        p.font.name = "Arial"


def _bullets(slide, items: list[tuple[str, str]], top: float = 1.8, left: float = 0.8, width: float = 11.8, height: float = 5.0, size: int = 18) -> None:
    box = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    frame = box.text_frame
    frame.word_wrap = True
    frame.clear()
    for index, (heading, detail) in enumerate(items):
        paragraph = frame.paragraphs[0] if index == 0 else frame.add_paragraph()
        paragraph.text = heading
        paragraph.font.size = Pt(size)
        paragraph.font.bold = True
        paragraph.font.color.rgb = INK
        paragraph.font.name = "Arial"
        paragraph.space_after = Pt(2)
        if detail:
            sub = frame.add_paragraph()
            sub.text = detail
            sub.font.size = Pt(size - 4)
            sub.font.color.rgb = SECONDARY
            sub.font.name = "Arial"
            sub.space_after = Pt(10)
        else:
            paragraph.space_after = Pt(10)


def _image(slide, path: Path, left: float, top: float, width: float | None = None, height: float | None = None) -> None:
    if not path.exists():
        return
    if width is None and height is None:
        width = 8.0
    if width is not None and height is None:
        slide.shapes.add_picture(str(path), Inches(left), Inches(top), width=Inches(width))
    elif height is not None and width is None:
        slide.shapes.add_picture(str(path), Inches(left), Inches(top), height=Inches(height))
    else:
        slide.shapes.add_picture(
            str(path), Inches(left), Inches(top), width=Inches(width), height=Inches(height)
        )


def _footer(slide, number: int) -> None:
    box = slide.shapes.add_textbox(Inches(0.7), Inches(7.05), Inches(11.9), Inches(0.3))
    frame = box.text_frame
    frame.clear()
    p = frame.paragraphs[0]
    p.text = f"Blood transcriptomic signatures of AD and MCI  |  {number}/10"
    p.font.size = Pt(9)
    p.font.color.rgb = SECONDARY
    p.font.name = "Arial"


def _accent_bar(slide) -> None:
    shape = slide.shapes.add_shape(
        1, Inches(0.7), Inches(1.3), Inches(1.2), Inches(0.06)
    )
    shape.fill.solid()
    shape.fill.fore_color.rgb = ORANGE
    shape.line.fill.background()


def main() -> None:
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)

    # 1
    slide = _add_slide(prs)
    background = slide.background.fill
    background.solid()
    background.fore_color.rgb = RGBColor(0xF7, 0xFA, 0xFD)
    title = slide.shapes.add_textbox(Inches(0.9), Inches(1.8), Inches(11.5), Inches(2.0))
    frame = title.text_frame
    frame.clear()
    p = frame.paragraphs[0]
    p.text = "Blood transcriptomic signatures of\nAlzheimer's disease and\nmild cognitive impairment"
    p.font.size = Pt(38)
    p.font.bold = True
    p.font.color.rgb = BLUE
    p.font.name = "Arial"
    p.line_spacing = 1.1
    subtitle = slide.shapes.add_textbox(Inches(0.9), Inches(4.1), Inches(11), Inches(1.2))
    sub = subtitle.text_frame
    sub.clear()
    p = sub.paragraphs[0]
    p.text = "A multi-cohort reanalysis with pre-specified independent validation"
    p.font.size = Pt(20)
    p.font.color.rgb = SECONDARY
    p.font.name = "Arial"
    note = slide.shapes.add_textbox(Inches(0.9), Inches(6.2), Inches(11), Inches(0.6))
    n = note.text_frame
    n.clear()
    p = n.paragraphs[0]
    p.text = "Independent research project  ·  2026  ·  Python  ·  GSE63060 / GSE63061 / GSE140829"
    p.font.size = Pt(12)
    p.font.color.rgb = SECONDARY
    p.font.name = "Arial"

    # 2
    slide = _add_slide(prs)
    _title(slide, "The problem: accessible but fragile biomarkers")
    _accent_bar(slide)
    _bullets(
        slide,
        [
            ("Blood is accessible and scalable", "But blood transcriptomic candidate lists often fail to replicate across cohorts and platforms."),
            ("Circular validation is common", "Selecting genes and validating them in the same cohort inflates apparent performance."),
            ("Confounders matter", "Age, sex, leukocyte composition, RNA quality, medication, and APOE can drive or mask signal."),
            ("MCI is the clinically relevant stage", "Changes present before dementia are more useful than end-stage differences."),
        ],
        top=1.7,
    )
    _footer(slide, 2)

    # 3
    slide = _add_slide(prs)
    _title(slide, "Study design: freeze before validation")
    _accent_bar(slide)
    _image(slide, FIGURES / "fig1_study_design.png", 0.6, 1.55, width=12.1)
    _footer(slide, 3)

    # 4
    slide = _add_slide(prs)
    _title(slide, "Methods: a pre-specified, reproducible pipeline")
    _accent_bar(slide)
    _bullets(
        slide,
        [
            ("Differential expression", "limma-style linear models (pylimma); ~ diagnosis + age + sex; BH FDR; genomic inflation and SVA sensitivity."),
            ("Candidate freeze", "Discovery FDR < 0.05 and |log2FC| ≥ 0.2; replication same direction, one-sided p < 0.05; two-cohort meta-analysis."),
            ("Independent validation", "GSE140829 opened once after freeze; no re-ranking; batch and APOE sensitivity."),
            ("Downstream", "GO/KEGG/Reactome; ssGSEA leukocyte composition; ordinal CTL→MCI→AD trend; nested-CV ML and APOE benchmark."),
        ],
        top=1.7,
        size=17,
    )
    _footer(slide, 4)

    # 5
    slide = _add_slide(prs)
    _title(slide, "Discovery and replication: 142 reproducible candidates")
    _accent_bar(slide)
    _image(slide, FIGURES / "fig4_concordance.png", 0.25, 1.55, width=9.1)
    _bullets(
        slide,
        [
            ("482 discovery DEGs", "FDR < 0.05, |log2FC| ≥ 0.2"),
            ("142 replicated", "replication + two-cohort meta-analysis"),
            ("133 measurable in GSE140829", "candidate validation set"),
            ("105 nominal / 85 batch-adjusted", "separate models; overlap = 75"),
        ],
        top=1.75,
        left=9.55,
        width=3.5,
        height=4.8,
        size=13,
    )
    note = slide.shapes.add_textbox(Inches(0.8), Inches(6.2), Inches(8.3), Inches(0.6))
    frame = note.text_frame
    frame.clear()
    p = frame.paragraphs[0]
    p.text = "Candidate list frozen before GSE140829; 96.8% direction concordance."
    p.font.size = Pt(11)
    p.font.color.rgb = SECONDARY
    p.font.name = "Arial"
    _footer(slide, 5)

    # 6
    slide = _add_slide(prs)
    _title(slide, "Independent validation in GSE140829")
    _accent_bar(slide)
    _bullets(
        slide,
        [
            ("133 of 142 candidates measured", "127 (95.5%) changed in the same direction."),
            ("105 (78.9%) nominal", "one-sided p < 0.05; 85 in the batch-adjusted model (overlap 75)."),
            ("131 early candidates", "123 measurable and 105 validated; 141 of 142 AD candidates were also significant in MCI meta-analysis."),
            ("Effect sizes were smaller", "VST-normalized validation: only 14 candidates with |log2FC| ≥ 0.2; direction was the robust signal."),
        ],
        top=1.7,
        size=18,
    )
    _footer(slide, 6)

    # 7
    slide = _add_slide(prs)
    _title(slide, "Biology: translation down, innate immunity up")
    _accent_bar(slide)
    _image(slide, FIGURES / "figS1_enrichment.png", 0.4, 1.55, width=7.4)
    _image(slide, FIGURES / "figS3_cell_composition.png", 8.0, 1.55, width=4.8)
    _footer(slide, 7)

    # 8
    slide = _add_slide(prs)
    _title(slide, "Machine learning: a reality check")
    _accent_bar(slide)
    _image(slide, FIGURES / "fig6_roc.png", 0.3, 1.7, width=9.3)
    _bullets(
        slide,
        [
            ("Internal 0.83 ± 0.01", "internal sensitivity; apparent 0.83"),
            ("External AUC 0.57 / 0.58", "AD / MCI"),
            ("APOE + age + sex 0.67", "AD; panel adds ~0"),
            ("MCI panel adds ~0.04", "0.563 → 0.602"),
        ],
        top=1.8,
        left=9.8,
        width=3.2,
        height=4.8,
        size=14,
    )
    _footer(slide, 8)

    # 9
    slide = _add_slide(prs)
    _title(slide, "Limitations")
    _accent_bar(slide)
    _bullets(
        slide,
        [
            ("Design", "Cross-sectional; no MCI-to-AD conversion labels. Blood is not brain."),
            ("Signal", "High genomic inflation (λ 3.0–5.6); SVA attenuates but does not eliminate the top genes."),
            ("Data", "Microarray/VST scale differences; no medication, comorbidity, or RNA-quality metrics."),
            ("Validation", "Same-consortium replication; APOE unavailable in discovery; no wet-lab validation."),
            ("Clinical", "The panel is not a diagnostic test and does not outperform APOE + age + sex for AD."),
        ],
        top=1.7,
        size=17,
    )
    _footer(slide, 9)

    # 10
    slide = _add_slide(prs)
    _title(slide, "Next steps and what I would like to learn")
    _accent_bar(slide)
    _bullets(
        slide,
        [
            ("Narrow the panel", "Select 10–20 candidates for qPCR or targeted protein measurement."),
            ("Prospective validation", "Test in an MCI cohort with conversion outcomes and medication/cell-composition data."),
            ("Mechanism", "Determine whether the signal is cell-intrinsic or driven by leukocyte composition."),
            ("Your guidance", "Assay design, cohort access, and whether this is suitable for a student journal or local conference."),
        ],
        top=1.7,
        size=18,
    )
    _footer(slide, 10)

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    prs.save(OUTPUT)
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
