"""Build a tagged, accessible Supplementary Figures PDF through Microsoft Word."""

from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
FIGURE_DIR = ROOT / "results" / "figures" / "supplementary"
LEGENDS = ROOT / "manuscript" / "supplementary_figure_legends.md"
DOCX_OUTPUT = ROOT / "results" / "figures" / "Additional_file_9_Supplementary_Figures.docx"
PDF_OUTPUT = ROOT / "results" / "figures" / "Additional_file_9_Supplementary_Figures.pdf"

STEMS = [
    "FigureS1_literature_and_signature_audit",
    "FigureS2_sample_level_qc",
    "FigureS3_secondary_comparisons",
    "FigureS4_random_gene_set_nulls",
    "FigureS5_signature_sensitivity",
    "FigureS6_pathway_stability",
    "FigureS7_prediction_and_cutoff_diagnostics",
    "FigureS8_duration_and_retinal_sensitivity",
]


def parse_legends(path: Path):
    text = path.read_text(encoding="utf-8")
    matches = list(re.finditer(r"^## (Figure S\d+\.[^\n]+)\n+", text, flags=re.MULTILINE))
    legends = []
    for idx, match in enumerate(matches):
        end = matches[idx + 1].start() if idx + 1 < len(matches) else len(text)
        body = " ".join(line.strip() for line in text[match.end():end].strip().splitlines())
        legends.append((match.group(1).strip(), body))
    if len(legends) != 8:
        raise RuntimeError(f"Expected 8 supplementary legends; found {len(legends)}")
    return legends


def set_run(run, size=11, bold=False, italic=False):
    run.font.name = "Times New Roman"
    run._element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), "Times New Roman")
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = RGBColor(0, 0, 0)


def add_alt_text(inline_shape, title: str, description: str):
    nodes = inline_shape._inline.xpath(".//pic:cNvPr")
    if not nodes:
        raise RuntimeError(f"Could not attach alt text to {title}")
    nodes[0].set("title", title)
    nodes[0].set("descr", description[:2000])


def configure_page(section):
    section.page_width = Cm(21.0)
    section.page_height = Cm(29.7)
    section.top_margin = Cm(1.5)
    section.bottom_margin = Cm(1.5)
    section.left_margin = Cm(1.7)
    section.right_margin = Cm(1.7)


def build_docx(legends):
    document = Document()
    configure_page(document.sections[0])
    styles = document.styles
    styles["Normal"].font.name = "Times New Roman"
    styles["Normal"]._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    styles["Normal"].font.size = Pt(11)

    paragraph = document.add_paragraph()
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    paragraph.paragraph_format.space_before = Pt(120)
    set_run(paragraph.add_run("Supplementary Figures S1–S8"), size=18, bold=True)
    paragraph = document.add_paragraph()
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    paragraph.paragraph_format.space_before = Pt(12)
    set_run(
        paragraph.add_run(
            "Cross-cohort transportability and complication specificity of circulating "
            "transcriptomic signatures for diabetic retinopathy: a leakage-aware benchmark"
        ),
        size=12,
    )
    paragraph = document.add_paragraph()
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    paragraph.paragraph_format.space_before = Pt(24)
    set_run(
        paragraph.add_run(
            "Complete legends are followed by Figures S1–S8. All quantitative panels were "
            "generated from frozen machine-readable outputs."
        ),
        size=10,
        italic=True,
    )

    document.add_page_break()
    paragraph = document.add_paragraph()
    set_run(paragraph.add_run("Supplementary figure legends"), size=16, bold=True)
    for title, body in legends:
        paragraph = document.add_paragraph()
        paragraph.paragraph_format.space_before = Pt(7)
        paragraph.paragraph_format.space_after = Pt(2)
        set_run(paragraph.add_run(title), size=10.5, bold=True)
        paragraph = document.add_paragraph()
        paragraph.paragraph_format.space_after = Pt(4)
        paragraph.paragraph_format.line_spacing = 1.15
        set_run(paragraph.add_run(body), size=9.5)

    for idx, ((title, body), stem) in enumerate(zip(legends, STEMS), start=1):
        document.add_page_break()
        paragraph = document.add_paragraph()
        paragraph.paragraph_format.space_after = Pt(5)
        set_run(paragraph.add_run(f"Figure S{idx}"), size=12, bold=True)
        png = FIGURE_DIR / f"{stem}.png"
        if not png.exists():
            raise FileNotFoundError(png)
        with Image.open(png) as image:
            ratio = image.height / image.width
        max_width = 6.55
        max_height = 9.25
        if max_width * ratio <= max_height:
            shape = document.add_picture(str(png), width=Inches(max_width))
        else:
            shape = document.add_picture(str(png), height=Inches(max_height))
        document.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
        add_alt_text(shape, f"Figure S{idx}", f"{title} {body}")

    document.core_properties.title = "Supplementary Figures S1–S8"
    document.core_properties.subject = "Diabetic retinopathy circulating transcriptome benchmark"
    document.core_properties.author = ""
    document.core_properties.last_modified_by = ""
    document.save(DOCX_OUTPUT)


def main():
    legends = parse_legends(LEGENDS)
    build_docx(legends)
    print(DOCX_OUTPUT)


if __name__ == "__main__":
    main()
