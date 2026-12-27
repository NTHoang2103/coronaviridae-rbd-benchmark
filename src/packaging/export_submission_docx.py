"""Export publication-formatted Word (.docx) submission documents for bioRxiv & JCIM (ACS).

Generates:
  - manuscript/submission_jcim/manuscript_final_v1.docx
      (ACS sequential numbered citations, clean Unicode math, embedded Tables 1-4,
       embedded high-res Figures 1-7 with captions, and full ACS-formatted Reference list)
  - manuscript/submission_jcim/supplementary_information_v1.docx
      (Supporting Information S1-S4, DOME checklist, DEC-10 matrix, extended captions)
  - manuscript/submission_jcim/cover_letter_v1.docx
      (Formal JCIM / ACS cover letter)

Deterministic and zero external dependencies beyond python-docx (already installed).
"""

from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Any

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[2]
MANUSCRIPT_DIR = ROOT / "manuscript"
OUT_DIR = MANUSCRIPT_DIR / "submission_jcim"

FIGURE_MAP = [
    ("Figure 1", ROOT / "results/figures/fig0_workflow_dataset_and_splits_v1.1.png",
     "Figure 1. Retrospective curation workflow, clade-specific RBD spans and strict label distributions (DEC-07), unmerged human wet-lab assay composition (n = 449) with hACE2 trypsin-conflict root causes, and residual train–test homology overlap across 79 locked folds."),
    ("Figure 2", ROOT / "results/figures/fig1_protocol_shift_heatmap_v1.1.png",
     "Figure 2. Pooled out-of-fold PR-AUC heatmap across all 22 models and 13 evaluation regimes (including hDPP4 non-Merbecovirus specificity) demonstrating systematic generalization declines under homology-disjoint and clade-held-out protocols."),
    ("Figure 3", ROOT / "results/figures/fig2_homology_and_exposure_reliability_v1.1.png",
     "Figure 3. Observational non-causal correlations (DEC-12) between individual Brier error, train-neighbor BLOSUM62 sequence identity, and reference-database exposure proxy tiers across ESM-1b, ProtT5-XL, and ESM-2 cutoff eras."),
    ("Figure 4", ROOT / "results/figures/fig3_embedding_tsne_pca_descriptive_v1.1.png",
     "Figure 4. Descriptive deterministic PCA and t-SNE projections (seed = 42, perplexity = 15) of frozen ESM-1b 650M, ProtT5-XL-U50, and ESM-2 650M RBD embeddings colored by clade anchor and receptor label (descriptive visualization only; not direct evidence of biological mechanism)."),
    ("Figure 5", ROOT / "results/figures/fig4_error_stratification_and_calibration_v1.1.png",
     "Figure 5. Multi-axis error stratification across clade anchors, assay strata, and label measurement support, OOD reliability diagrams highlighting uncalibrated calibration gaps, and aggregate retrospective hard-case error profiles (DEC-02; zero residue-hotspot or mutation inference)."),
    ("Figure 6", ROOT / "results/figures/fig5_calibration_and_abstention_v1.1.png",
     "Figure 6. In-fold post-hoc probability calibration comparisons (Uncalibrated, Temperature, Platt Sigmoid, Isotonic) with paired Wilcoxon/BH-FDR significance, per-model Brier/FPR shifts under Platt scaling, selective Risk–Coverage curves on hACE2 Sim-80, and tie-safe AURC across OOD/temporal regimes."),
    ("Figure 7", ROOT / "results/figures/fig6_sensitivity_and_ablations_v1.1.png",
     "Figure 7. Benchmark design sensitivity and controlled ablations A1–A4 across 10 cross-family models: single- versus complete-linkage identity sweeps (A1), DEC-07 label/QC/trypsin/NA→0 sensitivity (A2), exact duplicate-leakage inflation under naive raw-record splitting (A3), and class imbalance plus in-fold PCA/L2 regularization trade-offs (A4)."),
]

TABLE_SPECS = [
    ("Table 1", MANUSCRIPT_DIR / "tables/table1_dataset_and_splits_v1.1.csv",
     "Table 1. Summary of Locked Retrospective Split Protocols and Train–Test Homology Audit (v1.1; 79 Locked Folds; hACE2 n = 47, hDPP4 n = 76)."),
    ("Table 2", MANUSCRIPT_DIR / "tables/table2_benchmark_family_shift_v1.1.csv",
     "Table 2. Pooled Out-of-Fold Benchmark Performance (PR-AUC and Non-Merbecovirus Specificity) by Model Family Across All 22 Models (v1.1)."),
    ("Table 3", MANUSCRIPT_DIR / "tables/table3_calibration_and_abstention_v1.1.csv",
     "Table 3. In-Fold Probability Calibration (5-Bin ECE, Brier, NLL, MCC) and Selective Prediction (Tie-Safe AURC) Across OOD and Temporal Protocols (n = 22 Models, v1.1)."),
    ("Table 4", MANUSCRIPT_DIR / "tables/table4_ablations_summary_v1.1.csv",
     "Table 4. Summary of Benchmark Design Sensitivity and Controlled Methodological Ablations A1–A4 (Two-Sided Paired Wilcoxon Signed-Rank with Family-Wise BH-FDR, v1.1)."),
]


def parse_bibtex(bib_path: Path) -> dict[str, dict[str, str]]:
    text = bib_path.read_text(encoding="utf-8")
    raw_entries = [e.strip() for e in re.split(r"(?=@\w+\{)", text) if e.strip().startswith("@")]
    db: dict[str, dict[str, str]] = {}
    for raw in raw_entries:
        m = re.match(r"@(\w+)\{([^,]+),", raw)
        if not m:
            continue
        etype, key = m.group(1).lower(), m.group(2).strip()
        fields: dict[str, str] = {"_type": etype}
        for fm in re.finditer(r"^\s*(\w+)\s*=\s*(\{.*\}|\d+)\s*,?\s*$", raw, re.M):
            k = fm.group(1).lower()
            v = fm.group(2).strip()
            if v.startswith("{") and v.endswith("}"):
                v = v[1:-1]
            fields[k] = v
        db[key] = fields
    return db


def clean_latex_text(s: str) -> str:
    replacements = [
        (r"{\"o}", "ö"), (r"{\"u}", "ü"), (r"{\"a}", "ä"),
        (r"{\'e}", "é"), (r"{\'a}", "á"), (r"{\'i}", "í"), (r"{\'u}", "ú"), (r"{\'o}", "ó"),
        (r"\\textit\{([^}]*)\}", r"\1"),
        (r"--", "–"),
    ]
    out = s
    for pat, rep in replacements:
        if pat.startswith("\\") or "(" in pat:
            out = re.sub(pat, rep, out)
        else:
            out = out.replace(pat, rep)
    out = out.replace("{", "").replace("}", "")
    return re.sub(r"\s+", " ", out).strip()


def format_acs_authors(author_field: str) -> str:
    parts = [a.strip() for a in re.split(r"\s+and\s+", author_field) if a.strip()]
    formatted: list[str] = []
    for p in parts:
        p_clean = clean_latex_text(p)
        if "," in p_clean:
            fam, giv = [x.strip() for x in p_clean.split(",", 1)]
            inits = " ".join(
                (tok[0] + "." if not tok.endswith(".") else tok)
                for tok in re.split(r"[\s\-]+", giv) if tok
            )
            formatted.append(f"{fam}, {inits}".strip())
        else:
            formatted.append(p_clean)
    if len(formatted) > 10:
        return "; ".join(formatted[:10]) + "; et al."
    return "; ".join(formatted)


def format_acs_reference(num: int, f: dict[str, str]) -> list[tuple[str, bool, bool]]:
    """Return list of (text, bold, italic) runs formatted in ACS journal style."""
    runs: list[tuple[str, bool, bool]] = []
    authors = format_acs_authors(f.get("author", ""))
    title = clean_latex_text(f.get("title", "")).rstrip(".")
    year = f.get("year", "").strip()
    vol = f.get("volume", "").strip()
    issue = f.get("number", "").strip()
    pages = clean_latex_text(f.get("pages", "")).strip()
    doi = f.get("doi", "").strip()
    url = f.get("url", "").strip()
    etype = f.get("_type", "article")

    runs.append((f"({num}) {authors} {title}. ", False, False))

    if etype == "article":
        journal = clean_latex_text(f.get("journal", ""))
        runs.append((journal, False, True))
        runs.append((" ", False, False))
        if year:
            runs.append((year, True, False))
        if vol:
            runs.append((", ", False, False))
            runs.append((vol, False, True))
        if issue:
            runs.append((f" ({issue})", False, False))
        if pages:
            runs.append((f", {pages}", False, False))
        runs.append((".", False, False))
    elif etype in ("inproceedings", "incollection"):
        bk = clean_latex_text(f.get("booktitle", ""))
        ed = f.get("editor", "")
        pub = clean_latex_text(f.get("publisher", ""))
        runs.append(("In ", False, False))
        runs.append((bk, False, True))
        if ed:
            runs.append((f"; {format_acs_authors(ed)}, Eds.", False, False))
        if pub:
            runs.append((f"; {pub}", False, False))
        if year:
            runs.append((", ", False, False))
            runs.append((year, True, False))
        if vol:
            runs.append((", Vol. ", False, False))
            runs.append((vol, False, False))
        if pages:
            runs.append((f", pp {pages}", False, False))
        runs.append((".", False, False))
    else:
        venue = clean_latex_text(f.get("journal", f.get("booktitle", "")))
        if venue:
            runs.append((venue + " ", False, True))
        if year:
            runs.append((year + ".", True, False))

    if doi:
        runs.append((f" DOI: {doi}.", False, False))
    elif url:
        runs.append((f" {url}.", False, False))
    return runs


def normalize_math_and_symbols(text: str) -> str:
    """Convert inline LaTeX math tokens to crisp publication Unicode."""
    # Exact compound patterns first
    subs = [
        (r"\$\\le\$", "≤"),
        (r"\$\\ge\$", "≥"),
        (r"\$\\rightarrow\$", "→"),
        (r"\$\\beta\$", "β"),
        (r"\$\\tau=0\.05\$", "τ = 0.05"),
        (r"\$\\lambda=0\.01\$", "λ = 0.01"),
        (r"\$\\lambda=0\.20\$", "λ = 0.20"),
        (r"\$C=0\.5\$", "C = 0.5"),
        (r"\$C\$", "C"),
        (r"\$C \\in \\\{0\.01, 0\.1, 0\.5, 1\.0\\\}\$", "C ∈ {0.01, 0.1, 0.5, 1.0}"),
        (r"\$T \\in \[0\.05, 20\.0\]\$", "T ∈ [0.05, 20.0]"),
        (r"\$a \\in \[0\.05, 20\.0\]\$", "a ∈ [0.05, 20.0]"),
        (r"\$\\sigma\(a z \+ b\)\$", "σ(az + b)"),
        (r"\$k = \\min\(3, \\text\{min\\_class\}\)\$", "k = min(3, min_class)"),
        (r"\$1 - \\text\{train-NN BLOSUM62\}\$", "1 − train-NN BLOSUM62"),
        (r"\$n \\ge 2\$", "n ≥ 2"),
        (r"\$p\$-value", "p-value"),
        (r"\$2/2\^7 = 0\.0156\$", "2/2⁷ = 0.0156"),
        (r"\$p_\{\\min\} = 0\.0156\$", "p_min = 0.0156"),
        (r"\$\\Delta=-([0-9.]+)\$", r"Δ = −\1"),
        (r"\$\\rho = -([0-9.]+)\$", r"ρ = −\1"),
        (r"\$\\rho = \+([0-9.]+)\$", r"ρ = +\1"),
        (r"\$5\.0 \\times 10\^\{-6\}\$", "5.0 × 10⁻⁶"),
        (r"\$9\.0 \\times 10\^\{-6\}\$", "9.0 × 10⁻⁶"),
        (r"\$4\.7 \\times 10\^\{-4\}\$", "4.7 × 10⁻⁴"),
        (r"\$9\.7 \\times 10\^\{-4\}\$", "9.7 × 10⁻⁴"),
        (r"\$1\.8 \\times 10\^\{-4\}\$", "1.8 × 10⁻⁴"),
        (r"\$\\le 4\.7 \\times 10\^\{-4\}\$", "≤ 4.7 × 10⁻⁴"),
        (r"\$10\^\{-6\}\$", "10⁻⁶"),
        (r"\$\+10\^6\$", "+10⁶"),
        (r"\$\\\|\\mathbf\{w\}\\\|_2\$", "‖w‖₂"),
        (r"\$\\mathbb\{R\}\^\{1280\}\$", "ℝ¹²⁸⁰"),
        (r"\^1\\\*", "¹*"),
        (r"\^1(?=[A-Z])", "¹"),
    ]
    out = text
    for pat, rep in subs:
        out = re.sub(pat, rep, out)
    # Remove any leftover markdown link syntax [label](target) -> label (except http URLs kept readable)
    out = re.sub(r"\[([^\]]+)\]\((?!https?://)[^)]+\)", r"\1", out)
    # Strip backticks cleanly
    out = out.replace("`", "")
    return out


def format_citation_numbers(nums: list[int]) -> str:
    nums = sorted(set(nums))
    if not nums:
        return ""
    ranges: list[str] = []
    start = prev = nums[0]
    for n in nums[1:]:
        if n == prev + 1:
            prev = n
        else:
            ranges.append(f"{start}–{prev}" if prev - start >= 2 else (f"{start},{prev}" if prev > start else str(start)))
            start = prev = n
    ranges.append(f"{start}–{prev}" if prev - start >= 2 else (f"{start},{prev}" if prev > start else str(start)))
    return "[" + ",".join(ranges) + "]"


def replace_citations(text: str, cite_order: dict[str, int]) -> str:
    def _repl(m: re.Match[str]) -> str:
        block = m.group(1)
        keys = [tok.strip().lstrip("@") for tok in re.split(r"[;,]\s*@?", block) if tok.strip()]
        nums = []
        for k in keys:
            if k not in cite_order:
                cite_order[k] = len(cite_order) + 1
            nums.append(cite_order[k])
        return format_citation_numbers(nums)

    return re.sub(r"\[@([^\]]+)\]", _repl, text)


def add_formatted_runs(p: Any, text: str, font_size: float = 11.0, base_bold: bool = False, base_italic: bool = False) -> None:
    """Parse **bold**, *italic*, and nested **bold with *italic*** spans cleanly into runs."""
    # Stateful inline Markdown parser supporting nested *italic* inside **bold**
    i = 0
    n = len(text)
    bold = base_bold
    italic = base_italic
    buf: list[str] = []

    def _flush() -> None:
        if buf:
            r = p.add_run("".join(buf))
            r.bold = bold
            r.italic = italic
            r.font.name = "Times New Roman"
            r.font.size = Pt(font_size)
            buf.clear()

    while i < n:
        if text[i:i + 3] == "***":
            # Check if closing or opening bold+italic (handle ***Word* rest:** cleanly)
            _flush()
            if not bold and not italic:
                bold = True
                italic = True
            elif bold and italic:
                bold = base_bold
                italic = base_italic
            else:
                bold = not bold
                italic = not italic
            i += 3
        elif text[i:i + 2] == "**":
            _flush()
            bold = not bold
            i += 2
        elif text[i] == "*" and not (i > 0 and text[i - 1] == "¹") and not (i > 0 and text[i - 1] == "(" and i + 1 < n and text[i + 1] == ")"):
            # Toggle italic if matching single '*' exists ahead or currently italic
            if italic or ("*" in text[i + 1:]):
                _flush()
                italic = not italic
                i += 1
            else:
                buf.append("*")
                i += 1
        else:
            buf.append(text[i])
            i += 1
    _flush()


def setup_document(running_header: str) -> Document:
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.9)
        sec.bottom_margin = Inches(0.9)
        sec.left_margin = Inches(0.9)
        sec.right_margin = Inches(0.9)
        sec.different_first_page_header_footer = True
        hdr = sec.header.paragraphs[0]
        hdr.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        hr = hdr.add_run(running_header)
        hr.font.name = "Times New Roman"
        hr.font.size = Pt(9)
        hr.font.italic = True
        hr.font.color.rgb = RGBColor(0x55, 0x55, 0x55)

        # Page number in footer
        ftr = sec.footer.paragraphs[0]
        ftr.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r1 = ftr.add_run("Page ")
        r1.font.name = "Times New Roman"
        r1.font.size = Pt(9)
        fld = OxmlElement("w:fldSimple")
        fld.set(qn("w:instr"), "PAGE")
        ftr._p.append(fld)

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)
    normal.paragraph_format.line_spacing = 1.15
    normal.paragraph_format.space_after = Pt(6)
    return doc


def set_cell_shading(cell: Any, hex_color: str) -> None:
    shading = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{hex_color}"/>')
    cell._tc.get_or_add_tcPr().append(shading)


def set_table_borders(table: Any) -> None:
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="8" w:space="0" w:color="222222"/>'
        '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="222222"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="CCCCCC"/>'
        '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        "</w:tblBorders>"
    )
    tblPr.append(borders)


def add_csv_table(doc: Document, caption: str, csv_path: Path) -> None:
    p_cap = doc.add_paragraph()
    p_cap.paragraph_format.space_before = Pt(10)
    p_cap.paragraph_format.space_after = Pt(4)
    p_cap.paragraph_format.keep_with_next = True
    add_formatted_runs(p_cap, f"**{caption}**", font_size=10.0)

    with csv_path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f))
    if not rows:
        return
    ncols = len(rows[0])
    font_sz = 7.5 if ncols >= 10 else 8.5

    tbl = doc.add_table(rows=len(rows), cols=ncols)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_borders(tbl)

    for r_idx, row in enumerate(rows):
        for c_idx, val in enumerate(row):
            cell = tbl.cell(r_idx, c_idx)
            cell.text = ""
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(1.5)
            p.paragraph_format.space_after = Pt(1.5)
            p.paragraph_format.line_spacing = 1.05
            clean_val = val.replace("_", " ") if r_idx == 0 else val
            run = p.add_run(clean_val)
            run.font.name = "Times New Roman"
            run.font.size = Pt(font_sz)
            if r_idx == 0:
                run.bold = True
                set_cell_shading(cell, "E8EEF5")
            elif r_idx % 2 == 0:
                set_cell_shading(cell, "F8FAFC")

    p_sp = doc.add_paragraph()
    p_sp.paragraph_format.space_after = Pt(4)


def add_heading_styled(doc: Document, text: str, level: int) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.keep_with_next = True
    if level == 0:
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(8)
        add_formatted_runs(p, text, font_size=15.0, base_bold=True)
    elif level == 1:
        p.paragraph_format.space_before = Pt(12)
        p.paragraph_format.space_after = Pt(4)
        add_formatted_runs(p, text, font_size=12.5, base_bold=True)
    else:
        p.paragraph_format.space_before = Pt(8)
        p.paragraph_format.space_after = Pt(3)
        add_formatted_runs(p, text, font_size=11.0, base_bold=True)


def render_markdown_to_doc(
    doc: Document,
    md_text: str,
    cite_order: dict[str, int],
    skip_sections: set[str] | None = None,
) -> None:
    skip_sections = skip_sections or set()
    skipping = False
    lines = md_text.splitlines()
    i = 0
    while i < len(lines):
        raw = lines[i].rstrip()
        i += 1
        if not raw or raw == "---":
            continue
        if raw.startswith("# "):
            add_heading_styled(doc, normalize_math_and_symbols(raw[2:].strip()), 0)
            continue
        if raw.startswith("## "):
            sec_title = raw[3:].strip()
            if any(sec_title.startswith(s) for s in skip_sections):
                skipping = True
                continue
            skipping = False
            add_heading_styled(doc, normalize_math_and_symbols(sec_title), 1)
            continue
        if skipping:
            continue
        if raw.startswith("### "):
            add_heading_styled(doc, normalize_math_and_symbols(raw[4:].strip()), 2)
            continue

        # Markdown pipe table support (used in Supplementary Information)
        if raw.startswith("|") and i < len(lines) and re.match(r"^\|[\s:\-|]+\|$", lines[i].strip()):
            tbl_lines = [raw]
            i += 1  # skip separator row
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            parsed = [[c.strip() for c in ln.strip("|").split("|")] for ln in tbl_lines]
            ncols = len(parsed[0])
            tbl = doc.add_table(rows=len(parsed), cols=ncols)
            tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
            set_table_borders(tbl)
            for r_idx, row in enumerate(parsed):
                for c_idx, val in enumerate(row[:ncols]):
                    cell = tbl.cell(r_idx, c_idx)
                    cell.text = ""
                    p = cell.paragraphs[0]
                    p.paragraph_format.space_before = Pt(2)
                    p.paragraph_format.space_after = Pt(2)
                    txt = replace_citations(normalize_math_and_symbols(val), cite_order)
                    add_formatted_runs(p, txt, font_size=8.5, base_bold=(r_idx == 0))
                    if r_idx == 0:
                        set_cell_shading(cell, "E8EEF5")
                    elif r_idx % 2 == 0:
                        set_cell_shading(cell, "F8FAFC")
            continue

        # Bullet or numbered list item
        m_ul = re.match(r"^-\s+(.*)$", raw)
        m_ol = re.match(r"^(\d+)\.\s+(.*)$", raw)
        if m_ul:
            txt = replace_citations(normalize_math_and_symbols(m_ul.group(1)), cite_order)
            p = doc.add_paragraph(style="List Bullet")
            p.paragraph_format.space_after = Pt(3)
            add_formatted_runs(p, txt, font_size=10.5)
            continue
        if m_ol:
            txt = replace_citations(normalize_math_and_symbols(m_ol.group(2)), cite_order)
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.25)
            p.paragraph_format.first_line_indent = Inches(-0.2)
            p.paragraph_format.space_after = Pt(3)
            add_formatted_runs(p, f"{m_ol.group(1)}. {txt}", font_size=10.5)
            continue

        # Regular paragraph (strip blockquote marker > if present)
        body = raw[2:].strip() if raw.startswith("> ") else raw
        txt = replace_citations(normalize_math_and_symbols(body), cite_order)
        p = doc.add_paragraph()
        if raw.startswith("**Manuscript Version:**") or raw.startswith("**Author:**") or raw.startswith("**Affiliation:**") or raw.startswith("**Correspondence:**") or raw.startswith("**Date:**") or raw.startswith("**Running Title:**") or raw.startswith("**Keywords:**"):
            p.paragraph_format.space_after = Pt(2)
            add_formatted_runs(p, txt, font_size=10.0)
        else:
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            add_formatted_runs(p, txt, font_size=11.0)


def export_all() -> dict[str, Path]:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    bib_db = parse_bibtex(MANUSCRIPT_DIR / "references.bib")

    # 1. Main Manuscript DOCX (manuscript_final_v1.docx)
    cite_order: dict[str, int] = {}
    ms_text = (MANUSCRIPT_DIR / "manuscript_final_v1.md").read_text(encoding="utf-8")
    ms_doc = setup_document("Nguyen — Retrospective Audit of Coronaviridae RBD–Receptor AI Benchmarks")
    render_markdown_to_doc(ms_doc, ms_text, cite_order, skip_sections={"8. Figure and Table Index", "9. References"})

    # Append References in exact ACS sequential order
    add_heading_styled(ms_doc, "8. References", 1)
    for key, num in sorted(cite_order.items(), key=lambda kv: kv[1]):
        p = ms_doc.add_paragraph()
        p.paragraph_format.left_indent = Inches(0.3)
        p.paragraph_format.first_line_indent = Inches(-0.3)
        p.paragraph_format.space_after = Pt(3)
        for run_txt, b, it in format_acs_reference(num, bib_db[key]):
            r = p.add_run(run_txt)
            r.bold = b
            r.italic = it
            r.font.name = "Times New Roman"
            r.font.size = Pt(9.5)

    # Append Tables 1-4 cleanly on new page
    ms_doc.add_page_break()
    add_heading_styled(ms_doc, "Tables", 1)
    for _, csv_path, caption in TABLE_SPECS:
        add_csv_table(ms_doc, caption, csv_path)

    # Append Figures 1-7 embedded at high resolution with full captions
    ms_doc.add_page_break()
    add_heading_styled(ms_doc, "Figures", 1)
    for idx, (_, img_path, caption) in enumerate(FIGURE_MAP):
        if idx > 0:
            ms_doc.add_page_break()
        p_img = ms_doc.add_paragraph()
        p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_img.paragraph_format.space_before = Pt(4)
        p_img.paragraph_format.space_after = Pt(6)
        p_img.add_run().add_picture(str(img_path), width=Inches(6.5))

        p_cap = ms_doc.add_paragraph()
        p_cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        add_formatted_runs(p_cap, caption, font_size=9.5)

    ms_out = OUT_DIR / "manuscript_final_v1.docx"
    ms_doc.save(str(ms_out))

    # 2. Supplementary Information DOCX
    supp_text = (MANUSCRIPT_DIR / "supplementary_information_v1.md").read_text(encoding="utf-8")
    supp_doc = setup_document("Supporting Information — Retrospective Audit of Coronaviridae RBD Benchmarks")
    supp_cites = dict(cite_order)  # keep numbering aligned with main manuscript
    render_markdown_to_doc(supp_doc, supp_text, supp_cites)
    supp_out = OUT_DIR / "supplementary_information_v1.docx"
    supp_doc.save(str(supp_out))

    # 3. Cover Letter DOCX (JCIM)
    cl_text = (MANUSCRIPT_DIR / "cover_letter_v1.md").read_text(encoding="utf-8")
    cl_doc = setup_document("Cover Letter — Journal of Chemical Information and Modeling")
    render_markdown_to_doc(cl_doc, cl_text, {})
    cl_out = OUT_DIR / "cover_letter_v1.docx"
    cl_doc.save(str(cl_out))

    print(f"Exported main manuscript ({len(cite_order)} numbered ACS refs, 4 tables, 7 figures): {ms_out}")
    print(f"Exported supporting information: {supp_out}")
    print(f"Exported JCIM cover letter: {cl_out}")
    return {"manuscript": ms_out, "supplement": supp_out, "cover_letter": cl_out}


if __name__ == "__main__":
    export_all()
