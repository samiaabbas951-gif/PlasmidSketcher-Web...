from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import mm
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle,
    PageBreak, KeepTogether
)
from xml.sax.saxutils import escape
from pathlib import Path


def _table(rows, widths=None):
    table = Table(rows, colWidths=widths, repeatRows=1, hAlign="LEFT")
    table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#164E63")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 8),
        ("LEADING", (0, 0), (-1, -1), 10),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#CBD5E1")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#F1F5F9")]),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 5),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
    ]))
    return table


def export_to_pdf(project, output_path=None):
    if output_path is None:
        output_path = Path(__file__).resolve().parent / "plasmid_report.pdf"

    document = SimpleDocTemplate(
        str(output_path), pagesize=A4,
        rightMargin=16 * mm, leftMargin=16 * mm,
        topMargin=16 * mm, bottomMargin=16 * mm
    )
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle(
        name="SectionTitle", parent=styles["Heading2"],
        textColor=colors.HexColor("#164E63"), spaceBefore=12, spaceAfter=7
    ))
    styles.add(ParagraphStyle(
        name="DNASequence", parent=styles["Code"],
        fontSize=7, leading=9, wordWrap="CJK"
    ))
    story = [
        Paragraph("PlasmidSketcher - Complete Project Report", styles["Title"]),
        Spacer(1, 8),
        Paragraph("Project: " + escape(str(project.get("name", "Unnamed"))), styles["Normal"]),
        Paragraph("Project ID: " + escape(str(project.get("id", "Current"))), styles["Normal"]),
        Paragraph("Report includes outputs from all analysis modules in workflow order.", styles["Normal"]),
        Spacer(1, 12),
    ]

    stats = project.get("stats", {})
    story.append(Paragraph("1. Sequence Analysis", styles["SectionTitle"]))
    story.append(_table([
        ["Metric", "Result"],
        ["Sequence length", str(stats.get("length_bp", len(project.get("sequence", "")))) + " bp"],
        ["GC content", str(stats.get("gc_percent", "Not calculated")) + "%"],
        ["AT content", str(stats.get("at_percent", "Not calculated")) + "%"],
        ["Estimated molecular weight", str(stats.get("molecular_weight_da", "Not calculated")) + " Da"],
    ], [70 * mm, 95 * mm]))
    story.append(Spacer(1, 8))
    story.append(Paragraph("DNA Sequence", styles["Heading3"]))
    sequence = project.get("sequence", "")
    wrapped = "<br/>".join(escape(sequence[i:i + 60]) for i in range(0, len(sequence), 60))
    story.append(Paragraph(wrapped or "No sequence", styles["DNASequence"]))

    story.append(Paragraph("2. Restriction Analysis", styles["SectionTitle"]))
    restriction = project.get("restriction_results", [])
    restriction_rows = [["Enzyme", "Recognition site", "Site starts (bp)", "Cut boundaries", "Count", "Class"]]
    for item in restriction:
        restriction_rows.append([
            item.get("enzyme", ""), item.get("recognition_site", ""),
            ", ".join(map(str, item.get("positions", []))) or "None",
            ", ".join(map(str, item.get("cut_positions", []))) or "None",
            str(item.get("cuts", 0)), item.get("type", "")
        ])
    story.append(_table(restriction_rows, [22*mm, 25*mm, 31*mm, 31*mm, 15*mm, 25*mm]))

    story.append(Paragraph("3. GC Window Analysis", styles["SectionTitle"]))
    settings = project.get("gc_window_settings", {})
    story.append(Paragraph(
        "Window length: " + str(settings.get("window_size_bp", "N/A")) +
        " bp; movement step: " + str(settings.get("step_bp", "N/A")) + " bp.",
        styles["Normal"]
    ))
    windows = project.get("gc_windows", [])
    gc_rows = [["Window start", "Window end", "GC (%)", "Classification"]]
    for item in windows[:250]:
        gc_rows.append([str(item.get("start")), str(item.get("end")),
                        str(item.get("gc_percent")), str(item.get("classification"))])
    story.append(_table(gc_rows, [35*mm, 35*mm, 35*mm, 55*mm]))
    if len(windows) > 250:
        story.append(Paragraph(
            "For report readability, the PDF lists the first 250 of " +
            str(len(windows)) + " calculated windows. The full dataset is included in the Excel report.",
            styles["Italic"]
        ))

    story.append(Paragraph("4. ORF Analysis", styles["SectionTitle"]))
    orfs = project.get("orfs", [])
    orf_rows = [["ORF", "Strand", "Frame", "Start", "End", "Length", "Start codon", "Stop codon"]]
    for i, item in enumerate(orfs, 1):
        orf_rows.append([str(i), str(item.get("strand")), str(item.get("frame")),
                         str(item.get("start")), str(item.get("end")),
                         str(item.get("length_bp")) + " bp",
                         str(item.get("start_codon")), str(item.get("stop_codon"))])
    story.append(_table(orf_rows, [12*mm, 15*mm, 15*mm, 18*mm, 18*mm, 22*mm, 25*mm, 25*mm]))
    if not orfs:
        story.append(Paragraph("No ORFs were detected.", styles["Normal"]))

    story.append(Paragraph("5. Virtual Digest", styles["SectionTitle"]))
    digest = project.get("digest", {})
    story.append(Paragraph(
        "Unique predicted cleavage boundaries: " + str(digest.get("number_of_cuts", 0)) +
        "; predicted fragments: " + str(len(digest.get("fragments", []))) + ".",
        styles["Normal"]
    ))
    fragment_rows = [["Fragment", "Start boundary", "Next boundary", "Predicted size (bp)"]]
    for item in digest.get("fragments", []):
        fragment_rows.append([
            str(item.get("fragment")),
            str(item.get("start_cut") if item.get("start_cut") is not None else "Whole plasmid"),
            str(item.get("end_cut") if item.get("end_cut") is not None else "Whole plasmid"),
            str(item.get("size_bp"))
        ])
    story.append(_table(fragment_rows, [25*mm, 45*mm, 45*mm, 45*mm]))

    story.append(Paragraph("6. Feature Annotation", styles["SectionTitle"]))
    feature_rows = [["Feature", "Type", "Start (bp)", "End (bp)", "Length (bp)", "Strand", "Description"]]
    for item in project.get("features", []):
        feature_rows.append([
            str(item.get("name", "")), str(item.get("feature_type", "")),
            str(item.get("start", "")), str(item.get("end", "")),
            str(int(item.get("end", 0)) - int(item.get("start", 0)) + 1),
            str(item.get("strand", "")), escape(str(item.get("description", "")))
        ])
    story.append(_table(feature_rows, [24*mm, 30*mm, 18*mm, 18*mm, 18*mm, 18*mm, 34*mm]))
    if not project.get("features"):
        story.append(Paragraph("No features have been annotated.", styles["Normal"]))

    story.append(Paragraph("7. Plasmid Visualization", styles["SectionTitle"]))
    story.append(Paragraph(
        "The circular and linear maps use the complete sequence (1 to " +
        str(len(sequence)) + " bp) as their coordinate reference. The following table records each feature's location on the full sequence.",
        styles["Normal"]
    ))
    map_rows = [["Feature", "Start (bp)", "End (bp)", "Start (%)", "End (%)", "Strand"]]
    for item in sorted(project.get("features", []), key=lambda x: x.get("start", 0)):
        start = int(item.get("start", 0))
        end = int(item.get("end", 0))
        length = len(sequence) or 1
        map_rows.append([
            str(item.get("name", "")), str(start), str(end),
            str(round((start - 1) * 100 / length, 2)),
            str(round(end * 100 / length, 2)), str(item.get("strand", ""))
        ])
    story.append(_table(map_rows, [35*mm, 25*mm, 25*mm, 30*mm, 30*mm, 25*mm]))
    story.append(Spacer(1, 10))
    story.append(Paragraph(
        "Note: Restriction cleavage positions and virtual digest fragments are computational predictions. "
        "GC window settings are recorded above. This report summarizes the current sequence and its analysis outputs.",
        styles["Italic"]
    ))

    document.build(story)
    return str(output_path)
