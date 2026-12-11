import math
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
    cell_style = ParagraphStyle(
        name="ReportTableCell", fontName="Helvetica", fontSize=7.2,
        leading=9, wordWrap="CJK", spaceAfter=0, spaceBefore=0
    )
    header_style = ParagraphStyle(
        name="ReportTableHeader", parent=cell_style,
        fontName="Helvetica-Bold", textColor=colors.white
    )
    wrapped_rows = []
    for row_index, row in enumerate(rows):
        style = header_style if row_index == 0 else cell_style
        wrapped_rows.append([
            cell if isinstance(cell, Paragraph)
            else Paragraph(escape(str(cell if cell is not None else "")), style)
            for cell in row
        ])
    table = Table(wrapped_rows, colWidths=widths, repeatRows=1, hAlign="LEFT")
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


def _page_number(canvas, doc):
    canvas.saveState()
    canvas.setFont("Helvetica", 8)
    canvas.setFillColor(colors.HexColor("#64748B"))
    canvas.drawString(16 * mm, 9 * mm, "PlasmidSketcher | Computational analysis report")
    canvas.drawRightString(A4[0] - 16 * mm, 9 * mm, f"Page {doc.page}")
    canvas.restoreState()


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
    for item in windows:
        gc_rows.append([str(item.get("start")), str(item.get("end")),
                        str(item.get("gc_percent")), str(item.get("classification"))])
    story.append(_table(gc_rows, [35*mm, 35*mm, 35*mm, 55*mm]))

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
    feature_rows = [["Feature", "Type", "Start (bp)", "End (bp)", "Length (bp)", "Strand", "Evidence", "Description"]]
    for item in project.get("features", []):
        feature_rows.append([
            str(item.get("name", "")), str(item.get("feature_type", "")),
            str(item.get("start", "")), str(item.get("end", "")),
            str(int(item.get("end", 0)) - int(item.get("start", 0)) + 1),
            str(item.get("strand", "")), str(item.get("evidence", "")),
            escape(str(item.get("description", "")))
        ])
    story.append(_table(feature_rows, [21*mm, 25*mm, 15*mm, 15*mm, 17*mm, 14*mm, 27*mm, 42*mm]))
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
        "GC-rich windows indicate sequence composition only and do not prove promoter activity. ORFs are "
        "candidate coding regions, not confirmed protein identities. A named protein such as GFP or AmpR "
        "requires similarity matching against a trusted reference database, which is not currently part of "
        "the built-in offline annotation scan. Molecular weight is an estimate based on the software's "
        "base-weight formula.",
        styles["Italic"]
    ))

    story.append(Paragraph("8. Software tools, methods and functionality", styles["SectionTitle"]))
    tool_rows = [
        ["Module / tool", "Functionality and method", "Interpretation / limitation"],
        ["FASTA / DNA input and validation",
         "Reads pasted DNA or FASTA text, removes whitespace, converts bases to uppercase, checks A/T/G/C and enforces the 20,000 bp input limit.",
         "Only unambiguous A, T, G and C are accepted."],
        ["Sequence Analysis",
         "Counts bases, calculates sequence length, GC percentage, AT percentage and an estimated molecular weight; displays the sequence and composition chart.",
         "Molecular weight is an approximation, not a laboratory measurement."],
        ["Restriction Analysis",
         "Searches the bundled catalogue of 20 restriction enzymes for exact recognition-site matches; reports site starts, stored cleavage offsets, predicted cut boundaries and cutter class.",
         "Recognition matches are computational. Cleavage offsets depend on the stored enzyme table and should be checked against enzyme references before experimental use."],
        ["GC Window Analysis",
         "Slides a user-selected window across the sequence by the selected step, calculates GC percentage for each window, classifies windows as GC-rich, AT-rich or balanced, and plots the profile.",
         "GC-rich sequence composition alone does not identify a promoter, gene or protein."],
        ["ORF Analysis",
         "Scans all six reading frames for ATG start codons followed by in-frame TAA, TAG or TGA stop codons; reports strand, frame, coordinates and length.",
         "An ORF is a candidate coding region; it does not establish gene function or protein identity."],
        ["Virtual Digest",
         "Combines selected predicted cleavage boundaries, removes duplicate cut coordinates, and calculates fragment sizes for circular DNA.",
         "Fragment sizes are in-silico predictions and depend on the cleavage-offset table."],
        ["Automatic Feature Annotation",
         "Automatically adds six-frame ORF candidates, exact restriction recognition sites and GC-rich sliding windows with coordinates, evidence text and distinct colours.",
         "Named protein identification (for example GFP or AmpR) needs reference-database similarity search; current automatic scan does not confirm named proteins."],
        ["Plasmid Visualization",
         "Plots annotated intervals on a full-sequence linear map and proportional circular map; hover details show feature names, types and coordinates.",
         "Short features occupy a proportionally small arc on the full-length circular map; the coordinate table and expanded view aid inspection."],
        ["PDF and Excel export",
         "Collects current sequence statistics and module outputs into an ordered PDF report and separate Excel worksheets.",
         "The report describes computational outputs and their assumptions; it is not experimental validation."]
    ]
    story.append(_table(tool_rows, [36*mm, 67*mm, 62*mm]))
    story.append(Spacer(1, 8))
    story.append(Paragraph(
        "Automatic annotation evidence categories: six-frame ORF prediction; exact restriction-site match; "
        "and sliding-window GC composition. Feature colours distinguish individual detected records in the "
        "application. Overlapping detections are retained because different sequence signals can overlap.",
        styles["Normal"]
    ))


    # Visual summaries: compact vector charts and maps are embedded in the PDF.
    from reportlab.graphics.shapes import Drawing, String, Line, Rect, Circle, Wedge

    def add_bar_chart(title, labels, values, max_bars=18):
        labels = list(labels)[:max_bars]
        values = list(values)[:max_bars]
        drawing = Drawing(500, 185)
        drawing.add(String(8, 165, title, fontName="Helvetica-Bold", fontSize=10))
        if not values:
            drawing.add(String(8, 135, "No data available for this chart.", fontSize=8))
            story.append(drawing)
            return
        peak = max(values) or 1
        plot_x, plot_y, plot_w, plot_h = 38, 35, 445, 105
        drawing.add(Line(plot_x, plot_y, plot_x, plot_y+plot_h, strokeColor=colors.grey))
        drawing.add(Line(plot_x, plot_y, plot_x+plot_w, plot_y, strokeColor=colors.grey))
        slot = plot_w / len(values)
        for i, (label, value) in enumerate(zip(labels, values)):
            bar_h = (float(value) / peak) * (plot_h-8)
            x = plot_x + i*slot + slot*0.16
            drawing.add(Rect(x, plot_y, max(2,slot*0.68), bar_h,
                             fillColor=colors.HexColor("#2471A3"), strokeColor=None))
            drawing.add(String(x, plot_y+bar_h+3, str(value), fontSize=6))
            short = str(label)[:12]
            drawing.add(String(x-2, 19, short, fontSize=5.5))
        story.append(drawing)

    def add_line_chart(title, labels, values, max_points=100):
        pairs = list(zip(labels, values))[:max_points]
        drawing = Drawing(500, 190)
        drawing.add(String(8, 170, title, fontName="Helvetica-Bold", fontSize=10))
        if not pairs:
            drawing.add(String(8, 140, "No data available for this chart.", fontSize=8))
            story.append(drawing)
            return
        vals = [float(v) for _, v in pairs]
        lo, hi = min(vals), max(vals)
        span = (hi-lo) or 1.0
        x0, y0, w, h = 38, 35, 445, 115
        drawing.add(Line(x0, y0, x0, y0+h, strokeColor=colors.grey))
        drawing.add(Line(x0, y0, x0+w, y0, strokeColor=colors.grey))
        coords = []
        for i, value in enumerate(vals):
            x = x0 if len(vals)==1 else x0 + i*w/(len(vals)-1)
            y = y0 + 8 + (value-lo)/span*(h-16)
            coords.append((x,y))
        for a,b in zip(coords,coords[1:]):
            drawing.add(Line(a[0],a[1],b[0],b[1],strokeColor=colors.HexColor("#239B56"),strokeWidth=1.5))
        for x,y in coords:
            drawing.add(Circle(x,y,2.2,fillColor=colors.HexColor("#239B56"),strokeColor=None))
        drawing.add(String(4, y0+h/2, f"{lo:.1f}–{hi:.1f}%", fontSize=6))
        drawing.add(String(x0, 18, str(pairs[0][0]), fontSize=6))
        drawing.add(String(x0+w-30, 18, str(pairs[-1][0]), fontSize=6))
        story.append(drawing)

    # 1. Sequence composition chart
    add_bar_chart("Sequence composition (%)",
                  ["GC", "AT"], [stats.get("gc_percent", 0), stats.get("at_percent", 0)])

    # 2. Restriction enzyme site-count chart
    add_bar_chart("Restriction analysis - recognition site counts",
                  [x.get("enzyme", "") for x in restriction],
                  [x.get("cuts", 0) for x in restriction])

    # 3. GC sliding-window profile
    add_line_chart("GC percentage across sliding windows",
                   [x.get("start", i+1) for i,x in enumerate(windows)],
                   [x.get("gc_percent", 0) for x in windows])

    # 4. ORF length chart
    add_bar_chart("ORF lengths (bp)",
                  [f"ORF {i+1}" for i in range(len(orfs))],
                  [x.get("length_bp", 0) for x in orfs])

    # 5. Virtual digest fragment-size chart
    add_bar_chart("Predicted virtual digest fragment sizes (bp)",
                  [f"F{x.get('fragment', i+1)}" for i,x in enumerate(digest.get("fragments", []))],
                  [x.get("size_bp", 0) for x in digest.get("fragments", [])])

    # 6-7. Feature maps: full-length linear and circular coordinate maps.
    feature_items = sorted(project.get("features", []), key=lambda x: x.get("start", 0))
    seq_len = max(1, len(sequence))
    map_drawing = Drawing(500, max(150, 38*len(feature_items)+55))
    map_drawing.add(String(8, map_drawing.height-18, "Full-length linear feature map (1 to sequence length)", fontName="Helvetica-Bold", fontSize=9))
    track_x, track_w, track_y = 38, 440, map_drawing.height-55
    map_drawing.add(Line(track_x, track_y, track_x+track_w, track_y, strokeColor=colors.HexColor("#AAB7B8"), strokeWidth=5))
    for i, item in enumerate(feature_items):
        x1 = track_x + (int(item.get("start",1))-1)/seq_len*track_w
        x2 = track_x + int(item.get("end",1))/seq_len*track_w
        y = track_y - 20 - i*32
        colour = colors.HexColor(item.get("color", "#2471A3"))
        map_drawing.add(Line(x1, track_y, x2, track_y, strokeColor=colour, strokeWidth=8))
        map_drawing.add(Line((x1+x2)/2, track_y, (x1+x2)/2, y+9, strokeColor=colour, strokeWidth=0.8))
        map_drawing.add(String(42, y, f"{item.get('name','')}  {item.get('start','')}-{item.get('end','')} bp", fontSize=7))
    story.append(map_drawing)

    circular_drawing = Drawing(500, 260)
    circular_drawing.add(String(8, 242, "Circular plasmid feature map (full sequence coordinates)", fontName="Helvetica-Bold", fontSize=9))
    cx, cy, radius = 250, 125, 82
    circular_drawing.add(Circle(cx, cy, radius, strokeColor=colors.HexColor("#C5CDD5"), strokeWidth=8, fillColor=None))
    for i, item in enumerate(feature_items):
        start_deg = (int(item.get("start",1))-1)*360/seq_len
        end_deg = int(item.get("end",1))*360/seq_len
        sweep = max(1, end_deg-start_deg)
        colour = colors.HexColor(item.get("color", "#2471A3"))
        circular_drawing.add(Wedge(cx, cy, radius+1, start_deg, sweep,
                                   fillColor=colour, strokeColor=colour))
        mid = math.radians(start_deg+sweep/2)
        lx, ly = cx+(radius+22)*math.cos(mid), cy+(radius+22)*math.sin(mid)
        circular_drawing.add(Line(cx+radius*math.cos(mid), cy+radius*math.sin(mid), lx, ly, strokeColor=colour))
        circular_drawing.add(String(lx-16, ly+3, f"{item.get('name','')} {item.get('start','')}-{item.get('end','')}", fontSize=6, fillColor=colour))
    circular_drawing.add(String(cx-25, cy-3, f"{seq_len} bp", fontName="Helvetica-Bold", fontSize=10))
    story.append(circular_drawing)

    document.build(story, onFirstPage=_page_number, onLaterPages=_page_number)
    return str(output_path)
