from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
from pathlib import Path


def _make_sheet(workbook, title, headers, rows):
    sheet = workbook.create_sheet(title)
    sheet.append(headers)
    for row in rows:
        sheet.append(row)
    for cell in sheet[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="164E63")
        cell.alignment = Alignment(wrap_text=True)
    sheet.freeze_panes = "A2"
    sheet.auto_filter.ref = sheet.dimensions
    for column in sheet.columns:
        max_length = max((len(str(cell.value or "")) for cell in column), default=10)
        sheet.column_dimensions[get_column_letter(column[0].column)].width = min(max(max_length + 2, 12), 45)
    return sheet


def export_to_excel(project, output_path=None):
    if output_path is None:
        output_path = Path(__file__).resolve().parent / "plasmid_report.xlsx"

    workbook = Workbook()
    summary = workbook.active
    summary.title = "Sequence Analysis"
    stats = project.get("stats", {})
    for row in [
        ["Metric", "Result"],
        ["Project name", project.get("name", "")],
        ["Project ID", project.get("id", "")],
        ["DNA sequence", project.get("sequence", "")],
        ["Sequence length (bp)", stats.get("length_bp", len(project.get("sequence", "")))],
        ["GC content (%)", stats.get("gc_percent", "")],
        ["AT content (%)", stats.get("at_percent", "")],
        ["Estimated molecular weight (Da)", stats.get("molecular_weight_da", "")]
    ]:
        summary.append(row)
    for cell in summary[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="164E63")
    summary.column_dimensions["A"].width = 32
    summary.column_dimensions["B"].width = 80
    summary["B4"].alignment = Alignment(wrap_text=True, vertical="top")

    restriction_rows = []
    for item in project.get("restriction_results", []):
        restriction_rows.append([
            item.get("enzyme"), item.get("recognition_site"),
            ", ".join(map(str, item.get("positions", []))),
            ", ".join(map(str, item.get("cut_positions", []))),
            item.get("cuts"), item.get("type")
        ])
    _make_sheet(workbook, "Restriction Analysis",
                ["Enzyme", "Recognition site", "Site starts (bp)", "Cut boundaries", "Count", "Class"],
                restriction_rows)

    gc_rows = [[item.get("start"), item.get("end"), item.get("gc_percent"), item.get("classification")]
               for item in project.get("gc_windows", [])]
    gc_sheet = _make_sheet(workbook, "GC Window Analysis",
                           ["Window start", "Window end", "GC (%)", "Classification"], gc_rows)
    settings = project.get("gc_window_settings", {})
    gc_sheet["F1"] = "Window size (bp)"
    gc_sheet["G1"] = settings.get("window_size_bp", "")
    gc_sheet["F2"] = "Step (bp)"
    gc_sheet["G2"] = settings.get("step_bp", "")

    orf_rows = [[i, item.get("strand"), item.get("frame"), item.get("start"),
                 item.get("end"), item.get("length_bp"), item.get("start_codon"), item.get("stop_codon")]
                for i, item in enumerate(project.get("orfs", []), 1)]
    _make_sheet(workbook, "ORF Analysis",
                ["ORF", "Strand", "Frame", "Start", "End", "Length (bp)", "Start codon", "Stop codon"],
                orf_rows)

    digest = project.get("digest", {})
    digest_rows = [[item.get("fragment"), item.get("start_cut"), item.get("end_cut"), item.get("size_bp")]
                   for item in digest.get("fragments", [])]
    digest_sheet = _make_sheet(workbook, "Virtual Digest",
                               ["Fragment", "Start boundary", "Next boundary", "Predicted size (bp)"],
                               digest_rows)
    digest_sheet["F1"] = "Unique cuts"
    digest_sheet["G1"] = digest.get("number_of_cuts", 0)

    feature_rows = [[item.get("name"), item.get("feature_type"), item.get("start"), item.get("end"),
                     int(item.get("end", 0)) - int(item.get("start", 0)) + 1,
                     item.get("strand"), item.get("description", "")]
                    for item in project.get("features", [])]
    _make_sheet(workbook, "Feature Annotation",
                ["Feature", "Type", "Start (bp)", "End (bp)", "Length (bp)", "Strand", "Evidence", "Description"],
                [[item.get("name"), item.get("feature_type"), item.get("start"), item.get("end"),
                  int(item.get("end", 0)) - int(item.get("start", 0)) + 1,
                  item.get("strand"), item.get("evidence", ""), item.get("description", "")]
                 for item in project.get("features", [])])

    methods = [
        ["Module", "Functionality", "Interpretation / limitation"],
        ["DNA input and validation", "Reads pasted DNA or FASTA, normalizes case/spacing, validates A/T/G/C and limits input to 20,000 bp.", "Only unambiguous A/T/G/C accepted."],
        ["Sequence Analysis", "Calculates sequence length, GC%, AT%, estimated molecular weight and composition chart.", "Molecular weight is approximate."],
        ["Restriction Analysis", "Scans 20 bundled enzyme recognition motifs and reports site positions, stored cut offsets and predicted boundaries.", "Cleavage offsets are computational settings and should be verified before lab use."],
        ["GC Window Analysis", "Calculates GC percentage in moving windows and classifies windows as GC-rich, AT-rich or balanced.", "GC-richness alone does not prove promoter or gene identity."],
        ["ORF Analysis", "Scans six reading frames for ATG start codons followed by in-frame TAA, TAG or TGA stops.", "ORFs are candidate coding regions, not confirmed proteins."],
        ["Virtual Digest", "Combines predicted cleavage boundaries and calculates circular DNA fragment sizes.", "In-silico result depends on enzyme cleavage-offset settings."],
        ["Automatic Feature Annotation", "Adds ORF candidates, exact restriction sites and GC-rich windows with coordinates, strand/evidence and distinct colours.", "Named protein identification requires a reference sequence database search."],
        ["Plasmid Visualization", "Displays full-sequence linear and circular feature maps with actual bp coordinates.", "Short features appear proportionally small on the full-length circular map."],
        ["PDF and Excel export", "Compiles current sequence statistics, module tables, charts/maps and method descriptions.", "Report records computational outputs, not experimental validation."]
    ]
    _make_sheet(workbook, "Tool Descriptions", methods[0], methods[1:])

    sequence_length = len(project.get("sequence", "")) or 1
    map_rows = [[item.get("name"), item.get("start"), item.get("end"),
                 round((int(item.get("start", 0)) - 1) * 100 / sequence_length, 2),
                 round(int(item.get("end", 0)) * 100 / sequence_length, 2),
                 item.get("strand")]
                for item in sorted(project.get("features", []), key=lambda x: x.get("start", 0))]
    _make_sheet(workbook, "Plasmid Visualization",
                ["Feature", "Start (bp)", "End (bp)", "Start (% full length)", "End (% full length)", "Strand"],
                map_rows)

    workbook.save(output_path)
    return str(output_path)
