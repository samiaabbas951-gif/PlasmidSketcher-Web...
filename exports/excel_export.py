from openpyxl import Workbook
from pathlib import Path


def export_to_excel(project, output_path=None):
    if output_path is None:
        output_path = Path(__file__).resolve().parent / "plasmid_report.xlsx"

    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Plasmid Project"

    sheet.append(["Field", "Value"])
    sheet.append(["Project ID", project.get("id", "")])
    sheet.append(["Project Name", project.get("name", "")])
    sheet.append(["DNA Sequence", project.get("sequence", "")])
    sheet.append(["Sequence Length", len(project.get("sequence", ""))])

    sheet.append([])
    sheet.append(["Feature Name", "Start", "End"])

    for feature in project.get("features", []):
        sheet.append([
            feature.get("name", ""),
            feature.get("start", ""),
            feature.get("end", "")
        ])

    workbook.save(output_path)
    return str(output_path)