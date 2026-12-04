from reportlab.lib.pagesizes import A4
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table
from reportlab.lib.styles import getSampleStyleSheet
from pathlib import Path


def export_to_pdf(project, output_path=None):
    if output_path is None:
        output_path = Path(__file__).resolve().parent / "plasmid_report.pdf"

    document = SimpleDocTemplate(str(output_path), pagesize=A4)
    styles = getSampleStyleSheet()
    story = []

    story.append(Paragraph("PlasmidSketcher Project Report", styles["Title"]))
    story.append(Spacer(1, 20))

    story.append(Paragraph(
        f"Project Name: {project.get('name', 'Unnamed')}",
        styles["Normal"]
    ))
    story.append(Paragraph(
        f"Project ID: {project.get('id', 'N/A')}",
        styles["Normal"]
    ))
    story.append(Paragraph(
        f"Sequence Length: {len(project.get('sequence', ''))} bases",
        styles["Normal"]
    ))
    story.append(Spacer(1, 15))

    story.append(Paragraph("DNA Sequence", styles["Heading2"]))
    story.append(Paragraph(
        project.get("sequence", "No sequence"),
        styles["Code"]
    ))
    story.append(Spacer(1, 15))

    story.append(Paragraph("Features", styles["Heading2"]))

    data = [["Feature Name", "Start", "End"]]

    for feature in project.get("features", []):
        data.append([
            str(feature.get("name", "")),
            str(feature.get("start", "")),
            str(feature.get("end", ""))
        ])

    story.append(Table(data, repeatRows=1))
    document.build(story)

    return str(output_path)