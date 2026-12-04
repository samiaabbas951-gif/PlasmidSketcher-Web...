import tkinter as tk
from tkinter import filedialog
import os
import sys

# Make sure the core folder is available when the project is run from any location.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from sequence import DNASequence
from features import Feature, FeatureManager

# Member 3 analysis modules
from restriction import analyze_restriction
from gc_analysis import gc_percentage, sliding_window_gc
from digest import digest_with_enzymes
from orf import find_orfs


# =========================
# MAIN WINDOW
# =========================

window = tk.Tk()
window.title("PlasmidSketcher")
window.geometry("800x700")


# =========================
# TITLE
# =========================

title = tk.Label(
    window,
    text="PlasmidSketcher",
    font=("Arial", 24)
)
title.pack(pady=15)


message = tk.Label(
    window,
    text="Offline Plasmid Sequence Annotation Tool",
    font=("Arial", 14)
)
message.pack(pady=5)


# =========================
# DNA SEQUENCE
# =========================

sequence_label = tk.Label(
    window,
    text="Enter DNA Sequence:"
)
sequence_label.pack(pady=3)


sequence_box = tk.Text(
    window,
    height=1,
    width=70
)
sequence_box.pack(pady=3)


# =========================
# FEATURE MANAGER
# =========================

manager = FeatureManager(20000)


# =========================
# ANALYZE SEQUENCE
# =========================

def analyze_sequence():

    sequence = sequence_box.get("1.0", tk.END).strip()

    if not sequence:
        result_label.config(
            text="Please enter a DNA sequence."
        )
        return

    sequence = sequence.upper()
    sequence = sequence.replace(" ", "")
    sequence = "".join(
        char for char in sequence
        if not char.isdigit()
    )

    if len(sequence) > 20000:
        result_label.config(
            text="Sequence cannot exceed 20,000 bp."
        )
        return

    valid_bases = set("ATGCN")

    for base in sequence:
        if base not in valid_bases:
            result_label.config(
                text="Invalid DNA sequence."
            )
            return

    dna = DNASequence(sequence)

    result_label.config(
        text=f"Length: {dna.length()} bp\n"
             f"GC%: {dna.gc_content():.2f}\n"
             f"AT%: {dna.at_content():.2f}\n"
             f"Molecular Weight: {dna.molecular_weight():.2f} Da"
    )


analyze_button = tk.Button(
    window,
    text="Analyze Sequence",
    command=analyze_sequence
)

analyze_button.pack(pady=5)


# =========================
# UPLOAD FASTA
# =========================

def upload_fasta():

    filename = filedialog.askopenfilename(
        title="Select FASTA File",
        filetypes=[
            ("FASTA files", "*.fasta *.fa"),
            ("Text files", "*.txt"),
            ("All files", "*.*")
        ]
    )

    if filename:

        with open(filename, "r") as file:
            lines = file.readlines()

        sequence = ""

        for line in lines:

            line = line.strip()

            if not line.startswith(">"):
                sequence += line

        sequence = sequence.upper()
        sequence = sequence.replace(" ", "")
        sequence = "".join(
            char for char in sequence
            if not char.isdigit()
        )

        if len(sequence) > 20000:
            result_label.config(
                text="Sequence cannot exceed 20,000 bp."
            )
            return

        sequence_box.delete("1.0", tk.END)
        sequence_box.insert("1.0", sequence)

        result_label.config(
            text="FASTA file uploaded successfully."
        )


upload_button = tk.Button(
    window,
    text="Upload FASTA File",
    command=upload_fasta
)

upload_button.pack(pady=5)


# =========================
# FEATURE NAME
# =========================

feature_label = tk.Label(
    window,
    text="Feature Name:"
)
feature_label.pack(pady=2)


feature_name_box = tk.Entry(
    window,
    width=40
)
feature_name_box.pack(pady=2)


# =========================
# START POSITION
# =========================

start_label = tk.Label(
    window,
    text="Start Position:"
)
start_label.pack(pady=2)


start_box = tk.Entry(
    window,
    width=20
)
start_box.pack(pady=2)


# =========================
# END POSITION
# =========================

end_label = tk.Label(
    window,
    text="End Position:"
)
end_label.pack(pady=2)


end_box = tk.Entry(
    window,
    width=20
)
end_box.pack(pady=2)


# =========================
# FEATURE TYPE
# =========================

type_label = tk.Label(
    window,
    text="Feature Type:"
)
type_label.pack(pady=2)


feature_type = tk.StringVar()
feature_type.set("Gene")


type_menu = tk.OptionMenu(
    window,
    feature_type,
    "Gene",
    "Promoter",
    "Origin",
    "Marker"
)

type_menu.pack(pady=2)


# =========================
# COLOR
# =========================

color_label = tk.Label(
    window,
    text="Feature Color:"
)
color_label.pack(pady=2)


color_box = tk.Entry(
    window,
    width=20
)

color_box.insert(0, "blue")
color_box.pack(pady=2)


# =========================
# STRAND
# =========================

strand_label = tk.Label(
    window,
    text="Strand:"
)
strand_label.pack(pady=2)


strand = tk.StringVar()
strand.set("forward")


strand_menu = tk.OptionMenu(
    window,
    strand,
    "forward",
    "reverse"
)

strand_menu.pack(pady=2)


# =========================
# ADD FEATURE
# =========================

def add_feature():

    name = feature_name_box.get().strip()

    if not name:
        result_label.config(
            text="Please enter a feature name."
        )
        return

    try:
        start = int(start_box.get())
        end = int(end_box.get())

    except ValueError:
        result_label.config(
            text="Start and End positions must be numbers."
        )
        return

    feature_type_value = feature_type.get()
    color = color_box.get().strip()
    strand_value = strand.get()

    feature = Feature(
        name,
        start,
        end,
        feature_type_value,
        color,
        strand_value
    )

    if manager.add_feature(feature):

        result_label.config(
            text="Feature added: " + name
        )

    else:

        result_label.config(
            text="Feature was not added."
        )


# =========================
# EDIT FEATURE
# =========================

def edit_feature():

    name = feature_name_box.get().strip()

    if not name:
        result_label.config(
            text="Please enter a feature name."
        )
        return

    try:
        new_start = int(start_box.get())
        new_end = int(end_box.get())

    except ValueError:
        result_label.config(
            text="Start and End positions must be numbers."
        )
        return

    if manager.edit_feature(
        name,
        new_start,
        new_end
    ):

        result_label.config(
            text="Feature updated: " + name
        )

    else:

        result_label.config(
            text="Feature not found: " + name
        )


# =========================
# DELETE FEATURE
# =========================

def delete_feature():

    name = feature_name_box.get().strip()

    if not name:
        result_label.config(
            text="Please enter a feature name."
        )
        return

    if manager.delete_feature(name):

        result_label.config(
            text="Feature deleted: " + name
        )

    else:

        result_label.config(
            text="Feature not found: " + name
        )


# =========================
# SEARCH FEATURE
# =========================

def search_feature():

    keyword = feature_name_box.get().strip()

    if not keyword:
        result_label.config(
            text="Please enter a feature name."
        )
        return

    results = manager.search_features(keyword)

    if results:

        text = ""

        for feature in results:

            text += (
                f"{feature.name} | "
                f"{feature.feature_type} | "
                f"{feature.start}-{feature.end} | "
                f"{feature.color} | "
                f"{feature.strand}\n"
            )

        result_label.config(
            text=text
        )

    else:

        result_label.config(
            text="No matching feature found."
        )


# =========================
# SORT FEATURES
# =========================

def sort_features():

    sorted_features = manager.sort_features()

    if sorted_features:

        text = ""

        for feature in sorted_features:

            text += (
                f"{feature.name} | "
                f"{feature.start}-{feature.end}\n"
            )

        result_label.config(
            text=text
        )

    else:

        result_label.config(
            text="No features added."
        )


# =========================
# SHOW FEATURES
# =========================

def show_features():

    features_text = ""

    for feature in manager.features:

        features_text += (
            f"{feature.name} | "
            f"{feature.feature_type} | "
            f"{feature.start}-{feature.end} | "
            f"{feature.color} | "
            f"{feature.strand}\n"
        )

    if features_text:

        result_label.config(
            text=features_text
        )

    else:

        result_label.config(
            text="No features added."
        )


# =========================
# BUTTON FRAME
# =========================

button_frame = tk.Frame(window)
button_frame.pack(pady=5)


add_feature_button = tk.Button(
    button_frame,
    text="Add Feature",
    command=add_feature
)

add_feature_button.pack(
    side="left",
    padx=3
)


show_button = tk.Button(
    button_frame,
    text="Show Features",
    command=show_features
)

show_button.pack(
    side="left",
    padx=3
)


edit_button = tk.Button(
    button_frame,
    text="Edit Feature",
    command=edit_feature
)

edit_button.pack(
    side="left",
    padx=3
)


delete_button = tk.Button(
    button_frame,
    text="Delete Feature",
    command=delete_feature
)

delete_button.pack(
    side="left",
    padx=3
)


search_button = tk.Button(
    button_frame,
    text="Search",
    command=search_feature
)

search_button.pack(
    side="left",
    padx=3
)


sort_button = tk.Button(
    button_frame,
    text="Sort",
    command=sort_features
)

sort_button.pack(
    side="left",
    padx=3
)




# =========================
# MEMBER 3 ANALYSIS TOOLS
# =========================

def get_current_sequence():
    """Read and validate the DNA sequence from the main input box."""
    sequence = sequence_box.get("1.0", tk.END).strip().upper()
    sequence = "".join(sequence.split())
    sequence = "".join(char for char in sequence if not char.isdigit())

    if not sequence:
        raise ValueError("Please enter a DNA sequence or upload a FASTA file first.")
    if len(sequence) > 20000:
        raise ValueError("Sequence cannot exceed 20,000 bp.")
    invalid = sorted(set(sequence) - set("ATGCN"))
    if invalid:
        raise ValueError("Invalid DNA character(s): " + ", ".join(invalid))
    return sequence


def show_analysis_window(title_text, output_text):
    """Display analysis results in a scrollable window."""
    result_window = tk.Toplevel(window)
    result_window.title(title_text)
    result_window.geometry("720x500")
    output_box = tk.Text(result_window, wrap="none", font=("Consolas", 10))
    output_box.pack(side="left", fill="both", expand=True)
    scrollbar = tk.Scrollbar(result_window, command=output_box.yview)
    scrollbar.pack(side="right", fill="y")
    output_box.configure(yscrollcommand=scrollbar.set)
    output_box.insert("1.0", output_text)
    output_box.configure(state="disabled")


def run_restriction_analysis():
    try:
        sequence = get_current_sequence()
        results = analyze_restriction(sequence)
        lines = [f"Restriction enzyme analysis | DNA length: {len(sequence)} bp", ""]
        lines.append(f"{'Enzyme':<12}{'Site':<12}{'Cuts':<8}{'Classification':<18}Positions")
        lines.append("-" * 78)
        for item in results:
            lines.append(f"{item['enzyme']:<12}{item['recognition_site']:<12}{item['cuts']:<8}{item['type']:<18}{item['positions'] or '-'}")
        show_analysis_window("Restriction Enzyme Analysis", "\n".join(lines))
    except ValueError as error:
        result_label.config(text=str(error))


def run_gc_analysis():
    try:
        sequence = get_current_sequence()
        overall = gc_percentage(sequence)
        window_size = min(50, len(sequence))
        step = max(1, window_size // 2)
        results = sliding_window_gc(sequence, window_size=window_size, step=step)
        lines = [f"GC content analysis | DNA length: {len(sequence)} bp", f"Overall GC content: {overall:.2f}%", f"Window size: {window_size} bp | Step: {step} bp", ""]
        lines.append(f"{'Start':<10}{'End':<10}{'GC %':<12}Classification")
        lines.append("-" * 48)
        for item in results:
            lines.append(f"{item['start']:<10}{item['end']:<10}{item['gc_percent']:<12}{item['classification']}")
        show_analysis_window("GC Content Analysis", "\n".join(lines))
    except ValueError as error:
        result_label.config(text=str(error))


def run_virtual_digest():
    try:
        sequence = get_current_sequence()
        restriction_results = analyze_restriction(sequence)
        digest_result = digest_with_enzymes(sequence, restriction_results)
        lines = ["Virtual circular plasmid digest", f"Sequence length: {digest_result['sequence_length']} bp", f"Unique cut positions: {digest_result['cut_positions'] or 'None'}", f"Number of unique cuts: {digest_result['number_of_cuts']}", "", f"{'Fragment':<12}{'Start cut':<14}{'End cut':<12}{'Size (bp)'}", "-" * 48]
        for item in digest_result['fragments']:
            lines.append(f"{item['fragment']:<12}{str(item['start_cut'] or '-'):<14}{str(item['end_cut'] or '-'):<12}{item['size_bp']}")
        show_analysis_window("Virtual Digest", "\n".join(lines))
    except ValueError as error:
        result_label.config(text=str(error))


def run_orf_analysis():
    try:
        sequence = get_current_sequence()
        results = find_orfs(sequence)
        lines = [f"Open Reading Frame (ORF) analysis | DNA length: {len(sequence)} bp", f"ORFs found: {len(results)}", ""]
        if not results:
            lines.append("No ORFs found.")
        else:
            lines.append(f"{'#':<5}{'Strand':<9}{'Frame':<9}{'Start':<10}{'End':<10}{'Length':<10}{'Stop codon'}")
            lines.append("-" * 68)
            for number, item in enumerate(results, start=1):
                lines.append(f"{number:<5}{item['strand']:<9}{item['frame']:<9}{item['start']:<10}{item['end']:<10}{item['length_bp']:<10}{item['stop_codon']}")
        show_analysis_window("ORF Analysis", "\n".join(lines))
    except ValueError as error:
        result_label.config(text=str(error))


analysis_frame = tk.Frame(window)
analysis_frame.pack(pady=5)

tk.Label(window, text="Member 3 Analysis Tools", font=("Arial", 12, "bold")).pack(pady=(8, 2))

for button_text, callback in [
    ("Restriction Analysis", run_restriction_analysis),
    ("GC Content", run_gc_analysis),
    ("Virtual Digest", run_virtual_digest),
    ("ORF Analysis", run_orf_analysis),
]:
    tk.Button(analysis_frame, text=button_text, command=callback).pack(side="left", padx=3)


# =========================
# RESULT AREA
# =========================

result_label = tk.Label(
    window,
    text="",
    font=("Arial", 11),
    justify="left"
)

result_label.pack(pady=5)


# =========================
# START PROGRAM
# =========================

window.mainloop()