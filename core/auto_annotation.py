"""Automatic sequence-based annotation for PlasmidSketcher.

Detects computational candidates from the supplied DNA sequence:
- ORFs on forward and reverse strands (candidate coding regions)
- Exact recognition sites for the bundled restriction enzymes
- GC-rich windows (composition regions, not confirmed promoters)

This module does not claim to identify a named protein such as GFP or AmpR
unless its sequence is matched against a trusted reference database.
"""
from core.orf import find_orfs
from core.restriction import analyze_restriction
from core.gc_analysis import sliding_window_gc


FEATURE_COLORS = {
    "Predicted coding region": "#2563EB",
    "Restriction site": "#DC2626",
    "GC-rich region": "#16A34A",
}


def _reverse_coordinates(start, end, sequence_length):
    """Convert reverse-complement 1-based coordinates to original DNA coordinates."""
    return sequence_length - end + 1, sequence_length - start + 1


def detect_features(sequence, window_size=50, step=10):
    """Return automatically detected candidate annotations in original sequence coordinates."""
    sequence = "".join(sequence.split()).upper()
    length = len(sequence)
    if not sequence:
        raise ValueError("DNA sequence is empty.")
    invalid = sorted(set(sequence) - set("ATGC"))
    if invalid:
        raise ValueError("Invalid DNA character(s): " + ", ".join(invalid))

    detected = []
    # ORF finder scans all six frames. Reverse-strand coordinates are converted
    # back to the original sequence coordinate system for plotting and reporting.
    for index, orf in enumerate(find_orfs(sequence), 1):
        start, end = int(orf["start"]), int(orf["end"])
        if orf["strand"] == "-":
            start, end = _reverse_coordinates(start, end, length)
        detected.append({
            "name": f"Predicted ORF {index}",
            "start": start,
            "end": end,
            "feature_type": "Predicted coding region",
            "color": FEATURE_COLORS["Predicted coding region"],
            "strand": "reverse" if orf["strand"] == "-" else "forward",
            "description": (
                f"Computational ORF candidate; frame {orf['frame']}; "
                f"start codon {orf['start_codon']}; stop codon {orf['stop_codon']}. "
                "This is a predicted coding region, not a confirmed protein identity."
            ),
            "evidence": "Six-frame ORF prediction"
        })

    # Exact restriction recognition sites from the bundled enzyme catalogue.
    for result in analyze_restriction(sequence):
        site_length = len(result["recognition_site"])
        for site_number, start in enumerate(result["positions"], 1):
            end = start + site_length - 1
            detected.append({
                "name": f"{result['enzyme']} site {site_number}",
                "start": start,
                "end": end,
                "feature_type": "Restriction site",
                "color": FEATURE_COLORS["Restriction site"],
                "strand": "forward",
                "description": (
                    f"Exact {result['enzyme']} recognition sequence "
                    f"{result['recognition_site']}; predicted cleavage boundary "
                    f"{result['cut_positions'][site_number-1]} bp when available. "
                    "Cleavage is computationally predicted."
                ),
                "evidence": "Exact restriction-site match"
            })

    # GC-rich windows are compositional signals only; do not label them promoters.
    effective_window = min(max(1, int(window_size)), length)
    effective_step = max(1, int(step))
    for window in sliding_window_gc(sequence, effective_window, effective_step):
        if window["gc_percent"] > 60:
            detected.append({
                "name": f"GC-rich region {window['start']}-{window['end']}",
                "start": window["start"],
                "end": window["end"],
                "feature_type": "GC-rich region",
                "color": FEATURE_COLORS["GC-rich region"],
                "strand": "unknown",
                "description": (
                    f"GC content {window['gc_percent']}% in a {effective_window} bp window. "
                    "GC-rich composition alone does not confirm a promoter or gene."
                ),
                "evidence": "Sliding-window GC analysis"
            })

    # Stable ordering makes repeated runs predictable. Preserve overlapping
    # annotations because different biological signals can occupy the same bases.
    detected.sort(key=lambda item: (item["start"], item["end"], item["feature_type"], item["name"]))
    return detected
