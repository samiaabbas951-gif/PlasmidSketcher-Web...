"""
Member 3 - GC Content Sliding Window Analysis

This file calculates:

1. Overall GC percentage.
2. GC percentage in different windows.
3. Whether a window is:
   - GC-rich
   - AT-rich
   - Balanced
"""


# ============================================================
# 1. CLEAN DNA
# ============================================================

def clean_sequence(sequence):

    return "".join(sequence.split()).upper()


# ============================================================
# 2. VALIDATE DNA
# ============================================================

def validate_sequence(sequence):

    sequence = clean_sequence(sequence)

    if not sequence:

        raise ValueError(
            "DNA sequence is empty."
        )

    allowed = set("ATGCN")

    invalid_characters = sorted(
        set(sequence) - allowed
    )

    if invalid_characters:

        raise ValueError(
            "Invalid DNA character(s): "
            + ", ".join(invalid_characters)
        )


# ============================================================
# 3. CALCULATE GC %
# ============================================================

def gc_percentage(sequence):
    """
    Formula:

    GC% =
    (G + C) / total DNA length
    × 100
    """

    sequence = clean_sequence(sequence)

    validate_sequence(sequence)

    number_of_G = sequence.count("G")

    number_of_C = sequence.count("C")

    total_GC = (
        number_of_G
        + number_of_C
    )

    percentage = (
        total_GC
        / len(sequence)
    ) * 100

    return percentage


# ============================================================
# 4. CLASSIFY GC CONTENT
# ============================================================

def classify_gc(gc_percent):

    if gc_percent > 60:

        return "GC-rich"

    elif gc_percent < 40:

        return "AT-rich"

    else:

        return "Balanced"


# ============================================================
# 5. SLIDING WINDOW
# ============================================================

def sliding_window_gc(
    sequence,
    window_size=50,
    step=1
):
    """
    Move a window across DNA.

    Example:

    window_size = 50

    First:
    bases 1-50

    Then:
    bases 2-51

    Then:
    bases 3-52

    etc.
    """

    sequence = clean_sequence(sequence)

    validate_sequence(sequence)

    if window_size <= 0:

        raise ValueError(
            "window_size must be greater than 0."
        )

    if step <= 0:

        raise ValueError(
            "step must be greater than 0."
        )

    if window_size > len(sequence):

        raise ValueError(
            "window_size cannot be larger "
            "than the DNA sequence."
        )

    results = []

    # Start at Python position 0.
    for start_index in range(
        0,
        len(sequence)
        - window_size
        + 1,
        step
    ):

        end_index = (
            start_index
            + window_size
        )

        window = sequence[
            start_index:end_index
        ]

        gc = gc_percentage(window)

        result = {

            # Convert Python 0-based
            # position into biological
            # 1-based position.
            "start":
                start_index + 1,

            "end":
                end_index,

            "gc_percent":
                round(gc, 2),

            "classification":
                classify_gc(gc)
        }

        results.append(result)

    return results


# ============================================================
# 6. PRINT RESULTS
# ============================================================

def print_gc_results(results):

    print()
    print("=" * 65)
    print("GC SLIDING-WINDOW ANALYSIS")
    print("=" * 65)

    print(
        f"{'Start':<10}"
        f"{'End':<10}"
        f"{'GC %':<10}"
        f"Classification"
    )

    print("-" * 65)

    for result in results:

        print(
            f"{result['start']:<10}"
            f"{result['end']:<10}"
            f"{result['gc_percent']:<10}"
            f"{result['classification']}"
        )