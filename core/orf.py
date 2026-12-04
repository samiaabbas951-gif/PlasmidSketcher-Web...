"""
Member 3 - Basic ORF Finder

ORF = Open Reading Frame

This basic version searches for:

START:
ATG

STOP:
TAA
TAG
TGA

It checks:
+1
+2
+3

and the reverse complement:
-1
-2
-3
"""


START_CODON = "ATG"

STOP_CODONS = {
    "TAA",
    "TAG",
    "TGA"
}


# ============================================================
# 1. COMPLEMENT DICTIONARY
# ============================================================

COMPLEMENT = {

    "A": "T",

    "T": "A",

    "G": "C",

    "C": "G",

    "N": "N"
}


# ============================================================
# 2. CLEAN DNA
# ============================================================

def clean_sequence(sequence):

    return "".join(
        sequence.split()
    ).upper()


# ============================================================
# 3. VALIDATE DNA
# ============================================================

def validate_sequence(sequence):

    sequence = clean_sequence(
        sequence
    )

    if not sequence:

        raise ValueError(
            "DNA sequence is empty."
        )

    invalid = sorted(
        set(sequence)
        - set("ATGCN")
    )

    if invalid:

        raise ValueError(
            "Invalid DNA character(s): "
            + ", ".join(invalid)
        )


# ============================================================
# 4. REVERSE COMPLEMENT
# ============================================================

def reverse_complement(sequence):
    """
    Example:

    ATGC

    complement:
    TACG

    reverse:
    GCAT
    """

    sequence = clean_sequence(
        sequence
    )

    validate_sequence(sequence)

    result = ""

    for base in reversed(sequence):

        result += COMPLEMENT[base]

    return result


# ============================================================
# 5. SEARCH ONE FRAME
# ============================================================

def find_orfs_in_frame(
    sequence,
    frame,
    strand
):

    results = []

    # Move in groups of 3.
    for i in range(
        frame,
        len(sequence) - 2,
        3
    ):

        codon = sequence[
            i:i + 3
        ]

        # We only care about
        # start codons first.
        if codon != START_CODON:

            continue

        # Once ATG is found,
        # search forward for a stop.
        for j in range(
            i + 3,
            len(sequence) - 2,
            3
        ):

            stop_codon = sequence[
                j:j + 3
            ]

            if stop_codon in STOP_CODONS:

                results.append(
                    {

                        "strand":
                            strand,

                        "frame":
                            frame + 1,

                        "start":
                            i + 1,

                        "end":
                            j + 3,

                        "length_bp":
                            j + 3 - i,

                        "start_codon":
                            START_CODON,

                        "stop_codon":
                            stop_codon
                    }
                )

                # Stop looking for another
                # stop for this start codon.
                break

    return results


# ============================================================
# 6. SEARCH ALL SIX FRAMES
# ============================================================

def find_orfs(sequence):

    sequence = clean_sequence(
        sequence
    )

    validate_sequence(sequence)

    results = []

    # ------------------------------
    # Forward strand
    # ------------------------------

    for frame in range(3):

        results.extend(
            find_orfs_in_frame(
                sequence,
                frame,
                "+"
            )
        )

    # ------------------------------
    # Reverse strand
    # ------------------------------

    reverse = reverse_complement(
        sequence
    )

    for frame in range(3):

        results.extend(
            find_orfs_in_frame(
                reverse,
                frame,
                "-"
            )
        )

    return results


# ============================================================
# 7. PRINT ORFS
# ============================================================

def print_orfs(orfs):

    print()
    print("=" * 70)
    print("ORF ANALYSIS")
    print("=" * 70)

    if not orfs:

        print("No ORFs found.")

        return

    for number, orf in enumerate(
        orfs,
        start=1
    ):

        print(
            f"ORF {number}: "
            f"strand={orf['strand']}, "
            f"frame={orf['frame']}, "
            f"start={orf['start']}, "
            f"end={orf['end']}, "
            f"length={orf['length_bp']} bp, "
            f"stop={orf['stop_codon']}"
        )