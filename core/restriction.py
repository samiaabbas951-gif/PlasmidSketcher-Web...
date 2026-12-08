"""
Member 3 - Restriction Enzyme Analysis

This file:
1. Stores 20 restriction enzymes.
2. Finds their recognition sites in DNA.
3. Reports the positions of those sites.
4. Counts how many times each enzyme cuts.
5. Classifies enzymes as:
   - No cutter
   - Single cutter
   - Double cutter
   - Multiple cutter
"""

# ============================================================
# 1. OUR 20 RESTRICTION ENZYMES
# ============================================================

ENZYMES = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "NotI": "GCGGCCGC",
    "PstI": "CTGCAG",
    "XhoI": "CTCGAG",
    "SalI": "GTCGAC",
    "SmaI": "CCCGGG",
    "KpnI": "GGTACC",
    "SacI": "GAGCTC",
    "XbaI": "TCTAGA",
    "SpeI": "ACTAGT",
    "NdeI": "CATATG",
    "NcoI": "CCATGG",
    "BglII": "AGATCT",
    "ClaI": "ATCGAT",
    "EcoRV": "GATATC",
    "HaeIII": "GGCC",
    "MspI": "CCGG",
    "AluI": "AGCT",
}

# Cleavage offsets measured from the first base of each recognition site.
CUT_OFFSETS = {
    "EcoRI": 1, "BamHI": 1, "HindIII": 1, "NotI": 2,
    "PstI": 5, "XhoI": 1, "SalI": 1, "SmaI": 3,
    "KpnI": 5, "SacI": 5, "XbaI": 1, "SpeI": 1,
    "NdeI": 2, "NcoI": 1, "BglII": 1, "ClaI": 2,
    "EcoRV": 3, "HaeIII": 2, "MspI": 1, "AluI": 2,
}


# ============================================================
# 2. CLEAN THE DNA SEQUENCE
# ============================================================

def clean_sequence(sequence):
    """
    Remove spaces/new lines and convert DNA to uppercase.

    Example:

    "atgc
     gtaa"

    becomes:

    "ATGCGTAA"
    """

    return "".join(sequence.split()).upper()


# ============================================================
# 3. VALIDATE DNA
# ============================================================

def validate_sequence(sequence):
    """
    Check that DNA contains only:

    A
    T
    G
    C
    N

    N means unknown nucleotide.
    """

    sequence = clean_sequence(sequence)

    if not sequence:
        raise ValueError("DNA sequence is empty.")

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
# 4. FIND RESTRICTION SITES
# ============================================================

def find_sites(sequence, recognition_site):
    """
    Find every occurrence of a restriction enzyme's
    recognition sequence.

    Positions are returned as biological 1-based positions.

    Example:

    DNA:
    ATGCGAATTC

    GAATTC starts at position 5.

    Result:
    [5]
    """

    sequence = clean_sequence(sequence)
    recognition_site = clean_sequence(recognition_site)

    validate_sequence(sequence)

    if not recognition_site:
        raise ValueError(
            "Recognition site cannot be empty."
        )

    positions = []

    site_length = len(recognition_site)

    # Move through the DNA one position at a time.
    for i in range(
        len(sequence) - site_length + 1
    ):

        section = sequence[
            i:i + site_length
        ]

        if section == recognition_site:

            # Python starts counting from 0.
            # Biology normally reports positions from 1.
            position = i + 1

            positions.append(position)

    return positions


# ============================================================
# 5. CLASSIFY THE ENZYME
# ============================================================

def classify_cutter(number_of_cuts):
    """
    Decide what kind of cutter an enzyme is.
    """

    if number_of_cuts == 0:
        return "No cutter"

    elif number_of_cuts == 1:
        return "Single cutter"

    elif number_of_cuts == 2:
        return "Double cutter"

    else:
        return "Multiple cutter"


# ============================================================
# 6. ANALYZE ONE ENZYME
# ============================================================

def analyze_enzyme(sequence, enzyme_name):
    """
    Analyze one restriction enzyme.

    Example result:

    {
        "enzyme": "EcoRI",
        "recognition_site": "GAATTC",
        "positions": [5, 20],
        "cuts": 2,
        "type": "Double cutter"
    }
    """

    sequence = clean_sequence(sequence)

    validate_sequence(sequence)

    if enzyme_name not in ENZYMES:
        raise ValueError(
            f"Unknown enzyme: {enzyme_name}"
        )

    recognition_site = ENZYMES[enzyme_name]

    positions = find_sites(
        sequence,
        recognition_site
    )

    number_of_cuts = len(positions)
    cut_offset = CUT_OFFSETS[enzyme_name]
    sequence_length = len(sequence)
    cut_positions = sorted({
        ((position + cut_offset - 2) % sequence_length) + 1
        for position in positions
    })

    return {
        "enzyme": enzyme_name,
        "recognition_site": recognition_site,
        "positions": positions,
        "cut_offset": cut_offset,
        "cut_positions": cut_positions,
        "cuts": number_of_cuts,
        "type": classify_cutter(number_of_cuts)
    }


# ============================================================
# 7. ANALYZE ALL ENZYMES
# ============================================================

def analyze_restriction(
    sequence,
    selected_enzymes=None
):
    """
    Analyze all 20 enzymes.

    OR

    Analyze only selected enzymes.

    Example:

    analyze_restriction(
        sequence,
        ["EcoRI", "BamHI"]
    )
    """

    sequence = clean_sequence(sequence)

    validate_sequence(sequence)

    # If no enzymes were selected,
    # analyze all 20.
    if selected_enzymes is None:

        selected_enzymes = list(
            ENZYMES.keys()
        )

    results = []

    for enzyme_name in selected_enzymes:

        result = analyze_enzyme(
            sequence,
            enzyme_name
        )

        results.append(result)

    return results


# ============================================================
# 8. PRINT A NICE TABLE
# ============================================================

def print_restriction_table(results):
    """
    Print restriction results in the terminal.
    """

    print()
    print("=" * 80)
    print("RESTRICTION ENZYME ANALYSIS")
    print("=" * 80)

    print(
        f"{'Enzyme':<12}"
        f"{'Site':<12}"
        f"{'Positions':<25}"
        f"{'Cuts':<8}"
        f"Type"
    )

    print("-" * 80)

    for result in results:

        if result["positions"]:

            positions = ", ".join(
                str(position)
                for position in result["positions"]
            )

        else:

            positions = "None"

        print(
            f"{result['enzyme']:<12}"
            f"{result['recognition_site']:<12}"
            f"{positions:<25}"
            f"{result['cuts']:<8}"
            f"{result['type']}"
        )