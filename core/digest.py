"""
Member 3 - Virtual Restriction Digest

This module calculates the sizes of DNA fragments
created when a circular plasmid is cut.

Example:

Plasmid = 3000 bp

Cuts:
500
1500

Fragments:

500 -> 1500 = 1000 bp

1500 -> around the circle -> 500 = 2000 bp
"""


# ============================================================
# 1. CALCULATE CIRCULAR FRAGMENTS
# ============================================================

def calculate_circular_fragments(
    sequence_length,
    cut_positions
):
    """
    Calculate fragment sizes for circular DNA.
    """

    if sequence_length <= 0:

        raise ValueError(
            "Sequence length must be greater than 0."
        )

    # No cuts means the entire plasmid
    # remains one piece.
    if not cut_positions:

        return [sequence_length]

    # Remove duplicate positions.
    cuts = sorted(
        set(cut_positions)
    )

    # Make sure every cut is inside DNA.
    for position in cuts:

        if (
            position < 1
            or position > sequence_length
        ):

            raise ValueError(
                f"Cut position {position} "
                "is outside the DNA sequence."
            )

    fragments = []

    # Calculate normal fragments.
    for i in range(
        len(cuts) - 1
    ):

        fragment_size = (
            cuts[i + 1]
            - cuts[i]
        )

        fragments.append(
            fragment_size
        )

    # Last fragment wraps around
    # the circular plasmid.
    last_fragment = (
        sequence_length
        - cuts[-1]
        + cuts[0]
    )

    fragments.append(
        last_fragment
    )

    return fragments


# ============================================================
# 2. CREATE A DIGEST TABLE
# ============================================================

def create_digest_table(
    sequence_length,
    cut_positions
):
    """
    Create detailed information
    about every fragment.
    """

    fragments = calculate_circular_fragments(
        sequence_length,
        cut_positions
    )

    # No restriction sites.
    if not cut_positions:

        return [
            {
                "fragment": 1,
                "start_cut": None,
                "end_cut": None,
                "size_bp": sequence_length
            }
        ]

    cuts = sorted(
        set(cut_positions)
    )

    table = []

    for i, fragment_size in enumerate(
        fragments
    ):

        start_cut = cuts[i]

        # The last fragment connects
        # back to the first cut.
        end_cut = cuts[
            (i + 1) % len(cuts)
        ]

        table.append(
            {
                "fragment": i + 1,
                "start_cut": start_cut,
                "end_cut": end_cut,
                "size_bp": fragment_size
            }
        )

    return table


# ============================================================
# 3. DIGEST USING RESTRICTION RESULTS
# ============================================================

def digest_with_enzymes(
    sequence,
    restriction_results
):
    """
    Take the results from restriction.py
    and turn them into a virtual digest.
    """

    sequence = "".join(
        sequence.split()
    )

    sequence_length = len(sequence)

    all_cut_positions = []

    for result in restriction_results:

        all_cut_positions.extend(
            result["positions"]
        )

    # If two enzymes cut at exactly
    # the same position, it is still
    # one physical cut.
    all_cut_positions = sorted(
        set(all_cut_positions)
    )

    digest_table = create_digest_table(
        sequence_length,
        all_cut_positions
    )

    return {

        "sequence_length":
            sequence_length,

        "cut_positions":
            all_cut_positions,

        "number_of_cuts":
            len(all_cut_positions),

        "fragments":
            digest_table
    }


# ============================================================
# 4. PRINT DIGEST
# ============================================================

def print_digest(digest_result):

    print()
    print("=" * 65)
    print("VIRTUAL DIGEST")
    print("=" * 65)

    print(
        "Sequence length:",
        digest_result[
            "sequence_length"
        ],
        "bp"
    )

    print(
        "Cut positions:",
        digest_result[
            "cut_positions"
        ]
        or "None"
    )

    print(
        "Number of cuts:",
        digest_result[
            "number_of_cuts"
        ]
    )

    print()
    print("Fragments:")

    for fragment in digest_result[
        "fragments"
    ]:

        print(
            f"Fragment "
            f"{fragment['fragment']}: "
            f"{fragment['size_bp']} bp"
        )