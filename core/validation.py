def validate_dna(sequence):
    sequence = sequence.upper()
    sequence = sequence.replace(" ", "")
    sequence = sequence.replace("\n", "")

    allowed_bases = set("ATGCN")

    for base in sequence:
        if base not in allowed_bases:
            return False, base

    return True, None


dna = "ATGCGTACTA"
is_valid, invalid_base = validate_dna(dna)

if is_valid:
    print("Valid DNA sequence")
    print("Length:", len(dna), "bp")

    gc_count = dna.count("G") + dna.count("C")
    gc_percent = (gc_count / len(dna)) * 100
    print("GC%:", round(gc_percent, 2))

    at_count = dna.count("A") + dna.count("T")
    at_percent = (at_count / len(dna)) * 100
    print("AT%:", round(at_percent, 2))

else:
    print("Invalid DNA sequence")
    print("Invalid character:", invalid_base)