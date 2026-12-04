def read_fasta(filename):
    with open(filename, "r") as file:
        lines = file.readlines()

    sequence = ""

    for line in lines:
        line = line.strip()

        if not line.startswith(">"):
            sequence += line

    sequence = sequence.upper()
    sequence = sequence.replace(" ", "")
    sequence = "".join(char for char in sequence if not char.isdigit())
    return sequence


# Test
sequence = read_fasta("test.fasta")

print("FASTA sequence:", sequence)
print("Length:", len(sequence), "bp")
valid_bases = set("ATGCN")

invalid_characters = []

for base in sequence:
    if base not in valid_bases:
        invalid_characters.append(base)

if invalid_characters:
    print("Invalid characters:", set(invalid_characters))
else:
    print("FASTA sequence is valid")