class DNASequence:
    def __init__(self, sequence):
        self.sequence = sequence.upper()

    def length(self):
        return len(self.sequence)

    def gc_content(self):
        gc_count = self.sequence.count("G") + self.sequence.count("C")
        return (gc_count / len(self.sequence)) * 100

    def at_content(self):
        at_count = self.sequence.count("A") + self.sequence.count("T")
        return (at_count / len(self.sequence)) * 100

    def molecular_weight(self):
        weights = {"A": 313.2, "T": 304.2, "G": 329.2, "C": 289.2}
        return sum(weights.get(base, 0) for base in self.sequence)


dna = DNASequence("ATGCGTACTA")

print("Sequence:", dna.sequence)
print("Length:", dna.length(), "bp")
print("GC%:", round(dna.gc_content(), 2))
print("AT%:", round(dna.at_content(), 2))
print("Molecular Weight:", round(dna.molecular_weight(), 2), "Da") 