from sequence import DNASequence

dna = DNASequence("ATGCGTACTA")

print("Sequence:", dna.sequence)
print("Length:", dna.length(), "bp")
print("GC%:", round(dna.gc_content(), 2))
print("AT%:", round(dna.at_content(), 2))
print("Molecular Weight:", round(dna.molecular_weight(), 2), "Da")
print("Analysis completed successfully")
print("All sequence statistics calculated")