### select-longest1_brk.py
# This script extracts the longest transcript variant of each gene.
# This is designed for BRAKER2 (AUGUSTUS) output files.

# Assign the name of the input file to the variable
import sys
input_file = sys.argv[1]
output_file = sys.argv[2]

# Create a dictionary to store information about each gene
gene_info = {}

# Extract the longest transcript variant
with open(input_file, "r") as in_file:
	for line in in_file:
		transcript, length = line.strip().split('\t')
		length = int(length)
		
		gene = transcript.split('.')[0]
		if gene in gene_info:
			if length > gene_info[gene][1]:
				gene_info[gene] = (transcript, length)
		else:
			gene_info[gene] = (transcript, length)

# Create an output file
with open(output_file, "w") as out_file:
	for gene, (transcript, length) in gene_info.items():
		out_file.write(f"{transcript}\n")
