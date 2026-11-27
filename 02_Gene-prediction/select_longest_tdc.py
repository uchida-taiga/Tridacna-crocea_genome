import sys

input_file = sys.argv[1]
output_file = sys.argv[2]

# Store the longest CDS and its transcript ID for each gene.
gene_info = {}

# Read the transcript IDs and CDS lengths from the tab-separated input.
with open(input_file, "r") as in_file:
    for line in in_file:
        transcript, length = line.strip().split('\t')
        length = int(length)

        # The second dot-separated field identifies the gene.
        gene = transcript.split('.')[1]

        # Keep the first transcript encountered if the lengths are equal.
        if gene in gene_info:
            if length > gene_info[gene][1]:
                gene_info[gene] = (transcript, length)
        else:
            gene_info[gene] = (transcript, length)

# Write the selected transcript IDs, one per line.
with open(output_file, "w") as out_file:
    for gene, (transcript, length) in gene_info.items():
        out_file.write(f"{transcript}\n")
