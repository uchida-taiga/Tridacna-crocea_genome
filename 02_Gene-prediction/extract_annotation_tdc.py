import re
import sys

list_file = sys.argv[1]
input_gtf = sys.argv[2]
output_gtf = sys.argv[3]

selected_transcripts = set()
selected_genes = set()

# The first two dot-separated fields of a StringTie transcript ID form its gene ID.
with open(list_file, "r") as in_file:
    for line in in_file:
        transcript_id = line.strip()
        if not transcript_id:
            continue
        selected_transcripts.add(transcript_id)
        prefix, gene_number = transcript_id.split('.')[:2]
        selected_genes.add(f"{prefix}.{gene_number}")

written_genes = set()

with open(input_gtf, "r") as in_file, open(output_gtf, "w") as out_file:
    for line in in_file:
        if not line.strip() or line.startswith("#"):
            continue

        fields = line.strip().split('\t')
        attributes = fields[8].split(';')
        gene_id = re.search(r'gene_id "([A-Za-z0-9.]+)"', attributes[0]).group(1)

        if gene_id not in selected_genes:
            continue

        # Write each selected gene row once and keep features of selected transcripts.
        if fields[2] == 'gene':
            if gene_id not in written_genes:
                out_file.write(line)
                written_genes.add(gene_id)
        else:
            transcript_id = re.search(r'transcript_id "([A-Za-z0-9.]+)"', attributes[1]).group(1)
            if transcript_id in selected_transcripts:
                out_file.write(line)
