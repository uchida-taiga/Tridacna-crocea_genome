import sys

input_file = sys.argv[1]
output_file = sys.argv[2]

with open(input_file, "r") as in_file, open(output_file, "w") as out_file:
    for line in in_file:
        if not line.strip() or line.startswith("#"):
            continue

        fields = line.strip().split('\t')
        attributes = fields[8].split(';')

        # Remove the caret-delimited suffix from the TransDecoder gene ID.
        gene_attribute = attributes[0].split('^')[0] + '";'

        if fields[2] == 'gene':
            fields[8] = gene_attribute
        else:
            # Keep the transcript_id attribute as well.
            fields[8] = gene_attribute + attributes[1] + ';'

        out_file.write('\t'.join(fields) + '\n')
