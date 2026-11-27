import sys

input_file = sys.argv[1]
output_file = sys.argv[2]

with open(input_file, "r") as in_file, open(output_file, "w") as out_file:
    for line in in_file:
        if not line.strip() or line.startswith("#"):
            continue

        fields = line.strip().split('\t')
        attributes = fields[8].split('; ')

        # AUGUSTUS gene and transcript rows contain a bare ID.
        if fields[2] == 'gene':
            fields[8] = 'gene_id "' + attributes[0] + '";'
        elif fields[2] == 'transcript':
            transcript_id = attributes[0]
            gene_id = transcript_id.split('.')[0]
            fields[8] = f'gene_id "{gene_id}"; transcript_id "{transcript_id}";'
        else:
            # Put gene_id before transcript_id in the other feature rows.
            fields[8] = attributes[1].rstrip(';') + '; ' + attributes[0] + ';'

        out_file.write('\t'.join(fields) + '\n')
