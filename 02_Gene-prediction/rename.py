import sys

scaffold_list = sys.argv[1]
input_gtf = sys.argv[2]
output_gtf = sys.argv[3]

# The scaffold list contains one sequence ID prefix per line.
# Each gene's features must be grouped together and start with a gene row.
# The input contains one transcript model per gene.

with open(scaffold_list, "r") as in_file:
    scaffolds = [line.strip() for line in in_file if line.strip()]

with open(output_gtf, "w") as out_file:
    for scaffold in scaffolds:
        gene_number = 0

        with open(input_gtf, "r") as in_file:
            for line in in_file:
                if not line.strip() or line.startswith("#"):
                    continue

                fields = line.rstrip("\n").split("\t")
                if fields[0].split(".")[0] != scaffold:
                    continue

                # Restart gene numbering at 1 for each scaffold.
                if fields[2] == "gene":
                    gene_number += 1
                    gene_id = f"{scaffold}.g{gene_number:04d}"
                    fields[8] = f'gene_id "{gene_id}";'
                else:
                    if gene_number == 0:
                        sys.exit(f"{input_gtf}: expected a gene row before other features on {scaffold}")
                    fields[8] = f'gene_id "{gene_id}"; transcript_id "{gene_id}.t1";'

                out_file.write("\t".join(fields) + "\n")
