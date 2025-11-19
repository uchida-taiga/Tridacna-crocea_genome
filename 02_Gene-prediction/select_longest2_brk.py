### select_longest2_brk.py
# This script extract the longest transcript variant of each gene.
# This is designed for BRAKER2 (AUGUSTUS) output files.

import sys

# Assign file names to variables
input_file_1 = sys.argv[1]
input_file_2 = sys.argv[2]
output_file = sys.argv[3]

# Extract the longest variant
with open(output_file, "w") as out_file:

	with open(input_file_1, "r") as in_file1:
		longest_transcripts = set(line.strip() for line in in_file1)  # strip()を使って末尾の改行文字を消去

	with open(input_file_2, "r") as in_file2:
		for line in in_file2:
			data1 = line.strip().split('\t')
			data2 = data1[8].split(';')

			if data1[2] == 'gene':
				out_file.write(line)

			elif data1[2] == 'transcript':
				if data1[8] in longest_transcripts:
					out_file.write(line)

			else:
				if data2[0].replace('transcript_id "', '').rstrip('"') in longest_transcripts:
					out_file.write(line)
