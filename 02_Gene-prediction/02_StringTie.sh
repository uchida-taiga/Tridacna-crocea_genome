#!/usr/bin/env bash

# Commands for StringTie-based gene prediction.
# Use the merged, coordinate-sorted BAM from 01_BRAKER2.sh.
# Extract sequences from the unmasked genome of the same assembly used
# for alignment to the hard-masked genome. Sequence IDs and coordinates must match.
cd /PATH/TO/gene_prediction

#############################################
### 1. Transcript assembly with StringTie ###
#############################################

stringtie -p 24 -m 500 -o merged_sort.stringtie.gtf merged_sort.bam

# Convert the transcript alignments to GFF3
perl /PATH/TO/TransDecoder/util/gtf_to_alignment_gff3.pl \
    merged_sort.stringtie.gtf > merged_sort.stringtie.gff3

# Extract transcript sequences
gffread merged_sort.stringtie.gtf -g /PATH/TO/gene_prediction/genome.fna -w merged_sort.stringtie.fa


###########################################
### 2. ORF prediction with TransDecoder ###
###########################################

mkdir -p merged_sort.stringtie.transdecoder
cd merged_sort.stringtie.transdecoder

# Identify long ORFs and predict coding regions
TransDecoder.LongOrfs -t ../merged_sort.stringtie.fa
TransDecoder.Predict -t ../merged_sort.stringtie.fa

# Map the predicted ORFs back to genome coordinates
perl /PATH/TO/TransDecoder/util/cdna_alignment_orf_to_genome_orf.pl \
    merged_sort.stringtie.fa.transdecoder.gff3 \
    ../merged_sort.stringtie.gff3 ../merged_sort.stringtie.fa \
    > merged_sort.stringtie.fa.transdecoder.genome.gff3

# Convert GFF3 to GTF and remove blank lines
perl /PATH/TO/TransDecoder/util/gff3_gene_to_gtf_format.pl \
    merged_sort.stringtie.fa.transdecoder.genome.gff3 /PATH/TO/gene_prediction/genome.fna \
    | awk 'NF' > merged_sort.stringtie.fa.transdecoder.genome.gtf


#############################################################
### 3. Selection of the longest CDS variant for each gene ###
#############################################################

# Extract CDS sequences
gffread merged_sort.stringtie.fa.transdecoder.genome.gtf \
    -g /PATH/TO/gene_prediction/genome.fna -x merged_sort.stringtie.fa.transdecoder.genome.fa

# Get the transcript ID and CDS length from the FASTA file
seqkit fx2tab -n -i -l merged_sort.stringtie.fa.transdecoder.genome.fa \
    | awk -F '\t' 'BEGIN {OFS="\t"} {print $1, $NF}' > transcript_length.txt

# Select the transcript with the longest CDS for each gene
python3 /PATH/TO/02_Gene-prediction/select_longest_tdc.py \
    transcript_length.txt transcript_longest.list

# Keep GTF records for the selected transcript IDs
awk -F '\t' '
    FILENAME == ARGV[1] {selected[$0] = 1; next}
    /^#/ {print; next}
    match($9, /(^|;)[[:space:]]*transcript_id[[:space:]]+"[^"]+"/) {
        split(substr($9, RSTART, RLENGTH), attribute, /"/)
        if (attribute[2] in selected) print
    }
' transcript_longest.list merged_sort.stringtie.fa.transdecoder.genome.gtf \
    > merged_sort.stringtie.fa.transdecoder.genome.longest.gtf

# Extract CDS sequences for the selected models
gffread merged_sort.stringtie.fa.transdecoder.genome.longest.gtf \
    -g /PATH/TO/gene_prediction/genome.fna -x merged_sort.stringtie.fa.transdecoder.genome.longest.fa
