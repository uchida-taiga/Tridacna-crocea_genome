#!/usr/bin/env bash

cd /PATH/TO/gene_prediction

#########################
### 1. Repeat masking ###
#########################

# Create l-mer table
build_lmer_table -l 14 -sequence genome.fna -freq genome_output.freq

# Create FASTA file of repeat sequences
RepeatScout -sequence genome.fna -output genome_repeats.fa -freq genome_output.freq -l 14

# First round of filtering
cat genome_repeats.fa | filter-stage-1.prl > genome_repeats_filtered1.fa

# Determine the position and number of repetitive elements
RepeatMasker -parallel 32 -dir mask_stg1 -lib genome_repeats_filtered1.fa genome.fna

# Second round of filtering
cat genome_repeats_filtered1.fa | filter-stage-2.prl --thresh=10 --cat=mask_stg1/genome.fna.out > genome_repeats_filtered2.fa

# Final output (hard masked)
RepeatMasker -parallel 32 -dir mask_stg2_hard -s -gff -a -lib genome_repeats_filtered2.fa genome.fna

# Final output (soft masked)
RepeatMasker -parallel 32 -dir mask_stg2_soft -xsmall -s -gff -lib genome_repeats_filtered2.fa genome.fna


####################################
### 2. Trimming of RNA-seq reads ###
####################################

for i in EXAMPLE1 EXAMPLE2 EXAMPLE3
do
    trim_galore -j 8 --fastqc --paired "${i}_1.fastq.gz" "${i}_2.fastq.gz"
done


###################################
### 3. Mapping of RNA-seq reads ###
###################################

# Build the index from the hard-masked genome.
hisat2-build -p 24 mask_stg2_hard/genome.fna.masked genome_hmask1_index

# Map the trimmed RNA-seq reads, and sort the alignments by coordinate.
for i in EXAMPLE1 EXAMPLE2 EXAMPLE3
do
    hisat2 -p 24 -x genome_hmask1_index -1 "${i}_1_val_1.fq.gz" -2 "${i}_2_val_2.fq.gz" -S "${i}_output.sam"
    samtools view -@ 24 -bS "${i}_output.sam" -o "${i}_output.bam"
    samtools sort -@ 24 "${i}_output.bam" -o "${i}_output_sort.bam"
    rm "${i}_output.sam"
done

# Merge and sort the BAM files for the StringTie step.
samtools merge -@ 24 merged.bam *_sort.bam
samtools sort -@ 24 merged.bam -o merged_sort.bam


#####################################
### 4. Gene prediction by BRAKER2 ###
#####################################

export AUGUSTUS_SCRIPTS_PATH=/PATH/TO/braker/bin
export AUGUSTUS_CONFIG_PATH=/PATH/TO/braker/config
export AUGUSTUS_BIN_PATH=/PATH/TO/braker/bin
export PYTHON3_PATH=/PATH/TO/braker/bin

braker.pl --core=24 \
    --genome=/PATH/TO/gene_prediction/mask_stg2_soft/genome.fna.masked \
    --bam=/PATH/TO/gene_prediction/EXAMPLE1_output_sort.bam,/PATH/TO/gene_prediction/EXAMPLE2_output_sort.bam,/PATH/TO/gene_prediction/EXAMPLE3_output_sort.bam \
    --species=Tcro3 \
    --softmasking \
    --UTR=on \
    --AUGUSTUS_ab_initio


#######################################################
### 5. Extraction of the longest transcript variant ###
#######################################################

# Replace /PATH/TO/BRAKER_OUTPUT with the directory containing the two
# AUGUSTUS GTF files. Run the following commands in the analysis directory.

# Create transcript FASTA files using the same genome as BRAKER2.
gffread /PATH/TO/BRAKER_OUTPUT/augustus.hints_utr.gtf \
    -g /PATH/TO/gene_prediction/mask_stg2_soft/genome.fna.masked -w augustus.hints_utr.fa
gffread /PATH/TO/BRAKER_OUTPUT/augustus.ab_initio_utr.gtf \
    -g /PATH/TO/gene_prediction/mask_stg2_soft/genome.fna.masked -w augustus.ab_initio_utr.fa

# Get the name and length of each transcript.
seqkit fx2tab -l augustus.hints_utr.fa | awk '{print $1 "\t" $3}' > hints_transcript_length.txt
seqkit fx2tab -l augustus.ab_initio_utr.fa | awk '{print $1 "\t" $3}' > ab_initio_transcript_length.txt

# Create the list of the longest transcript variant of each gene.
python3 /PATH/TO/02_Gene-prediction/select-longest1_brk.py \
    hints_transcript_length.txt hints_transcript_longest.list
python3 /PATH/TO/02_Gene-prediction/select-longest1_brk.py \
    ab_initio_transcript_length.txt ab_initio_transcript_longest.list

# Create the GTF files used in the integration step.
python3 /PATH/TO/02_Gene-prediction/select_longest2_brk.py \
    hints_transcript_longest.list /PATH/TO/BRAKER_OUTPUT/augustus.hints_utr.gtf augustus.hints_utr_longest.gtf
python3 /PATH/TO/02_Gene-prediction/select_longest2_brk.py \
    ab_initio_transcript_longest.list /PATH/TO/BRAKER_OUTPUT/augustus.ab_initio_utr.gtf augustus.ab_initio_utr_longest.gtf

# Create CDS FASTA files.
gffread augustus.hints_utr_longest.gtf \
    -g /PATH/TO/gene_prediction/mask_stg2_soft/genome.fna.masked -x augustus.hints_utr_longest.fa
gffread augustus.ab_initio_utr_longest.gtf \
    -g /PATH/TO/gene_prediction/mask_stg2_soft/genome.fna.masked -x augustus.ab_initio_utr_longest.fa
