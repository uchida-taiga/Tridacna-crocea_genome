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
RepeatMasker -parallel 32 -dir mask_stg2_soft -xsmall -s -gff -lib genome_repeats_filtered2.1.fa genome.fna



####################################
### 2. Trimming of RNA-seq reads ###
####################################

for i in EXAMPLE1 EXAMPLE2 EXAMPLE3
do
trim_galore -j 8 --fastqc --paired ${i}_1.fastq.gz ${i}_2.fastq.gz
done



###################################
### 3. Mapping of RNA-seq reads ###
###################################

# Create indices
hisat2-build -p 24 /PATH/TO/mask_stg2_hard/genome.fna.masked genome_hmask1_index

# Mapping of RNA-seq reads by hisat
for i in EXAMPLE1 EXAMPLE2 EXAMPLE3
do
hisat2 -p 24 -x genome_hmask1_index -1 /PATH/TO/${i}_1_val_1.fq.gz -2 /PATH/TO/${i}_2_val_2.fq.gz -S ${i}_output.sam
samtools view -@ 24 -bS ${i}_output.sam -o ${i}_output.bam
samtools sort -@ 24 ${i}_output.bam -o ${i}_output_sort.bam
rm ${i}_output.sam
done

# Merge BAM files
samtools merge -@ 24 merged.bam *_sort.bam

# Sort the BAM file
samtools sort -@ 24 merged.bam -o merged_sort.bam



#####################################
### 4. Gene prediction by BRAKER2 ###
#####################################

export AUGUSTUS_SCRIPTS_PATH=/PATH/TO/braker/bin
export AUGUSTUS_CONFIG_PATH=/PATH/TO/braker/config
export AUGUSTUS_BIN_PATH=/PATH/TO/braker/bin
export PYTHON3_PATH=/PATH/TO/braker/bin

braker.pl --core=24 \
--genome=/PATH/TO/mask_stg2_soft/genome.fna.masked \
--bam=/PATH/TO/EXAMPLE1_output_sort.bam,\
/PATH/TO/EXAMPLE2_output_sort.bam,\
/PATH/TO/EXAMPLE3_output_sort.bam,\
--species=Tcro3 \
--softmasking \
--UTR=on \
--AUGUSTUS_ab_initio



#######################################################
### 5. Extraction of the longest transcript variant ###
#######################################################

# Create FASTA files of transcripts
gffread /PATH/TO/augustus.hints_utr.gtf -g GCA_943736015.1_nc.fna.masked -w augustus.hints_utr.fa
gffread /PATH/TO/augustus.ab_initio_utr.gtf -g GCA_943736015.1_nc.fna.masked -w augustus.ab_initio_utr.fa

# Get the name and length of each transcript
seqkit fx2tab -l augustus.hints_utr.fa |awk '{print$1"\t"$3}' > hints_transcript_length.txt
seqkit fx2tab -l augustus.ab_initio_utr.fa |awk '{print$1"\t"$3}' > ab_initio_transcript_length.txt

# Create the list of the longest transcript variant of each gene
python3 select-longest1_brk.py hints_transcript_length.txt hints_transcript_longest.list
python3 select-longest1_brk.py ab_initio_transcript_length.txt ab_initio_transcript_longest.list

# Create GTF file using the list
python3 select-longest2_brk.py hints_transcript_longest.list /PATH/TO/augustus.hints_utr.gtf augustus.hints_utr_longest.gtf
python3 select-longest2_brk.py ab_initio_transcript_longest.list /PATH/TO/augustus.ab_initio_utr.gtf augustus.ab_initio_utr_longest.gtf

# Create FASTA file
gffread augustus.hints_utr_longest.gtf -x augustus.hints_utr_longest.fa -g /PATH/TO/mask_stg2_soft/genome.fna.masked
gffread augustus.ab_initio_utr_longest.gtf -x augustus.ab_initio_utr_longest.fa -g /PATH/TO/mask_stg2_soft/genome.fna.masked
