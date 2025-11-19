###################
### 1. Trimming ###
###################

trim_galore -j 8 --quality 20 --length 20 --fastqc --paired RNASEQ_L001_R1_001.fastq.gz RNASEQ_L001_R2_001.fastq.gz


##################
### 2. Mapping ###
##################

# Create genome index
STAR --runMode genomeGenerate \
--genomeDir /PATH/TO/GENOME_INDEX \
--genomeFastaFiles GENOME.fa \
--sjdbGTFfile GENOME.gtf \
--sjdbOverhang 149 \
--runThreadN 24

# Perform alignment to the reference genome
ulimit -n 65535
STAR --genomeDir /PATH/TO/GENOME_INDEX \
--readFilesCommand zcat \
--readFilesIn RNASEQ_L001_R1_001_val_1.fq.gz RNASEQ_L001_R2_001_val_2.fq.gz \
--outFileNamePrefix /PATH/TO/MAPPING/OUTPUT/RNASEQ_ \
--outSAMtype BAM SortedByCoordinate \
--runThreadN 36


#########################
### 3. Quantification ###
#########################

featureCounts -T 36 \
-p \
-a /PATH/TO/GENOME_INDEX/GENOME.gtf \
-g gene_id \
-o RNASEQ_counts.txt \
/PATH/TO/MAPPING/OUTPUT/RNASEQ_Aligned.sortedByCoord.out.bam


###############################
### 4. Statistical analysis ###
###############################

# Run the script EdgeR.R
