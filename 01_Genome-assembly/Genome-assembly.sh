##################################
### 1. Filtering of HiFi reads ###
##################################

# Adaptor trimming by HiFiAdapterFilt
pbadapterfilt.sh

# Discard sequences shorter than 20kb
seqkit seq -m 20000 hifi_reads.filt.fastq.gz > hifi_reads.filt.20kb.fastq.gz



###########################################
### 2. Haplotype-phased genome assembly ###
###########################################

# Hifiasm
hifiasm -o hifiasm_out -t 24 hifi_reads.filt.20kb.fastq.gz 2>log

# Convert gfa files to fasta files
awk '/^S/{print ">"$2;print $3}' hifiasm_out.bp.p_ctg.gfa > hifiasm_out.bp.p_ctg.fa
awk '/^S/{print ">"$2;print $3}' hifiasm_out.bp.hap1.p_ctg.gfa > hifiasm_out.bp.hap1.p_ctg.fa
awk '/^S/{print ">"$2;print $3}' hifiasm_out.bp.hap2.p_ctg.gfa > hifiasm_out.bp.hap2.p_ctg.fa

# Mapping of HiFi reads to contigs by minimap2
minimap2 -t 12 -ax map-hifi 231128.bp.hap1.p_ctg.fa hifi_reads.filt.fastq.gz --secondary=no > minimap2_out.sam

# Purge Haplotigs
purge_haplotigs hist -b minimap2_out.bam -g hifiasm_out.bp.hap1.p_ctg.fa -t 12
purge_haplotigs cov -i minimap2_out.bam.gencov -l 5 -m 65 -h 195 -o coverage_stats.csv -j 80 -s 80    # for hifiasm_out.bp.hap2.p_ctg.fa, -h 190 was used.
purge_haplotigs purge -g hifiasm_out.bp.hap1.p_ctg.fa -c coverage_stats.csv



########################################################################
### 3. Screening of mitochondria- or contamination-derived sequences ###
########################################################################

# Search for mitogenome sequences by BLASTN
blastn -query curated.fasta -db mtgenome.fna -evalue 1e-1 -num_threads 4 -num_alignments 5 -outfmt 6 > blast.out

# Search for contamination by FCS-GX
python3 fcs.py screen genome --fasta curated.fasta --out-dir ./gx_out/ --gx-db "$LOCAL_DB/gxdb"  --tax-id 80833 --generate-logfile T

# Sequences without mitogenome and contamination > curated.nc.fasta



######################################
### 4. Scaffolding using Hi-C data ###
######################################

# Trimming of Illumina paired-end sequences
trim_galore -j 8 --paired R1_001.fastq.gz R2_001.fastq.gz

# Make BAM file
samtools faidx curated.nc.fa
cut -f1,2 curated.nt.fa.fai > curated.nc.genome
bwa index curated.nc.fa
bwa mem -5SP -T0 -t24 curated.nc.fa R1_001_val_1.fq.gz R2_001_val_2.fq.gz| \
pairtools parse --min-mapq 40 --walks-policy 5unique \
--max-inter-align-gap 30 --nproc-in 16 --nproc-out 16 --chroms-path curated.nc.genome | \
pairtools sort --tmpdir=/PATH/TO/temp --nproc 16|pairtools dedup --nproc-in 24 \
--nproc-out 24 --mark-dups --output-stats stats.txt|pairtools split --nproc-in 24 \
--nproc-out 24 --output-pairs mapped.pairs --output-sam -|samtools view -bS -@16 | \
samtools sort -@16 -o mapped.PT.bam;samtools index mapped.PT.bam

# Scaffolding by YaHS
yahs curated.nc.fa mapped.PT.bam

# Preperation for manual curation with Juicebox
juicer pre -a -o out_JBAT mapped.PT.bam yahs.out_scaffolds_final.agp curated.nc.fa.fai >out_JBAT.log 2>&1
java -jar -Xmx32G PATH/TO/juicer_tools.1.9.9_jcuda.0.8.jar pre out_JBAT.txt out_JBAT.hic.part <(cat out_JBAT.log  | grep PRE_C_SIZE | awk '{print $2" "$3}') && (mv out_JBAT.hic.part out_JBAT.hic)

# Resulted files were subjected to manual curation.



##############################################
### 5. Search for telomere repeats by tidk ###
##############################################
tidk find -c Cardiida -o tidk_out -d tidk_out final.fa
