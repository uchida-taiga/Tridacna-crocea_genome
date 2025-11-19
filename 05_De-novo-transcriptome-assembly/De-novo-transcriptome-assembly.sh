#################################
### Trimming of RNA-seq reads ###
#################################

trim_galore -j 36 --fastqc --paired RNASEQ1_1.fastq RNASEQ1_2.fastq


#####################################
### Subsampling of RNA-seq reads ###
#####################################

seqkit sample -p 0.1 -s 11　/PATH/TO/RNASEQ1_1_val_1.fq > RNASEQ1_1_val_1.sample10.fq
seqkit sample -p 0.1 -s 11　/PATH/TO/RNASEQ1_2_val_2.fq > RNASEQ1_2_val_2.sample10.fq


################
### Assemble ###
################

Trinity --seqType fq \
--left RNASEQ1_1_val_1.sample10.fq,RNASEQ2_1_val_1.sample10.fq,RNASEQ3_1_val_1.sample10.fq \
--right RNASEQ1_2_val_2.sample10.fq,RNASEQ2_2_val_2.sample10.fq,RNASEQ3_2_val_2.sample10.fq \
--min_contig_length 200 \
--CPU 24 \
--max_memory 200G \
--output trinity_output


##################
### Clustering ###
##################

cd-hit-est -i /PATH/TO/trinity_output.Trinity.fasta -c 0.9 -T 20 -M 20000 -o trinity_output.Trinity_cd-hit90.fasta
awk '{print $1}' trinity_output.Trinity_cd-hit90.fasta > trinity_output.Trinity_cd-hit90_rename.fasta


##############################################
### Screening and removal of contamination ###
##############################################

# Screening with FCS-GX
LOCAL_DB=/PATH/TO/FCS
python3 /PATH/TO/fcs.py screen genome --fasta /PATH/TO/trinity_output.Trinity.fasta --out-dir /PATH/TO/trinity_output.Trinity.fasta_gx_out/ --gx-db "$LOCAL_DB/gxdb"  --tax-id 80830 --generate-logfile T

# Removal
# Most of the contaminants were Symbiodinium or Cladocopium
grep -E 'EXCLUDE|REVIEW' /PATH/TO/trinity_output.Trinity.fasta_gx_out/trinity_output.Trinity.80830.fcs_gx_report.txt | awk '{print $1}' | grep -f - trinity_output.Trinity_cd-hit90_rename.fasta |perl -pe 's/>//g' | seqkit grep -v -f - trinity_output.Trinity_cd-hit90_rename.fasta > trinity_output.Trinity_cd-hit90_rename_no-contam.fasta

# Rename genes
perl -pe 's/>/>Tsqu_/g' trinity_output.Trinity_cd-hit90_rename_no-contam.fasta > trinity_output.Trinity_cd-hit90_rename_no-contam_rename.fasta
