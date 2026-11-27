#!/usr/bin/env bash

# Commands for integrating BRAKER2 and StringTie/TransDecoder gene models.
# Use the same analysis directory as 01_BRAKER2.sh and 02_StringTie.sh.
# Read the BRAKER2 GTFs from this directory and the StringTie/TransDecoder
# GTF from the subdirectory created by 02_StringTie.sh.
# This example uses the Tcro ID prefix for Tridacna crocea.
cd /PATH/TO/gene_prediction

################################
### 1. Format the input GTFs ###
################################

python3 /PATH/TO/02_Gene-prediction/format-gtf_brk.py \
    augustus.ab_initio_utr_longest.gtf augustus.ab_initio_utr_longest.fmt.gtf

python3 /PATH/TO/02_Gene-prediction/format-gtf_brk.py \
    augustus.hints_utr_longest.gtf augustus.hints_utr_longest.fmt.gtf

python3 /PATH/TO/02_Gene-prediction/format-gtf_tdc.py \
    merged_sort.stringtie.transdecoder/merged_sort.stringtie.fa.transdecoder.genome.longest.gtf \
    merged_sort.stringtie.fa.transdecoder.genome.longest.fmt.gtf


##################################################
### 2. Add StringTie models at intergenic loci ###
##################################################

# Use the evidence-based BRAKER2 models as the reference.
gffcompare -r augustus.hints_utr_longest.fmt.gtf -o gffcmp1 \
    merged_sort.stringtie.fa.transdecoder.genome.longest.fmt.gtf

# Extract query transcript IDs with class code u.
awk -F '\t' '$3 == "u" {print $5}' \
    gffcmp1.merged_sort.stringtie.fa.transdecoder.genome.longest.fmt.gtf.tmap \
    > gffcmp1.keep.list

python3 /PATH/TO/02_Gene-prediction/extract_annotation_tdc.py \
    gffcmp1.keep.list merged_sort.stringtie.fa.transdecoder.genome.longest.fmt.gtf \
    gffcmp1.keep.gtf

# Combine the evidence-based BRAKER2 and selected StringTie models.
cat augustus.hints_utr_longest.fmt.gtf gffcmp1.keep.gtf > tmp1
agat_convert_sp_gxf2gxf.pl -g tmp1 -o gffcmp1.merged.gff3
agat_convert_sp_gff2gtf.pl --gff gffcmp1.merged.gff3 -o gffcmp1.merged.gtf


##########################################################
### 3. Add BRAKER2 ab initio models at intergenic loci ###
##########################################################

# Use the first merged annotation as the reference.
gffcompare -r gffcmp1.merged.gtf -o gffcmp2 augustus.ab_initio_utr_longest.fmt.gtf

awk -F '\t' '$3 == "u" {print $5}' \
    gffcmp2.augustus.ab_initio_utr_longest.fmt.gtf.tmap > gffcmp2.keep.list

python3 /PATH/TO/02_Gene-prediction/extract_annotation_brk.py \
    gffcmp2.keep.list augustus.ab_initio_utr_longest.fmt.gtf gffcmp2.keep.gtf

# Change the g prefix to gg in the selected ab initio models to avoid ID collisions.
perl -pe 's/"g/"gg/g' gffcmp2.keep.gtf | cat gffcmp1.merged.gtf - > tmp2
agat_convert_sp_gxf2gxf.pl -g tmp2 -o gffcmp2.merged.gff3


#########################################
### 4. Finalize the merged annotation ###
#########################################

# Add intron features to the merged GFF3 and convert it to GTF.
agat_sp_add_introns.pl --gff gffcmp2.merged.gff3 -o gffcmp2.merged.intron.gff3
agat_convert_sp_gff2gtf.pl --gff gffcmp2.merged.intron.gff3 -o gffcmp2.merged.intron.gtf

# Prepare scaffold.list in the analysis directory. List one sequence ID
# prefix per line, in the desired output order. Use the part of each GTF
# sequence ID (column 1) before its first dot, or the full ID if it has no dot.
# Rename gene models using the scaffold list.
python3 /PATH/TO/02_Gene-prediction/rename.py \
    scaffold.list gffcmp2.merged.intron.gtf gffcmp2.merged.intron.rename.gtf

# Standardize UTR labels and add the species prefix to gene and transcript IDs.
perl -pe 's/3UTR|three_prime_UTR/3'\''-UTR/g; s/5UTR|five_prime_UTR/5'\''-UTR/g; s/gene_id "/gene_id "Tcro./; s/transcript_id "/transcript_id "Tcro./g' \
    gffcmp2.merged.intron.rename.gtf > gffcmp2.merged.intron.rename.rename.gtf

# Extract the CDS sequences for the final gene models.
gffread gffcmp2.merged.intron.rename.rename.gtf \
    -g /PATH/TO/gene_prediction/genome.fna -x gffcmp2.merged.intron.rename.rename.fa
