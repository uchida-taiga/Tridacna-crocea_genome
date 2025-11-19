#######################
### OrthoFinder #######
#######################

orthofinder.py -t /PATH/TO/GENE_MODELS/


#######################################
### Molecular Phylogenetic Analysis ###
#######################################

mafft --auto sequences.fa > sequences.fa.mafft
trimal -in sequences.fa.mafft -out sequences.fa.mafft.gappyout -gappyout
raxmlHPC-PTHREADS-AVX -f a -# 100 -n raxml -T 8 -x 12345 -p 12345 -m PROTGAMMAAUTO -s sequences.fa.mafft.gappyout -o Out-group

# Replace the "--auto" and "-gappyout" options as needed. (e.g. replace "-gappyout" with "-nogaps" when creating a species tree)
