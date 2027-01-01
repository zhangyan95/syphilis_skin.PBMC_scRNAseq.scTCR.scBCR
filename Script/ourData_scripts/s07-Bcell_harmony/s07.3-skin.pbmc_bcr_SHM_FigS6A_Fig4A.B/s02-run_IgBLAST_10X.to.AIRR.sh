export LD_LIBRARY_PATH="/mnt/dfc_data1/home/zhangyan/software/ncbi-igblast-1.17.0/lib/" 
export PATH=$PATH:/mnt/dfc_data1/home/zhangyan/software/ncbi-igblast-1.17.0/bin
# igblastn --version

export PATH=$HOME/.local/bin:$PATH
which AssignGenes.py
which MakeDb.py

######## Step 1: AssignGenes.py igblast —— Run IgBLAST for gene annotation
AssignGenes.py igblast -s res01-skin.pbmc_filtered_contig.fasta \
-b /mnt/dfc_data2/project/zhangyan/data/Ref/Immcantation/igblast_1.17.1 \
--organism human --loci ig --format blast -o res02-skin.pbmc_filtered_contig_igblast.fmt7

#The -b argument specifies the path containing the database, internal_data, and optional_file directories required by IgBLAST.
# The output is "lesion_pbmc_filtered_contig_igblast.fmt7".

####### Step 2: MakeDb.py igblast —— Convert IgBLAST results into an AIRR/Change-O database
MakeDb.py igblast -i res02-skin.pbmc_filtered_contig_igblast.fmt7 \
-s res01-skin.pbmc_filtered_contig.fasta \
-r /mnt/dfc_data2/project/zhangyan/data/Ref/Immcantation/germlines/imgt/human/vdj/imgt_human_*.fasta \
--10x res01-skin.pbmc_filtered_contig_annotations.csv \
--extended

