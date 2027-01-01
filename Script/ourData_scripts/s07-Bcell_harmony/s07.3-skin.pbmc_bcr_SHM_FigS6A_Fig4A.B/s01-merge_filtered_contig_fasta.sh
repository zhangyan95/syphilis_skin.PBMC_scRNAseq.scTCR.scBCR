#!/bin/bash
output=/mnt/dfc_data3/project/zhangyan/syphilis/04-harmony/res04-Bcell_harmony/res4.5-skin.pbmc_bcr_SHM/res01-add_sample_name_fasta


input=/mnt/dfc_data3/project/zhangyan/syphilis/01-cellranger_multi/


# skin
sed 's/>/>HC23y_skin_/g' ${input}/HC23y_skin_multi/outs/per_sample_outs/HC23y_skin_multi/vdj_b/filtered_contig.fasta > ${output}/HC23y_skin_filtered_contig.fasta
sed 's/>/>HC28y_skin_/g' ${input}/HC28y_skin_multi/outs/per_sample_outs/HC28y_skin_multi/vdj_b/filtered_contig.fasta > ${output}/HC28y_skin_filtered_contig.fasta
sed 's/>/>HC35y_skin_/g' ${input}/HC35y_skin_multi/outs/per_sample_outs/HC35y_skin_multi/vdj_b/filtered_contig.fasta > ${output}/HC35y_skin_filtered_contig.fasta

sed 's/>/>PS1229_skin_/g' ${input}/PS1229_skin_multi/outs/per_sample_outs/PS1229_skin_multi/vdj_b/filtered_contig.fasta > ${output}/PS1229_skin_filtered_contig.fasta
sed 's/>/>PS527_skin_/g' ${input}/PS527_skin_multi/outs/per_sample_outs/PS527_skin_multi/vdj_b/filtered_contig.fasta > ${output}/PS527_skin_filtered_contig.fasta
sed 's/>/>PS602_skin_/g' ${input}/PS602_skin_multi/outs/per_sample_outs/PS602_skin_multi/vdj_b/filtered_contig.fasta > ${output}/PS602_skin_filtered_contig.fasta

sed 's/>/>SS013_skin_/g' ${input}/SS013_skin_multi/outs/per_sample_outs/SS013_skin_multi/vdj_b/filtered_contig.fasta > ${output}/SS013_skin_filtered_contig.fasta
sed 's/>/>SS523_dermis_skin_/g' ${input}/SS523_dermis_skin_multi/outs/per_sample_outs/SS523_dermis_skin_multi/vdj_b/filtered_contig.fasta > ${output}/SS523_dermis_skin_filtered_contig.fasta
sed 's/>/>SS523_epidermis_skin_/g' ${input}/SS523_epidermis_skin_multi/outs/per_sample_outs/SS523_epidermis_skin_multi/vdj_b/filtered_contig.fasta > ${output}/SS523_epidermis_skin_filtered_contig.fasta
sed 's/>/>SS612_skin_/g' ${input}/SS612_skin_multi/outs/per_sample_outs/SS612_skin_multi/vdj_b/filtered_contig.fasta > ${output}/SS612_skin_filtered_contig.fasta



# pbmc
sed 's/>/>HC016_PBMC_/g' ${input}/HC016_PBMC_multi/outs/per_sample_outs/HC016_PBMC_multi/vdj_b/filtered_contig.fasta > ${output}/HC016_PBMC_filtered_contig.fasta
sed 's/>/>HC017_PBMC_/g' ${input}/HC017_PBMC_multi/outs/per_sample_outs/HC017_PBMC_multi/vdj_b/filtered_contig.fasta > ${output}/HC017_PBMC_filtered_contig.fasta
sed 's/>/>HC020_PBMC_/g' ${input}/HC020_PBMC_multi/outs/per_sample_outs/HC020_PBMC_multi/vdj_b/filtered_contig.fasta > ${output}/HC020_PBMC_filtered_contig.fasta

sed 's/>/>PS527_PBMC_/g' ${input}/PS527_PBMC_multi/outs/per_sample_outs/PS527_PBMC_multi/vdj_b/filtered_contig.fasta > ${output}/PS527_PBMC_filtered_contig.fasta
sed 's/>/>PS602_PBMC_/g' ${input}/PS602_PBMC_multi/outs/per_sample_outs/PS602_PBMC_multi/vdj_b/filtered_contig.fasta > ${output}/PS602_PBMC_filtered_contig.fasta

sed 's/>/>SS013_PBMC_/g' ${input}/SS013_PBMC_multi/outs/per_sample_outs/SS013_PBMC_multi/vdj_b/filtered_contig.fasta > ${output}/SS013_PBMC_filtered_contig.fasta
sed 's/>/>SS523_PBMC_/g' ${input}/SS523_PBMC_multi/outs/per_sample_outs/SS523_PBMC_multi/vdj_b/filtered_contig.fasta > ${output}/SS523_PBMC_filtered_contig.fasta
sed 's/>/>SS620_PBMC_/g' ${input}/SS620_PBMC_multi/outs/per_sample_outs/SS620_PBMC_multi/vdj_b/filtered_contig.fasta > ${output}/SS620_PBMC_filtered_contig.fasta


cat ${output}/*.fasta > res01-skin_pbmc_filtered_contig.fasta
