#!/bin/bash


# samples=(HC016 HC017 HC020 PS527 PS602 SS013 SS523 SS620)
# tissue="PBMC"
# samples=(HC23y HC28y HC35y PS1229 PS527 PS602 SS013 SS523_dermis SS523_epidermis SS612)
# tissue="skin"
fastq_dir="/mnt/dfc_data2/project/zhangyan/project/syphilis/0-RawData/fastq"
transcriptome="/mnt/dfc_data2/project/zhangyan/data/Ref/cellRanger_mkref/refdata-gex-GRCh38-2024-A"
vdj_reference="/mnt/dfc_data2/project/zhangyan/data/Ref/cellRanger_mkref/refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0"
cellranger="/mnt/dfc_data1/home/zhangyan/software/cellranger-10.0.0/bin/cellranger"

# create output dir
mkdir -p multi_configs
mkdir -p multi_scripts


# ================= generate CSV file and .sh scripts =================
for sample in "${samples[@]}"
do
    sample_tag="${sample}_${tissue}"
    config_file="multi_configs/config_${sample_tag}.csv"
    sh_file="multi_scripts/run_${sample_tag}.sh"
    
    echo "Processing: ${sample_tag} ..."
    
    # 1. config.csv
    cat << EOF > ${config_file}
[gene-expression]
reference,${transcriptome}
create-bam,true

[vdj]
reference,${vdj_reference}

[libraries]
fastq_id,fastqs,feature_types
${sample_tag}_scRNA,${fastq_dir},Gene Expression
${sample_tag}_scTCR,${fastq_dir},VDJ-T
${sample_tag}_scBCR,${fastq_dir},VDJ-B
EOF

    # 2. cellranger_multi.sh
    cat << EOF > ${sh_file}
#!/bin/bash

echo "====================================== Starting: ${sample_tag} ======================================"

${cellranger} multi \\
    --id=${sample_tag}_multi \\
    --csv=${config_file} \\
    --localcores=32 \\
    --localmem=128

if [ \$? -ne 0 ]; then
    echo "[ERROR] cellranger multi failed for ${sample_tag}"
    exit 1
fi

echo "====================================== Completed: ${sample_tag} ======================================"
EOF

done
