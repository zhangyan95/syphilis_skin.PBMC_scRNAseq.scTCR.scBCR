#!/bin/bash

samples=(SRR32744355 SRR32744356 SRR32744357 SRR32744358 SRR32744359 SRR32744360 SRR32744361 SRR32744362 SRR32744363)

fastq_dir=/mnt/dfc_data3/project/zhangyan/syphilis/GSE292160_2025.frontiers_scRNAseq/00-rawData/02-fastq
cellranger=/mnt/dfc_data1/home/zhangyan/software/cellranger-10.0.0/bin/cellranger

transcriptome=/mnt/dfc_data2/project/zhangyan/data/Ref/cellRanger_mkref/refdata-gex-GRCh38-2024-A
probe_set=/mnt/dfc_data1/home/zhangyan/software/cellranger-10.0.0/probe_sets/Chromium_Human_Transcriptome_Probe_Set_v1.1.0_GRCh38-2024-A.csv


out_dir=/mnt/dfc_data3/project/zhangyan/syphilis/GSE292160_2025.frontiers_scRNAseq/00-rawData/03-cellranger
mkdir -p ${out_dir}/multi_configs
mkdir -p ${out_dir}/multi_scripts

run_all_script="run_all.sh"
echo "#!/bin/bash" > ${run_all_script}
echo "# Run the cellranger multi task for all samples" >> ${run_all_script}
echo "" >> ${run_all_script}

for sample in "${samples[@]}"; do
    config_csv="${out_dir}/multi_configs/${sample}_flex_config.csv"
    sh_file="${out_dir}/multi_scripts/run_${sample}_flex_cellranger_multi.sh"
    echo "Processing samples: ${sample} ..."
    cat > "${config_csv}" <<EOF
[gene-expression]
reference,${transcriptome}
probe-set,${probe_set}
create-bam,true

[libraries]
fastq_id,fastqs,feature_types
${sample},${fastq_dir}/${sample},Gene Expression
EOF
    cat << EOF > ${sh_file}
#!/bin/bash

echo "====================================== Starting: ${sample} ======================================"
${cellranger} multi \\
        --id=${sample} \\
        --csv=${config_csv} \\
        --localcores=32 \\
        --localmem=60

if [ \$? -ne 0 ]; then
        echo "[ERROR] cellranger multi failed for ${sample}"
        continue
fi

echo "====================================== Completed: ${sample} ======================================"
echo ""
EOF


    chmod +x ${sh_file}
    echo "qsub -cwd -V -j y ${sh_file}" >> ${run_all_script}
    echo "  └─ Configuration generated: ${config_file}"
    echo "  └─ Script generated: ${sh_file}"
    echo
done
chmod +x ${run_all_script}
