input="/mnt/dfc_data3/project/zhangyan/syphilis/01-cellranger_multi"
output="/mnt/dfc_data3/project/zhangyan/syphilis/02-soupX"

sample_list=$(ls $input | grep -E "PBMC_multi|skin_multi")

for sample in ${sample_list[@]}
do
  filename=$sample"_runSoupx.R"
  cat>"${filename}"<<EOF
  
  sample = "$sample"
  print(paste0("============================  ", sample, "  ======================="))
  print(paste("Start time:",format(Sys.time(), "%Y%m%d %X"),sep = " "))

  library(SoupX)
  library(Seurat)

  dir = paste0("/mnt/dfc_data3/project/zhangyan/syphilis/01-cellranger_multi/", sample, 
                 "/outs/per_sample_outs/", sample)
  FilterMatrix = paste0(dir, "/sample_filtered_feature_bc_matrix")
  RawMatrix = paste0(dir, "/sample_raw_feature_bc_matrix")
    
  toc <- Read10X(FilterMatrix,gene.column =2)
  tod <- Read10X(RawMatrix,gene.column =2)
  tod <- tod[intersect(rownames(toc), rownames(tod)), ]
  toc <- toc[intersect(rownames(toc), rownames(tod)), ]
  all <- toc
  all <- CreateSeuratObject(all)
  all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
  all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 3000)
  all.genes <- rownames(all)
  all <- ScaleData(all, features = all.genes)
  all <- RunPCA(all, features = VariableFeatures(all), npcs = 40, verbose = F)
  all <- FindNeighbors(all, dims = 1:30)
  all <- FindClusters(all, resolution = 0.5)
  all <- RunUMAP(all, dims = 1:30)
  matx <- all@meta.data
  sc = SoupChannel(tod, toc)
  sc = setClusters(sc, setNames(matx\$seurat_clusters, rownames(matx)))

  pdf(file = paste0(sample, "_soupx.pdf"), width = 6, height = 5)
        sc = autoEstCont(sc)
        out = adjustCounts(sc)
  dev.off()

  write.table(out, file = paste0(sample, "_soupx.txt"), sep = "\t", quote = F)

  rho <- sc\$metaData\$rho[1]
  print(paste("Estimated contamination fraction:", round(rho, 4)))
EOF

filename=$sample"_runSoupx.sh"
cat>"${filename}"<<EOF
/mnt/dfc_data1/home/zhangyan//software/anaconda3/envs/r4.4.1/bin/Rscript ${sample}_runSoupx.R
EOF

done
