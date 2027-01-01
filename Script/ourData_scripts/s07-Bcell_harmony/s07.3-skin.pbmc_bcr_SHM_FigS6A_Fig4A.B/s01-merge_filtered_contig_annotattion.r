dir <- "/mnt/dfc_data3/project/zhangyan/syphilis/01-cellranger_multi/"

pbmc.sample <- list.dirs(dir,full.names = FALSE, recursive = FALSE)
pbmc.sample = gsub("_multi", "", pbmc.sample[grep("PBMC", pbmc.sample)])

skin.sample <- list.dirs(dir,full.names = FALSE, recursive = FALSE)
skin.sample = gsub("_multi", "", skin.sample[grep("skin", skin.sample)])

sample = c(skin.sample, pbmc.sample)           
sample

# load scBCR
scBCR <- NULL
for(i in 1:length(sample)){
  dir = paste0("/mnt/dfc_data3/project/zhangyan/syphilis/01-cellranger_multi/", 
               sample[i], "_multi/outs/per_sample_outs/", sample[i], "_multi/vdj_b/")
  obj <- read.csv(paste0(dir, "/filtered_contig_annotations.csv"))
  
  obj$sample <- sample[i] 
  scBCR <- rbind(scBCR, obj)
}
dim(scBCR) 

head(scBCR, 2)

colnames(scBCR)

scBCR$patient  = scBCR$sample
scBCR$patient [ scBCR$patient %in% c("SS523_dermis_skin", "SS523_epidermis_skin")] = "SS523_skin"
sum(table(scBCR$patient)) == nrow(scBCR)

scBCR$barcode = paste0(scBCR$sample, "_", scBCR$barcode)
scBCR$barcode[1:5]

scBCR$contig_id <- paste0(scBCR$sample, "_", scBCR$contig_id)
scBCR$contig_id[1:5]

dim(scBCR)
dim(unique(scBCR))
table(gsub("_[ATGC]*-.*$", "", scBCR$barcode))
table(gsub("_[ATGC]*-.*$", "", scBCR$contig_id))
write.csv(scBCR, file = "res01-skin.pbmc_filtered_contig_annotations.csv", row.names = F)


