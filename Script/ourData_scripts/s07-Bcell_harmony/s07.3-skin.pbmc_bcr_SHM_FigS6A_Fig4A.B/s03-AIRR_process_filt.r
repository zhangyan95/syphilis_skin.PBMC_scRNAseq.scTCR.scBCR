library(dplyr)

# ======================================
# 1. load AIRR data
# ======================================
data = read.table("res02-skin.pbmc_filtered_contig_igblast_db-pass.tsv", sep = "\t", header = T)
dim(data)
head(data, 2)

colnames(data)
table(data$productive)


# ======================================
# 2. extract scBCRs from scRNA-seq data annotated as B cells
# ======================================
skin.pbmc.bcr = read.table("../res4.3-skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell/skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell.txt", sep = "\t", header = T)
dim(skin.pbmc.bcr)

filt.data <- subset(data, cell_id %in% skin.pbmc.bcr$barcode)
dim(filt.data)

length(unique(filt.data$cell_id))
table(gsub("_[ATGC]*-.*", "", filt.data$cell_id))


# check whether each cell has only one heavy chain
igh= subset(filt.data, locus == "IGH")
range(table(igh$cell_id))
table(igh$cell_id)[table(igh$cell_id)>1]

# select the IGH or IGK/IGL chain with the highest expression (counts or UMI) as the cell’s dominant the IGH or IGK/IGL chain
filt.data$H_or_L = filt.data$locus
filt.data$H_or_L [ filt.data$H_or_L %in% c("IGH")] <- "H"
filt.data$H_or_L [ filt.data$H_or_L %in% c("IGK", "IGL")] <- "L"
filt.data = arrange(filt.data, cell_id, H_or_L, desc(consensus_count), desc(umi_count))
filt.data$group = paste0(filt.data$cell_id, "_", filt.data$H_or_L)
filt.data <- filt.data %>% group_by(group) %>% do(head(., n=1))
dim(filt.data)

range(table(filt.data$cell_id)) # 2 2

# check whether each cell has only one heavy chain
igh= subset(filt.data, locus == "IGH")
range(table(igh$cell_id))
table(igh$cell_id)[table(igh$cell_id)>1]
write.table(filt.data, file = "res03-skin.pbmc_filtered_contig_igblast_db-pass_filt.tsv", sep = "\t", quote = F, row.names = F)


