# healthy control pbmc: GSE158055
# No.samples (frozen pbmc, with BCR and bcr) : 2 samples (S-HC013, S-HC014)
# sequencing type: 10X 5`
# data type: processed data
# processing step:
#    1. RNA align and quantify: kallisto/bustools (KB, v0.24.4)
#    2. RNA prerocesse: remove ( UMI counts < 1000, detected genes < 500, mt > 10%)
#                   potential doublets (UMI counts > 25000, detected genes > 5000)
#                   doublets (Scrublet, expected doublet rate= 0.08, doubletScore > 0.25)
#    3. TCR: cellranger
#            remove (low confidence, non-productive, or UMI < 2)
#            filter (at least one BCR α chain (TRA) and one BCR β-chain (TRB))
#            BCR clonetype (two or more α or β chains assembled, the highest expression level (UMI or reads) α or β chains was regarded as the dominated α or β chain in the cell)
#            BCR clonetype (Each unique dominated α-β pair (CDR3 nucleotide sequences and rearranged VDJ genes included) was defined as a clonotype.)
#    4. BCR: cellranger
#            remove (low confidence, non-productive, or UMI < 2)
#            filter (at least one heavy chain (IGH) and one light chain (IGL or IGK))
#            BCR clonetype (two or more IGH or IGL/IGK assembled, the highest expression level (UMI or reads) IGH or IGL/IGK was defined as the dominated IGH or IGL/IGK in the cell)
#            BCR clonetype ( Each unique dominated IGH-IGL/IGK pair (CDR3 nucleotide sequences and rearranged VDJ genes) was defined as a clonotype)


dir <- "/mnt/dfc_data3/project/zhangyan/syphilis/01-cellranger_multi/"

pbmc.sample <- list.dirs(dir,full.names = FALSE, recursive = FALSE)
pbmc.sample = gsub("_multi", "", pbmc.sample[grep("PBMC", pbmc.sample)])

skin.sample <- list.dirs(dir,full.names = FALSE, recursive = FALSE)
skin.sample = gsub("_multi", "", skin.sample[grep("skin", skin.sample)])

sample = c(skin.sample, pbmc.sample)           
sample


# ===============================================
# 1. load scBCR
# ===============================================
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

scBCR$sample = factor(scBCR$sample, levels = sample)
sum(table(scBCR$sample)) == nrow(scBCR)

scBCR = dplyr::arrange(scBCR, sample)
table(scBCR$sample)
table(scBCR$is_cell)
table(scBCR$high_confidence)
table(scBCR$productive)
dir.create("res4.2-tcr_processing")
write.table(scBCR, file = "./res4.2-tcr_processing/skin_pbmc_scBCR_raw.txt", sep = "\t", quote = F, row.names = F)


# ===============================================
# 2. filer
# ===============================================
table(scBCR$high_confidence)
table(scBCR$productive)

# 2.1 remove low confidence, non-productive, or UMI < 2
filt <- subset(scBCR, high_confidence == "true" & productive == "true")
dim(filt)

filt <- subset(filt, umis >= 2)
dim(filt)


# 2.2 at least one BCR H chain (IGH) and one BCR K/L-chain (IHK/IGL)
temp = aggregate(filt$chain, by = list(filt$barcode), FUN = paste)
colnames(temp) = c("barcode", "chain")
temp = temp[ intersect(grep("IGH", temp$chain), grep("IG[L|K]", temp$chain)),]
filt = subset(filt, barcode %in% temp$barcode)
dim(filt)

range(table(filt$barcode)) 

# 2.2 Select the H or K/L chain with the highest expression (counts or UMI) as the cell’s dominant H or K/L chain
# There are scBCR where reads are high but umis are low
library(dplyr)
filt$H_or_L = filt$chain
filt$H_or_L [ filt$H_or_L %in% c("IGH")] <- "H"
filt$H_or_L [ filt$H_or_L %in% c("IGK", "IGL")] <- "L"
filt = arrange(filt, barcode, H_or_L, desc(reads), desc(umis))
filt$group = paste0(filt$barcode, "_", filt$H_or_L)
filt <- filt %>% group_by(group) %>% do(head(., n=1))
dim(filt)

range(table(filt$barcode)) # 2 2

filt$group = NULL
head(filt, 2)
write.table(filt, file = "./res4.2-tcr_processing/skin_pbmc_scBCR_filt_res.txt", sep = "\t", quote = F, row.names = F)

colnames(filt)


# ===============================================
# 2. combine IGH and IGK/IGL
# ===============================================
col = c("contig_id", "length", "chain", "v_gene", "d_gene", "j_gene", "c_gene", 
        "fwr1", "fwr1_nt", "cdr1", "cdr1_nt", "fwr2", "fwr2_nt", "cdr2", "cdr2_nt", 
        "fwr3", "fwr3_nt", "cdr3", "cdr3_nt", "fwr4", "fwr4_nt",
        "reads", "umis", "raw_consensus_id", "H_or_L")

igh  = subset(filt, chain == "IGH")
dim(igh)

idx <- match(col, colnames(igh))
stopifnot(!anyNA(idx))        

colnames(igh)[idx] <- paste0("IGH_", colnames(igh)[idx])
colnames(igh)

igk.igl  = subset(filt, chain %in% c("IGL", "IGK"))
dim(igk.igl)

idx <- match(col, colnames(igk.igl))
stopifnot(!anyNA(idx))        

colnames(igk.igl)[idx] <- paste0("IGK.IGL_", colnames(igk.igl)[idx])
colnames(igk.igl)

intersect(colnames(igh), colnames(igk.igl))
res <- merge(igh, igk.igl)
dim(res) 

res$BCR_clone.seq <- paste0(res$IGH_v_gene, "_", res$IGH_d_gene,"_", res$IGH_j_gene, "_", res$IGH_cdr3_nt,
                            ":", res$IGK.IGL_v_gene, "_", res$IGK.IGL_d_gene,"_", res$IGK.IGL_j_gene, "_", res$IGK.IGL_cdr3_nt)
res$cdr3_nt <- paste0( res$IGH_chain, ":", res$IGH_cdr3_nt,";", res$IGK.IGL_chain,  ":", res$IGK.IGL_cdr3_nt)
dim(res)
write.table(res, file = "./res4.2-tcr_processing/02-skin_pbmc_scBCR_filt_res_clonetype.txt", sep = "\t", quote = F, row.names =F)

head(res,2)


