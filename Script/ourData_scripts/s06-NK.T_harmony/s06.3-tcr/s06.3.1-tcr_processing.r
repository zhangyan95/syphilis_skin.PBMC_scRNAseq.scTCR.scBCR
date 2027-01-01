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


library(dplyr)

dir <- "/mnt/dfc_data3/project/zhangyan/syphilis/01-cellranger_multi/"

pbmc.sample <- list.dirs(dir,full.names = FALSE, recursive = FALSE)
pbmc.sample = gsub("_multi", "", pbmc.sample[grep("PBMC", pbmc.sample)])

skin.sample <- list.dirs(dir,full.names = FALSE, recursive = FALSE)
skin.sample = gsub("_multi", "", skin.sample[grep("skin", skin.sample)])

sample = c(skin.sample, pbmc.sample)           
sample

# ==================================
# 1. load scTCR
# ==================================
scTCR <- NULL
for(i in 1:length(sample)){
  dir = paste0("/mnt/dfc_data3/project/zhangyan/syphilis/01-cellranger_multi/", 
               sample[i], "_multi/outs/per_sample_outs/", sample[i], "_multi/vdj_t/")
  obj <- read.csv(paste0(dir, "/filtered_contig_annotations.csv"))
  
  obj$sample <- sample[i] 
  scTCR <- rbind(scTCR, obj)
}
dim(scTCR) 
head(scTCR, 2)
colnames(scTCR)

scTCR$sample = factor(scTCR$sample, levels = sample)
sum(table(scTCR$sample)) == nrow(scTCR)

scTCR = dplyr::arrange(scTCR, sample)
table(scTCR$sample)
table(scTCR$is_cell)
table(scTCR$high_confidence)
table(scTCR$productive)
dir.create("res4.2-tcr_processing")
write.table(scTCR, file = "./res4.2-tcr_processing/skin_pbmc_scTCR_raw.txt", sep = "\t", quote = F, row.names = F)


# ==================================
# 2. filter
# ==================================
table(scTCR$high_confidence)
table(scTCR$productive)

# 2.1 remove: low confidence, non-productive, or UMI < 2
filt <- subset(scTCR, high_confidence == "true" & productive == "true")
dim(filt)

filt <- subset(filt, umis >= 2)
dim(filt)


# 2.2 at least one BCR α chain (TRA) and one BCR β-chain (TRB)
temp = aggregate(filt$chain, by = list(filt$barcode), FUN = paste)
colnames(temp) = c("barcode", "chain")
temp = temp[ intersect(grep("TRA", temp$chain), grep("TRB", temp$chain)),]
filt = subset(filt, barcode %in% temp$barcode)
dim(filt)

range(table(filt$barcode)) 

# 2.2 Select the α or β chain with the highest expression (counts or UMI) as the cell’s dominant α or β chain
# There are scTCR where reads are high but umis are low
filt = arrange(filt, barcode, chain, desc(reads), desc(umis))
filt$group = paste0(filt$barcode, "_", filt$chain)
filt <- filt %>% group_by(group) %>% do(head(., n=1))
print("dominated a or b chain:")
dim(filt) 
range(table(filt$barcode)) # There may be scTCR where chain is Multi

if(max(table(filt$barcode)) > 2){
  filt = subset(filt, chain != "Multi")
  print(dim(filt)) 
  print(range(table(filt$barcode))) 
}

filt$group = NULL
head(filt, 2)
dir.create("res4.2-tcr_processing")
write.table(filt, file = "./res4.2-tcr_processing/skin.pbmc_scTCR_filt_res.txt", sep = "\t", quote = F, row.names = F)

colnames(filt)
table(filt$chain)


# ==================================
# 2. combine IGH and IGK/IGL
# ==================================
col = c("contig_id", "length", "chain", "v_gene", "d_gene", "j_gene", "c_gene", 
        "fwr1", "fwr1_nt", "cdr1", "cdr1_nt", "fwr2", "fwr2_nt", "cdr2", "cdr2_nt", 
        "fwr3", "fwr3_nt", "cdr3", "cdr3_nt", "fwr4", "fwr4_nt",
        "reads", "umis", "raw_consensus_id")

tra  = subset(filt, chain == "TRA")
dim(tra)

idx <- match(col, colnames(tra))
stopifnot(!anyNA(idx))        

colnames(tra)[idx] <- paste0("TRA_", colnames(tra)[idx])
colnames(tra)

trb  = subset(filt, chain == "TRB")
dim(trb)

idx <- match(col, colnames(trb))
stopifnot(!anyNA(idx))        

colnames(trb)[idx] <- paste0("TRB_", colnames(trb)[idx])
colnames(trb)

intersect(colnames(tra), colnames(trb))
res <- merge(tra, trb)
dim(res) 

res$TCR_clone.seq <- paste0(res$TRA_v_gene, "_", res$TRA_d_gene,"_", res$TRA_j_gene, "_", res$TRA_cdr3_nt,
                            ":", res$TRB_v_gene, "_", res$TRB_d_gene,"_", res$TRB_j_gene, "_", res$TRB_cdr3_nt)
res$cdr3_nt <- paste0("TRA:", res$TRA_cdr3_nt,";", "TRB:", res$TRB_cdr3_nt)
dim(res)
write.table(res, file = "./res4.2-tcr_processing/02-skin.pbmc_scTCR_filt_res_clonetype.txt", sep = "\t", quote = F, row.names =F)

head(res,2)




