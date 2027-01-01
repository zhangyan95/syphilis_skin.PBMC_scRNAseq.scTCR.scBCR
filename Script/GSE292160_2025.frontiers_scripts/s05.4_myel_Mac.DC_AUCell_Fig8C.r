library(AUCell)
library(Seurat)
library(dplyr)

###################### gene sets
show.pathway = c("pattern recognition receptor signaling pathway",
                 "toll-like receptor signaling pathway",
                 "Fc receptor signaling pathway", 
                 "phagocytosis", 
                 "MyD88-independent toll-like receptor signaling pathway",
                 "antigen processing and presentation of endogenous peptide antigen",
                 "antigen processing and presentation of peptide antigen via MHC class I",
                 "antigen processing and presentation of endogenous peptide antigen via MHC class I",
                 "antigen processing and presentation of exogenous peptide antigen via MHC class I",
                 "antigen processing and presentation of exogenous peptide antigen",
                 "antigen processing and presentation of peptide antigen via MHC class II",
                 "antigen processing and presentation of peptide or polysaccharide antigen via MHC class II")

go = read.table("/mnt/dfc_data2/project/zhangyan/data/signatures/GO_term_gene/human_GO_term_gene.txt", sep = "\t", header = T, quote = "")
genelist = subset(go, Name %in% show.pathway)
colnames(genelist) = c("ID", "DESCRPTION", "Type", "GSEA", "SYMBOL")

genelist$DESCRPTION = factor(genelist$DESCRPTION, levels = show.pathway)
genelist = dplyr::arrange(genelist, DESCRPTION)
table(genelist$DESCRPTION)
genelist <- split(genelist, genelist$DESCRPTION)
genelist <- lapply(genelist, function(x){unique(x$SYMBOL)})
lengths(genelist)

######################### scRNAseq data
myel = readRDS("res02-myeloid_harmony_cellAnno.rds")
myel
head(myel, 2)

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(myel, group.by = "cellType", label = T)

options(repr.plot.width = 5*2, repr.plot.height = 5)
DimPlot(myel, group.by = "cellType", label = T, split.by = "group")

myel.cellType = c("M1_Mac","M2_Mac", "TREM2_Mac", "cDC1", "cDC2", "migDC", "LC")
sc = subset(myel, cellType %in% myel.cellType)
table(sc$cellType)

################# AUCell score
expr_matrix <- GetAssayData(sc, assay = "RNA", layer = "data")
dim(expr_matrix)

options(repr.plot.width = 8, repr.plot.height = 6)
cell_ranking <- AUCell_buildRankings(expr_matrix, plotStats=TRUE) 
cells_AUC <- AUCell_calcAUC(genelist, cell_ranking, aucMaxRank=nrow(cell_ranking)*0.1)
cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist=TRUE, assign=TRUE)

aucs <- as.matrix(getAUC(cells_AUC))
table(colnames(sc) == colnames(aucs))
sc@meta.data <- cbind(sc@meta.data, t(aucs))
head(sc, 2)
saveRDS(sc, file = paste0("Fig8C-AUCell_FunctionScore.rds"))
write.table(sc@meta.data, file = paste0("Fig8C-AUCell_FunctionScore.txt"), sep = "\t", quote = F)



##################### vis - heatmap (remove groups with fewer than 10 cells)
min.cells = 10

sub = subset(sc, cellType %in% myel.cellType)
sub$cellType = factor(sub$cellType, levels = myel.cellType)
sum(table(sub$cellType)) == ncol(sub)
sub$temp = paste0(sub$cellType, "|", sub$group)
sub$temp = factor(sub$temp, levels = paste0(rep(levels(sub$cellType), each=2), "|", c("Ctrl", "SS")))
sum(table(sub$cellType)) == ncol(sub)      

tab = table(sub$temp)
print(tab)
keep.grp = names(tab)[tab >= min.cells]
cat("remain: \n"); print(keep.grp)
sub = subset(sub, subset = temp %in% keep.grp)
print(split(sub("^.*\\|", "", unique(sub$temp)), sub("\\|.*$", "", unique(sub$temp))))

present.group = sort(unique(sub("^.*\\|", "", sub$temp)))
present.combo = as.vector(t(outer(levels(sub$cellType), present.group, paste, sep = "|")))
present.combo = present.combo[present.combo %in% unique(sub$temp)]   # 只保留实际存在的
sub$temp = factor(sub$temp, levels = present.combo)
sum(table(sub$temp)) == ncol(sub)

cluster = levels(sub$temp)
cat("final cluster: \n"); print(cluster)

MarkerNameVector <- show.pathway
FunctionScoreMatrix <- matrix(0,
                              ncol = length(cluster),
                              nrow = length(MarkerNameVector))
colnames(FunctionScoreMatrix) <- cluster
rownames(FunctionScoreMatrix) <- MarkerNameVector
for(ci in 1:ncol(FunctionScoreMatrix)){
    for(ri in 1:nrow(FunctionScoreMatrix)){
        FunctionVec <- tibble::as_tibble(sub@meta.data) %>% dplyr::pull(MarkerNameVector[ri])
        fv <- mean(FunctionVec[sub$temp == cluster[ci] ])
        FunctionScoreMatrix[ri, ci] <- fv
    }
}
myel.scaled <- t(apply(FunctionScoreMatrix, 1, scales::rescale, to = c(-1, 1)))
myel.scaled


my.breaks <- c(seq(-1, 0, by = 0.1), seq(0.1, 1, by = 0.1))
my.colors <- c(
    colorRampPalette(colors = c("#0571B0", "white"))(length(my.breaks) / 2),
    colorRampPalette(colors = c("white", "#D4324C"))(length(my.breaks) / 2))

ct = sub("\\|.*$", "", colnames(myel.scaled))
gap.pos = cumsum(rle(ct)$lengths)
gap.pos = gap.pos[-length(gap.pos)] 
cat("gaps_col: \n"); print(gap.pos)

#### Figure 8C
pheatmap::pheatmap(myel.scaled,
         show_colnames = T,
         show_rownames = T,
         cellheight = 15,
         cellwidth = 15,
         gaps_col = gap.pos,
         angle_col = 90,
         cluster_rows = F,
         cluster_cols = F,
         breaks = my.breaks,
         color = my.colors,
         border_color = "grey",
         fontsize = 8,
         width = 10,
         height =5, 
         filename = paste0("Fig8C-myel_DC.Mac_pathway_heatmap_min10cells.pdf"))
