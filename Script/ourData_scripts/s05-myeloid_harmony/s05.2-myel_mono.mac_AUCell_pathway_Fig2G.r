library(Seurat)
library(ggplot2)
library(dplyr)
library(pheatmap)

# Minimum number of cells for each cellType|grade combination; no plot if below this value
min.cells <- 10

skin = readRDS("./skin/res02-myeloid.skin_harmony/AUCell_GO/AUCell_FunctionScore.rds")
pbmc = readRDS("./pbmc/res02-myeloid.pbmc_harmony/AUCell_GO/AUCell_FunctionScore.rds")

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

skin.cellType = c("pDC", "cDC1", "cDC2", "migDC", "LC")
pbmc.cellType = c("pDC", "cDC")


############### skin
sub = subset(skin, cellType %in% skin.cellType)
sub$cellType = factor(sub$cellType, levels = skin.cellType)
sub$temp = paste0(sub$cellType, "|", gsub("skin-|pbmc-", "", sub$grade))

tab = table(sub$temp)
print(tab)
keep.grp = names(tab)[tab >= min.cells]
cat("remain: \n"); print(keep.grp)
sub = subset(sub, subset = temp %in% keep.grp)
cat("remain celltype_group: \n")
print(split(sub("^.*\\|", "", unique(sub$temp)), sub("\\|.*$", "", unique(sub$temp))))

present.grade = sort(unique(sub("^.*\\|", "", sub$temp)))
present.combo = as.vector(t(outer(levels(sub$cellType), present.grade, paste, sep = "|")))
present.combo = present.combo[present.combo %in% unique(sub$temp)]
sub$temp = factor(sub$temp, levels = present.combo)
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
write.csv(FunctionScoreMatrix, file = "Fig2G-10cells_skin_dc_pathway_heatmap.csv")

skin.scaled <- t(apply(FunctionScoreMatrix, 1, scales::rescale, to = c(-1, 1)))
skin.scaled[1:4, 1:5]
write.csv(skin.scaled, file = "Fig2G-10cells_skin_dc_pathway_heatmap_scale.csv")


############### pbmc
sub = subset(pbmc, cellType %in% pbmc.cellType)
sub$cellType = factor(sub$cellType, levels = pbmc.cellType)
sub$temp = paste0(sub$cellType, "|", gsub("pbmc-|pbmc-", "", sub$grade))

tab = table(sub$temp)
print(tab)
keep.grp = names(tab)[tab >= min.cells]
cat("remain: \n"); print(keep.grp)
sub = subset(sub, subset = temp %in% keep.grp)
cat("remain celltype_group: \n")
print(split(sub("^.*\\|", "", unique(sub$temp)), sub("\\|.*$", "", unique(sub$temp))))

present.grade = sort(unique(sub("^.*\\|", "", sub$temp)))
present.combo = as.vector(t(outer(levels(sub$cellType), present.grade, paste, sep = "|")))
present.combo = present.combo[present.combo %in% unique(sub$temp)]
sub$temp = factor(sub$temp, levels = present.combo)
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
write.csv(FunctionScoreMatrix, file = "Fig2G-10cells_pbmc_dc_pathway_heatmap.csv")

pbmc.scaled <- t(apply(FunctionScoreMatrix, 1, scales::rescale, to = c(-1, 1)))
pbmc.scaled[1:5, 1:5]
write.csv(pbmc.scaled, file = "Fig2G-10cells_pbmc_dc_pathway_heatmap_scale.csv")



scale = cbind(skin.scaled, pbmc.scaled)

my.breaks <- c(seq(-1, 0, by = 0.1), seq(0.1, 1, by = 0.1))
my.colors <- c(
    colorRampPalette(colors = c("#6DCCFD", "white"))(length(my.breaks) / 2),
    colorRampPalette(colors = c("white", "#FD9AA0"))(length(my.breaks) / 2))


ct = sub("\\|.*$", "", colnames(scale))
gap.pos = cumsum(rle(ct)$lengths)
gap.pos = gap.pos[-length(gap.pos)]
cat("gaps_col: \n"); print(gap.pos)

pheatmap::pheatmap(scale,
         show_colnames = T,
         show_rownames = T,
         cellheight = 15,
         cellwidth = 15,
         gaps_col = gap.pos,
         angle_col = 0,
         cluster_rows = F,
         cluster_cols = F,
         breaks = my.breaks,
         color = my.colors,
         border_color = "grey",
         fontsize = 8)

pheatmap::pheatmap(scale,
         show_colnames = T,
         show_rownames = T,
         cellheight = 15,
         cellwidth = 15,
         gaps_col = gap.pos,
         angle_col = 0,
         cluster_rows = F,
         cluster_cols = F,
         breaks = my.breaks,
         color = my.colors,
         border_color = "grey",
         fontsize = 8,
         width = 15,
         height = 6.5,
         filename = paste0("Fig2G-10cells_skin.pbmc_dc_pathway_heatmap.pdf"))


