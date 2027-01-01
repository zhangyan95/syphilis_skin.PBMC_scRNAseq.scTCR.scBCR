library(Seurat)
library(ggplot2)
library(dplyr)

################### ourData
myel_2 = readRDS("/res02-myeloid.skin_harmony/res02-myel.skin_cellAnno.rds")
myel_2
head(myel_2, 2)
table(myel_2$cellType)

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(myel_2, label = T)

############### mac marker in frontiers scRNAseq
marker = c("LYZ", "SOD2", "IL1B", "SRGN", "SLC39A8", "FTH1", 
           "SELENOP", "LILRB5", "RNASE1","STAB1", "F13A1",
           "CTSB", "CHIT1", "SPP1", "TREM2", "CTSD")
color = paletteer::paletteer_d("basetheme::royal")[c(7,  8, 10, 4, 9,  6, 2, 1,  3, 5)]
color = c(color, "grey", "lightgrey")
sub = subset(myel_2, cellType %in% c("IL1B+_Mac", "C1QB+_Mac", "FLOR2+_Mac"))
Idents(sub) = factor(sub$cellType, levels = rev(levels(sub$cellType)))
p = VlnPlot(sub, features = unlist(marker), stack  = T, fill = "ident", cols = rev(color[1:3]) ) + 
    NoLegend() + labs(y = "")+
    theme(strip.text = element_text(size = 12, hjust = 1),
          axis.text = element_text(size = 12))
ggsave(p, file = "res02-myeloid_transferData/res1-frontiers.scRNAseq_marker_in_ourData_vlnPlot.pdf", width = 8, height = 3)
options(repr.plot.width = 8, repr.plot.height = 3)
p

marker = c("SOD2", "IL1B", "SRGN", "SLC39A8", "FTH1", 
           "SELENOP", "LILRB5", "RNASE1","STAB1", "F13A1",
           "CTSB", "CHIT1", "SPP1", "TREM2", "CTSD")
myel.rm.mix_2 = subset(myel_2, cellType != "Doublets_1" & cellType != "Doublets_2")
p = FeaturePlot(myel.rm.mix_2, features = marker, pt.size = 3,
                 cols = c("lightgrey", "red"), ncol = 5, raster = T) 
ggsave(p, file = "res02-myeloid_transferData/res1-frontiers.scRNAseq_marker_in_ourData_FeaturePlot.pdf", width = 4.5*5, height = 4*3)
options(repr.plot.width = 4.5*5, repr.plot.height = 4*3)
p


######## Figure 8D
level = unlist(lapply(levels(myel.rm.mix_2$cellType), function(x){ paste0(x, "; ", c("HC", "PS", "SS")) }))
Idents(myel.rm.mix_2) = factor(gsub(paste0("skin-"), "", paste0(myel.rm.mix_2$cellType, "; ", myel.rm.mix_2$grade)), levels = level )
table(Idents(myel.rm.mix_2))

gene.list = c("IL10", "TGFB1", "IDO1", "CXCL13", "CD274")
p = DotPlot(myel.rm.mix_2, features = gene.list, scale = F) + labs(x = "", y = "")
data = p$data
data$celltype = gsub("; .*", "", data$id)
data$celltype = factor(data$celltype, levels = rev(levels(myel.rm.mix_2$cellType)))
data$grade = gsub(".*; ", "", data$id)
data$grade = factor(data$grade, levels = c("HC", "PS", "SS"))

scaled = NULL
for(gene in gene.list){
  tmp = subset(data, features.plot == gene)
  tmp = tmp[, c("celltype", "grade", "avg.exp")]
  exp = tidyr::pivot_wider(tmp, names_from = grade, values_from = avg.exp)
  exp = tibble::column_to_rownames(exp, var = "celltype")
  exp = t(apply(exp, 1, scales::rescale, to=c(-1, 1)))
  exp = tibble::rownames_to_column(as.data.frame(exp), var = "celltype")
  exp = tidyr::pivot_longer(exp, cols = !celltype, names_to = "grade", values_to = "avg.exp.row.scaled")
  exp$features.plot = gene
  scaled = rbind(scaled, exp)
}

df = merge(data, as.data.frame(scaled))
dim(df)
head(df, 2)

p = ggplot(df, aes(grade, celltype, size = pct.exp, fill = avg.exp.row.scaled)) + 
    geom_point(color = "#737373", shape=21) +
    scale_size_continuous(range = c(1, 7)) +
    scale_fill_distiller(palette = "RdPu", direction = 1) +
    theme_bw() +
    labs(x = "", y = "") +
    facet_wrap(~features.plot, ncol = 5) +
    theme(panel.grid = element_blank(),
          text = element_text(size = 20),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          strip.text = element_text(size = 20),
          strip.background = element_blank())
ggsave(p, file = "res02-myeloid_transferData/Fig8D-imm.respone.gene_in_ourData_dotplot.pdf", 
       width = 2*5, height = 4,limitsize = FALSE)

options(repr.plot.width = 2*5, repr.plot.height = 4)
p