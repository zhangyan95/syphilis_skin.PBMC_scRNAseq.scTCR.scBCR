library(Seurat)
library(ggplot2)
library(pheatmap)

################# frontiers scRNAseq
myel_1 = readRDS("res02-myeloid_harmony/res02-myeloid_harmony_cellAnno.rds")
myel_1
head(myel_1, 2)

table(myel_1$cellType)

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(myel_1, label = T)

############## mac marker in ourData
### Figure 8A
color = c(
 '#E5C494', '#FCCDE5', '#E78AC3',"#3B79A2",'#FFD92F',# '#74C476',
 '#E6AB02', '#D94801', '#EF3B2C',  "orange","#F9A46F",
 "grey", "lightgrey","#3B79A2", "#66A0D2", "#A4A1E7", "#6264A2")
marker = c("CD14", "CD163", "CD68", 
                      "IL1B", "S100A8", "PDE4B", "RAK2", "TRAF1", "TNFAIP3",
                      "FCGR3A", "CX3CR1", "LILRA2", "LILRB1", "LST1 ",
                      "FOLR2", 
                      "FCGR2A","MS4A6A")
sub = subset(myel_1, cellType %in% c("M1_Mac", "M2_Mac", "TREM2_Mac"))
Idents(sub) = factor(sub$cellType, levels = rev(levels(sub$cellType)))
p = VlnPlot(sub, features = unlist(marker), stack  = T, fill = "ident", cols = rev(color[1:3]) ) + 
    NoLegend() + labs(y = "")+
    theme(strip.text = element_text(size = 12, hjust = 1),
          axis.text = element_text(size = 12))
ggsave(p, file = "res02-myeloid_transferData/Fig8A-ourData_marker_in_frontiers.scRNAseq.pdf", width = 8, height = 3)
options(repr.plot.width = 8, repr.plot.height = 3)
p

marker = c("CD14", "CD163", "CD68", 
                      "IL1B", "S100A8", "PDE4B", "RAK2", "TRAF1", "TNFAIP3",
                      "FCGR3A", "CX3CR1", "LILRA2", "LILRB1", "LST1 ",
                      "FOLR2", 
                      "FCGR2A","MS4A6A")
p = FeaturePlot(myel_1, features = marker,pt.size = 3,
                 cols = c("lightgrey", "red"), ncol = 5, raster = T) 
ggsave(p, file = "res02-myeloid_transferData/res1-ourData_marker_in_frontiers.scRNAseq_FeaturePlot.pdf", width = 4.5*5, height = 4*3)
options(repr.plot.width = 4.5*5, repr.plot.height = 4*3)
p
