library(Seurat)
library(ggplot2)

###################### load scRNAseq data
###### all cells
all.cells = readRDS("res01-all.cells_cellAnno/res01-all.cells_cellAnno.rds")
all.cells
options(repr.plot.width = 6, repr.plot.height = 5)
DimPlot(all.cells, reduction = "umap", label = T)


######### myel
myel = readRDS("res02-myeloid_harmony/res02-myeloid_harmony_cellAnno.rds")
myel
options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(myel, group.by = "cellType", label = T)

######### NKT
nk.t = readRDS("res06-NK.T_harmony/res06-NK.T_harmony_rm.mix_cellAnno.rds")
nk.t
options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(nk.t, group.by = "cellType", label = T)

######## add secType to all cells
all.cells$secType = as.character(all.cells$cellType)
all.cells$secType[ match(colnames(nk.t), colnames(all.cells)) ] = as.character(nk.t$cellType)
all.cells$secType[ match(colnames(myel), colnames(all.cells)) ] = as.character(myel$cellType)
all.cells$secType[all.cells$secType == "Cycling T" ] = "Cycling_T"
sum(table(all.cells$secType)) == ncol(all.cells)
table(all.cells$secType)

unique(all.cells$secType)
levels(all.cells$cellType)
levels(nk.t$cellType)
levels(myel$cellType)

levels = c("Basal KC", "Spinous KC", "Grandular KC", "Cycling KC", "KRT6A+ KC", "HF", 
"Melano", "Schwann", "Fibro", "SMC", "SGC", "VEC", "LEC", 
"CD4_Tn", "CD4_Tcm", "CD4_Treg", "CD4_Tcyto_GZMB", "CD4_Tfh-like", "CD4_Tex-like", 
"CD8_Tem", "CD8_Tcyto_GZMK", "CD8_Tcyto_GZMB", "gdT", "Cycling_T",
"NK_CD16hi", "NK_CD16dim",
"Plasma", 
"M1_Mac", "M2_Mac", "TREM2_Mac", "cDC1", "cDC2", "migDC", "LC", "Neutrophil", "Low_gene", 
"Mast", "Unknown", "Mix","T", "Myeloid")
table(levels)[table(levels) > 1]
setdiff(t, levels)

all.cells$secType = factor(all.cells$secType, levels = levels)
sum(table(all.cells$secType)) == ncol(all.cells)
table(all.cells$secType)
table(all.cells$sample, all.cells$secType)
saveRDS(all.cells, file = "res07-all.cells_secType/res07-all.cells_secType_upload.rds")






######### rm Mix, cycling
rm.celltype = c("Low_gene", "Unknown", "Mix", "T", "Myeloid", "Cycling_T")
remian.celltype = setdiff(levels(all.cells$secType), rm.celltype)
all.cells = subset(all.cells, secType %in% remian.celltype)
all.cells$secType = factor(all.cells$secType, levels = remian.celltype)
sum(table(all.cells$secType)) == ncol(all.cells)
all.cells
table(all.cells$secType)

# maojorType
all.cells$majorType = as.character(all.cells$secType)
all.cells$majorType[ grep("KC", all.cells$majorType) ] = "KC"
all.cells$majorType[all.cells$majorType %in% c("CD4_Tn", "CD4_Tcm", "CD4_Treg", "CD4_Tcyto_GZMB", "CD4_Tfh-like", "CD4_Tex-like", 
"CD8_Tem", "CD8_Tcyto_GZMK", "CD8_Tcyto_GZMB", "gdT", "Cycling_T") ] = "T"
all.cells$majorType[all.cells$majorType %in% c("NK_CD16hi", "NK_CD16dim") ] = "NK"
all.cells$majorType[ grep("Mac", all.cells$majorType) ] = "Mac"
all.cells$majorType[all.cells$majorType %in% c("cDC1", "cDC2", "migDC", "LC") ] = "DC"
table(all.cells$majorType)
all.cells$majorType <- factor(all.cells$majorType, levels = c("KC", "HF", "Melano", "Schwann", "Fibro", "SMC", "SGC",
                                                "VEC", "LEC", "T", "NK",   "Plasma", "Mac", "DC", "Neutrophil", "Mast"))
sum(table(all.cells$majorType)) == ncol(all.cells)
table(all.cells$group)

############ IFNG expression
gene = "IFNG"

## secType color
color = c("#19ae648e", "#74C476", "#12e315", "#4fb12b8e", "#c1f5c2", "#519a54",
                 "#E5C494", "#CDA975", "#E78AC3", "#FCCDE5", "#D94801", "#F9A46F", "#F36A25")
color.levels = c("Basal KC", "Spinous KC", "Grandular KC", "Cycling KC", "KRT6A+ KC", "HF", 
                 "Melano", "Schwann", "Fibro", "SMC", "SGC", "VEC", "LEC")
names(color) =color.levels

nkt.color = c("#FFBB78FF", "#98DF8AFF", "#FF9896FF", "#D62728FF", "#9467BDFF","#AEC7E8FF",
          "#9EDAE5FF", "#FF7F0EFF","#1F77B4FF", "#FF7F0EFF", "#2CA02CFF",
          "#C5B0D5FF", "#C49C94FF")
nkt.levels = c("CD4_Tn", "CD4_Tcm", "CD4_Treg", "CD4_Tcyto_GZMB", "CD4_Tfh-like", "CD4_Tex-like", 
              "CD8_Tem", "CD8_Tcyto_GZMK", "CD8_Tcyto_GZMB", "gdT", "Cycling_T",
              "NK_CD16hi", "NK_CD16dim")
names(nkt.color) = nkt.levels

plasma.color = c("#E6AB02")
plasma.levels = c("Plasma")
names(plasma.color) = plasma.levels

myel.color = c('#E5C494', '#FCCDE5', '#E78AC3',"#3B79A2",'#FFD92F', '#E6AB02', '#D94801', '#EF3B2C')
myel.levels = c("M1_Mac", "M2_Mac", "TREM2_Mac", "cDC1", "cDC2", "migDC", "LC", "Neutrophil")
names(myel.color) = myel.levels

mast.color = c("#10528C")
mast.levels = c("Mast")
names(mast.color) = mast.levels


all.color = c(color, nkt.color, plasma.color, myel.color, mast.color)
color = all.color[levels(all.cells$secType)]
color
print(color)

majorType.color = c("#1f78b4","#60ae43","#E5C494","#CDA975","#9C9BE9","#F09496", "brown", "#D62728FF","#C49C94FF",
                    "#DBDB8DFF", "#8491B4CC", "#4AC6AEFF", "#997950FF", "#B33941FF", "#2E8B57FF")
names(majorType.color) = c("KC", 'Sebocyte', "Melano", 'Schwann', "Fib", "SMC", "EC", "T", "NKT","NK",  "B", "Mac", "DC", 'Neutrophil', "Mast")
majorType.color

############  IFNG expression
DefaultAssay(all.cells) <- "RNA"
all.cells <- NormalizeData(all.cells)
data <- LayerData(all.cells, layer = "data")
df <- data.frame(expr = data[gene, ], group = all.cells$group, secType = all.cells$secType, majortype = all.cells$majorType)
df <- subset(df, expr != 0)

# mean expression
exp <- aggregate(df$expr, by = list(df$secType, df$majortype, df$group), FUN = mean)
colnames(exp) <- c("secType", "majortype", "group", "expr")

# expression ratio
stat <- as.data.frame(table( df$secType, df$group))
stat <- subset(stat, Freq != 0)
stat <- plyr::ddply(stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(stat) <- c("secType", "group", "freq", "ratio")
head(stat)


df <- merge(stat, exp, all = F)
dim(df)
head(df, 2)


##### Figure 8E
group.choose = "Ctrl"
sub <- subset(df, group == group.choose)
sub$secType <- factor(sub$secType, levels = levels(all.cells$secType)[ levels(all.cells$secType) %in% sub$secType ])
sub <- dplyr::arrange(sub, secType)
sub$x <- cumsum(c(0, sub$ratio[-length(sub$ratio)])) + sub$ratio/2
p <- ggplot(sub, aes(x = x, y = expr, fill = secType)) +
  scale_fill_manual(values = color[levels(sub$secType)], name = "secType", 
                    label = paste0(levels(sub$secType), " (", round(sub$ratio * 100, digits = 2) [ match(levels(sub$secType), sub$secType)], "%)")) +
  geom_bar(stat = "identity", width = sub$ratio) +
  # geom_text(aes(label = round(expr, digits = 2)),  angle = 90) + 
  theme_minimal()+
  labs(x="", y = "", title = group.choose) + 
  theme(#legend.position = "none",  
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_blank(),
        plot.title = element_text(hjust = 0.5)) + 
        # guides(fill = guide_legend(ncol = 2, byrow = FALSE)) +
        # guides(fill = "none") + 
  coord_polar(theta = "x") +  
  guides(fill = guide_legend( ncol = 2))
  #scale_x_discrete(expand = expansion(add = 0), labels = round(sub$expr, digits = 2)) +
  # theme(axis.text.x = element_text(angle = cumsum(c(90,-rep(180/20, 20))), vjust=0, hjust = 1))
p = p + annotate("text", x = sub$x, y = sub$expr+0.1, label = round(sub$expr, digits = 2), size = 4, angle = cumsum(c(90,-rep(360/(nrow(sub)-1), (nrow(sub)-1) )) ) )
#### add arcs
sub$seg.x <- cumsum(sub$ratio)
arc.df = aggregate(sub$seg.x, by = list(sub$majortype), FUN = max)
colnames(arc.df) = c("majortype", "max")
arc.df = dplyr::arrange(arc.df, max)
if(identical(arc.df$majortype, unique(sub$majortype))){
  arc.df$min = c(0, arc.df$max[-nrow(arc.df)]) + 0.001
  arc.df$text.x = (arc.df[, "max"] + arc.df[, "min"])/2
} else { print("error!") }
arc.df[, c("majortype", "min", "max", "text.x")]
for(i in 1:nrow(arc.df)){
  p <- p + annotate("segment", x = arc.df[i, "min"], xend = arc.df[i, "max"] , y = max(sub$expr)+0.3, yend = max(sub$expr)+0.3, color = majorType.color[arc.df[i, "majortype"]]) +
           annotate("text", x = arc.df[i, "text.x"], y =  max(sub$expr)+0.7, label = arc.df[i, "majortype"], color = majorType.color[arc.df[i, "majortype"]])
}
ggsave(p, file = paste0("Fig8E-", gene, "_", group.choose, "_secType_piechart.pdf"), width = 10, height = 6)
p1 = p


group.choose = "SS"
sub <- subset(df, group == group.choose)
sub$secType <- factor(sub$secType, levels = levels(all.cells$secType)[ levels(all.cells$secType) %in% sub$secType ])
sub <- dplyr::arrange(sub, secType)
sub$x <- cumsum(c(0, sub$ratio[-length(sub$ratio)])) + sub$ratio/2
p <- ggplot(sub, aes(x = x, y = expr, fill = secType)) +
  scale_fill_manual(values = color[levels(sub$secType)], name = "secType", 
                    label = paste0(levels(sub$secType), " (", round(sub$ratio * 100, digits = 2) [ match(levels(sub$secType), sub$secType)], "%)")) +
  geom_bar(stat = "identity", width = sub$ratio) +
  # geom_text(aes(label = round(expr, digits = 2)),  angle = 90) + 
  theme_minimal()+
  labs(x="", y = "", title = group.choose) + 
  theme(#legend.position = "none",  
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_blank(),
        plot.title = element_text(hjust = 0.5)) + 
        # guides(fill = guide_legend(ncol = 2, byrow = FALSE)) +
        # guides(fill = "none") + 
  coord_polar(theta = "x") +  
  guides(fill = guide_legend( ncol = 2))
  #scale_x_discrete(expand = expansion(add = 0), labels = round(sub$expr, digits = 2)) +
  # theme(axis.text.x = element_text(angle = cumsum(c(90,-rep(180/20, 20))), vjust=0, hjust = 1))
p = p + annotate("text", x = sub$x, y = sub$expr+0.1, label = round(sub$expr, digits = 2), size = 4, angle = cumsum(c(90,-rep(360/(nrow(sub)-1), (nrow(sub)-1) )) ) )
sub$seg.x <- cumsum(sub$ratio)
arc.df = aggregate(sub$seg.x, by = list(sub$majortype), FUN = max)
colnames(arc.df) = c("majortype", "max")
arc.df = dplyr::arrange(arc.df, max)
if(identical(arc.df$majortype, unique(sub$majortype))){
  arc.df$min = c(0, arc.df$max[-nrow(arc.df)]) + 0.001
  arc.df$text.x = (arc.df[, "max"] + arc.df[, "min"])/2
} else { print("error!") }
arc.df[, c("majortype", "min", "max", "text.x")]
for(i in 1:nrow(arc.df)){
  p <- p + annotate("segment", x = arc.df[i, "min"], xend = arc.df[i, "max"] , y = max(sub$expr)+0.3, yend = max(sub$expr)+0.3, color = majorType.color[arc.df[i, "majortype"]]) +
           annotate("text", x = arc.df[i, "text.x"], y =  max(sub$expr)+0.7, label = arc.df[i, "majortype"], color = majorType.color[arc.df[i, "majortype"]])
}
ggsave(p, file = paste0("Fig8E-", gene, "_", group.choose, "_secType_piechart.pdf"), width = 10, height = 6)
p2 = p

###### Figure 8E
library(patchwork)
p = p1 + p2  + plot_layout(guides = 'collect')
ggsave(p, file = paste0( "Fig8E-", gene, "_group_secType_piechart.pdf"), width = 8*2, height = 6)
options(rpr.plot.width = 8*2, repr.plot.height = 6)
p
