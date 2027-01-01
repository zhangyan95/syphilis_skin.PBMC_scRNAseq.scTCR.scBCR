library(Seurat)
library(ggplot2)
library(RColorBrewer)
library(plyr)
library(tidyr)
library(ggalluvial)

############ INGF expression of skin
tissue = "skin"
gene = "IFNG"

sc = readRDS(paste0("res08-all.cells_secType_v2/skin_secType_rm.mix.rds"))
table(sc$cellType)
table(sc$grade)
table(sc$tissue_grade)
table(sc$secType)

sc = subset(sc, secType != "Cycling")
sc$secType = factor(sc$secType, levels = setdiff(levels(sc$secType), "Cycling"))
table(sc$secType)

# majorType
sc$majorType = as.character(sc$secType)
sc$majorType[ grep("KC", sc$majorType) ] = "KC"
sc$majorType[ grep("Fib", sc$majorType) ] = "Fib"
sc$majorType[ grep("EC", sc$majorType) ] = "EC"
sc$majorType[sc$majorType %in% c('CD4_naive', 'CD4_memory',  'CD4_cyto_GZMB', 'CD4_Tfh',  'Treg', 
           'CD8_naive', 'CD8_cyto_GZMB',  'CD8_cyto_GZMK', 'Tex','MAIT','gdT') ] = "T"
sc$majorType[sc$majorType %in% c("NK_CD16di", "NK_CD16hi") ] = "NK"
sc$majorType[sc$majorType %in% c("Naive_B", "Memory_B", "Plasma") ] = "B"
sc$majorType[ grep("Mac", sc$majorType) ] = "Mac"
sc$majorType[sc$majorType %in% c("pDC", "cDC1", "cDC2", "migDC", "LC") ] = "DC"
table(sc$majorType)
sc$majorType <- factor(sc$majorType, levels = c("KC", "Sebocyte", "Melano", "Schwann", "Fib", "SMC", 
                                                "EC","T", "NKT","NK",   "B", "Mac", "DC", "Neutrophil", "Mast"))
sum(table(sc$majorType)) == ncol(sc)
 

# secType color
kc.levels = c("Basal_KC", "Spinous_KC", "Supraspinous_KC", "Glandular_KC", 
             "Follicular_KC", "Cycling_KC", "Sebocyte")
kc.color = c("#8acc72","#aadbf4", "#caa2f4","#6a3d9a","#4dc2a3", "#1f78b4","#60ae43")
names(kc.color) = kc.levels

melano.color = c('#E5C494',"#CDA975")
names(melano.color) = c("Melano", "Schwann")

fib.color = c("#F5AB5E", "#5F97C6", "#F09496", "#9C9BE9", "#AFC778", "#EFD8B9")
fib.levels = c("FNDC1+_Fib","CRABP1+_Fib", "APOC1+_Fib",  "CLDN1+_Fib","CXCL3+_Fib","Cycling_Fib")
names(fib.color) = fib.levels

smc.color = c('#FCCDE5')
names(smc.color) = c("SMC")

vec.color = c('#FDB462',  "#AB82FF", "#C77CFF","#90EE90","#7CAE00","#00BFC4", "brown")
vec.levels = c("A_VEC", "C1_VEC", "C2_VEC", "P1_VEC", "P2_VEC", "V_VEC", "Cycling_VEC")
names(vec.color) = vec.levels

lec.color = c('#E6AB02')
names(lec.color) = c("LEC")

nkt.color = c("#FFBB78FF", "#98DF8AFF", "#1F77B4FF", "#D62728FF", "#AEC7E8FF", 
          "#FF7F0EFF", "#9EDAE5FF","#FF9896FF",  "#9467BDFF",
          "#2CA02CFF","#C5B0D5FF", "#C49C94FF", 
          "#DBDB8DFF", "#F7B6D2FF", "#E377C2FF")
nkt.levels = c("CD4_naive", "CD4_memory", "CD4_cyto_GZMB", "CD4_Tfh", "Treg", 
               "CD8_naive","CD8_cyto_GZMB", "CD8_cyto_GZMK", "Tex","MAIT", 
               "gdT","NKT", "NK_CD16hi", "NK_CD16di")
names(nkt.color) = nkt.levels

library(ggsci)
Bcell.color = c(pal_npg("nrc", alpha = 0.8)(8)[c( 6,2,5)])
Bcell.levels = c( 'Naive_B', 'Memory_B', 'Plasma')
names(Bcell.color) = Bcell.levels

myel.pbmc.color = as.character(paletteer::paletteer_d("basetheme::clean")[c(1,5,2,4,6,3)])
myel.pbmc.levels = c("cMo",  "ncMo", "cDC", "pDC", "HSPC", "Mega")
names(myel.pbmc.color) = myel.pbmc.levels

myel.skin.color = as.character(paletteer::paletteer_d("basetheme::royal")[c(7,  8, 10, 4, 9,  6, 2, 1,  3, 5)])
myel.skin.levels = c("IL1B+_Mac", "C1QB+_Mac", "FLOR2+_Mac",  "pDC","cDC1", "cDC2", "migDC","LC","Neutrophil","Mast")
names(myel.skin.color) = myel.skin.levels

all.color = c(kc.color, melano.color , fib.color, smc.color, vec.color,lec.color, nkt.color, Bcell.color, myel.skin.color)
color = all.color[levels(sc$secType)]
color

print(color)

majorType.color = c(
  brewer.pal(9,"Greens")[6], '#E5C494',"#CDA975", brewer.pal(8,"Set2")[c(7,4)] , brewer.pal(9, "Set1")[8],  brewer.pal(8,"Dark2")[6], 
  brewer.pal(9,"Reds")[8], brewer.pal(9,"Reds")[6], brewer.pal(9,"Reds")[5], brewer.pal(9,"Oranges")[6], 
  brewer.pal(9,"Blues")[5], brewer.pal(9,"Blues")[7], brewer.pal(9,"Purples")[7])

majorType.color = c("#1f78b4","#60ae43","#E5C494","#CDA975","#9C9BE9","#F09496", "brown", "#D62728FF","#C49C94FF",
                    "#DBDB8DFF", "#8491B4CC", "#4AC6AEFF", "#997950FF", "#B33941FF", "#2E8B57FF")
names(majorType.color) = c("KC", 'Sebocyte', "Melano", 'Schwann', "Fib", "SMC", "EC", "T", "NKT","NK",  "B", "Mac", "DC", 'Neutrophil', "Mast")
majorType.color


############  IFNG expression
DefaultAssay(sc) <- "RNA"
sc <- NormalizeData(sc)
data <- LayerData(sc, layer = "data")
df <- data.frame(expr = data[gene, ], grade = sc$grade, secType = sc$secType, majortype = sc$majorType)
df <- subset(df, expr != 0)

# mean expression
exp <- aggregate(df$expr, by = list(df$secType, df$majortype, df$grade), FUN = mean)
colnames(exp) <- c("secType", "majortype", "grade", "expr")

# expression ratio
stat <- as.data.frame(table( df$secType, df$grade))
stat <- subset(stat, Freq != 0)
stat <- plyr::ddply(stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(stat) <- c("secType", "grade", "freq", "ratio")
head(stat)

df <- merge(stat, exp, all = F)
dim(df)
print(df)

#####  Figure 3C
grade.choose = "HC"
sub <- subset(df, grade == grade.choose)
sub$secType <- factor(sub$secType, levels = levels(sc$secType)[ levels(sc$secType) %in% sub$secType ])
sub <- dplyr::arrange(sub, secType)
sub$x <- cumsum(c(0, sub$ratio[-length(sub$ratio)])) + sub$ratio/2
p <- ggplot(sub, aes(x = x, y = expr, fill = secType)) +
  scale_fill_manual(values = color[levels(sub$secType)], name = "secType", 
                    label = paste0(levels(sub$secType), " (", round(sub$ratio * 100, digits = 2) [ match(levels(sub$secType), sub$secType)], "%)")) +
  geom_bar(stat = "identity", width = sub$ratio) +
  # geom_text(aes(label = round(expr, digits = 2)),  angle = 90) + 
  theme_minimal()+
  labs(x="", y = "", title = grade.choose) + 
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
ggsave(p, file = paste0("Fig3C-", tissue, "_", gene, "_", grade.choose, "_secType_piechart.pdf"), width = 10, height = 6)
p1 = p


grade.choose = "PS"
sub <- subset(df, grade == grade.choose)
sub$secType <- factor(sub$secType, levels = levels(sc$secType)[ levels(sc$secType) %in% sub$secType ])
sub <- dplyr::arrange(sub, secType)
sub$x <- cumsum(c(0, sub$ratio[-length(sub$ratio)])) + sub$ratio/2
p <- ggplot(sub, aes(x = x, y = expr, fill = secType)) +
  scale_fill_manual(values = color[levels(sub$secType)], name = "secType", 
                    label = paste0(levels(sub$secType), " (", round(sub$ratio * 100, digits = 2) [ match(levels(sub$secType), sub$secType)], "%)")) +
  geom_bar(stat = "identity", width = sub$ratio) +
  # geom_text(aes(label = round(expr, digits = 2)),  angle = 90) + 
  theme_minimal()+
  labs(x="", y = "", title = grade.choose) + 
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
ggsave(p, file = paste0("Fig3C-", tissue, "_", gene, "_", grade.choose, "_secType_piechart.pdf"), width = 10, height = 6)
p2 = p


grade.choose = "SS"
sub <- subset(df, grade == grade.choose)
sub$secType <- factor(sub$secType, levels = levels(sc$secType)[ levels(sc$secType) %in% sub$secType ])
sub <- dplyr::arrange(sub, secType)
sub$x <- cumsum(c(0, sub$ratio[-length(sub$ratio)])) + sub$ratio/2
p <- ggplot(sub, aes(x = x, y = expr, fill = secType)) +
  scale_fill_manual(values = color[levels(sub$secType)], name = "secType", 
                    label = paste0(levels(sub$secType), " (", round(sub$ratio * 100, digits = 2) [ match(levels(sub$secType), sub$secType)], "%)")) +
  geom_bar(stat = "identity", width = sub$ratio) +
  # geom_text(aes(label = round(expr, digits = 2)),  angle = 90) + 
  theme_minimal()+
  labs(x="", y = "", title = grade.choose) + 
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
ggsave(p, file = paste0("Fig3C-", tissue, "_", gene, "_", grade.choose, "_secType_piechart.pdf"), width = 10, height = 6)
p3 = p

# Figure 3C
library(patchwork)
p = p1 + p2 + p3 + plot_layout(guides = 'collect')
ggsave(p, file = paste0("Fig3C-", tissue, "_", gene, "_grade_secType_piechart.pdf"), width = 8*3, height = 6)
options(rpr.plot.width = 8*3, repr.plot.height = 6)
p



############# Proportions of secType in skin samples
# Figure S4A
sc$sample = factor(sc$sample, levels = unique(sc$sample))
sum(table(sc$sample)) == ncol(sc)
sc.stat = as.data.frame(table(sc$secType, sc$sample))
sc.stat.prop = ddply(sc.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(sc.stat.prop)[1:2] <- c("cluster", "group")
head(sc.stat.prop, 2)
p = ggplot(sc.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = color)+ 
            theme_bw()+
            labs(x="", y = "Percent in Immune cells (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res09-IFNG_expr_piechart/FigS4A-skin_prop_sample.pdf", width = 12, height = 6)
options(repr.plot.width = 12, repr.plot.height = 6)
p

### Figure S4A - exclude KC cells
sub = subset(sc, cellType != "KC")
table(sub$secType)

sub$sample = factor(sub$sample, levels = unique(sub$sample))
sum(table(sub$sample)) == ncol(sub)
sub.stat = as.data.frame(table(sub$secType, sub$sample))
sub.stat.prop = ddply(sub.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(sub.stat.prop)[1:2] <- c("cluster", "group")
head(sub.stat.prop, 2)

p = ggplot(sub.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = color)+ 
            theme_bw()+
            labs(x="", y = "Percent (exclude KC) (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res09-IFNG_expr_piechart/FigS4A-skin_prop_sample_rm.KC.pdf", width = 12, height = 6)
options(repr.plot.width = 12, repr.plot.height = 6)
p


### Figure S4A - only immune cells
imm.celltype = c('CD4_naive', 'CD4_memory',  'CD4_cyto_GZMB', 'CD4_Tfh',  'Treg', 
           'CD8_naive', 'CD8_cyto_GZMB',  'CD8_cyto_GZMK', 'Tex','MAIT','gdT',
           'NKT', 'NK_CD16hi', 'NK_CD16di', 
           'Naive_B', 'Memory_B', 'Plasma',
           'IL1B+_Mac', 'C1QB+_Mac', 'FLOR2+_Mac',
           'pDC', 'cDC1', 'cDC2', 'migDC', 'LC', 'Neutrophil', 'Mast')
sub = subset(sc, secType %in% imm.celltype)
table(sub$secType)
sub$sample = factor(sub$sample, levels = unique(sub$sample))
sum(table(sub$sample)) == ncol(sub)

sub.stat = as.data.frame(table(sub$secType, sub$sample))
sub.stat.prop = ddply(sub.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(sub.stat.prop)[1:2] <- c("cluster", "group")
head(sub.stat.prop, 2)

p = ggplot(sub.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = color)+ 
            theme_bw()+
            labs(x="", y = "Percent in immune cells (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res09-IFNG_expr_piechart/FigS4A-skin_prop_sample_imm.pdf", width = 12, height = 6)
options(repr.plot.width = 12, repr.plot.height = 6)
p



######### IFNG expression of PBMC
tissue = "PBMC"
gene = "IFNG"

sc = readRDS(paste0("res08-all.cells_secType_v2//PBMC_secType_rm.mix.rds"))
table(sc$cellType)
table(sc$grade)
table(sc$tissue_grade)
table(sc$secType)

sc = subset(sc, secType != "Cycling")
sc$secType = factor(sc$secType, levels = setdiff(levels(sc$secType), "Cycling"))
table(sc$secType)

levels = c("CD4_naive", "CD4_memory", "CD4_cyto_GZMB", "CD4_Tfh", "Treg",
           "CD8_naive", "CD8_cyto_GZMB", "CD8_cyto_GZMK", "Tex", "MAIT", "gdT",
           "NKT", "NK_CD16hi", "NK_CD16di", 
           "Naive_B", "Memory_B", "Plasma",
           "cMo", "ncMo", "pDC", "cDC", "HSPC", "Mega")
sc$secType = factor(sc$secType, levels = levels)
sum(table(sc$secType)) == ncol(sc)
table(sc$secType)

### majorType
sc$majorType = as.character(sc$secType)
sc$majorType[sc$majorType %in% c('CD4_naive', 'CD4_memory',  'CD4_cyto_GZMB', 'CD4_Tfh',  'Treg', 
           'CD8_naive', 'CD8_cyto_GZMB',  'CD8_cyto_GZMK', 'Tex','MAIT','gdT') ] = "T"
sc$majorType[sc$majorType %in% c("NK_CD16di", "NK_CD16hi") ] = "NK"
sc$majorType[sc$majorType %in% c("Naive_B", "Memory_B", "Plasma") ] = "B"
sc$majorType[ grep("Mo", sc$majorType) ] = "Mono"
sc$majorType[sc$majorType %in% c("pDC", "cDC") ] = "DC"
table(sc$majorType)
sc$majorType <- factor(sc$majorType, levels = c("T", "NKT","NK",   "B", "Mono", "DC", "HSPC", "Mega"))
sum(table(sc$majorType)) == ncol(sc)

### secType color
nkt.color = c("#FFBB78FF", "#98DF8AFF", "#1F77B4FF", "#D62728FF", "#AEC7E8FF", 
          "#FF7F0EFF", "#9EDAE5FF","#FF9896FF",  "#9467BDFF",
          "#2CA02CFF","#C5B0D5FF", "#C49C94FF", 
          "#DBDB8DFF", "#F7B6D2FF", "#E377C2FF")
nkt.levels = c("CD4_naive", "CD4_memory", "CD4_cyto_GZMB", "CD4_Tfh", "Treg", 
               "CD8_naive","CD8_cyto_GZMB", "CD8_cyto_GZMK", "Tex","MAIT", 
               "gdT","NKT", "NK_CD16hi", "NK_CD16di")
names(nkt.color) = nkt.levels

library(ggsci)
Bcell.color = c(pal_npg("nrc", alpha = 0.8)(8)[c( 6,2,5)])
Bcell.levels = c( 'Naive_B', 'Memory_B', 'Plasma')
names(Bcell.color) = Bcell.levels

myel.pbmc.color = as.character(paletteer::paletteer_d("basetheme::clean")[c(1,5,2,4,6,3)])
myel.pbmc.levels = c("cMo",  "ncMo", "cDC", "pDC", "HSPC", "Mega")
names(myel.pbmc.color) = myel.pbmc.levels

myel.skin.color = as.character(paletteer::paletteer_d("basetheme::royal")[c(7,  8, 10, 4, 9,  6, 2, 1,  3, 5)])
myel.skin.levels = c("IL1B+_Mac", "C1QB+_Mac", "FLOR2+_Mac",  "pDC","cDC1", "cDC2", "migDC","LC","Neutrophil","Mast")
names(myel.skin.color) = myel.skin.levels

all.color = c(nkt.color, Bcell.color, myel.pbmc.color)
color = all.color[levels(sc$secType)]
color
print(color)

majorType.color = c(
  brewer.pal(9,"Greens")[6], '#E5C494',"#CDA975", brewer.pal(8,"Set2")[c(7,4)] , brewer.pal(9, "Set1")[8],  brewer.pal(8,"Dark2")[6], 
  brewer.pal(9,"Reds")[8], brewer.pal(9,"Reds")[6], brewer.pal(9,"Reds")[5], brewer.pal(9,"Oranges")[6], 
  brewer.pal(9,"Blues")[5], brewer.pal(9,"Blues")[7], brewer.pal(9,"Purples")[7])

majorType.color = c("#D62728FF","#C49C94FF","#DBDB8DFF", 
                    "#8491B4CC", "#B276B2FF", "#FAA43AFF" , "#8D4B08FF",   "#60BD68FF" )
names(majorType.color) = c( "T", "NKT","NK",  "B", "Mono", "DC",  "HSPC", "Mega")
majorType.color

############  IFNG expression
DefaultAssay(sc) <- "RNA"
sc <- NormalizeData(sc)
data <- LayerData(sc, layer = "data")
df <- data.frame(expr = data[gene, ], grade = sc$grade, secType = sc$secType, majortype = sc$majorType)
df <- subset(df, expr != 0)

# mean expression
exp <- aggregate(df$expr, by = list(df$secType, df$majortype, df$grade), FUN = mean)
colnames(exp) <- c("secType", "majortype", "grade", "expr")

# expression ratio
stat <- as.data.frame(table( df$secType, df$grade))
stat <- subset(stat, Freq != 0)
stat <- plyr::ddply(stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(stat) <- c("secType", "grade", "freq", "ratio")
head(stat)

df <- merge(stat, exp, all = F)
dim(df)
head(df, 2)

#### Figure 3C
grade.choose = "HC"
sub <- subset(df, grade == grade.choose)
sub$secType <- factor(sub$secType, levels = levels(sc$secType)[ levels(sc$secType) %in% sub$secType ])
sub <- dplyr::arrange(sub, secType)
sub$x <- cumsum(c(0, sub$ratio[-length(sub$ratio)])) + sub$ratio/2
p <- ggplot(sub, aes(x = x, y = expr, fill = secType)) +
  scale_fill_manual(values = color[levels(sub$secType)], name = "secType", 
                    label = paste0(levels(sub$secType), " (", round(sub$ratio * 100, digits = 2) [ match(levels(sub$secType), sub$secType)], "%)")) +
  geom_bar(stat = "identity", width = sub$ratio) +
  # geom_text(aes(label = round(expr, digits = 2)),  angle = 90) + 
  theme_minimal()+
  labs(x="", y = "", title = grade.choose) + 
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
ggsave(p, file = paste0("Fig3C-", tissue, "_", gene, "_", grade.choose, "_secType_piechart.pdf"), width = 10, height = 6)
p1 = p

grade.choose = "PS"
sub <- subset(df, grade == grade.choose)
sub$secType <- factor(sub$secType, levels = levels(sc$secType)[ levels(sc$secType) %in% sub$secType ])
sub <- dplyr::arrange(sub, secType)
sub$x <- cumsum(c(0, sub$ratio[-length(sub$ratio)])) + sub$ratio/2
p <- ggplot(sub, aes(x = x, y = expr, fill = secType)) +
  scale_fill_manual(values = color[levels(sub$secType)], name = "secType", 
                    label = paste0(levels(sub$secType), " (", round(sub$ratio * 100, digits = 2) [ match(levels(sub$secType), sub$secType)], "%)")) +
  geom_bar(stat = "identity", width = sub$ratio) +
  # geom_text(aes(label = round(expr, digits = 2)),  angle = 90) + 
  theme_minimal()+
  labs(x="", y = "", title = grade.choose) + 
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
ggsave(p, file = paste0(tissue, "_", gene, "_", grade.choose, "_secType_piechart.pdf"), width = 10, height = 6)
p2 = p


grade.choose = "SS"
sub <- subset(df, grade == grade.choose)
sub$secType <- factor(sub$secType, levels = levels(sc$secType)[ levels(sc$secType) %in% sub$secType ])
sub <- dplyr::arrange(sub, secType)
sub$x <- cumsum(c(0, sub$ratio[-length(sub$ratio)])) + sub$ratio/2
p <- ggplot(sub, aes(x = x, y = expr, fill = secType)) +
  scale_fill_manual(values = color[levels(sub$secType)], name = "secType", 
                    label = paste0(levels(sub$secType), " (", round(sub$ratio * 100, digits = 2) [ match(levels(sub$secType), sub$secType)], "%)")) +
  geom_bar(stat = "identity", width = sub$ratio) +
  # geom_text(aes(label = round(expr, digits = 2)),  angle = 90) + 
  theme_minimal()+
  labs(x="", y = "", title = grade.choose) + 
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
ggsave(p, file = paste0(tissue, "_", gene, "_", grade.choose, "_secType_piechart.pdf"), width = 10, height = 6)
p3 = p

### Figure 3C
library(patchwork)
p = p1 + p2 + p3 + plot_layout(guides = 'collect')
ggsave(p, file = paste0("Fig3C-", tissue, "_", gene, "_grade_secType_piechart.pdf"), width = 8*3, height = 6)



###### Proportions of secType in PBMC samples
# Figure S4A
sc$sample = factor(sc$sample, levels = unique(sc$sample))
sum(table(sc$sample)) == ncol(sc)

sc.stat = as.data.frame(table(sc$secType, sc$sample))
sc.stat.prop = ddply(sc.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(sc.stat.prop)[1:2] <- c("cluster", "group")
head(sc.stat.prop, 2)

p = ggplot(sc.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = color)+ 
            theme_bw()+
            labs(x="", y = "Percent in Immune cells (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res09-IFNG_expr_piechart/FigS4A-pbmc_prop_sample.pdf", width = 9, height = 6)

options(repr.plot.width = 9, repr.plot.height = 6)
p



