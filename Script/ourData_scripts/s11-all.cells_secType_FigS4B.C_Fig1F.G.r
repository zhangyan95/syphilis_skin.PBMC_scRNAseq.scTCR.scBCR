library(Seurat)
library(ggplot2)
library(plyr)
library(tidyr)
library(ggplot2)
library(ggalluvial)

################ load scRNAseq data
### all cells
all.cells = readRDS("res01-all.cells_cellAnno/res01-all.cells_cellAnno.rds")
all.cells

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(all.cells, group.by = "cellType", label = T)

table(all.cells$sample, all.cells$cellType)
df = table(all.cells$sample, all.cells$cellType)
write.csv(df, file = "all.cells_cellType_cell.number.csv")



####### KC
kc = readRDS("res05-KC_harmony/res05-KC_harmony_cellAnno.rds")
kc

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(kc, group.by = "cellType", label = T)

kc$cellType = as.character(kc$cellType)
kc$cellType [kc$cellType %in% c("Mix_1")] = "Mix"

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(kc, group.by = "cellType", label = T)

table(kc$cellType)
df = table(kc$sample, kc$cellType)
df
write.csv(df, file = "KC_cellType_cell.number.csv")



##### fibro
fibro = readRDS("res06-fibro_harmony/res06-fibro_harmony_cellAnno.rds")
fibro

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(fibro, group.by = "cellType", label = T)

fibro$cellType = as.character(fibro$cellType)
fibro$cellType [fibro$cellType == "High_MT"] = "High_MT_Fib"
fibro$cellType [fibro$cellType %in% c("Mix_1", "Mix_2", "Mix_3", "Mix_4")] = "Mix"

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(fibro, group.by = "cellType", label = T)

table(fibro$cellType)
df = table(fibro$sample, fibro$cellType)
df
write.csv(df, file = "Fib_cellType_cell.number.csv")



##### VEC
vec = readRDS("res07-VEC_harmony/res07-VEC_cellAnno.rds")
vec

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(vec, group.by = "cellType", label = T)

vec$cellType = paste0(as.character(vec$cellType), "_VEC")
vec$cellType [ vec$cellType == "Cycling_VEC_VEC"] = "Cycling_VEC"
vec$cellType [ vec$cellType == "Mix_1_VEC"] = "Mix"
vec$cellType [ vec$cellType == "Mix_2_VEC"] = "Mix"
vec$cellType [ vec$cellType == "Mix_3_VEC"] = "Mix"
vec$cellType [ vec$cellType == "Mix_4_VEC"] = "Mix"
options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(vec, group.by = "cellType", label = T)

table(vec$cellType)

df = table(vec$sample, vec$cellType)
df
write.csv(df, file = "VEC_cellType_cell.number.csv")



##### myel.skin
myel.skin = readRDS("res02-myeloid.skin_harmony/res02-myel.skin_harmony_cellAnno.rds")
myel.skin

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(myel.skin, group.by = "cellType", label = T)

myel.skin$cellType = as.character(myel.skin$cellType)
myel.skin$cellType [ myel.skin$cellType == "Doublets_1"] = "Mix"
myel.skin$cellType [ myel.skin$cellType == "Doublets_2"] = "Mix"
options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(myel.skin, group.by = "cellType", label = T)

table(myel.skin$cellType)
df = table(myel.skin$sample, myel.skin$cellType)
df
write.csv(df, file = "myel.skin_cellType_cell.number.csv")

##### myel.pbmc
myel.pbmc = readRDS("res02-myeloid.pbmc_harmony/res02-myeloid.pbmc_harmony_cellAnno.rds")
myel.pbmc

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(myel.pbmc, group.by = "cellType", label = T)

myel.pbmc$cellType = as.character(myel.pbmc$cellType)
myel.pbmc$cellType [ myel.pbmc$cellType == "Doublets_1"] = "Mix"
myel.pbmc$cellType [ myel.pbmc$cellType == "Doublets_2"] = "Mix"
options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(myel.pbmc, group.by = "cellType", label = T)

table(myel.pbmc$cellType)
df = table(myel.pbmc$sample, myel.pbmc$cellType)
df
write.csv(df, file = "myel.pbmc_cellType_cell.number.csv")


######### NK/T
nk.t = readRDS("res03-NK.T_harmony/res03-NK.T_harmony_cellAnno.rds")
nk.t

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(nk.t, group.by = "cellType", label = T)

table(nk.t$cellType)
df = table(nk.t$sample, nk.t$cellType)
df
write.csv(df, file = "nk.t_cellType_cell.number.csv")



##### Bcell
Bcell = readRDS("res04-Bcell_harmony/res04-Bcell_cellAnno.rds")
Bcell

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(Bcell, group.by = "cellType", label = T)

table(Bcell$cellType)
df = table(Bcell$sample, Bcell$cellType)
df
write.csv(df, file = "Bcell_cellType_cell.number.csv")



##### add secType to all cells
all.cells$secType = as.character(all.cells$cellType)
all.cells$secType[ match(colnames(kc), colnames(all.cells)) ] = as.character(kc$cellType)
all.cells$secType[ match(colnames(fibro), colnames(all.cells)) ] = as.character(fibro$cellType)
all.cells$secType[ match(colnames(vec), colnames(all.cells)) ] = as.character(vec$cellType)
all.cells$secType[ match(colnames(nk.t), colnames(all.cells)) ] = as.character(nk.t$cellType)
all.cells$secType[ match(colnames(Bcell), colnames(all.cells)) ] = as.character(Bcell$cellType)
all.cells$secType[ match(colnames(myel.skin), colnames(all.cells)) ] = as.character(myel.skin$cellType)
all.cells$secType[ match(colnames(myel.pbmc), colnames(all.cells)) ] = as.character(myel.pbmc$cellType)
sum(table(all.cells$secType)) == ncol(all.cells)
table(all.cells$secType)

levels = c('Basal_KC', 'Spinous_KC', 'Supraspinous_KC', 'Glandular_KC', 'Follicular_KC', 
           'Cycling_KC', 'Sebocyte', 
           'Melano', 'Schwann', 
           'FNDC1+_Fib', 'CRABP1+_Fib','APOC1+_Fib','CLDN1+_Fib',  'CXCL3+_Fib',
           'Cycling_Fib',  
           'SMC', 
           'A_VEC','C1_VEC', 'C2_VEC',  'P1_VEC', 'P2_VEC', 'V_VEC', 'Cycling_VEC',
           'LEC',
           'CD4_naive', 'CD4_memory',  'CD4_cyto_GZMB', 'CD4_Tfh',  'Treg', 
           'CD8_naive', 'CD8_cyto_GZMB',  'CD8_cyto_GZMK', 'Tex','MAIT','gdT',
           'NKT', 'NK_CD16hi', 'NK_CD16di', 
           'Naive_B', 'Memory_B', 'Plasma',
           'IL1B+_Mac', 'FCGR3A+_Mac', 'FLOR2+_Mac',
           'pDC', 'cDC1', 'cDC2', 'migDC', 'LC', 'Neutrophil', 'Mast', 
           'cMo', 'ncMo', 'cDC',  'HSPC', 'Mega',
           'Cycling', 
           'High_MT_Fib', 'High_MT_NK.T', 'Unknown_VEC',
           'Doublets', 'Mix', 'KC', 'Fibro',"B")
table(levels)[table(levels) > 1]
setdiff(t, levels)

all.cells$secType = factor(all.cells$secType, levels = levels)
sum(table(all.cells$secType)) == ncol(all.cells)
table(all.cells$secType)

table(all.cells$sample, all.cells$secType)
all.cells
saveRDS(all.cells, file = "res08-all.cells_secType/res08-all.cells_secType.rds")













###### remove Mix cells/doublets
rm.celltype = c("High_MT_Fib", "High_MT_NK.T", "Unknown_VEC", "Doublets", "Mix", "KC", "Fibro", "B")
choose.celltype = setdiff(levels(all.cells$secType), rm.celltype)
choose.celltype

sub = subset(all.cells, secType %in% choose.celltype & tissue == "skin")
sub$secType = factor(sub$secType, levels = intersect(levels, unique(sub$secType)))
sum(table(sub$secType)) == ncol(sub)
table(sub$tissue, sub$secType)
saveRDS(sub, file = "res08-all.cells_secType/res08-skin_secType_rm.mix.rds")

sub = subset(all.cells, secType %in% choose.celltype & tissue == "PBMC")
sub$secType = factor(sub$secType, levels = intersect(levels, unique(sub$secType)))
sum(table(sub$secType)) == ncol(sub)
table(sub$tissue, sub$secType)
saveRDS(sub, file = "res08-all.cells_secType/res08-PBMC_secType_rm.mix.rds")





###########################  immune cell proportions
imm.celltype = c('CD4_naive', 'CD4_memory',  'CD4_cyto_GZMB', 'CD4_Tfh',  'Treg', 
           'CD8_naive', 'CD8_cyto_GZMB',  'CD8_cyto_GZMK', 'Tex','MAIT','gdT',
           'NKT', 'NK_CD16hi', 'NK_CD16di', 
           'Naive_B', 'Memory_B', 'Plasma',
           'IL1B+_Mac', 'C1QB+_Mac', 'FLOR2+_Mac',
           'pDC', 'cDC1', 'cDC2', 'migDC', 'LC', 'Neutrophil', 'Mast', 
           'cMo', 'ncMo', 'cDC',  'HSPC', 'Mega')

# nkt.color = c("#FFBB78FF", "#C5B0D5FF", "#1F77B4FF", "#D62728FF", "#AEC7E8FF", 
#           "#FF7F0EFF", "#9EDAE5FF","#FF9896FF",  "#9467BDFF","#98DF8AFF",
#            "#2CA02CFF","#C49C94FF", "#DBDB8DFF", "#F7B6D2FF")
nkt.color = c("#FFBB78FF", "#98DF8AFF", "#1F77B4FF", "#D62728FF", "#AEC7E8FF", 
          "#FF7F0EFF", "#9EDAE5FF","#FF9896FF",  "#9467BDFF",
          "#2CA02CFF","#C5B0D5FF", "#C49C94FF", 
          "#DBDB8DFF", "#F7B6D2FF", "#E377C2FF")
nkt.levels = c("CD4_naive", "CD4_memory", "CD4_cyto_GZMB", "CD4_Tfh", "Treg", 
               "CD8_naive","CD8_cyto_GZMB", "CD8_cyto_GZMK", "Tex","MAIT", 
               "gdT","NKT", "NK_CD16hi", "NK_CD16di")
names(nkt.color) = nkt.levels
nkt.color

library(ggsci)
Bcell.color = c(pal_npg("nrc", alpha = 0.8)(8)[c( 6,2,5)])
Bcell.levels = c( 'Naive_B', 'Memory_B', 'Plasma')
names(Bcell.color) = Bcell.levels
Bcell.color

myel.pbmc.color = as.character(paletteer::paletteer_d("basetheme::clean")[c(1,5,2,4,6,3)])
myel.pbmc.levels = c("cMo",  "ncMo", "cDC", "pDC", "HSPC", "Mega")
names(myel.pbmc.color) = myel.pbmc.levels
myel.pbmc.color

myel.skin.color = as.character(paletteer::paletteer_d("basetheme::royal")[c(7,  8, 10, 4, 9,  6, 2, 1,  3, 5)])
myel.skin.levels = c("IL1B+_Mac", "C1QB+_Mac", "FLOR2+_Mac",  "pDC","cDC1", "cDC2", "migDC","LC","Neutrophil","Mast")
names(myel.skin.color) = myel.skin.levels
myel.skin.color

###### skin
sub = subset(all.cells, secType %in% imm.celltype & tissue == "skin" )
sub

sub$secType = factor(sub$secType, levels = intersect(levels(sub$secType), unique(sub$secType)))
sum(table(sub$secType)) == ncol(sub)
table(sub$tissue, sub$secType)

all.color = c(nkt.color, Bcell.color, myel.skin.color)
color = all.color[levels(sub$secType)]
color


# Figure 1F
sub$tissue_grade = factor(sub$tissue_grade, levels = unique(sub$tissue_grade))
sum(table(sub$tissue_grade)) == ncol(sub)

sub.stat = as.data.frame(table(sub$secType, sub$tissue_grade))
sub.stat.prop = ddply(sub.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(sub.stat.prop)[1:2] <- c("cluster", "group")
head(sub.stat.prop, 2)
write.csv(sub.stat.prop, file = "res08-all.cells_secType/Fig1F-skin_imm_barplot_grade.csv")

p = ggplot(sub.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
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
ggsave(p, file = "res08-all.cells_secType/Fig1F-skin_imm_barplot_grade.pdf", width = 7, height = 6)
options(repr.plot.width = 7, repr.plot.height = 6)
p



# Figure 1G
stat = as.data.frame(table(sub$secType, sub$sample))
stat.prop = ddply(stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(stat.prop)[1:2] <- c("secType", "patient")
stat.prop <- merge(stat.prop, unique(data.frame(grade = sub$grade, patient = sub$sample)))
stat.prop$grade = factor(stat.prop$grade, levels = c("HC", "PS", "SS"))
head(stat.prop, 2)
write.csv(stat.prop, file = "res08-all.cells_secType/Fig1G-skin_imm_prop_boxplot.csv")

comp = list(c("HC", "PS"), c("PS", "SS"), c("HC", "SS"))
options(repr.plot.width = 3*6, repr.plot.height = 4*2)
p = ggplot(stat.prop, aes(grade, Ratio*100, fill = grade)) +
     geom_boxplot(width = 0.6) +
     geom_point() +
     theme_bw() +
     #scale_fill_manual(values = c("#00AFBB", "#37AB78", "#ADE0B4",  "#589FF3", "#ABC6E4")) + 
# scale_fill_manual(values = c("#FF5744","#208A42", "#FCB31A"))+
     scale_fill_brewer(palette = "Accent") + 
     # scale_fill_manual(values = c("#FFC839", brewer.pal(12, "Paired")[1:4])) + 
     facet_wrap(~secType, scale = "free", ncol  = 9) +
     theme(panel.grid = element_blank(), 
           axis.text = element_text(size = 15),
           strip.text.x = element_text(size = 15),
           axis.title.y = element_text(size = 20),
           strip.background = element_blank(),
           ) +   
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
     labs(x = "", y= "Proportion in all cells (%)") + NoLegend()


p1 = p + stat_compare_means(comparisons = comp, method = "wilcox.test") 
ggsave(p1, file = "res08-all.cells_secType/Fig1G-skin_imm_prop_boxplot_wilcox.pdf", width = 2*9, height = 3*3)
p2 = p + stat_compare_means(comparisons = comp, method = "t.test") 
ggsave(p2, file = "res08-all.cells_secType/Fig1G-skin_imm_prop_boxplot_ttest.pdf", width = 2*9, height = 3*3)
options(repr.plot.width = 2*9, repr.plot.height = 3*3)
p1
p2





#### pbmc
sub = subset(all.cells, secType %in% imm.celltype & tissue == "PBMC")
sub

sub$secType = factor(sub$secType, levels = intersect(levels(sub$secType), unique(sub$secType)))
sum(table(sub$secType)) == ncol(sub)
table(sub$tissue, sub$secType)

all.color = c(nkt.color, Bcell.color, myel.pbmc.color)
color = all.color[levels(sub$secType)]
color

# Figure 1F
sub$tissue_grade = factor(sub$tissue_grade, levels = unique(sub$tissue_grade))
sum(table(sub$tissue_grade)) == ncol(sub)

sub.stat = as.data.frame(table(sub$secType, sub$tissue_grade))
sub.stat.prop = ddply(sub.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(sub.stat.prop)[1:2] <- c("cluster", "group")
head(sub.stat.prop, 2)
write.csv(sub.stat.prop, file = "res08-all.cells_secType/Fig1F-pbmc_imm_barplot_grade.csv")

p = ggplot(sub.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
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
ggsave(p, file = "res08-all.cells_secType/Fig1F-pbmc_imm_barplot_grade.pdf", width = 7, height = 6)

options(repr.plot.width = 7, repr.plot.height = 6)
p


# Figure 1G
stat = as.data.frame(table(sub$secType, sub$sample))
stat.prop = ddply(stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(stat.prop)[1:2] <- c("secType", "patient")
stat.prop <- merge(stat.prop, unique(data.frame(grade = sub$grade, patient = sub$sample)))
stat.prop$grade = factor(stat.prop$grade, levels = c("HC", "PS", "SS"))
head(stat.prop, 2)
write.csv(stat.prop, file = "res08-all.cells_secType/Fig1G-pbmc_imm_prop_boxplot.csv")

comp = list(c("HC", "PS"), c("PS", "SS"), c("HC", "SS"))
options(repr.plot.width = 3*6, repr.plot.height = 4*2)
p = ggplot(stat.prop, aes(grade, Ratio*100, fill = grade)) +
     geom_boxplot(width = 0.6) +
     geom_point() +
     theme_bw() +
     #scale_fill_manual(values = c("#00AFBB", "#37AB78", "#ADE0B4",  "#589FF3", "#ABC6E4")) + 
# scale_fill_manual(values = c("#FF5744","#208A42", "#FCB31A"))+
     scale_fill_brewer(palette = "Accent") + 
     # scale_fill_manual(values = c("#FFC839", brewer.pal(12, "Paired")[1:4])) + 
     facet_wrap(~secType, scale = "free", ncol  = 9) +
     theme(panel.grid = element_blank(), 
           axis.text = element_text(size = 15),
           strip.text.x = element_text(size = 15),
           axis.title.y = element_text(size = 20),
           strip.background = element_blank(),
           ) +   
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
     labs(x = "", y= "Proportion in all cells (%)") + NoLegend()


p1 = p + stat_compare_means(comparisons = comp, method = "wilcox.test") 
ggsave(p1, file = "res08-all.cells_secType/Fig1G-pbmc_imm_prop_boxplot_wilcox.pdf", width = 2*9, height = 3*3)
p2 = p + stat_compare_means(comparisons = comp, method = "t.test") 
ggsave(p2, file = "res08-all.cells_secType/Fig1G-pbmc_imm_prop_boxplot_ttest.pdf", width = 2*9, height = 3*3)
options(repr.plot.width = 2*9, repr.plot.height = 3*3)
p1
p2





######################### Ro/e
library(Startrac)
library(pheatmap)
library(Seurat)

table(all.cells$secType, all.cells$tissue)

##### shared celltype  ( ~ tissue)
shared.celltype = c("CD4_naive", "CD4_memory", "CD4_cyto_GZMB", "CD4_Tfh", "Treg", 
"CD8_naive", "CD8_cyto_GZMB", "CD8_cyto_GZMK", "Tex", "MAIT", "gdT", 
"NKT", "NK_CD16hi", "NK_CD16di", "Naive_B", "Memory_B", "Plasma")

sub = subset(all.cells, secType %in% shared.celltype)
sub$secType = factor(sub$secType, levels = shared.celltype)
sum(table(sub$secType)) == ncol(sub)
table(sub$secType, sub$tissue)

data_use <- sub@meta.data
dim(data_use)

# Figure S4B
Roe <- calTissueDist(data_use, byPatient = F, 
                     colname.patient = "sample", 
                     colname.cluster = "secType",
                     colname.tissue = "tissue",
                     method = "chisq", 
                     min.rowSum = 30 
                    )
write.csv(Roe, file = "res08-all.cells_secType/FigS4B-Roe_shared.celltype_skin.pbmc_tissue.csv")


Roe[!is.finite(Roe)] <- NA
rng <- range(Roe, na.rm = TRUE)
n_total <- 100
frac_lo <- (1 - rng[1]) / (rng[2] - rng[1]) 
n_lo <- round(n_total * frac_lo)
n_hi <- n_total - n_lo
breaks <- c(
  seq(rng[1], 1, length.out = n_lo + 1),
  seq(1, rng[2], length.out = n_hi + 1)[-1]  
)
colors <- c(
  colorRampPalette(c("#2166AC", "white"))(n_lo),
  colorRampPalette(c("white", "#B2182B"))(n_hi)
)

pheatmap(
    Roe,
    scale = "none",
    display_numbers = TRUE,
    number_color = "black",
    number_format = "%.2f",
    color = colors,
    cluster_rows = F,
    cluster_cols = F,
    fontsize = 10,
    fontsize_row = 10,
    fontsize_col = 10,
    border_color = "grey80",
    cellwidth = 30,
    cellheight = 25,
    filename = "res08-all.cells_secType/FigS4B-Roe_shared.celltype_skin.pbmc_tissue.pdf", width = 5, height = 5
)






######### skin - Ro/e ( ~ grade)
skin = readRDS("res08-all.cells_secType/skin_secType_rm.mix.rds")
levels(skin$secType)

df = table(skin$secType, skin$sample)
df[rowSums(df) >0, colSums(df) > 0]

##### dermis
celltype.choose = c('CD4_naive', 'CD4_memory', 'CD4_cyto_GZMB', 'CD4_Tfh', 'Treg',
                    'CD8_naive', 'CD8_cyto_GZMB', 'CD8_cyto_GZMK', 'Tex', 'MAIT', 'gdT', 
                    'NKT', 'NK_CD16hi', 'NK_CD16di',
                    'Naive_B', 'Memory_B', 'Plasma', 
                    'IL1B+_Mac', 'C1QB+_Mac', 'FLOR2+_Mac', 'pDC', 'cDC1', 'cDC2', 'migDC', 'LC', 'Neutrophil', 'Mast')

sub = subset(skin, secType %in% celltype.choose)
sub$secType = factor(sub$secType, levels = celltype.choose)
sum(table(sub$secType)) == ncol(sub)

df = table(sub$secType, sub$tissue_grade)
df[rowSums(df) >0, colSums(df) > 0]

data_use <- sub@meta.data
dim(data_use)

# Figure S4C
Roe <- calTissueDist(data_use, byPatient = F,
                     colname.patient = "sample",
                     colname.cluster = "secType",
                     colname.tissue = "grade", 
                     method = "chisq", 
                     min.rowSum = 30
                    )
write.csv(Roe, file = "res08-all.cells_secType/FigS4C-Roe_skin.imm_grade_tissue.csv")


Roe[!is.finite(Roe)] <- NA 
rng <- range(Roe, na.rm = TRUE)
n_total <- 100
frac_lo <- (1 - rng[1]) / (rng[2] - rng[1])  
n_lo <- round(n_total * frac_lo)
n_hi <- n_total - n_lo
breaks <- c(
  seq(rng[1], 1, length.out = n_lo + 1),
  seq(1, rng[2], length.out = n_hi + 1)[-1]  
)
colors <- c(
  colorRampPalette(c("#2166AC", "white"))(n_lo),
  colorRampPalette(c("white", "#B2182B"))(n_hi)
)
pheatmap(
    Roe,
    scale = "none",
    display_numbers = TRUE,
    number_color = "black",
    number_format = "%.2f",
    color = colors,
    cluster_rows = F,
    cluster_cols = F,
    fontsize = 10,
    fontsize_row = 10,
    fontsize_col = 10,
    border_color = "grey80",
    cellwidth = 30,
    cellheight = 25,
    filename = "res08-all.cells_secType/FigS4C-Roe_skin.imme_grade_tissue.pdf", width = 5, height = 10
)







###### PBMC - Ro/e ( ~ grade)
pbmc = readRDS("res08-all.cells_secType/PBMC_secType_rm.mix.rds")
table(pbmc$secType, pbmc$tissue_grade)

data_use <- pbmc@meta.data
dim(data_use)

# Figure S4C
Roe <- calTissueDist(data_use, byPatient = F,
                     colname.patient = "sample",
                     colname.cluster = "secType",
                     colname.tissue = "grade", 
                     method = "chisq", 
                     min.rowSum = 30
                    )
write.csv(Roe, file = "res08-all.cells_secType/FigS4C-Roe_pbmc_grade_tissue.csv")


Roe[!is.finite(Roe)] <- NA 
rng <- range(Roe, na.rm = TRUE)
n_total <- 100
frac_lo <- (1 - rng[1]) / (rng[2] - rng[1])  
n_lo <- round(n_total * frac_lo)
n_hi <- n_total - n_lo
breaks <- c(
  seq(rng[1], 1, length.out = n_lo + 1),
  seq(1, rng[2], length.out = n_hi + 1)[-1]  
)
colors <- c(
  colorRampPalette(c("#2166AC", "white"))(n_lo),
  colorRampPalette(c("white", "#B2182B"))(n_hi)
)
pheatmap(
    Roe,
    scale = "none",
    display_numbers = TRUE,
    number_color = "black",
    number_format = "%.2f",
    color = colors,
    cluster_rows = F,
    cluster_cols = F,
    fontsize = 10,
    fontsize_row = 10,
    fontsize_col = 10,
    border_color = "grey80",
    cellwidth = 30,
    cellheight = 25,
    filename = "res08-all.cells_secType/FigS4C-Roe_pbmc_grade_tissue.pdf", width = 5, height = 10
)








