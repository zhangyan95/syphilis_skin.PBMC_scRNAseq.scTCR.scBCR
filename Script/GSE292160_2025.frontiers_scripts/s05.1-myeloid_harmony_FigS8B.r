library(Seurat)
library(ggplot2)
library(dplyr)
# library(clustree)
library(patchwork)
library(plyr)
library(tidyr)
library(ggalluvial)


############## load scRNAseq data 
all.cells = readRDS("res01-all.cells_cellAnno/res01-all.cells_cellAnno.rds")
all.cells
head(all.cells, 2)

options(repr.plot.width = 6, repr.plot.height = 5)
DimPlot(all.cells, reduction = "umap", label = T)

############## Myeloid
myel <- subset(all.cells, cellType %in% c("Myeloid"))
myel
table(myel$cellType)
table(myel$sample)

# Remove samples with fewer than 30 cells
min_cells <- 30
cell_counts <- table(myel$sample)
print(cell_counts)
samples_to_remove <- names(cell_counts)[cell_counts < min_cells]
print(samples_to_remove)
samples_keep <- names(cell_counts)[cell_counts >= min_cells]
print(samples_keep)
myel <- subset(myel, subset = sample %in% samples_keep)
table(myel$sample)


print(myel)
Layers(myel[["RNA"]])

myel <- DietSeurat(
  myel,
  assays = c("RNA", "original.RNA"),
  layers = c("counts"),
  dimreducs = NULL,
  graphs = NULL   
)

print(myel)
Layers(myel[["RNA"]])
myel[["RNA"]] <- split(myel[["RNA"]], f = myel$sample)
myel
Layers(myel[["RNA"]])

############## nCount, nFeature, percent.mt
options(repr.plot.width = 12, repr.plot.height = 4*1)
VlnPlot(myel, feature = c("nCount_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(myel, feature = c("nFeature_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(myel, feature = c("percent.mt_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)



############## PC and nCount, percent.mt, percent.ribo
myel <- myel %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
    ScaleData() %>%
    RunPCA(npcs = 40, verbose = FALSE) 

# ==========================================
# Loading Genes
# ==========================================
# Examine and visualize PCA results a few different ways
print(myel[["pca"]], dims = 1:30, nfeatures = 30)







############### harmony
myel <- IntegrateLayers(
  object = myel,
  method = HarmonyIntegration,              
  orig.reduction = "pca",
  new.reduction = "integrated.harmony",
  normalization.method = "LogNormalize",
  verbose = FALSE
)
myel 

# re-join layers after integration
myel[["RNA"]] <- JoinLayers(myel[["RNA"]])
myel

myel <- myel %>%
  FindNeighbors(reduction = "integrated.harmony", dims = 1:30) %>%
  FindClusters(resolution = seq(0.1, 1, by = 0.1)) %>%
  RunUMAP(reduction = "integrated.harmony", dims = 1:30)

# tree_base <- clustree(myel, prefix = "RNA_snn_res.") 
# options(repr.plot.width = 5, repr.plot.height = 7)
# tree_base

p1 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.1")
p2 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.2")
p3 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.3")
p4 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.4")
p5 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.5")
p6 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.6")
p7 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.7")
p8 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.8")
p9 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.9")
p10 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.1")
p = wrap_plots(list(p1,p2,p3,p4,p5,p6,p7,p8,p9,p10), ncol = 5)

options(repr.plot.width = 5*5, repr.plot.height = 5*2)
p

##### subcluster
Idents(myel) = myel$RNA_snn_res.0.7
myel <- FindSubCluster(myel, cluster = "5", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.1)
table(myel$subcluster)
myel$subcluster <- factor(myel$subcluster, levels = c(0:4, paste0("5_", 0:1), 6:13))

# celltype.color <- c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f","#8bc96d","#4dae47","#5c9e43","#b79973","#f38989","#ec5051","#e32427","#ef6a45","#f9b769","#f9a341","#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8","#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28")
options(repr.plot.width =6, repr.plot.height = 5)
DimPlot(myel, reduction = "umap", group.by = "subcluster", label = T,label.size = 5, # cols = celltype.color, 
        raster = F)





############### cell markers
marker = list(## Epidermal-non immune
              kc =  c("KRT5", "KRT14", "KRT1", "KRT10", "FLG", "KRT2"), # basal spinous granular
              melanocyte =  c("TYRP1","MITF", "MLANA","DCT","PMEL"),
              ## Dermal-non immune
              Neuron = c("NRXN1","SCN7A"),
              sgc = c("AQP5", "DCD", "SCGB1B2P"), # secretory (glandular) cells
              #smc = c("ACTA2"),
              Schwann =  c("DKK3","PLEKHA4",     "CRY1B","CDH19", "SOX10"),
              Fib =  c("PDGFRA", "COL1A1","COL3A1", "DCN", "SERPINH1","CXCL12"),
              SMC = c("ACTA2","MYH11","TPM2","TAGLN"),
              Pericyte =  c("PDGFRB", "KCNE4", "CPE", "RGS5"),
              VEC =  c("CCL14", "ACKR1","PECAM1", "HEY1", "SELE", "CD93", "PCAT19", "ENG", "CDH5", "EMCN"),
              LEC =  c("MMRN1","LYVE1","FLT4", "CCL21", "PDPN", "PROX1"),
              ##  Immune Cell
              Imm = c("PTPRC"), 
              T =  c("CD3D", "CD3G","CD3E", "TRAC","IL7R","CD4","CD8A"), #  "TCRG-C1",  
              gdT=c("TRDC", "TRGV9","TRGV2", "ZBTB16"), # 
              B =  c("CD19", "CD79A","CD79B", "MS4A1"),
              plasma = c( "IGHM", "IGHG1", "MZB1", "SDC1"),# "CD79A", 
              #ILC= c("KLRB1", "CCR6", "ICOS", "RORC"),# "CD3D",,  "CD3G" # CD161(KLRB1)+ CD3(CD3D/CD3G)–
              #NK = c("GNLY","NKG7", "KLRD1", "PRF1", "GZMB","FCGR3A", "GZMK", "GZMA", "CCL4", "CCL5", "IL17A"),
              ILC = c("GATA3", "RORC"),  
              NK = c("NCAM1", "GNLY","NKG7", "GZMB","FCGR3A", "KLRF1", "TRAV24"),
              Myeloid =  c("LYZ","C1QB"), # "CD74",
              Mast = c("KIT", "CMA1", "IL1RL1","TPSAB1"),
              LC = c("CD207", "EPCAM",           "CD1C", "CD36", "CD1A"),
              DC = c("HLA-DRA", "ITGAM", "ITGAX"),
              pDC = c("LILRA4", "CLEC4C",        "IL3RA",    "IRF8"),  # "NRP1",
              cDC1 = c("CLEC9A",                  "XCR1", "CADM1", "THBD", "CLEC7A"),
              cDC2 = c("CLEC10A", "FCER1A",          "HLA-DQB1", "CXCR3"), # "SIRP1A", 
              Mono = c("CD14",               "C5AR1", "FCAR", "CSF3R"),
              Macro = c("CD163", "CD68", "CD209"),
              basophil <- c("ENPP3",    # CD203c
                                    # "FCER1A",   # FcεRIα
                                    # "IL3RA",    # CD123
                                    "PTGDR2",   # CRTH2
                                    "CCR3",
                                    "CD63","CD164",
                                    "CEBPA","GATA2","MS4A2"),
              Neutrophil = c('FCGR3B', 'CXCR2', 'G0S2', 'CXCL8', 'S100A8', 'IFITM2', 'IL1R2', 'FPR2',
                             'CXCL1', 'NAMPT', 'SOD2', 'BCL2A1'), #  'CSF3R',
              Profiler = "MKI67",
              "Platelet" = "PPBP"
              )

DefaultAssay(myel) = "RNA"
Idents(myel) = myel$`RNA_snn_res.0.7`

options(repr.plot.width = 35, repr.plot.height = 8)
DotPlot(myel, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(myel) = "RNA"
Idents(myel) = myel$subcluster

options(repr.plot.width = 35, repr.plot.height = 10)
DotPlot(myel, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")



#############  myeloid markers
marker = list(myel = c("LYZ"),
              pDC = c( "IRF7",  "SPIB", "SOX4", "PTPRS", "CLEC4C", "BCL11A", "SCT", "PLXNA4"),
              cDC1 = c("CLEC9A", "XCR1", "CLNK", "IRF8", "WDFY4"),
              cDC2 = c("CLEC10A", "CD1C", "FCER1A", "JAML"),
              migDC = c("LAMP3", "BIRC3", "CD83", "CSF2RA", "CCR7"),
              LC = c("FCGBP", "CD207", "SLC18A2", "LIMS2", "CD1A"),
              M1.Mac = c("SOD2", "IL1B", "SRGN", "SLC39A8", "FTH1"),
              M2.Mac = c("SELENOP", "LILRB5", "RNASE1", "STAB1", "F13A1"),
              TREM2.Mac = c("CTSB", "CHIT1", "SPP1", "TREM2", "CTSD"),
              Mono = c("AGER", "NFXL1", "GABBR1"),
             # mac = c("CD14", "CD163", "CD68","FCGR2A", "MS4A6A", "C1QB", "IL1B","FOLR2", "TREM2"),
              plasma = c( "IGHM", "IGHG1", "MZB1", "SDC1"),
              Neutrophil = c('FCGR3B', 'CXCR2', 'G0S2', 'CXCL8', 'S100A8', 'IFITM2', 'IL1R2', 'FPR2',
                             'CXCL1', 'NAMPT', 'BCL2A1'),
              mast = c("CPA3", "TPSAB1"),
              cycling = c("MKI67", "CENPH", "CENPW", "UBE2C"),
              kc =  c("KRT5", "KRT14", "KRT1", "KRT10", "FLG", "KRT2")
              )
table(unlist(marker))[table(unlist(marker)) > 1]

DefaultAssay(myel) = "RNA"
Idents(myel) = myel$RNA_snn_res.0.7

options(repr.plot.width = 20, repr.plot.height = 6)
DotPlot(myel, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(myel) = "RNA"
Idents(myel) = myel$subcluster

options(repr.plot.width = 20, repr.plot.height = 6)
DotPlot(myel, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(myel) = "RNA"
Idents(myel) = myel$subcluster

options(repr.plot.width = 20, repr.plot.height = 6)
VlnPlot(myel, features = unlist(marker), stack = T) + NoLegend()

i = 1
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 2
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 2
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, order = T, raster = F)

i = 3
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 4
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 5
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 6
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 7
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 8
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 9
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 10
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 11
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 12
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 14
DefaultAssay(myel) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(myel))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(myel, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)





score = AddModuleScore(myel, features = marker, name = "score")
colnames(score@meta.data)[ grep("score", colnames(score@meta.data) )] = names(marker)
head(score, 2)

options(repr.plot.width = 4.5*5, repr.plot.height = 4*3)
FeaturePlot(score, features = names(marker), ncol = 5, cols = c("lightgrey", "red"), min.cutoff = "q5")





############## nFeature, nCount, percent.mt¶

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(myel, feature = c("nCount_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(myel, feature = c("nFeature_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(myel, feature = c("percent.mt_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(myel, feature = c("nCount_RNA"), group.by = "RNA_snn_res.0.7", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(myel, feature = c("nFeature_RNA"), group.by = "RNA_snn_res.0.7", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(myel, feature = c("percent.mt_RNA"), group.by = "RNA_snn_res.0.7", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(myel, feature = c("nCount_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(myel, feature = c("nFeature_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(myel, feature = c("percent.mt_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)





############### FindAllMarkers
DefaultAssay(myel) = "RNA"
Idents(myel) = myel$subcluster
marker = FindAllMarkers(myel)
marker$diff.pct = marker$pct.1 - marker$pct.2
head(marker, 2)
write.csv(marker, file = "./res02-myeloid_harmony/res02-myeloid_FindAllMarkers_res0.7.subcluster.csv", row.names = F)

library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(avg_log2FC)) %>%slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)
head(top50, 2)
write.table(top50, file = "res02-myeloid_harmony/res02-myeloid_FindAllMarkers_res0.7.subcluster_top50.txt", sep = "\t", quote = F, row.names = F, col.names =F)

library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(diff.pct)) %>%slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)
head(top50, 2)
write.table(top50, file = "res02-myeloid_harmony/res02-myeloid_FindAllMarkers_res0.7.subcluster_diff.pct_top50.txt", sep = "\t", quote = F, row.names = F, col.names =F)




############# cell annotation
levels(myel$subcluster)
Idents(myel) <- myel$subcluster
new.cluster.id=c("0" = "M1_Mac", "1" = "M1_Mac", "2" = "Low_gene", 
                 "3" = "M1_Mac", "4" = "M2_Mac",
                 "5_0" = "M1_Mac", "5_1" = "TREM2_Mac",   "6" = "cDC2",
                 "7" = "Neutrophil", "8" = "Plasma", "9" = "cDC1",
                 "10" = "Mix", "11" = "LC", "12" = "Unknown",
                 "13" = "migDC" 
                 )   
names(new.cluster.id)=levels(myel)
new.cluster.id
myel <- RenameIdents(myel, new.cluster.id)
table(Idents(myel))
Idents(myel) <- factor(Idents(myel), levels = c("M1_Mac", "M2_Mac", "TREM2_Mac",
                                                "cDC1", "cDC2", "migDC","LC",
                                                "Neutrophil", "Plasma", 
                                                "Low_gene","Unknown", "Mix"))

myel$cellType = Idents(myel)
sum(table(myel$cellType)) == ncol(myel)

paletteer::paletteer_d("basetheme::royal")

color = paletteer::paletteer_d("basetheme::royal")# [c(7,10, 6,  4, 9, 8,  2, 1,  3, 5)]
color = c(color, "grey", "lightgrey", "lightgrey", "lightgrey")

color = c(
 '#E5C494', '#FCCDE5', '#E78AC3',"#3B79A2",'#FFD92F',# '#74C476',
 '#E6AB02', '#D94801', '#EF3B2C',  "orange","#F9A46F",
 "grey", "lightgrey","#3B79A2", "#66A0D2", "#A4A1E7", "#6264A2")  # 
p = DimPlot(myel, reduction = "umap",label = T,label.size = 4, 
            cols = color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res02-myeloid_harmony/res02-myeloid_harmony_cellAnno.pdf", width = 6, height = 5)

options(repr.plot.width = 6, repr.plot.height = 5)
p

########### Figure S8B
p = DimPlot(myel, reduction = "umap", split.by = "group", label = T,label.size = 4, ncol =3,
            cols = color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res02-myeloid_harmony/FigS8B-myel_cellAnno_split.sample.pdf", 
       width = 5*2, height = 5*1)

options(repr.plot.width = 5*2, repr.plot.height = 5*1)
p

saveRDS(myel, file = "res02-myeloid_harmony/res02-myeloid_harmony_cellAnno.rds")



###################  remove mix cells/doublets
table(myel$sample)
myel.rm.mix = subset(myel, cellType != "Mix" & cellType != "Unknown" & cellType != "Low_gene" & cellType != "Plasma" )
myel.rm.mix$cellType = factor(myel.rm.mix$cellType, levels = 
                              setdiff(levels(myel.rm.mix$cellType), c("Mix","Unknown", "Low_gene","Plasma" )))
sum(table(myel.rm.mix$cellType)) == ncol(myel.rm.mix)

table(myel.rm.mix$sample)


p = DimPlot(myel.rm.mix, reduction = "umap",label = T,label.size = 4, 
            cols = color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res02-myeloid_harmony/res02-myeloid_cellAnno_rm.mix.pdf", width = 6, height = 5)

options(repr.plot.width = 6, repr.plot.height = 5)
p

p = DimPlot(myel.rm.mix, reduction = "umap", split.by = "group", label = T,label.size = 4, ncol =2,
            cols = color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res02-myeloid_harmony/res02-myeloid_cellAnno_rm.mix_group.pdf", width = 5*2, height = 5)

options(repr.plot.width = 5*3, repr.plot.height = 5*1)
p





###### Figure S8B
level = c("8911-JF-13", "8911-JF-14", "8911-JF-15", "8911-JF-16", 
          "8325-JF-2", "8821-JF-24", "8821-JF-25","8821-JF-26",  "8821-JF-27")
myel.rm.mix$sample = factor(myel.rm.mix$sample, levels = intersect(level, unique(myel.rm.mix$sample)))
sum(table(myel.rm.mix$sample)) == ncol(myel.rm.mix)
myel.rm.mix.stat = as.data.frame(table(myel.rm.mix$cellType, myel.rm.mix$sample))
myel.rm.mix.stat.prop = ddply(myel.rm.mix.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(myel.rm.mix.stat.prop)[1:2] <- c("cluster", "group")
head(myel.rm.mix.stat.prop, 2)
p = ggplot(myel.rm.mix.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = color)+ 
            theme_bw()+
            labs(x="", y = "Percent in Myeloid (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res02-myeloid_harmony/FigS8B-myel_cellAnno_barplot_sample.pdf", width = 6, height = 6)
options(repr.plot.width = 6, repr.plot.height = 6)
p




myel.rm.mix.stat = as.data.frame(table(myel.rm.mix$cellType, myel.rm.mix$group))
myel.rm.mix.stat.prop = ddply(myel.rm.mix.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(myel.rm.mix.stat.prop)[1:2] <- c("cluster", "group")
head(myel.rm.mix.stat.prop, 2)
p = ggplot(myel.rm.mix.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = color)+ 
            theme_bw()+
            labs(x="", y = "Percent in Myeloid (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(size = 20),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res02-myeloid_harmony//res02-myel_cellAnno_barplot_group.pdf", width = 5, height = 6)
options(repr.plot.width = 5, repr.plot.height = 6)
p







##### Figure S8B
myel.rm.mix = subset(myel, cellType != "Mix" & cellType != "Unknown" & cellType != "Low_gene" )
myel.rm.mix$cellType = factor(myel.rm.mix$cellType, levels = 
                              setdiff(levels(myel.rm.mix$cellType), c("Mix","Unknown", "Low_gene")))
sum(table(myel.rm.mix$cellType)) == ncol(myel.rm.mix)

marker = list(myel = c("LYZ"),
              M1.Mac = c("SOD2", "IL1B", "SRGN", "SLC39A8", "FTH1"),
              M2.Mac = c("SELENOP", "LILRB5", "RNASE1", "STAB1", "F13A1"),
              TREM2.Mac = c("CTSB", "CHIT1", "SPP1", "TREM2", "CTSD"),
              # pDC = c( "IRF7",  "SPIB", "SOX4", "PTPRS", "CLEC4C", "BCL11A", "SCT", "PLXNA4"),
              cDC1 = c("CLEC9A", "XCR1", "CLNK", "IRF8", "WDFY4"),
              cDC2 = c("CLEC10A", "CD1C", "FCER1A", "JAML"),
              migDC = c("LAMP3", "BIRC3", "CD83", "CSF2RA", "CCR7"),
              LC = c("FCGBP", "CD207", "SLC18A2", "LIMS2", "CD1A"),
              Neutrophil = c('FCGR3B', 'CXCR2', 'G0S2', 'CXCL8', 'S100A8', 'IFITM2', 'IL1R2', 'FPR2', # 'CXCL1',
                             'NAMPT', 'BCL2A1'),
               plasma = c( "IGHM", "IGHG1", "MZB1") #, "SDC1"
              #Mono = c("AGER", "NFXL1", "GABBR1"),
             # mac = c("CD14", "CD163", "CD68","FCGR2A", "MS4A6A", "C1QB", "IL1B","FOLR2", "TREM2"),
              # mast = c("CPA3", "TPSAB1")
             # cycling = c("MKI67", "CENPH", "CENPW", "UBE2C")
              # kc =  c("KRT5", "KRT14", "KRT1", "KRT10", "FLG", "KRT2")
              )
table(unlist(marker))[table(unlist(marker)) > 1]

Idents(myel.rm.mix) = factor(myel.rm.mix$cellType, levels = rev(levels(myel.rm.mix$cellType)))
p = DotPlot(myel.rm.mix, features = unique(unlist(marker))) +
    scale_color_distiller(palette = "RdYlBu") + 
    theme_bw() + labs(x = "", y = "") + 
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    guides(size = guide_legend(title = "Percent\nExpressed"), 
           color = guide_colorbar(title = "Average\nExpression"))
# ggsave(p, file = "Figure1C_features_DotPlot.pdf", width = 10, height = 6)
p = p + theme(axis.text = element_text(size = 15, color = "black"))
ggsave(p, file = "res02-myeloid_harmony/FigS8B-myel_features_DotPlot.pdf", width = 13, height = 4)
options(repr.plot.width = 13, repr.plot.height = 4)
p







############################## iLISI and cLISI
library(lisi)
all_emb <- Embeddings(myel, reduction = "integrated.harmony")
all_meta <- myel@meta.data

lisi <- compute_lisi(
  X = all_emb,
  meta_data = all_meta,
  label_colnames = c("sample", "cellType"),
  perplexity = 30
)
df <- all_meta
df$iLISI_batch <- lisi$sample
df$cLISI_type  <- lisi$cellType

# Boxplots of iLISI (batch homogeneity) and cLISI (cell purity) for skin cell subpopulations
p1_ilisi <- ggplot(df, aes(x = cellType, y = iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "Skin: Batch Mixing (iLISI)", x = "", y = "iLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
p1_clisi <- ggplot(df, aes(x = cellType, y = cLISI_type, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "Skin: Cell Type Purity (cLISI)", x = "", y = "cLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
combined_plot <- (p1_ilisi | p1_clisi)
options(repr.plot.width = 4*2, repr.plot.height = 4*1)
print(combined_plot)


all_emb <- Embeddings(myel.rm.mix, reduction = "integrated.harmony")
all_meta <- myel.rm.mix@meta.data
lisi <- compute_lisi(
  X = all_emb,
  meta_data = all_meta,
  label_colnames = c("sample", "cellType"),
  perplexity = 30
)
df <- all_meta
df$iLISI_batch <- lisi$sample
df$cLISI_type  <- lisi$cellType
# Boxplots of iLISI (batch homogeneity) and cLISI (cell purity) for skin cell subpopulations
p1_ilisi <- ggplot(df, aes(x = cellType, y = iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "Skin: Batch Mixing (iLISI)", x = "", y = "iLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
p1_clisi <- ggplot(df, aes(x = cellType, y = cLISI_type, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "Skin: Cell Type Purity (cLISI)", x = "", y = "cLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
combined_plot <- (p1_ilisi | p1_clisi)
options(repr.plot.width = 4*2, repr.plot.height = 4*1)
print(combined_plot)






