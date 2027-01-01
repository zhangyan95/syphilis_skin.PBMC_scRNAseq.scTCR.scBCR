library(Seurat)
library(ggplot2)
library(dplyr)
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


############# NK/T
nk.t <- subset(all.cells, cellType %in% c("T"))
nk.t

table(nk.t$cellType)
table(nk.t$group)
table(nk.t$sample)

# remove samples with fewer than 30 cells
min_cells <- 30
cell_counts <- table(nk.t$sample)
print(cell_counts)
samples_to_remove <- names(cell_counts)[cell_counts < min_cells]
print(samples_to_remove)
samples_keep <- names(cell_counts)[cell_counts >= min_cells]
print(samples_keep)
nk.t <- subset(nk.t, subset = sample %in% samples_keep)
table(nk.t$sample)


print(nk.t)
Layers(nk.t[["RNA"]])
nk.t <- DietSeurat(
  nk.t,
  assays = c("RNA", "original.RNA"),
  layers = c("counts"),
  dimreducs = NULL, 
  graphs = NULL    
)

print(nk.t)
Layers(nk.t[["RNA"]])
nk.t[["RNA"]] <- split(nk.t[["RNA"]], f = nk.t$orig.ident)
nk.t
Layers(nk.t[["RNA"]])



################ nCount, nFeature, percent.mt
options(repr.plot.width = 12, repr.plot.height = 4*1)
VlnPlot(nk.t, feature = c("nCount_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("nFeature_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("percent.mt_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("percent.ribo_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 

##################### harmony
nk.t <- nk.t %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
    ScaleData() %>%
    RunPCA(npcs = 40, verbose = FALSE) 

nk.t <- IntegrateLayers(
  object = nk.t,
  method = HarmonyIntegration,              
  orig.reduction = "pca",
  new.reduction = "integrated.harmony",
  normalization.method = "LogNormalize",
  verbose = FALSE
)
nk.t 

# re-join layers after integration
nk.t[["RNA"]] <- JoinLayers(nk.t[["RNA"]])
nk.t

nk.t <- nk.t %>%
  FindNeighbors(reduction = "integrated.harmony", dims = 1:30) %>%
  FindClusters(resolution = seq(0.1, 1, by = 0.1)) %>%
  RunUMAP(reduction = "integrated.harmony", dims = 1:30)

# options(repr.plot.width = 5, repr.plot.height = 7)
# clustree(myel, prefix = "RNA_snn_res.") 

p1 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.1")
p2 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.2")
p3 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.3")
p4 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.4")
p5 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.5")
p6 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.6")
p7 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.7")
p8 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.8")
p9 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.9")
p10 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.1")
p = wrap_plots(list(p1,p2,p3,p4,p5,p6,p7,p8,p9,p10), ncol = 5)
options(repr.plot.width = 5*5, repr.plot.height = 5*2)
p

nk.t = FindClusters(nk.t, res = 1.5)
options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.1.5")

##### subcluster
Idents(nk.t) = nk.t$RNA_snn_res.1
nk.t <- FindSubCluster(nk.t, cluster = "1", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.5)
Idents(nk.t) = nk.t$subcluster
nk.t <- FindSubCluster(nk.t, cluster = "6", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.5)
nk.t$subcluster <- factor(nk.t$subcluster, levels = c(0, paste0("1_", 0:2), 2:5,paste0("6_", 0:2), 7:8 ))
sum(table(nk.t$subcluster)) == ncol(nk.t)
table(nk.t$subcluster)

# celltype.color <- c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f","#8bc96d","#4dae47","#5c9e43","#b79973","#f38989","#ec5051","#e32427","#ef6a45","#f9b769","#f9a341","#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8","#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28")
options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(nk.t, reduction = "umap", group.by = "subcluster", label = T,label.size = 5, # cols = celltype.color, 
        raster = F)

# #### subcluster
Idents(nk.t) = nk.t$RNA_snn_res.1
nk.t <- FindSubCluster(nk.t, cluster = "1", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.5)
Idents(nk.t) = nk.t$subcluster
nk.t <- FindSubCluster(nk.t, cluster = "6", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.5)
Idents(nk.t) = nk.t$subcluster
nk.t <- FindSubCluster(nk.t, cluster = "0", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.5)
nk.t$subcluster <- factor(nk.t$subcluster, levels = c(paste0("0_", 0:1), paste0("1_", 0:2), 2:5,paste0("6_", 0:2), 7:8 ))
sum(table(nk.t$subcluster)) == ncol(nk.t)
table(nk.t$subcluster)

# celltype.color <- c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f","#8bc96d","#4dae47","#5c9e43","#b79973","#f38989","#ec5051","#e32427","#ef6a45","#f9b769","#f9a341","#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8","#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28")
options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(nk.t, reduction = "umap", group.by = "subcluster", label = T,label.size = 5, # cols = celltype.color, 
        raster = F)

gene = c("CD3G", "CD4", "CD8A", "LEF1", "SELL", "IL7R", "S100A4", "CCL5", "ANXA2", "GZMB", "GZMK", 
         "GNLY", "PRF1", "NCAM1", "FCGR3A", "IL21", "CXCR5", "PDCD1", "FOXP3", 
         "TGFB1", "TIGIT", "CTLA4", "HAVCR2", "TCF7", "IFNG", "TNF", "SLC4A10", 
         "ZBTB16", "TRDV2", "TRGV9", "PPBP")

options(repr.plot.width = 20, repr.plot.height = 8)
VlnPlot(nk.t, features = gene, stack = T, group.by = "RNA_snn_res.1")



#################  cell markers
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

DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$`RNA_snn_res.1`

options(repr.plot.width = 35, repr.plot.height = 10)
DotPlot(nk.t, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$`RNA_snn_res.1.5`

options(repr.plot.width = 35, repr.plot.height = 10)
DotPlot(nk.t, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

##################### NK.T markers
marker <- list(
               imm = c("PTPRC"), 
               T = c("CD3D", "CD3G", "CD3E","TRAC", "IL7R",  "CD4", "CD8A"),# , "IL7R""TRDC",
               NK = c("NCAM1", "NKG7", "FCGR3A", "KLRG1", "KLRF1"),
               Naive = c("SELL", "CCR7",  "LEF1", "ZBTB7B", "RUNX3" ), #"THPOK": ZBTB7B
               Cytotoxic = c("GNLY", "PRF1", "GZMK", "GZMB", "GZMA", "EOMES", "CX3CR1"),  # BLIMP1(PRDM1)
               Th1 = c("IL2", "IFNG", "TBX21"),
               Th2 = c("IL4",  "IL13","GATA3"), # 
               Th17 = c("IL17A", "IL22", "RORA"), # , "RORC"
               Treg = c("IL2RA", "IL10", "TGFB1", "IL1RL1","FOXP3"), # IL1RL1(ST2, IL33R)
               Tph.Tfh = c( "IL21", "CXCR5", "PDCD1","BCL6", "ICOS", "CXCL13", "PRDM1"),
               Memory = c("S100A4", "ACTN1", "CCL5", "ANXA2", "SCML4", "JAML", "LPAR6", "LTBP4", "PHTF2", "LDB1", "SLAMF1"),
               TRM = c("ZNF683", "CXCR6", "ITGA1"),
               MAIT = c("SLC4A10", "ZBTB16", "RORC"),
               Tex = c( "TIGIT", "CTLA4", "HAVCR2" ,"TCF7","TOX"), # ,  "TOX2"
               Prolifer = c("CENPH", "CENPW", "MKI67"),
               other = c("CCR6", "PTGDR2", "TNFRSF1A", "FAS","CD69",  "ITGAE"),# , "ITGA1"
               dying = c("BAG1", "BID", "BAD", "BAX", "BCL2L11"),
               gdT=c("TRDC","TRGV2", "TRGV9", "TNFRSF18", "KLRF2", "EPS8L2", "SPINK2", "DPF3"),  # "ZBTB16"
               #ILC = c("GATA3", "RORC"), 
               # "GZMB","GNLY",
               kc = c("KRT4", "KRT15", "KRT1", "KRT10")
              )
table(unlist(marker))[ table(unlist(marker)) > 1]

DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$`RNA_snn_res.1`

options(repr.plot.width = 25, repr.plot.height = 6)
DotPlot(nk.t, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$subcluster

options(repr.plot.width = 25, repr.plot.height = 6)
DotPlot(nk.t, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$subcluster

options(repr.plot.width = 25, repr.plot.height = 6)
DotPlot(nk.t, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

rm.gene = c("IL4", "KRT4")

options(repr.plot.width = 4.5*6, repr.plot.height = 8)
VlnPlot(nk.t, features = setdiff(unique(unlist(marker)), rm.gene), stack = T, group.by = "RNA_snn_res.1")+ NoLegend()

rm.gene = c("IL4", "KRT4")

options(repr.plot.width = 4.5*6, repr.plot.height = 8)
VlnPlot(nk.t, features = setdiff(unique(unlist(marker)), rm.gene), stack = T, group.by = "subcluster")+ NoLegend()

rm.gene = c("IL4", "KRT4")

options(repr.plot.width = 4.5*6, repr.plot.height = 8)
VlnPlot(nk.t, features = setdiff(unique(unlist(marker)), rm.gene), stack = T, group.by = "subcluster")+ NoLegend()

i = 1
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 2
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F, order  =T)

i = 3
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 4
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 5
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F, order = T)

i = 4
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 6
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 7
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 8
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 9
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 10
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F, order = T)

i = 11
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 12
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 13
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 14
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 15
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 16
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 17
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 18
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)



gene = c("CD3D", "CD3G", "CD3E", "CD4", "CD8A", "LEF1", "SELL", "IL7R", "S100A4", "CCL5", "ANXA2", 
         "GZMB", "GZMK", "GNLY", "PRF1", "NCAM1", "FCGR3A", "IL21", "CXCR5", "PDCD1", "FOXP3", 
         "TGFB1", "TIGIT", "CTLA4", "HAVCR2", "TCF7", "IFNG", "TNF", "SLC4A10", "ZBTB16", "TRDV2", "TRGV9")

options(repr.plot.width = 12, repr.plot.height = 6)
VlnPlot(nk.t, features = gene, stack = T, group.by = "subcluster") + NoLegend()

p = DotPlot(subset(nk.t, RNA_snn_res.1 %in% c("0", "3", "7")), 
            features = c("CD3D", "CD3E", "CD3G", "CD4", "CD8A", "CD8B", "TRAC", "TRDC",
                         "GZMK", "GZMB", "PRF1", "GNLY", "CCL5", "CD69", "ITGAE", "CXCR6"), group.by = "subcluster") 
p$data

####################### nFeature, nCount, percent.mt
options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(nk.t, feature = c("nCount_RNA"), group.by = "RNA_snn_res.1", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("nFeature_RNA"), group.by = "RNA_snn_res.1", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("percent.mt_RNA"), group.by = "RNA_snn_res.1", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("percent.ribo_RNA"), group.by = "RNA_snn_res.1", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 





############################## FindAllMarkers
DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$RNA_snn_res.1
marker = FindAllMarkers(nk.t)
marker$diff.pct = marker$pct.1 - marker$pct.2
write.csv(marker, file = "./res06-NK.T_harmony/res06-NK.T_FindAllMarkers_rm.mix_res1.csv", row.names = F)

library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(avg_log2FC)) %>%slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)
head(top50, 2)
write.table(top50, file = "./res06-NK.T_harmony/res06-NK.T_FindAllMarkers_rm.mix_res1_top50.txt", sep = "\t", quote = F, row.names = F, col.names =F)

library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(diff.pct)) %>% slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)
head(top50, 2)
write.table(top50, file = "./res06-NK.T_harmony/res06-NK.T_FindAllMarkers_rm.mix_res1_top50_diff.pct.txt", sep = "\t", quote = F, row.names = F, col.names =F)



DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$subcluster
marker = FindAllMarkers(nk.t)
marker$diff.pct = marker$pct.1 - marker$pct.2
write.csv(marker, file = "./res06-NK.T_harmony/res06-NK.T_FindAllMarkers_rm.mix_res1_subcluster.csv", row.names = F)

library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(avg_log2FC)) %>%slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)
head(top50, 2)
write.table(top50, file = "./res06-NK.T_harmony/res06-NK.T_FindAllMarkers_rm.mix_res1_subcluster_top50.txt", sep = "\t", quote = F, row.names = F, col.names =F)

library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(diff.pct)) %>% slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)
head(top50, 2)
write.table(top50, file = "./res06-NK.T_harmony/res06-NK.T_FindAllMarkers_rm.mix_res1_subcluster_top50_diff.pct.txt", sep = "\t", quote = F, row.names = F, col.names =F)






########################## cell annotation
Idents(nk.t) <- nk.t$subcluster
new.cluster.id=c("0_0" = "CD8_Tcyto_GZMK", "0_1" = "CD8_Tcyto_GZMB", 
                 "1_0" = "CD4_Tex-like", "1_1" = "CD4_Tfh-like", "1_2" = "CD4_Tcyto_GZMB",
                 "2" = "CD4_Treg", "3" = "CD8_Tcyto_GZMK", 
                 "4" = "CD4_Tcm", "5" = "CD4_Tn",
                 "6_0" = "NK_CD16dim", "6_1" = "NK_CD16hi", "6_2" = "gdT", 
                 "7" = "CD8_Tem", "8" = "Cycling_T"
                 )   
names(new.cluster.id)=levels(nk.t)
new.cluster.id
nk.t <- RenameIdents(nk.t, new.cluster.id)
Idents(nk.t) = factor(Idents(nk.t), levels = c( "CD4_Tn","CD4_Tcm","CD4_Treg", "CD4_Tcyto_GZMB", "CD4_Tfh-like", "CD4_Tex-like",
                                                "CD8_Tem", "CD8_Tcyto_GZMK","CD8_Tcyto_GZMB", 
                                                "gdT","Cycling_T",  "NK_CD16hi", "NK_CD16dim"))
table(Idents(nk.t))


nk.t$cellType = Idents(nk.t)
sum(table(nk.t$cellType)) == ncol(nk.t)

library(paletteer)
color = paletteer_d("ggthemes::Classic_20", n = 20)[c(1, 6, 3:5, 2, 8, 7, 9:10, 20, 12, 18, 14, 13)] 

color = c("#FFBB78FF", "#98DF8AFF", "#1F77B4FF", "#D62728FF", "#AEC7E8FF", 
          "#FF7F0EFF", "#9EDAE5FF", "#FF9896FF", "#9467BDFF",
          "#2CA02CFF","#C5B0D5FF", "#C49C94FF", 
          "#DBDB8DFF", "#F7B6D2FF", "#E377C2FF")


p = DimPlot(nk.t, reduction = "umap", label = T, raster = F, pt.size = 0.2) +
    scale_color_manual(values = color) +
    theme_void() +
    labs(title = "") 
ggsave(p, file = "res06-NK.T_harmony/res06-NK.T_harmony_cellAnno.pdf", width = 5.5, height = 5)

options(repr.plot.width = 5.5, repr.plot.height = 5)
p


#### Figure S8C
Idents(nk.t) = nk.t$cellType
p = DimPlot(nk.t, reduction = "umap", label = T, pt.size = 0.2,split.by = "group", ncol = 2) +
    scale_color_manual(values = color) +
    theme_void() +
    labs(title = "") 
ggsave(p, file = "res06-NK.T_harmony//FigS8C-NK.T_harmony_cellAnno_split.grade.pdf", width = 5*2, height = 5*1)
options(repr.plot.width = 5*2, repr.plot.height = 5*1)
p

p = DimPlot(nk.t, reduction = "umap", label = F, pt.size = 3,raster = T, split.by = "sample", ncol = 3) +
    scale_color_manual(values = color) +
    theme_void() +
    labs(title = "") 
ggsave(p, file = "res06-NK.T_harmony//res06-NK.T_harmony_cellAnno_sample.pdf", width = 5*3, height = 5*2)
options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p

##### Figure S8C
gene = c( "CD3E",  "TRAC","TRDC","CD4", "CD8A", # "CD3D","CD3G",
         "IL7R","SELL","TCF7",# naive "CCR7","LEF1", 
         # "S100A4", "CCL5", 
         "ANXA2", "SCML4","JAML","LPAR6",# "CXCR6","CD69",# memory
         "FOXP3","IL2RA", # treg
         "GZMB","GZMK", "GZMA", "GNLY","PRF1","EOMES","RUNX3", "CX3CR1", "IFNG", "TNF",# "MAF","IL21",# cyto
         "CXCL13","BCL6","CXCR5", # Tfh/Tph
         "PDCD1","CTLA4",  "HAVCR2","LAG3","TIGIT",# "TOX", # Tex
         # gdT
         "KLRF2","EPS8L2","DPF3", # "TNFRSF18","SPINK2", 
         # Cycling
         "PCNA","TYMS","MCM2",
         # NK
         "NCAM1","FCGR3A", "KLRD1", "KLRG1", "KLRF1"# "NCR1","NKG7","KLRK1"
)
table(gene)[table(gene) > 1]
Idents(nk.t) = factor(nk.t$cellType, levels = rev(levels(nk.t$cellType)))
p = VlnPlot(nk.t, features = gene, stack  = T, fill = "ident", cols = rev(color) ) + NoLegend() + labs(y = "") +
    theme(strip.text = element_text(hjust = 1))
ggsave(p, file = "res06-NK.T_harmony//FigS8C-NK.T_harmony_cellAnno_VlnPlot.pdf", width = 12, height = 5)
options(repr.plot.width = 12, repr.plot.height = 5)
p

Idents(nk.t) = factor(nk.t$cellType, levels = rev(levels(nk.t$cellType)))
p = DotPlot(nk.t, features = as.character(unlist(gene))) +
    scale_color_distiller(palette = "RdYlBu") + 
    theme_bw() + labs(x = "", y = "") + 
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 15),
          axis.text.y = element_text(size = 15))
ggsave(p, file = "res06-NK.T_harmony//res06-NK.T_harmony_cellAnno_DotPlot.pdf", width = 13, height = 5)
options(repr.plot.width = 13, repr.plot.height = 4.5)
p


##### Figure S8C
nk.t$sample = factor(nk.t$sample, levels = unique(nk.t$sample))
sum(table(nk.t$sample)) == ncol(nk.t)
nk.t.stat = as.data.frame(table(nk.t$cellType, nk.t$sample))
nk.t.stat.prop = ddply(nk.t.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(nk.t.stat.prop)[1:2] <- c("cluster", "group")
head(nk.t.stat.prop, 2)
p = ggplot(nk.t.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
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
ggsave(p, file = "res06-NK.T_harmony//FigS8C-NK.T_harmony_rm.mix_cellAnno_barplot.pdf", width = 6, height = 5)
options(repr.plot.width = 6, repr.plot.height = 5)
p




nk.t$group = factor(nk.t$group, levels = unique(nk.t$group))
sum(table(nk.t$group)) == ncol(nk.t)
nk.t.stat = as.data.frame(table(nk.t$cellType, nk.t$group))
nk.t.stat.prop = ddply(nk.t.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(nk.t.stat.prop)[1:2] <- c("cluster", "group")
head(nk.t.stat.prop, 2)
p = ggplot(nk.t.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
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
ggsave(p, file = "res06-NK.T_harmony//res06-NK.T_harmony_rm.mix_cellAnno_grade_barplot.pdf", width = 5, height = 5)
options(repr.plot.width = 5, repr.plot.height = 5)
p








###############  iLISI and cLISI
library(lisi)
library(patchwork)

all_emb <- Embeddings(nk.t, reduction = "integrated.harmony")
all_meta <- nk.t@meta.data
cat("Computing LISI...\n")
all_lisi <- compute_lisi(
  X = all_emb,
  meta_data = all_meta,
  label_colnames = c("sample", "cellType"),
  perplexity = 30
)

all_df <- all_meta
all_df$iLISI_batch <- all_lisi$sample
all_df$cLISI_type  <- all_lisi$cellType
all_df
p1_ilisi <- ggplot(all_df, aes(x = cellType, y = iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
  theme_classic() +
  labs(title = "all: Batch Mixing (iLISI)", x = "", y = "iLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
p1_clisi <- ggplot(all_df, aes(x = cellType, y = cLISI_type, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
  theme_classic() +
  labs(title = "all: Cell Type Purity (cLISI)", x = "", y = "cLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
combined_plot <- (p1_ilisi | p1_clisi)  & scale_fill_manual(values = color)
options(repr.plot.width = 4*2, repr.plot.height = 3*1)
combined_plot 

saveRDS(nk.t, file = "res06-NK.T_harmony/res06-NK.T_harmony_rm.mix_cellAnno.rds")


############### Ro/e
library(Startrac)
library(pheatmap)

nk.t$group = factor(nk.t$group, levels = intersect(levels(nk.t$group), unique(nk.t$group)))
table(nk.t$group)
nk.t$cellType = factor(nk.t$cellType, levels = intersect(levels(nk.t$cellType), unique(nk.t$cellType)))
table(nk.t$cellType)

data_use <- nk.t@meta.data
dim(data_use)
Roe <- calTissueDist(data_use, byPatient = F, 
                     colname.patient = "sample",
                     colname.cluster = "cellType", 
                     colname.tissue = "group", 
                     method = "chisq",
                     min.rowSum = 0 
                    )
write.csv(Roe, file = "res06-NK.T_harmony/Roe_nk.t_group.csv")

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
    filename = "res06-NK.T_harmony/Roe_nk.t_group.pdf", width = 5, height = 5
)


#### Figure 8F
p = VlnPlot(nk.t, features = c("IFNG"), group.by = "cellType", split.by = "group", cols = c("#287392", "#864D23")) +
    theme(legend.position = "right", axis.text.x = element_text(size = 15)) + labs(x = "")
ggsave(p, file = "Fig8F-IFNG_vlnPlot.pdf", width = 8, height = 4)

options(repr.plot.width = 8, repr.plot.height = 4)
p

#### Figure 8F
p = FeaturePlot(nk.t, features = c("IFNG"),  split.by = "group", cols = c("lightgrey", "red")) +
    theme(legend.position = "right")
ggsave(p, file = "Fig8F-IFNG_FeaturenPlot.pdf", width = 4.5*2, height = 4)
options(repr.plot.width = 4.5*2, repr.plot.height = 4)
p

#### Figure 8G
p = VlnPlot(nk.t, features = c("GZMK", "GZMB"), group.by = "cellType", split.by = "group", 
            cols = c("#287392", "#864D23"), ncol = 1) &
    theme(legend.position = "right", axis.text.x = element_text(size = 15)) + labs(x = "")
ggsave(p, file = "Fig8G-GZMK.GZMB_vlnPlot.pdf", width = 8, height = 4*2)
options(repr.plot.width = 8, repr.plot.height = 4*2)
p

#### Figure 8G
p = FeaturePlot(nk.t, features = c("GZMK", "GZMB"),  split.by = "group", cols = c("lightgrey", "red")) +
    theme(legend.position = "right")
ggsave(p, file = "Fig8G-GZMK.GZMB_FeaturenPlot.pdf", width = 4.5*2, height = 4*2)
options(repr.plot.width = 4.5*2, repr.plot.height = 4*2)
p


