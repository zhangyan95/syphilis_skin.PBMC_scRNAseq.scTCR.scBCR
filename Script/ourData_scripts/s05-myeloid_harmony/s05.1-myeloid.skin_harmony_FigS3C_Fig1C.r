library(Seurat)
library(ggplot2)
library(dplyr)
# library(clustree)
library(patchwork)

all.cells = readRDS("res01-all.cells_cellAnno/res01-all.cells_cellAnno.rds")
all.cells
head(all.cells, 2)

options(repr.plot.width = 6, repr.plot.height = 5)
DimPlot(all.cells, reduction = "umap", label = T)


# ==========================================
# 1. myeloid skin
# ==========================================
myel <- subset(all.cells, cellType %in% c("pDC", "DC/Mono-Mac", "Mast") & tissue == "skin")
myel

table(myel$cellType)
table(myel$tissue)
table(myel$tissue_grade)
table(myel$orig.ident)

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

myel[["RNA"]] <- split(myel[["RNA"]], f = myel$orig.ident)
myel

Layers(myel[["RNA"]])

options(repr.plot.width = 12, repr.plot.height = 4*1)
VlnPlot(myel, feature = c("nCount_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(myel, feature = c("nFeature_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(myel, feature = c("percent.mt_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(myel, feature = c("percent.ribo_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 


# ==========================================
# 2. Check the correlation between PC and nFeature, nCount, and percent
# ==========================================
myel <- myel %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
    ScaleData() %>%
    RunPCA(npcs = 40, verbose = FALSE) 

# check batch effect
tmp = myel %>%
    RunUMAP(dims = 1:30, reduction = "pca", reduction.name = "umap.merge") %>%
    FindNeighbors(reduction = "pca", dims = 1:30) %>%
    FindClusters(resolution = 0.5)

options(repr.plot.width = 5*3, repr.plot.height = 5*6)
DimPlot(tmp, reduction = "umap.merge", split.by = "orig.ident", ncol = 3)

# ==========================================
# 2.1 checking technical Noise
# ==========================================
# Check whether the PC space is strongly dominated by tissue of origin (Skin vs PBMC)
qc.vars <- c("nCount_RNA", "nFeature_RNA", "percent.mt_RNA", "percent.ribo_RNA")

check_qc_per_tissue <- function(obj, tissue_name) {
    cells_sub <- WhichCells(obj, expression = tissue == tissue_name)
    sub_obj <- subset(obj, cells = cells_sub)
    
    sub_obj <- RunPCA(sub_obj, npcs = 20, verbose = FALSE)
    sub_emb <- Embeddings(sub_obj, "pca")
    sub_meta <- sub_obj@meta.data
    
    do.call(rbind, lapply(qc.vars, function(v) {
        data.frame(
            Tissue = tissue_name,
            variable = v,
            PC = colnames(sub_emb)[1:20],
            correlation = sapply(1:20, function(i) {
                cor(sub_emb[, i], sub_meta[[v]], method = "spearman", use = "complete.obs")
            })
        )
    }))
}

skin_cor <- check_qc_per_tissue(myel, "skin")
local_cor <- skin_cor
local_cor$PC <- factor(local_cor$PC, levels = paste0("PC_", 1:20))

options(repr.plot.width = 8*2, repr.plot.height =4)
ggplot(local_cor, aes(x = PC, y = variable, fill = correlation)) +
    geom_tile(color = "white") +
    geom_text(aes(label = round(correlation, 2)), size = 5) +   
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-1, 1)) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5), 
          axis.text = element_text(size = 15),
          strip.text = element_text(size = 20)) +
    labs(x = NULL, y = NULL, fill = "Spearman\ncorrelation") +
    facet_wrap(~Tissue)

local_cor %>%
    select(Tissue, variable, PC, correlation) %>%
    tidyr::pivot_wider(names_from = PC, values_from = correlation)


# ==========================================
# 2.2 Sample Reproducibility Check — Accurately Identifying Technical Noise
# ==========================================
check_qc_per_sample <- function(obj, sample_name) {
    cells_sub <- WhichCells(obj, expression = orig.ident == sample_name)
    sub_obj <- subset(obj, cells = cells_sub)

    if (ncol(sub_obj) < 50) {
        warning(sprintf("Sample %s has only %d cells, skipping.", 
                        sample_name, ncol(sub_obj)))
        return(NULL)
    }
    
    sub_obj <- RunPCA(sub_obj, npcs = 20, verbose = FALSE)
    sub_emb  <- Embeddings(sub_obj, "pca")
    sub_meta <- sub_obj@meta.data
    
    n_pc <- min(20, ncol(sub_emb))  
    
    do.call(rbind, lapply(qc.vars, function(v) {
        data.frame(
            sample   = sample_name,
            variable = v,
            PC       = colnames(sub_emb)[1:n_pc],
            correlation = sapply(1:n_pc, function(i) {
                cor(sub_emb[, i], sub_meta[[v]],
                    method = "spearman", use = "complete.obs")
            })
        )
    }))
}

samples <- unique(myel$orig.ident) 

sample_cor_list <- lapply(samples, function(s) {
    check_qc_per_sample(myel, s)
})
sample_cor <- do.call(rbind, sample_cor_list)
sample_cor$PC <- factor(sample_cor$PC, levels = paste0("PC_", 1:20))

# Heatmap: 15 sample facets, each with 20 PCs × several QC variables
options(repr.plot.width = 10*3, repr.plot.height = 3*6)
ggplot(sample_cor, aes(x = PC, y = variable, fill = correlation)) +
    geom_tile(color = "white") +
    geom_text(aes(label = round(correlation, 2)), size = 4) +   
    scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                         midpoint = 0, limits = c(-1, 1)) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5, size = 15),
          axis.text    = element_text(size = 15),
          strip.text   = element_text(size = 20)) +
    labs(x = NULL, y = NULL, fill = "Spearman\ncorrelation") +
    facet_wrap(~sample, ncol = 3)    

sample_cor %>%
    select(sample, variable, PC, correlation) %>%
    tidyr::pivot_wider(names_from = PC, values_from = correlation)

# ==========================================
# 2.3 Loading Genes
# ==========================================
# Examine and visualize PCA results a few different ways
print(myel[["pca"]], dims = 1:30, nfeatures = 30)



# ==========================================
# 3. harmony
# ==========================================
myel <- myel %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
    ScaleData(vars.to.regress = c("nCount_RNA", "percent.mt_RNA")) %>%
    RunPCA(npcs = 40, verbose = FALSE) 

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
p2 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.3")
p3 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.5")
p4 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.8")
p5 = DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.1")
p = wrap_plots(list(p1,p2,p3,p4,p5), ncol = 3)

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(myel, reduction = "umap", label = T)

options(repr.plot.width = 5*3, repr.plot.height = 5)
DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.3", split.by = "tissue_grade")

options(repr.plot.width = 5*6, repr.plot.height = 5*2)
DimPlot(myel, reduction = "umap", label = T, group.by = "RNA_snn_res.0.3", split.by = "orig.ident", ncol = 6)

# subcluster
Idents(myel) = myel$RNA_snn_res.0.3
myel <- FindSubCluster(myel, cluster = "4", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.1)
table(myel$subcluster)
myel$subcluster <- factor(myel$subcluster, levels = c(0:3, paste0("4_", 0:1), 5:12))

# celltype.color <- c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f","#8bc96d","#4dae47","#5c9e43","#b79973","#f38989","#ec5051","#e32427","#ef6a45","#f9b769","#f9a341","#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8","#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28")
options(repr.plot.width =6, repr.plot.height = 5)
DimPlot(myel, reduction = "umap", group.by = "subcluster", label = T,label.size = 5, # cols = celltype.color, 
        raster = F)





# ==========================================
# 4. cell marker
# ==========================================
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
              # NKT = c(), 
              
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
Idents(myel) = myel$`RNA_snn_res.0.3`

options(repr.plot.width = 35, repr.plot.height = 10)
DotPlot(myel, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

marker = list(myel = c("LYZ"),
              mac = c("CD14", "CD163", "CD68","FCGR2A", "MS4A6A", "C1QB", "IL1B","FOLR2", "TREM2"),
              pDC = c( "IRF7",  "SPIB", "SOX4"),
              cDC1 = c("CLEC9A", "IRF8", "WDFY4"),
              cDC2 = c("CLEC10A", "CD1C", "FCER1A"),
              migDC = c("CCR7"),
              LC = c("CD207", "CD1A"),
              mast = c("CPA3", "TPSAB1"),
              cycling = c("MKI67", "CENPH", "CENPW", "UBE2C"),
              LEC = c("MMRN1", "LYVE1","CCL21"), 
              KC = c("KRT5", "KRT14"),
              T = c("CD3D", "CD3E", "CD3G")
              )

DefaultAssay(myel) = "RNA"
Idents(myel) = myel$RNA_snn_res.0.3

options(repr.plot.width = 15, repr.plot.height = 6)
DotPlot(myel, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(myel) = "RNA"

options(repr.plot.width = 15, repr.plot.height = 8)
VlnPlot(myel, features = setdiff(unique(unlist(marker)), "TRAV24"), group.by = "RNA_snn_res.0.3", stack = T) + labs(y = "") + NoLegend()

DefaultAssay(myel) = "RNA"
Idents(myel) = myel$subcluster

options(repr.plot.width = 15, repr.plot.height = 6)
DotPlot(myel, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(myel) = "RNA"

options(repr.plot.width = 15, repr.plot.height = 8)
VlnPlot(myel, features = setdiff(unique(unlist(marker)), "TRAV24"), group.by = "subcluster", stack = T) + labs(y = "") + NoLegend()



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

gene = c("C1QB", "FOLR2", "IL1B", "TREM2", "CXCL13")
options(repr.plot.width = 4.5*6, repr.plot.height = 4*1)
FeaturePlot(myel, reduction = "umap", features = gene, cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

gene = c("C1QB", "FOLR2", "IL1B", "TREM2", "CXCL13", "MARCO", "FCN1", "S100A8", "S100A12")
options(repr.plot.width = 5, repr.plot.height = 6)
VlnPlot(myel, features = gene, group.by = "RNA_snn_res.0.5", stack = T, pt.size =0)

gene = c("LYZ", "CD68", "CD163", "C1QA", "C1QB", "C1QC", "CSF1R", "FCER1G", "TYROBP", "LST1")
options(repr.plot.width = 5, repr.plot.height = 6)
VlnPlot(myel, features = gene, group.by = "RNA_snn_res.0.5", stack = T, pt.size =0)

gene = c("LYZ", "FCGR3A", "CX3CR1", "C1QB", "C1QC", "FCN1", "ISG15", "CD86", "CD163", "IL1B", "CXCL9", "CXCL10", "IL10", "TGFB1", "MT")
options(repr.plot.width = 5, repr.plot.height = 6)
VlnPlot(myel, features = gene, group.by = "subcluster",stack = T, pt.size =0)



# ==========================================
# 5. nCount, nFeature, percent.mt
# ==========================================
options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(myel, feature = c("nCount_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(myel, feature = c("nFeature_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(myel, feature = c("percent.mt_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(myel, feature = c("percent.ribo_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(myel, feature = c("nCount_RNA"), group.by = "RNA_snn_res.0.3", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(myel, feature = c("nFeature_RNA"), group.by = "RNA_snn_res.0.3", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(myel, feature = c("percent.mt_RNA"), group.by = "RNA_snn_res.0.3", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(myel, feature = c("percent.ribo_RNA"), group.by = "RNA_snn_res.0.3", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(myel, feature = c("nCount_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(myel, feature = c("nFeature_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(myel, feature = c("percent.mt_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(myel, feature = c("percent.ribo_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)

# DefaultAssay(myel) <- "RNA"
# s.genes <- cc.genes$s.genes 
# g2m.genes <- cc.genes$g2m.genes 
# myel <- CellCycleScoring(myel, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE) 
# myel$CC.Difference <- myel$S.Score - myel$G2M.Score



# ==========================================
# 6. FindAllMarkers
# ==========================================
DefaultAssay(myel) = "RNA"
Idents(myel) = myel$subcluster
marker = FindAllMarkers(myel)
marker$diff.pct = marker$pct.1 - marker$pct.2
head(marker, 2)
write.csv(marker, file = "./res02-myeloid.skin_harmony/res02-myeloid.skin_FindAllMarkers_subcluster.csv", row.names = F)


library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(avg_log2FC)) %>%slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)
head(top50, 2)
write.table(top50, file = "./res02-myeloid.skin_harmony/res02-myeloid.skin_FindAllMarkers_res0.5_top50.txt", sep = "\t", quote = F, row.names = F, col.names =F)



gene = c("FPR1", "RHOC", "FCGR3A", "TESC", "FABP5", "PLP2", "SERPINA1", "UCP2", "LILRA2", "SYNGR2", "LRRC25", "CORO1A",
         "RNASE1", "SELENOP", "FOLR2", "F13A1", "MS4A6A", "DAB2", "C1QA", "SLC40A1", "C1QC", "STAB1", "LILRB5", "LGMN", "PLTP", "C1QB",
         "PDE4B", "G0S2", "DOCK4", "GK", "SIPA1L1", "IL1B", "TNFAIP3", "FNDC3B", "IRAK2", "SERPINB9", "SLC2A3", "EREG")

options(repr.plot.width = 6, repr.plot.height = 15)
VlnPlot(myel, features = gene, group.by = "cellType",stack = T, flip = T,pt.size =0) + NoLegend()


# ==========================================
# 7. cell annotation
# ==========================================
Idents(myel) <- myel$subcluster
new.cluster.id=c("0" = "IL1B+_Mac", "1" = "IL1B+_Mac", "2" = "FLOR2+_Mac",   "3" = "FCGR3A+_Mac",
                 "4_0" = "cDC2","4_1" = "LC", "5" = "cDC2", "6" = "Mast",
                 "7" = "Doublets_1", "8" = "pDC", "9" = "migDC",
                 "10" = "Neutrophil", "11" = "cDC1", "12" = "Doublets_2"
                 )   
names(new.cluster.id)=levels(myel)
new.cluster.id
myel <- RenameIdents(myel, new.cluster.id)
table(Idents(myel))
Idents(myel) <- factor(Idents(myel), levels = c("IL1B+_Mac", "FCGR3A+_Mac", "FLOR2+_Mac", 
                                                "pDC","cDC1", "cDC2", "migDC","LC",
                                                "Neutrophil","Mast",
                                                "Doublets_1", "Doublets_2"))

myel$cellType = Idents(myel)
sum(table(myel$cellType)) == ncol(myel)



# Figure 1C
paletteer::paletteer_d("basetheme::royal")
color = paletteer::paletteer_d("basetheme::royal")[c(7,  8, 10, 4, 9,  6, 2, 1,  3, 5)]
color = c(color, "grey", "lightgrey", "lightgrey", "lightgrey")
celltype.color = c(
'#74C476', '#E5C494', '#E78AC3', '#FCCDE5', 
'#FFD92F', '#E6AB02', '#D94801', '#EF3B2C',  "orange","#F9A46F",
"#3B79A2", "#66A0D2", "#A4A1E7", "#6264A2", "grey")  # 
p = DimPlot(myel, reduction = "umap",label = T,label.size = 4, 
            cols = color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res02-myeloid.skin_harmony/res02-myeloid.skin_harmony_cellAnno.pdf", width = 6, height = 5)

options(repr.plot.width = 6, repr.plot.height = 5)
p


# Figure S3C
color = paletteer::paletteer_d("basetheme::royal")[c(7,  8, 10, 4, 9,  6, 2, 1,  3, 5)]
color = c(color, "grey", "lightgrey", "lightgrey", "lightgrey")
p = DimPlot(myel, reduction = "umap", split.by = "tissue_grade", label = F,label.size = 4, ncol =3,
            cols = color, repel = F, raster = T, pt.size = 3) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res02-myeloid.skin_harmony/FigS3C-myel.skin_cellAnno_split.grade.pdf", 
      width = 5*3, height = 5*1)

options(repr.plot.width = 5*3, repr.plot.height = 5*1)
p

# Figure S3C
marker = list(myel = c("LYZ"),
              mac = c("CD14", "CD163", "CD68", 
                      "IL1B", "S100A8", "PDE4B", "RAK2", "TRAF1", "TNFAIP3",
                      "FCGR3A", "CX3CR1", "LILRA2", "LILRB1", "LST1 ",
                      "FOLR2", 
                      "FCGR2A","MS4A6A"),
              pDC = c( "IRF7",  "SPIB", "SOX4"),
              cDC1 = c("CLEC9A", "IRF8", "WDFY4", "XCR1", "CLNK"),
              cDC2 = c("CLEC10A", "CD1C", "FCER1A"), #, "JAML"
              migDC = c("LAMP3", "CCR7", "BIRC3"), #, "CD83", "CSF2RA"
              LC = c("CD207", "CD1A", "FCGBP"),# , "LIMS2", "SLC18A2"
              
              Neutrophil = c( 'G0S2', 'CXCL8',  'IFITM2' # 'IL1R2', 'FPR2', #'FCGR3B', 'CXCR2','CXCL1', 'NAMPT', 'SOD2', 'BCL2A1'
                             ), 
              mast = c("CPA3", "TPSAB1"),# 
              #cycling = c("MKI67", "CENPH", "CENPW", "UBE2C"),
              KC = c("KRT5", "KRT14"),
              T = c("CD3D", "CD3E")
              )
table(unlist(marker))[table(unlist(marker))>1 ]

color = paletteer::paletteer_d("basetheme::royal")[c(7,  8, 10, 4, 9,  6, 2, 1,  3, 5)]
color = c(color, "grey", "lightgrey")
Idents(myel) = factor(myel$cellType, levels = rev(levels(myel$cellType)))
p = VlnPlot(myel, features = unlist(marker), stack  = T, fill = "ident", cols = rev(color) ) + 
    NoLegend() + labs(y = "")+
    theme(strip.text = element_text(size = 12, hjust = 1),
          axis.text = element_text(size = 12))
ggsave(p, file = "res02-myeloid.skin_harmony//FigS3C-myel_marker_VlnPlot_new.pdf", width = 15, height = 5)
options(repr.plot.width = 15, repr.plot.height = 5)
p


saveRDS(myel, file = "res02-myeloid.skin_harmony/res02-myel.skin_cellAnno.rds")




# ==========================================
# 8. remove doublets
# ==========================================
myel.rm.mix = subset(myel, cellType != "Doublets_1" & cellType != "Doublets_2")
myel.rm.mix$cellType = factor(myel.rm.mix$cellType, levels = 
                              setdiff(levels(myel.rm.mix$cellType), c("Doublets_1", "Doublets_2")))
sum(table(myel.rm.mix$cellType)) == ncol(myel.rm.mix)

# Figure 1C
Idents(myel) = myel$cellType
p = DimPlot(myel.rm.mix, reduction = "umap",label = T,label.size = 4, 
            cols = color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res02-myeloid.skin_harmony/Fig1C-myel.skin_harmony_cellAnno_rm.mix.pdf", width = 6, height = 5)

options(repr.plot.width = 6, repr.plot.height = 5)
p

p = DimPlot(myel.rm.mix, reduction = "umap", split.by = "tissue_grade", label = T,label.size = 4, ncol =3,
            cols = color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
#ggsave(p, file = "res02-myeloid.skin_harmony/res02-myel.skin_cellAnno_split.sample.pdf", 
#       width = 5*3, height = 5*1)

options(repr.plot.width = 5*3, repr.plot.height = 5*1)
p


# ==========================================
# 9. cell proporation
# ==========================================
library(plyr)
library(tidyr)
library(ggplot2)
library(ggalluvial)

myel.rm.mix$orig.ident = factor(myel.rm.mix$orig.ident, levels = unique(myel.rm.mix$orig.ident))
sum(table(myel.rm.mix$orig.ident)) == ncol(myel.rm.mix)

myel.rm.mix.stat = as.data.frame(table(myel.rm.mix$cellType, myel.rm.mix$orig.ident))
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

options(repr.plot.width = 7.5, repr.plot.height = 6)
p



# Figure S3C
myel.rm.mix$sample = factor(myel.rm.mix$sample, levels = unique(myel.rm.mix$sample))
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
ggsave(p, file = "res02-myeloid.skin_harmony/FigS3C-myel.skin_harmony_cellAnno_rm.mix_barplot_smaple.pdf", width = 7.5, height = 6)

options(repr.plot.width = 7.5, repr.plot.height = 6)
p




myel.rm.mix$tissue_grade = factor(myel.rm.mix$tissue_grade, levels = unique(myel.rm.mix$tissue_grade))
sum(table(myel.rm.mix$tissue_grade)) == ncol(myel.rm.mix)

myel.rm.mix.stat = as.data.frame(table(myel.rm.mix$cellType, myel.rm.mix$tissue_grade))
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
ggsave(p, file = "res02-myeloid.skin_harmony/res02-myel.skin_harmony_cellAnno_rm.mix_barplot_grade.pdf", width = 5, height = 6)

options(repr.plot.width = 5, repr.plot.height = 6)
p



# ==========================================
# 10. cell marker vlnplot
# ==========================================
gene = unique(c("LYZ", "CD68", "CD163", "C1QA", "C1QB", "C1QC", "CSF1R", "FCER1G", "TYROBP", "LST1",
        "C1QB", "FOLR2", "IL1B", "TREM2", "CXCL13", "MARCO", "FCN1", "S100A8", "S100A12"))
options(repr.plot.width = 12, repr.plot.height = 6)
VlnPlot(myel, features = gene, group.by = "cellType", stack = T, pt.size =0)



# ==========================================
# 11. skin - LISI (cLISI and iLISI)
# ==========================================
library(lisi)

myel.rm.mix = subset(myel, cellType != "Doublets_1" & cellType != "Doublets_2")
myel.rm.mix$cellType = factor(myel.rm.mix$cellType, levels = 
                              setdiff(levels(myel.rm.mix$cellType), c("Doublets_1", "Doublets_2")))
sum(table(myel.rm.mix$cellType)) == ncol(myel.rm.mix)


all_emb <- Embeddings(myel.rm.mix, reduction = "integrated.harmony")
all_meta <- myel.rm.mix@meta.data

skin_cells <- rownames(all_meta)[grepl("_skin$", all_meta$orig.ident, ignore.case = T)]

cat("Computing LISI for Skin...\n")
skin_emb <- all_emb[skin_cells, ]
skin_meta <- all_meta[skin_cells, c("orig.ident", "cellType")]

skin_lisi <- compute_lisi(
  X = skin_emb,
  meta_data = skin_meta,
  label_colnames = c("orig.ident", "cellType"),
  perplexity = 30
)

skin_df <- skin_meta
skin_df$iLISI_batch <- skin_lisi$orig.ident
skin_df$cLISI_type  <- skin_lisi$cellType
skin_df$Group <- "Skin"
write.csv(skin_df, file = "skin.myel_lisi_df.csv")

color = paletteer::paletteer_d("basetheme::royal")[c(7,  8, 10, 4, 9,  6, 2, 1,  3, 5)]
color = c(color, "grey", "lightgrey", "lightgrey", "lightgrey")

p1_skin_ilisi <- ggplot(skin_df, aes(x = cellType, y = iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "Skin: Batch Mixing (iLISI)", x = "", y = "iLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

p1_skin_clisi <- ggplot(skin_df, aes(x = cellType, y = cLISI_type, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "Skin: Cell Type Purity (cLISI)", x = "", y = "cLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

combined_plot <- (p1_skin_ilisi | p1_skin_clisi) & scale_fill_manual(values = color)
ggsave(combined_plot, file = "skin.myel_lisi.pdf", width = 4*2, height = 3)

options(repr.plot.width = 4*2, repr.plot.height = 4*1)
print(combined_plot)





# ==========================================
# 12. ROUGE
# ==========================================
library(ROGUE)
library(tibble) 

expr <- as.matrix(GetAssayData(myel.rm.mix, assay = "RNA", layer = "counts"))
expr <- matr.filter(expr, min.cells = 10, min.genes = 10)
ent.res <- SE_fun(expr)
head(ent.res)
SEplot(ent.res)

rogue.value <- CalculateRogue(ent.res, platform = "UMI")
rogue.value

meta = myel.rm.mix@meta.data
rogue.res <- rogue(expr, labels = meta$cellType, samples = meta$sample, platform = "UMI", span = 0.6)
rogue.res

rogue.boxplot(rogue.res)


# ==========================================
# 13. skin - Ro/e
# ==========================================
library(Startrac)
library(pheatmap)

skin = subset(myel.rm.mix, tissue == "skin")
table(skin$tissue)

skin$tissue_grade = factor(skin$tissue_grade, levels = intersect(levels(myel.rm.mix$tissue_grade), unique(skin$tissue_grade)))
table(skin$tissue_grade)

skin$cellType = factor(skin$cellType, levels = intersect(levels(myel.rm.mix$cellType), unique(skin$cellType)))
table(skin$cellType)

data_use <- skin@meta.data
dim(data_use)

Roe <- calTissueDist(data_use, byPatient = F, 
                     colname.patient = "sample", 
                     colname.cluster = "cellType", 
                     colname.tissue = "tissue_grade", 
                     method = "chisq", 
                     min.rowSum = 30 
                    )
write.csv(Roe, file = "./res02-myeloid.skin_harmony/Roe_skin.myel_grade.csv")

options(rerp.plot.width = 5, repr.plot.height = 10)
pheatmap(
    Roe,
    scale = "none",
    display_numbers = TRUE,
    number_color = "black",
    number_format = "%.2f",
    color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
    cluster_rows = F,
    cluster_cols = F,
    fontsize = 10,
    fontsize_row = 10,
    fontsize_col = 10,
    border_color = "grey80",
    cellwidth = 30,
    cellheight = 25
)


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

options(rerp.plot.width = 5, repr.plot.height = 10)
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
    cellheight = 25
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
    filename = "res02-myeloid.skin_harmony/Roe_skin.myel_grade.pdf", width = 5, height = 10
)


