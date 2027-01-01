library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)
library(lisi)

pbmc.sample.list = readRDS("../03-filt/PBMC_DF_list.rds")
skin.sample.list = readRDS("../03-filt/skin_DF_list.rds")
sample.list = c(pbmc.sample.list, skin.sample.list)
sample.list

# ==========================================
# 1. combine samples
# ==========================================
combined.obj <- merge(
  x = sample.list[[1]],
  y = sample.list[-1],
  add.cell.ids = names(sample.list),
  project = "syphilis"
)
combined.obj

Layers(combined.obj[["RNA"]])

count.layers <- grep( "^counts\\.",  Layers(combined.obj[["RNA"]]),  value = TRUE)
combined.obj <- DietSeurat(combined.obj, assays = c("RNA", "original.RNA"), layers = c("counts"),  
                           dimreducs = NULL,   graphs = NULL)
combined.obj
Layers(combined.obj[["RNA"]])


# ==========================================
# 2. meta data
# ==========================================
combined.obj$orig.ident = factor(combined.obj$orig.ident, levels = c(names(skin.sample.list), names(pbmc.sample.list) ))
sum(table(combined.obj$orig.ident)) == ncol(combined.obj)

combined.obj$sequencing <- combined.obj$orig.ident
table(combined.obj$sequencing)

combined.obj$sample <- as.character(combined.obj$orig.ident)
combined.obj$sample [ combined.obj$sample %in% c("SS523_dermis_skin", "SS523_epidermis_skin")] <- "SS523_skin"
combined.obj$sample <- factor(combined.obj$sample, levels = unique(gsub("_dermis|_epidermis", "", levels(combined.obj$orig.ident))))
sum(table(combined.obj$sample)) == ncol(combined.obj)
table(combined.obj$sample, combined.obj$orig.ident)

combined.obj$patient = gsub("_.*", "", combined.obj$orig.ident)
table(combined.obj$patient, combined.obj$orig.ident)

combined.obj$tissue = gsub(".*_", "", combined.obj$orig.ident)
combined.obj$tissue = factor(combined.obj$tissue, levels = c("skin", "PBMC"))
sum(table(combined.obj$tissue)) == ncol(combined.obj)
table(combined.obj$tissue, combined.obj$orig.ident)

combined.obj$grade = stringr::str_extract(combined.obj$patient, "^[A-Z]+")
combined.obj$grade = factor(combined.obj$grade, levels = c("HC", "PS", "SS"))
sum(table(combined.obj$grade)) == ncol(combined.obj)
table(combined.obj$grade, combined.obj$orig.ident)

combined.obj$tissue_grade = paste0(combined.obj$tissue, "_", combined.obj$grade)
combined.obj$tissue_grade = factor(combined.obj$tissue_grade, levels = c("skin_HC", "skin_PS", "skin_SS", 
                                                                         "PBMC_HC", "PBMC_PS", "PBMC_SS"))
sum(table(combined.obj$tissue_grade)) == ncol(combined.obj)
table(combined.obj$tissue_grade, combined.obj$orig.ident)



# ==========================================
# 3. Check the correlation between PC and nFeature, nCount, and percent
# ==========================================
combined.obj <- combined.obj %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
    ScaleData() %>%
    RunPCA(npcs = 40, verbose = FALSE)

# check batch effect
tmp = combined.obj %>%
    RunUMAP(dims = 1:30, reduction = "pca", reduction.name = "umap.merge") %>%
    FindNeighbors(reduction = "pca", dims = 1:30) %>%
    FindClusters(resolution = 0.5)
options(repr.plot.width = 5*3, repr.plot.height = 5*6)
DimPlot(tmp, reduction = "umap.merge", split.by = "orig.ident", ncol = 3)

# ==========================================
# 3.1 checking organizational differences vs. technical mixing
# ==========================================
# Check whether the PC space is strongly dominated by tissue of origin (Skin vs PBMC)
p_tissue <- DimPlot(combined.obj, reduction = "pca", group.by = "tissue") + 
  theme_classic() + 
  labs(title = "PCA colored by Tissue")
options(repr.plot.width = 5, repr.plot.height = 5)
print(p_tissue)

# Calculate the correlation between the first 20 PCs and QC metrics
pca.emb <- Embeddings(combined.obj, "pca")
meta <- combined.obj@meta.data
qc.vars <- c("nCount_RNA", "nFeature_RNA", "percent.mt_RNA", "percent.ribo_RNA")

pc.cor.global <- do.call(
    rbind,
    lapply(qc.vars, function(v) {
        data.frame(
            variable = v,
            PC = colnames(pca.emb)[1:20],
            correlation = sapply(1:20, function(i) {
                cor(pca.emb[, i], meta[[v]], method = "spearman", use = "complete.obs")
            })
        )
    })
)
pc.cor.global$PC <- factor(pc.cor.global$PC, levels = paste0("PC_", 1:20))

# Create a global correlation heatmap (high correlation is only an indication, not a direct basis for regression.)
options(repr.plot.width = 8, repr.plot.height =4)
ggplot(pc.cor.global, aes(x = PC, y = variable, fill = correlation)) +
    geom_tile(color = "white") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-1, 1)) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, hjust = 0.5), 
          axis.text = element_text(size = 15),
          strip.text = element_text(size = 20)) +
    labs(x = NULL, y = NULL, fill = "Spearman\ncorrelation", title = "Global Correlation (Skin + PBMC)")

# ==========================================
# 3.2 Localized/Segmented Organization Screening—Precisely Identifying Technical Noise
# ==========================================
# Given that skin cells are inherently larger than PBMCs and capture more RNA, examining global correlations directly can be misleading. 
# It is recommended to examine correlations separately within the skin and PBMC groups:

check_qc_per_tissue <- function(obj, tissue_name) {
    cells_sub <- WhichCells(obj, expression = tissue == tissue_name)
    sub_obj <- subset(obj, cells = cells_sub)
    
    sub_obj <- RunPCA(sub_obj, npcs = 20, verbose = FALSE)
    sub_emb <- Embeddings(sub_obj, "pca")
    sub_meta <- sub_obj@meta.data
    
    # corr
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

skin_cor <- check_qc_per_tissue(combined.obj, "skin")
pbmc_cor <- check_qc_per_tissue(combined.obj, "PBMC")
local_cor <- rbind(skin_cor, pbmc_cor)

# Examine the heatmaps after grouping by tissue: 
# only if PC1/PC2 within a given tissue still shows an extremely strong correlation with nCount does it indicate that the tissue is severely affected by sequencing depth technical artifacts.

local_cor$PC <- factor(local_cor$PC, levels = paste0("PC_", 1:20))
options(repr.plot.width = 8*2, repr.plot.height =4)
ggplot(local_cor, aes(x = PC, y = variable, fill = correlation)) +
    geom_tile(color = "white") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-1, 1)) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, hjust = 0.5), 
          axis.text = element_text(size = 15),
          strip.text = element_text(size = 20)) +
    labs(x = NULL, y = NULL, fill = "Spearman\ncorrelation") +
    facet_wrap(~Tissue)

# ==========================================
# 3.3 Sample Reproducibility Check — Accurately Identifying Technical Noise
# ==========================================
check_qc_per_sample <- function(obj, sample_name) {
    cells_sub <- WhichCells(obj, expression = orig.ident == sample_name)
    sub_obj <- subset(obj, cells = cells_sub)
    
    # When the number of sample cells is too small, PCA is unstable; skip it and issue a warning
    if (ncol(sub_obj) < 50) {
        warning(sprintf("Sample %s has only %d cells, skipping.", 
                        sample_name, ncol(sub_obj)))
        return(NULL)
    }
    
    sub_obj <- RunPCA(sub_obj, npcs = 20, verbose = FALSE)
    sub_emb  <- Embeddings(sub_obj, "pca")
    sub_meta <- sub_obj@meta.data
    
    n_pc <- min(20, ncol(sub_emb))   # When cells are few, PC may be less than 20
    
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

samples <- unique(combined.obj$orig.ident)   

sample_cor_list <- lapply(samples, function(s) {
    check_qc_per_sample(combined.obj, s)
})
sample_cor <- do.call(rbind, sample_cor_list)

sample_cor$PC <- factor(sample_cor$PC, levels = paste0("PC_", 1:20))

# Heatmap: 15 sample facets, each with 20 PCs × several QC variables
options(repr.plot.width = 8*3, repr.plot.height = 4*6)
ggplot(sample_cor, aes(x = PC, y = variable, fill = correlation)) +
    geom_tile(color = "white") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                         midpoint = 0, limits = c(-1, 1)) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, hjust = 0.5,size = 15),
          axis.text    = element_text(size = 15),
          strip.text   = element_text(size = 20)) +
    labs(x = NULL, y = NULL, fill = "Spearman\ncorrelation") +
    facet_wrap(~sample, ncol = 3)   

# ==========================================
# 3.4 Loading Genes
# ==========================================
# Examine and visualize PCA results a few different ways
print(combined.obj[["pca"]], dims = 1:30, nfeatures = 30)






# ==========================================
# 4. harmony
# ==========================================
combined.obj <- IntegrateLayers(
  object = combined.obj,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.harmony",
  normalization.method = "LogNormalize",
  verbose = FALSE
)

combined.obj

# re-join layers after integration
combined.obj[["RNA"]] <- JoinLayers(combined.obj[["RNA"]])
combined.obj

combined.obj <- combined.obj %>%
  FindNeighbors(reduction = "integrated.harmony", dims = 1:30) %>%
  FindClusters(resolution = c(0.1, 0.3, 0.5, 0.6)) %>%
  RunUMAP(reduction = "integrated.harmony", dims = 1:30)

options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(combined.obj, reduction = "umap", group.by = "orig.ident") 

p1 = DimPlot(combined.obj, reduction = "umap", label =T, raster = F, group.by = "RNA_snn_res.0.6")   
p2 = DimPlot(combined.obj, reduction = "umap", label =T, raster = F, group.by = "RNA_snn_res.0.5")   
p3 = DimPlot(combined.obj, reduction = "umap", label =T, raster = F, group.by = "RNA_snn_res.0.3")
p4 = DimPlot(combined.obj, reduction = "umap", label =T, raster = F, group.by = "RNA_snn_res.0.1")

options(repr.plot.width = 6*4, repr.plot.height = 5)
wrap_plots(list(p1,p2,p3, p4), ncol = 4)

options(repr.plot.width = 6*9, repr.plot.height = 5*4)
DimPlot(combined.obj, reduction = "umap", label =T, raster = F, split.by = "RNA_snn_res.0.6", group.by = "RNA_snn_res.0.6", ncol = 9)

# subcluster
Idents(combined.obj) = combined.obj$RNA_snn_res.0.6
combined.obj <- FindSubCluster(combined.obj, cluster = "17", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.07)
combined.obj$subcluster <- factor(combined.obj$subcluster, levels = c(0:16,paste0("17_", 0:4),18:36))
sum(table(combined.obj$subcluster)) == ncol(combined.obj)
table(combined.obj$subcluster)

# celltype.color <- c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f","#8bc96d","#4dae47","#5c9e43","#b79973","#f38989","#ec5051","#e32427","#ef6a45","#f9b769","#f9a341","#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8","#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28")
options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(combined.obj, reduction = "umap", group.by = "subcluster", label = T,label.size = 5, # cols = celltype.color, 
        raster = F)

options(repr.plot.width =6, repr.plot.height = 5)
DimPlot(subset(combined.obj, RNA_snn_res.0.6 == "17"), reduction = "umap", 
        group.by = "subcluster",label = T,label.size = 5,
        raster = F)

Mast = c("CMA1", "IL1RL1","TPSAB1", "CPA3")
options(repr.plot.width = 4.5*4, repr.plot.height = 5)
FeaturePlot(subset(combined.obj,  RNA_snn_res.0.6 == "17"), features = Mast,reduction = "umap", ncol = 4)

options(repr.plot.width = 4.5*4, repr.plot.height = 5)
FeaturePlot(subset(combined.obj,  RNA_snn_res.0.6 == "17"), features = Mast, reduction = "umap",ncol = 4, order = T)

# subcluster
Idents(combined.obj) = combined.obj$RNA_snn_res.0.6
combined.obj <- FindSubCluster(combined.obj, cluster = "17", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 1)
combined.obj$subcluster[ combined.obj$subcluster %in% c(paste0("17_", 0:5), paste0("17_", 7:16))] = "17_0"
combined.obj$subcluster[ combined.obj$subcluster %in% paste0("17_", 6)] = "17_1"
combined.obj$subcluster <- factor(combined.obj$subcluster, levels = c(0:16,paste0("17_", 0:1),18:36))
sum(table(combined.obj$subcluster)) == ncol(combined.obj)
table(combined.obj$subcluster)

# celltype.color <- c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f","#8bc96d","#4dae47","#5c9e43","#b79973","#f38989","#ec5051","#e32427","#ef6a45","#f9b769","#f9a341","#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8","#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28")
options(repr.plot.width =6, repr.plot.height = 5)
DimPlot(subset(combined.obj, RNA_snn_res.0.6 == "17"), reduction = "umap", 
        group.by = "subcluster",label = T,label.size = 5,
        raster = F)



options(repr.plot.width = 5*2, repr.plot.height = 5)
DimPlot(combined.obj, reduction = "umap", label =T, split.by = "tissue", group.by = "RNA_snn_res.0.6")  

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
DimPlot(combined.obj, reduction = "umap", label =T, group.by = "RNA_snn_res.0.5", split.by = "tissue_grade", ncol = 3) 









# ==========================================
# 5. cell marker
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
              
              Myeloid =  c("LYZ","C1QB"), # "CD74",
              Mast = c("KIT", "CMA1", "IL1RL1","TPSAB1"),
              LC = c("CD207", "EPCAM",           "CD1C", "CD36", "CD1A"),
              DC = c("HLA-DRA", "ITGAM", "ITGAX"),
              pDC = c("LILRA4", "CLEC4C",        "IL3RA",    "IRF8"),  # "NRP1",
              cDC1 = c("CLEC9A",                  "XCR1", "CADM1", "THBD", "CLEC7A"),
              cDC2 = c("FCER1A",          "HLA-DQB1", "CXCR3"), # "SIRP1A", 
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

table(unlist(marker))[ table(unlist(marker)) > 1]

DefaultAssay(combined.obj) = "RNA"
Idents(combined.obj) = combined.obj$`RNA_snn_res.0.6`

options(repr.plot.width = 35, repr.plot.height = 10)
DotPlot(combined.obj, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")



DefaultAssay(combined.obj) = "RNA"
Idents(combined.obj) = combined.obj$`RNA_snn_res.0.5`

options(repr.plot.width = 35, repr.plot.height = 10)
DotPlot(combined.obj, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

i = 1
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F, min.cutoff = "q5")

?FeaturePlot

i = 2
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*5, repr.plot.height = 4*ceiling(length(gene)/5))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 5, raster = F)

i = 3
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 4
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 5
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 6
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 7
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

DefaultAssay(combined.obj) = "RNA"
options(repr.plot.width = 4.5*2, repr.plot.height = 4)
FeaturePlot(combined.obj, reduction = "umap", features = c("PDGFRA", "PDGFRB"), cols = c("lightgrey", "red"), raster = F)

DefaultAssay(combined.obj) = "RNA"
options(repr.plot.width = 4.5*3, repr.plot.height = 4*2)
FeaturePlot(combined.obj, reduction = "umap", features = c("VIM", "THY1", "S100A4", "COL1A1", "MME"), cols = c("lightgrey", "red"), raster = F, ncol = 3)

DefaultAssay(combined.obj) = "RNA"
# Myofibroblasts
DefaultAssay(combined.obj) = "RNA"

options(repr.plot.width = 4.5*4, repr.plot.height = 4*2)
FeaturePlot(combined.obj, reduction = "umap", features = c("ACTA2", "S100A4", "FAP", "PDGFRB", "CALD1", "MY19", "TAGLN", "POSTN"), 
            cols = c("lightgrey", "red"), raster = F, ncol = 4)

DefaultAssay(combined.obj) = "RNA"
# Smooth Muscle Cells
options(repr.plot.width = 4.5*4, repr.plot.height = 4*2)
FeaturePlot(combined.obj, reduction = "umap", features = c("MYH11", "CNN1", "CNN2", "CALD1", "ACTA2", "MYOCD", "SMA"), cols = c("lightgrey", "red"), raster = F, ncol = 4)

i = 8
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 9
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 10
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 11
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 12
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 13
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 14
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 15
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 15
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F, order = T)

i = 16
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 17
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 18
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 19
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 20
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 21
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 22
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 23
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 24
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 25
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 26
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 27
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 28
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 29
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

i = 30
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*4, repr.plot.height = 4*ceiling(length(gene)/4))
FeaturePlot(combined.obj, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 4, raster = F)

options(repr.plot.width = 4.5*1, repr.plot.height = 4*1)
FeaturePlot(combined.obj, reduction = "umap", features = "HBB" , cols = c("lightgrey", "red"),  raster = F)


# https://zhuanlan.zhihu.com/p/688125090
Neutrophil.marker =  list( PMID33657410 = c("FCGR3B", "CSF3R"), # cell, Q1, 2021.02, human, PBMC
                           PMID36368318 = c("FCGR3B", "CSF3R", "CXCR2", "G0S2"), # Cancer cell, Q1, 2022.11, NSCLC
                           PMID30979687 = c("CSF3R"), # Immunity, Q1, 2019.05, human lung
                           PMID35972800 = c("CXCL8", "G0S2", "CSF3R", "FCGR3B"), # J Clin Invest, Q1, 2022.10, human oral
                           PMID35361264 = c("S100A8", "IFITM2", "FCGR3B", "CXCL8", "G0S2"), # Genome Biol, Q1, 2022.03, renal
                           PMID34228647 = c("IL1R2", "CSF3R", "FPR2", "CXCR2", "CXCL1"), #JCI Insight, Q1, 2021.08, human brain
                           PMID35154475 = c("FCGR3B", "CSF3R", "NAMPT", "CXCR2"), # heranostics, Q1, 2022.01, human oral
                           PMID34129837 = c("G0S2","CXCL8", "SOD2", "NAMPT", "S100A8"), # Cell, Q1, 2021.07, human oral
                           PMID39084404 = c("BCL2A1", "CXCL8", "CSF3R", "FCGR3B") # J Adv Res, Q1, 2024.07, human oral
                         )

DefaultAssay(combined.obj) = "RNA"
Idents(combined.obj) = combined.obj$`RNA_snn_res.0.5`

options(repr.plot.width = 8, repr.plot.height = 8)
DotPlot(combined.obj, features = unique(unlist(Neutrophil.marker)), cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

# Sweat Gland Duct cell
gene = c("DEFB1", "TACSTD2", "GJB6", "GJB2", "KRT23", "KRT7", "MMP7", "SOX9")

DefaultAssay(combined.obj) = "RNA"
Idents(combined.obj) = combined.obj$`RNA_snn_res.0.5`

options(repr.plot.width = 8, repr.plot.height = 8)
DotPlot(combined.obj, features = gene, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")





# ==========================================
# 6. check doublets cluster
# ==========================================
C = "36"
celltype1 = "kc"
celltype2 = "Fib"

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 6, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)

C = "35"
celltype1 = "LEC"
celltype2 = "Myeloid"

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 6, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)

C = "34"
celltype1 = "LEC"
celltype2 = "T"

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 6, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)

C = "32"
celltype1 = "kc"
celltype2 = "Myeloid"

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 6, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)

C = "29"
celltype1 = "T"
celltype2 = "B"

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 6, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)

C = "26"
celltype1 = "kc"
celltype2 = "VEC"

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 6, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*2)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)

C = "25"
celltype1 = "Fib"
celltype2 = "LEC"

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 6, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)

C = "24"
celltype1 = "kc"
celltype2 = "melanocyte"

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 6, raster = F)bb

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)

C = "23"
celltype1 = "T"
celltype2 = 'Platelet'

options(repr.plot.width = 5*7, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 7, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)


# subcluster
Idents(combined.obj) = combined.obj$RNA_snn_res.0.6
combined.obj <- FindSubCluster(combined.obj, cluster = "17", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.07)
combined.obj$subcluster <- factor(combined.obj$subcluster, levels = c(0:16,paste0("17_", 0:4),18:36))
sum(table(combined.obj$subcluster)) == ncol(combined.obj)
table(combined.obj$subcluster)

# celltype.color <- c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f","#8bc96d","#4dae47","#5c9e43","#b79973","#f38989","#ec5051","#e32427","#ef6a45","#f9b769","#f9a341","#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8","#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28")
options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(combined.obj, reduction = "umap", group.by = "subcluster", label = T,label.size = 5, # cols = celltype.color, 
        raster = F)

options(repr.plot.width =6, repr.plot.height = 5)
DimPlot(subset(combined.obj, RNA_snn_res.0.6 == "17"), reduction = "umap", 
        group.by = "subcluster",label = T,label.size = 5,
        raster = F)

C = "17_0"
celltype1 = "T"
celltype2 = 'Myeloid'

options(repr.plot.width = 5*7, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 7, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)

C = "17_1"
celltype1 = "Mast"

options(repr.plot.width = 5*7, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 7, raster = F)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 7, raster = F, order = T)

options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = unlist(marker[celltype1]), stack = T)

C = "17_2"
celltype1 = "T"
celltype2 = 'B'
celltype3 = 'Myeloid'

options(repr.plot.width = 5*7, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 7, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype3]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]), unlist(marker[celltype3]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)

C = "17_3"
celltype1 = "Myeloid"
celltype2 = 'B'

options(repr.plot.width = 5*7, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 7, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12", "C1QB")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)

C = "17_4"
celltype1 = "T"
celltype2 = 'B'

options(repr.plot.width = 5*7, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype1]), ncol = 7, raster = F)

options(repr.plot.width = 5*6, repr.plot.height=  5*1)
FeaturePlot(subset(combined.obj, subcluster %in% C), reduction = "umap", 
            features = unlist(marker[celltype2]), ncol = 6, raster = F)

rm.gene = c("FLG", "CXCL12")
gene = c(unlist(marker[celltype1]), unlist(marker[celltype2]))
gene = setdiff(gene, rm.gene)
options(repr.plot.width = 10, repr.plot.height=  3)
VlnPlot(subset(combined.obj, subcluster %in% C), features = gene, stack = T)



# subcluster
Idents(combined.obj) = combined.obj$RNA_snn_res.0.6
combined.obj <- FindSubCluster(combined.obj, cluster = "17", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 1)
combined.obj$subcluster[ combined.obj$subcluster %in% c(paste0("17_", 0:5), paste0("17_", 7:16))] = "17_0"
combined.obj$subcluster[ combined.obj$subcluster %in% paste0("17_", 6)] = "17_1"

Idents(combined.obj) = combined.obj$subcluster
combined.obj <- FindSubCluster(combined.obj, cluster = "20", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.05)

combined.obj$subcluster <- factor(combined.obj$subcluster, levels = c(0:16,paste0("17_", 0:1),18:19,
                                                                      "20_0", "20_1", 21:36))
sum(table(combined.obj$subcluster)) == ncol(combined.obj)
table(combined.obj$subcluster)

# celltype.color <- c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f","#8bc96d","#4dae47","#5c9e43","#b79973","#f38989","#ec5051","#e32427","#ef6a45","#f9b769","#f9a341","#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8","#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28")
options(repr.plot.width =6, repr.plot.height = 5)
DimPlot(combined.obj, reduction = "umap", 
        group.by = "subcluster",label = T,label.size = 5,
        raster = F)

DefaultAssay(combined.obj) = "RNA"
Idents(combined.obj) = combined.obj$subcluster

options(repr.plot.width = 35, repr.plot.height = 15)
DotPlot(combined.obj, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")








# ==========================================
# 7. cell annotation
# ==========================================
levels(combined.obj$subcluster)

Idents(combined.obj) <- combined.obj$subcluster
new.cluster.id=c("0" = "DC/Mono-Mac", "1" = "NK/T", "2" = "LEC", "3" = "T",  "4" = "KC", "5" = "NK",
                 "6" = "T", "7" = "NK/T", "8" = "VEC", 
                 "9" = "Fibro", "10" = "B", "11" = "KC", "12" = "B", "13" = "KC", "14" = "NK/T", "15" = "DC/Mono-Mac", 
                 "16" = "DC/Mono-Mac", "17_0" = "Doublets", "17_1" = "Mast", "18" = "SMC", "19" = "Mega",
                 "20_0" = "Melano", "21_1" = "Schwann",
                 "21" = "Cycling", "22" = "KC", "23" = "Doublets", "24" = "Doublets",
                 "25" = "Doublets", "26" = "Doublets", "27" = "KC", "28" = "Plasma", "29" = "Doublets",
                 "30" = "pDC", "31" = "Fibro", "32" = "KC", "33" = "NK/T", "34" = "LEC", "35" = "Doublets", 
                 "36" = "Doublets"
                 )   
names(new.cluster.id)=levels(combined.obj)
new.cluster.id
combined.obj <- RenameIdents(combined.obj, new.cluster.id)
table(Idents(combined.obj))
Idents(combined.obj) <- factor(Idents(combined.obj), levels = c("KC", "Melano", "Schwann",
                                                                "Fibro", "SMC", "VEC","LEC",
                                                                "NK", "NK/T", "T", "B", "Plasma",
                                                                "pDC", "DC/Mono-Mac", "Mast", "Mega", "Cycling",
                                                                "Doublets"))

combined.obj$cellType = Idents(combined.obj)
sum(table(combined.obj$cellType)) == ncol(combined.obj)

table(combined.obj$cellType, combined.obj$tissue)

combined.obj$cellType [ combined.obj$cellType %in% c( "VEC", "Mast") & combined.obj$tissue == "PBMC"] = "Cycling"
sum(table(combined.obj$cellType)) == ncol(combined.obj)

table(combined.obj$cellType, combined.obj$tissue)

table(combined.obj$tissue)
3144/78270
3739/78747

#celltype.color =c( "#bc80bd","#80b1d3", '#6778AE', "#fb8072", "#2E8B57",
#                  "#8dd3c7","#bebada","#b3de69",  '#AA9A59', '#E39A35',
#                 '#C1E6F3',  "gold", '#6778AE',"#fccde5",'lightgrey', "#FFA54F",
#                 '#B53E2B',  '#E63863') # 
celltype.color = c(
'#74C476', '#E5C494', "#CDA975", '#E78AC3', '#FCCDE5', 
'#FFD92F', '#E6AB02', "#F36A25", '#D94801', '#EF3B2C',
"#F9A46F",  "#E35A04",# "#3B79A2", "#66A0D2",
"#10528C","#66A0D2", "#0F1264","#6B66CC", "#A4A1E7", "lightgrey") 
p = DimPlot(combined.obj, reduction = "umap",label = T,label.size = 4, cols = celltype.color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_cellAnno.pdf", width = 6, height = 5)

options(repr.plot.width = 6, repr.plot.height = 5)
p

p = DimPlot(combined.obj, reduction = "umap", split.by = "tissue", label = T,label.size = 4, 
            cols = celltype.color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_cellAnno_split.group.pdf", width = 5*2, height = 5)

options(repr.plot.width = 5*2, repr.plot.height = 5)
p

# Figure S3A
p = DimPlot(combined.obj, reduction = "umap", split.by = "tissue_grade", label = T,label.size = 4, ncol =3,
            cols = celltype.color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res01-all.cells_cellAnno/FigureS3A-all.cells_cellAnno_split.gade.pdf", width = 5*3, height = 5*2)

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p

# Figure S3A
celltype.color = c(
'#74C476', '#E5C494', "#CDA975", '#E78AC3', '#FCCDE5', 
'#FFD92F', '#E6AB02', "#F36A25", '#D94801', '#EF3B2C',
"#F9A46F",  "#E35A04",# "#3B79A2", "#66A0D2",
"#10528C","#66A0D2", "#0F1264","#6B66CC", "#A4A1E7", "lightgrey") 
p = DimPlot(all.cells, reduction = "umap", split.by = "tissue_grade", pt.size = 2, label = F,label.size = 4, ncol =3,
            cols = celltype.color, repel = F, raster = T) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res01-all.cells_cellAnno/FigureS3A-all.cells_cellAnno_split.grade.pdf", width = 5*3, height = 5*2)

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p


# # Figure S3A: feature DotPlot
marker = list(KC =  c("KRT5", "KRT14", "KRT1", "KRT10"),
              Melano =  c("TYRP1","MITF", "MLANA","DCT"),
              Schwann = c("NRXN1","SCN7A","CRY1B","CDH19"),
              Fib =  c("PDGFRA", "COL1A1","COL3A1", "DCN"),
              SMC =  c("ACTA2","MYH11","TPM2","TAGLN"),
              VEC =  c("CCL14", "ACKR1","PECAM1"),
              LEC =  c("MMRN1","LYVE1", "CCL21"),
              Imm = c("PTPRC"), 
              NK = c("GNLY","NKG7", "GZMB"), 
              T =  c("CD3D", "CD3G","CD3E"),
              B =  c("CD79A","CD79B", "MS4A1"),
              plasma = c( "IGHM", "IGHG1", "MZB1"),
              pDC = c("LILRA4", "CLEC4C","IL3RA","IRF8"),  
              Myeloid =  c("LYZ", "CD86", "CD163"),#"CD14", "C5AR1", "CSF3R", "FCER1A",
                          # "CLEC9A","CD1C","CLEC10A","CLEC4C","IL3RA","XCR1",
                          #  "HLA-DRA", "ITGAM", "ITGAX"), 
              Mast = c("CMA1", "IL1RL1","TPSAB1", "CPA3"),
              Megakaryocyte = c("ITGA2B", "PPBP", "PF4"),
              Cycling = c("MKI67", "CENPH", "CENPW")
             )

Idents(combined.obj) = factor(combined.obj$cellType, levels = rev(levels(combined.obj$cellType)))
p = DotPlot(combined.obj, features = unique(unlist(marker))) +
    scale_color_distiller(palette = "RdYlBu") + 
    theme_bw() + labs(x = "", y = "") + 
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    guides(size = guide_legend(title = "Percent\nExpressed"), 
           color = guide_colorbar(title = "Average\nExpression"))
# ggsave(p, file = "Figure1C_features_DotPlot.pdf", width = 10, height = 6)
p = p + theme(axis.text = element_text(size = 15, color = "black"))
ggsave(p, file = "res01-all.cells_cellAnno/FigureS3A-all.cells_cellAnno_features_DotPlot.pdf", width = 15, height = 5)

options(repr.plot.width = 15, repr.plot.height = 5)
p



p1 = VlnPlot(combined.obj, feature = c("nCount_RNA"), group.by = "tissue", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
p2 = VlnPlot(combined.obj, feature = c("nFeature_RNA"), group.by = "tissue", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
p3 = VlnPlot(combined.obj, feature = c("percent.mt_RNA"), group.by = "tissue", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
p4 = VlnPlot(combined.obj, feature = c("percent.ribo_RNA"), group.by = "tissue", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 

options(repr.plot.width = 4*4, repr.plot.height = 4*1)
wrap_plots(list(p1, p2, p3, p4), ncol = 4)

options(repr.plot.width = 12, repr.plot.height = 4*1)
VlnPlot(combined.obj, feature = c("nCount_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("nFeature_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("percent.mt_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("percent.ribo_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 

options(repr.plot.width = 12, repr.plot.height = 4*1)
VlnPlot(combined.obj, feature = c("nCount_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("nFeature_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("percent.mt_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("percent.ribo_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 

options(repr.plot.width = 12, repr.plot.height = 4*1)
VlnPlot(combined.obj, feature = c("nCount_RNA"), group.by = "cellType", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("nFeature_RNA"), group.by = "cellType", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("percent.mt_RNA"), group.by = "cellType", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("percent.ribo_RNA"), group.by = "cellType", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 




# ==========================================
# 8. remove doublets
# ==========================================
all.rm.mix = subset(combined.obj, cellType != "Doublets")
all.rm.mix$cellType = factor(all.rm.mix$cellType, levels = setdiff(levels(all.rm.mix$cellType), "Doublets"))

sum(table(all.rm.mix$cellType)) == ncol(all.rm.mix)


# Figure 1B
#celltype.color =c( "#bc80bd","#80b1d3", '#6778AE', "#fb8072", "#2E8B57",
#                  "#8dd3c7","#bebada","#b3de69",  '#AA9A59', '#E39A35',
#                 '#C1E6F3',  "gold", '#6778AE',"#fccde5",'lightgrey', "#FFA54F",
#                 '#B53E2B',  '#E63863') # 
celltype.color = c(
'#74C476', '#E5C494', "#CDA975", '#E78AC3', '#FCCDE5', 
'#FFD92F', '#E6AB02', "#F36A25", '#D94801', '#EF3B2C',
"#F9A46F",  "#E35A04",# "#3B79A2", "#66A0D2",
"#10528C","#66A0D2", "#0F1264","#6B66CC", "#A4A1E7", "lightgrey") 
p = DimPlot(all.rm.mix, reduction = "umap",label = T,label.size = 4, cols = celltype.color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res01-all.cells_cellAnno/Fig1B-all.cells_rm.doublets_cellAnno.pdf", width = 6, height = 5)

options(repr.plot.width = 6, repr.plot.height = 5)
p

# Figure 1B
p = DimPlot(all.rm.mix, reduction = "umap", split.by = "tissue", label = T,label.size = 4, 
            cols = celltype.color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res01-all.cells_cellAnno/Fig1B-all.cells_rm.doublets_cellAnno_split.tissue.pdf", width = 5*2, height = 5)

options(repr.plot.width = 5*2, repr.plot.height = 5)
p


p = DimPlot(all.rm.mix, reduction = "umap", split.by = "tissue_grade", label = T,label.size = 4, ncol =3,
            cols = celltype.color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_split.grade.pdf", width = 5*3, height = 5*2)

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p

# # Figure S3A: feature DotPlot
marker = list(KC =  c("KRT5", "KRT14", "KRT1", "KRT10"),
              Melano =  c("TYRP1","MITF", "MLANA","DCT"),
              Schwann = c("NRXN1","SCN7A","CRY1B","CDH19"),
              Fib =  c("PDGFRA", "COL1A1","COL3A1", "DCN"),
              SMC =  c("ACTA2","MYH11","TPM2","TAGLN"),
              VEC =  c("CCL14", "ACKR1","PECAM1"),
              LEC =  c("MMRN1","LYVE1", "CCL21"),
              Imm = c("PTPRC"), 
              NK = c("GNLY","NKG7", "GZMB"), 
              T =  c("CD3D", "CD3G","CD3E"),
              B =  c("CD79A","CD79B", "MS4A1"),
              plasma = c( "IGHM", "IGHG1", "MZB1"),
              pDC = c("LILRA4", "CLEC4C","IL3RA","IRF8"),  
              Myeloid =  c("LYZ", "CD86", "CD163"),#"CD14", "C5AR1", "CSF3R", "FCER1A",
                          # "CLEC9A","CD1C","CLEC10A","CLEC4C","IL3RA","XCR1",
                          #  "HLA-DRA", "ITGAM", "ITGAX"), 
              Mast = c("CMA1", "IL1RL1","TPSAB1", "CPA3"),
              Megakaryocyte = c("ITGA2B", "PPBP", "PF4"),
              Cycling = c("MKI67", "CENPH", "CENPW")
             )

p = DotPlot(all.rm.mix, features = unique(unlist(marker))) +
    scale_color_distiller(palette = "RdYlBu") + 
    theme_bw() + labs(x = "", y = "") + 
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    guides(size = guide_legend(title = "Percent\nExpressed"), 
           color = guide_colorbar(title = "Average\nExpression"))
# ggsave(p, file = "Figure1C_features_DotPlot.pdf", width = 10, height = 6)
p = p + theme(axis.text = element_text(size = 15, color = "black"))
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_features_DotPlot.pdf", width = 15, height = 5)

options(repr.plot.width = 15, repr.plot.height = 5)
p






# ==========================================
# 9. cell porporation
# ==========================================
library(plyr)
library(tidyr)
library(ggplot2)
library(ggalluvial)

all.rm.mix.stat = as.data.frame(table(all.rm.mix$cellType, all.rm.mix$orig.ident))
all.rm.mix.stat.prop = ddply(all.rm.mix.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(all.rm.mix.stat.prop)[1:2] <- c("cluster", "group")
head(all.rm.mix.stat.prop, 2)


p = ggplot(all.rm.mix.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = celltype.color)+ 
            theme_bw()+
            labs(x="", y = "Percent (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_barplot.pdf", width = 4, height = 5)

options(repr.plot.width = 10, repr.plot.height = 6)
p

# Figure S3A
all.rm.mix.stat = as.data.frame(table(all.rm.mix$cellType, all.rm.mix$sample))
all.rm.mix.stat.prop = ddply(all.rm.mix.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(all.rm.mix.stat.prop)[1:2] <- c("cluster", "group")
head(all.rm.mix.stat.prop, 2)

p = ggplot(all.rm.mix.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = celltype.color)+ 
            theme_bw()+
            labs(x="", y = "Percent (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res01-all.cells_cellAnno/FigureS3A-all.cells_rm.doublets_cellAnno_sample_barplot.pdf", 
       width = 10, height = 5)

options(repr.plot.width = 10, repr.plot.height = 5)
p



all.rm.mix.stat = as.data.frame(table(all.rm.mix$cellType, all.rm.mix$tissue_grade))
all.rm.mix.stat.prop = ddply(all.rm.mix.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(all.rm.mix.stat.prop)[1:2] <- c("cluster", "group")
tail(all.rm.mix.stat.prop, 2)

options(repr.plot.width = 8, repr.plot.height = 8)
p = ggplot(all.rm.mix.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = celltype.color)+ 
            theme_bw()+
            labs(x="", y = "Percent (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_grade_barplot.pdf", width = 6, height = 5)

options(repr.plot.width = 6, repr.plot.height = 6)
p









combined.obj
table(combined.obj$tissue)
table(combined.obj$tissue_grade)
table(combined.obj$cellType)
table(combined.obj$tissue_grade, combined.obj$cellType)
table(combined.obj$sample, combined.obj$cellType)
table(combined.obj$orig.ident, combined.obj$cellType)


# ==========================================
# 10. Skin - LISI (iLISI and cLISI)
# ==========================================
library(lisi)
library(ggplot2)

all_emb <- Embeddings(all.rm.mix, reduction = "integrated.harmony")
all_meta <- all.rm.mix@meta.data

skin_cells <- rownames(all_meta)[grepl("_skin$", all_meta$orig.ident, ignore.case = T)]
pbmc_cells <- rownames(all_meta)[grepl("_pbmc$", all_meta$orig.ident, ignore.case = T)]
length(skin_cells)
length(pbmc_cells)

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
write.csv(skin_df, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_skin_LISI.csv")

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

p1 = wrap_plots(list(p1_skin_ilisi, p1_skin_clisi), ncol = 2) & 
        scale_fill_manual(values = celltype.color)
ggsave(p1, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_skin_LISI.pdf", width = 6*2, height = 4*1)



# ==========================================
# 10. PBMC - LISI (iLISI, cLISI )
# ==========================================
cat("Computing LISI for PBMC...\n")
pbmc_emb <- all_emb[pbmc_cells, ]
pbmc_meta <- all_meta[pbmc_cells, c("orig.ident", "cellType")]

pbmc_lisi <- compute_lisi(
  X = pbmc_emb,
  meta_data = pbmc_meta,
  label_colnames = c("orig.ident", "cellType"),
  perplexity = 30
)

pbmc_df <- pbmc_meta
pbmc_df$iLISI_batch <- pbmc_lisi$orig.ident
pbmc_df$cLISI_type  <- pbmc_lisi$cellType
pbmc_df$Group <- "PBMC"
write.csv(pbmc_df, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_pbmc_LISI.csv")

p2_pbmc_ilisi <- ggplot(pbmc_df, aes(x = cellType, y = iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "PBMC: Batch Mixing (iLISI)", x = "", y = "iLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

p2_pbmc_clisi <- ggplot(pbmc_df, aes(x = cellType, y = cLISI_type, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "PBMC: Cell Type Purity (cLISI)", x = "", y = "cLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")


p2 = wrap_plots(list(p2_pbmc_ilisi,p2_pbmc_clisi), ncol = 2) & 
        scale_fill_manual(values = celltype.color[-c(1:7)])
ggsave(p2, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_PBMC_LISI.pdf", width = 5*2, height = 4*1)

options(repr.plot.width = 6*2, repr.plot.height = 4*1)
p1
p2


# ==========================================
# 10. skin and PBMC - LISI (iLISI, cLISI )
# ==========================================
all_emb <- Embeddings(all.rm.mix, reduction = "integrated.harmony")
all_meta <- all.rm.mix@meta.data

all_lisi <- compute_lisi(
  X = all_emb,
  meta_data = all_meta,
  label_colnames = c("orig.ident", "cellType"),
  perplexity = 30
)

all_df <- all_meta
all_df$iLISI_batch <- all_lisi$orig.ident
all_df$cLISI_type  <- all_lisi$cellType
all_df$Group <- "all"
write.csv(all_df, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_all_LISI.csv")

p1_all_ilisi <- ggplot(all_df, aes(x = cellType, y = iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "all: Batch Mixing (iLISI)", x = "", y = "iLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

p1_all_clisi <- ggplot(all_df, aes(x = cellType, y = cLISI_type, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "all: Cell Type Purity (cLISI)", x = "", y = "cLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

p = wrap_plots(list(p1_all_ilisi, p1_all_clisi), ncol = 2) & 
        scale_fill_manual(values = celltype.color)
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_all_LISI.pdf", width = 6*2, height = 4*1)

options(repr.plot.width = 6*2, repr.plot.height = 4*1)
p


# ==========================================
# 10. shared celltype between skin and PBMC - LISI (iLISI, cLISI )
# ==========================================
shared_immune_types <- c("NK", "NK/T", "T", "B", "Plasma", "pDC", "DC/Mono-Mac")

immune_cells_idx <- which(combined.obj$cellType %in% shared_immune_types)
immune_cell_barcodes <- colnames(combined.obj)[immune_cells_idx]

immune_emb <- Embeddings(combined.obj, reduction = "integrated.harmony")[immune_cell_barcodes, ]
immune_meta <- combined.obj@meta.data[immune_cell_barcodes, c("orig.ident", "tissue", "cellType")]

immune_lisi <- compute_lisi(
  X = immune_emb,
  meta_data = immune_meta,
  label_colnames = c("orig.ident", "tissue", "cellType"),
  perplexity = 30
)

combined.obj$immuneCell_iLISI_batch <- immune_lisi$orig.ident
combined.obj$immuneCell_iLISI_tissue <- immune_lisi$tissue
combined.obj$immuneCell_cLISI_cellType <- immune_lisi$cellType

plot_df <- immune_meta
plot_df$immuneCell_iLISI_batch <- immune_lisi$orig.ident
plot_df$immuneCell_iLISI_tissue <- immune_lisi$tissue
plot_df$immuneCell_cLISI_cellType <- immune_lisi$cellType

p1 = ggplot(plot_df, aes(x = cellType, y = immuneCell_iLISI_tissue, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(
    title = "Cross-tissue Integration (Skin vs. PBMC) of Immune Cells",
    subtitle = "Measured by iLISI (Tissue dimension)",
    x = "Shared Immune Cell Types",
    y = "iLISI Score (Higher = Better Skin-PBMC Alignment)"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  NoLegend()

p2 = ggplot(plot_df, aes(x = cellType, y = immuneCell_iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(
    title = "Batch Integration  of Immune Cells",
    subtitle = "Measured by iLISI",
    x = "Shared Immune Cell Types",
    y = "iLISI Score"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  NoLegend()

p3= ggplot(plot_df, aes(x = cellType, y = immuneCell_cLISI_cellType, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(
    title = "Cell Type Purity of Shared Immune Populations",
    subtitle = "Measured by cLISI (Target close to 1)",
    x = "Shared Immune Cell Types",
    y = "cLISI Score (Closer to 1 = Clean Boundaries)"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  NoLegend()


p = wrap_plots(list(p1,p2,p3), ncol = 3) & 
        scale_fill_manual(values = celltype.color[-c(1:7)])
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_shared_LISI.pdf", width = 5*3, height = 4.5)

options(repr.plot.width = 5*3, repr.plot.height = 4.5)
p



saveRDS(combined.obj, file = "res01-all.cells_cellAnno/res01-all.cells_cellAnno.rds")


# ==========================================
# 11. skin and PBMC - Ro/e
# ==========================================
library(Startrac)
library(pheatmap)
library(Seurat)

data_use <- all.rm.mix@meta.data
dim(data_use)
Roe <- calTissueDist(data_use, byPatient = F, 
                     colname.patient = "sample", 
                     colname.cluster = "cellType",
                     colname.tissue = "tissue", 
                     method = "chisq",
                     min.rowSum = 30
                    )
write.csv(Roe, file = "res01-all.cells_cellAnno//Roe_skin.pbmc_tissue.csv")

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

# color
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
    filename = "res01-all.cells_cellAnno/Roe_skin.pbmc_tissue.pdf", width = 5, height = 10
)

# ==========================================
# 11. skin - Ro/e
# ==========================================
skin = subset(all.rm.mix, tissue == "skin")
table(skin$tissue)

skin$tissue_grade = factor(skin$tissue_grade, levels = intersect(levels(all.rm.mix$tissue_grade), unique(skin$tissue_grade)))
table(skin$tissue_grade)

skin$cellType = factor(skin$cellType, levels = intersect(levels(all.rm.mix$cellType), unique(skin$cellType)))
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
write.csv(Roe, file = "res01-all.cells_cellAnno/Roe_skin_grade.csv")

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
    filename = "res01-all.cells_cellAnno/Roe_skin_grade.pdf", width = 5, height = 10
)

# ==========================================
# 11. PBMC - Ro/e
# ==========================================
pbmc = subset(all.rm.mix, tissue == "PBMC")
table(pbmc$tissue)

pbmc$tissue_grade = factor(pbmc$tissue_grade, levels = intersect(levels(all.rm.mix$tissue_grade), unique(pbmc$tissue_grade)))
table(pbmc$tissue_grade)

pbmc$cellType = factor(pbmc$cellType, levels = intersect(levels(all.rm.mix$cellType), unique(pbmc$cellType)))
table(pbmc$cellType)

data_use <- pbmc@meta.data
dim(data_use)

Roe <- calTissueDist(data_use, byPatient = F,
                     colname.patient = "sample", 
                     colname.cluster = "cellType", 
                     colname.tissue = "tissue_grade", 
                     method = "chisq",
                     min.rowSum = 30 
                    )
write.csv(Roe, file = "res01-all.cells_cellAnno/Roe_pbmc_grade.csv")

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
    filename = "res01-all.cells_cellAnno/Roe_pbmc_grade.pdf", width = 5, height = 10
)














