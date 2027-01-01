library(Seurat)
library(ggplot2)
library(dplyr)
# library(clustree)
library(patchwork)

all.cells = readRDS("../res01-all.cells_cellAnno/res01-all.cells_cellAnno.rds")
all.cells
head(all.cells, 2)

options(repr.plot.width = 6, repr.plot.height = 5)
DimPlot(all.cells, reduction = "umap", label = T)


# =============================
# KC
# ==============================
kc <- subset(all.cells, cellType %in% c("KC"))
kc

table(kc$tissue)
table(kc$tissue_grade)
table(kc$orig.ident)

# exclude samples with fewer than 30 cells
min_cells <- 30
cell_counts <- table(kc$orig.ident)
print(cell_counts)
samples_to_remove <- names(cell_counts)[cell_counts < min_cells]
print(samples_to_remove)
samples_keep <- names(cell_counts)[cell_counts >= min_cells]
print(samples_keep)
kc <- subset(kc, subset = orig.ident %in% samples_keep)
table(kc$orig.ident)

print(kc)
Layers(kc[["RNA"]])

kc <- DietSeurat(
  kc,
  assays = c("RNA", "original.RNA"),
  layers = c("counts"),
  dimreducs = NULL,
  graphs = NULL
)

print(kc)
Layers(kc[["RNA"]])

kc[["RNA"]] <- split(kc[["RNA"]], f = kc$orig.ident)
kc

Layers(kc[["RNA"]])


# ==========================================
# 2. Check the correlation between PC and nFeature, nCount, and percent
# ==========================================
kc <- kc %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
    ScaleData() %>%
    RunPCA(npcs = 40, verbose = FALSE) 

### check batch effect
tmp = kc %>%
    RunUMAP(dims = 1:30, reduction = "pca", reduction.name = "umap.merge") %>%
    FindNeighbors(reduction = "pca", dims = 1:30) %>%
    FindClusters(resolution = 0.5)

options(repr.plot.width = 5*3, repr.plot.height = 5*6)
DimPlot(tmp, reduction = "umap.merge", split.by = "orig.ident", ncol = 3)

# ==========================================
# 2.1 checking organizational differences vs. technical mixing
# ==========================================
# Check whether the PC space is strongly dominated by tissue of origin (Skin vs PBMC)
# p_tissue <- DimPlot(kc, reduction = "pca", group.by = "tissue") + 
#   theme_classic() + 
#   labs(title = "PCA colored by Tissue")
# options(repr.plot.width = 5, repr.plot.height = 5)
# print(p_tissue)

# Calculate the correlation between the first 20 PCs and QC metrics
# pca.emb <- Embeddings(kc, "pca")
# meta <- kc@meta.data
# qc.vars <- c("nCount_RNA", "nFeature_RNA", "percent.mt_RNA", "percent.ribo_RNA")

# pc.cor.global <- do.call(
#     rbind,
#     lapply(qc.vars, function(v) {
#         data.frame(
#             variable = v,
#             PC = colnames(pca.emb)[1:20],
#             correlation = sapply(1:20, function(i) {
#                 cor(pca.emb[, i], meta[[v]], method = "spearman", use = "complete.obs")
#             })
#         )
#     })
# )
# pc.cor.global$PC <- factor(pc.cor.global$PC, levels = paste0("PC_", 1:20))

# options(repr.plot.width = 8, repr.plot.height =4)
# ggplot(pc.cor.global, aes(x = PC, y = variable, fill = correlation)) +
#     geom_tile(color = "white") +
#     scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-1, 1)) +
#     theme_classic() +
#     theme(axis.text.x = element_text(angle = 90, hjust = 0.5), 
#           axis.text = element_text(size = 15),
#           strip.text = element_text(size = 20)) +
#     labs(x = NULL, y = NULL, fill = "Spearman\ncorrelation", title = "Global Correlation (Skin + PBMC)")


# ==========================================
# 2.2 Localized/Segmented Organization Screening—Precisely Identifying Technical Noise
# ==========================================
# Given that skin cells are inherently larger than PBMCs and capture more RNA, examining global correlations directly can be misleading. 
# It is recommended to examine correlations separately within the skin and PBMC groups:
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


skin_cor <- check_qc_per_tissue(kc, "skin")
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
# 2.3 Sample Reproducibility Check — Accurately Identifying Technical Noise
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

samples <- unique(kc$orig.ident)  
sample_cor_list <- lapply(samples, function(s) {
    check_qc_per_sample(kc, s)
})
sample_cor <- do.call(rbind, sample_cor_list)
sample_cor$PC <- factor(sample_cor$PC, levels = paste0("PC_", 1:20))

# Heatmap: 15 sample facets, each with 20 PCs × several QC variables
options(repr.plot.width = 10*2, repr.plot.height = 3*3)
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
    facet_wrap(~sample, ncol = 2)   

sample_cor %>%
    select(sample, variable, PC, correlation) %>%
    tidyr::pivot_wider(names_from = PC, values_from = correlation)

# ==========================================
# Loading Genes
# ==========================================
# Examine and visualize PCA results a few different ways
print(kc[["pca"]], dims = 1:30, nfeatures = 30)





# ==========================================
# 3. harmony
# ==========================================
kc <- kc %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
    ScaleData() %>%
    RunPCA(npcs = 40, verbose = FALSE) 
    
kc <- IntegrateLayers(
  object = kc,
  method = HarmonyIntegration,              
  orig.reduction = "pca",
  new.reduction = "integrated.harmony",
  normalization.method = "LogNormalize",
  verbose = FALSE
)

kc 

# re-join layers after integration
kc[["RNA"]] <- JoinLayers(kc[["RNA"]])
kc

kc <- kc %>%
  FindNeighbors(reduction = "integrated.harmony", dims = 1:30) %>%
  FindClusters(resolution = seq(0.1, 1, by = 0.1)) %>%
  RunUMAP(reduction = "integrated.harmony", dims = 1:30)

# options(repr.plot.width = 5, repr.plot.height = 7)
# clustree(Bcell, prefix = "RNA_snn_res.") 

library(patchwork)

p1 = DimPlot(kc, reduction = "umap", label = T, group.by = "RNA_snn_res.0.1")
p2 = DimPlot(kc, reduction = "umap", label = T, group.by = "RNA_snn_res.0.1")
p3 = DimPlot(kc, reduction = "umap", label = T, group.by = "RNA_snn_res.0.2")
p4 = DimPlot(kc, reduction = "umap", label = T, group.by = "RNA_snn_res.0.3")
p5 = DimPlot(kc, reduction = "umap", label = T, group.by = "RNA_snn_res.0.5")
p6 = DimPlot(kc, reduction = "umap", label = T, group.by = "RNA_snn_res.0.6")
p = wrap_plots(list(p1,p2,p3,p4,p5,p6), ncol = 3)

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p

options(repr.plot.width = 5*2, repr.plot.height = 5)
DimPlot(kc, reduction = "umap", label = T, group.by = "RNA_snn_res.0.1", split.by = "tissue_grade")

options(repr.plot.width = 5*6, repr.plot.height = 5*1)
DimPlot(kc, reduction = "umap", label = T, group.by = "RNA_snn_res.0.1", split.by = "orig.ident", ncol = 6)

# #### 亚群细分
Idents(kc) = kc$RNA_snn_res.0.1
kc <- FindSubCluster(kc, cluster = "0", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.1)
Idents(kc) = kc$subcluster
kc <- FindSubCluster(kc, cluster = "0_1", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.2)
kc$subcluster <- factor(kc$subcluster, levels = c( "0_0", paste0("0_1_", 0:5), paste0("0_", 2:7), 1:7))
sum(table(kc$subcluster)) == ncol(kc)
table(kc$subcluster)

# celltype.color <- c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f","#8bc96d","#4dae47","#5c9e43","#b79973","#f38989","#ec5051","#e32427","#ef6a45","#f9b769","#f9a341","#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8","#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28")
options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(kc, reduction = "umap", group.by = "subcluster", label = T,label.size = 5, # cols = celltype.color, 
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
              
              # 髓系
              kcoid =  c("LYZ","C1QB"), # "CD74",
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

DefaultAssay(kc) = "RNA"
Idents(kc) = kc$`RNA_snn_res.0.1`

options(repr.plot.width = 35, repr.plot.height = 6)
DotPlot(kc, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(kc) = "RNA"
Idents(kc) = kc$subcluster

options(repr.plot.width = 35, repr.plot.height = 8)
DotPlot(kc, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(kc) = "RNA"
Idents(kc) = kc$RNA_snn_res.0.6

options(repr.plot.width = 25, repr.plot.height = 10)
DotPlot(kc, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")



marker = list(basal = c("COL17A1", "DST", "KRT15", "KRT14", "KRT5"), 
              spinous = c("KRT6A", "KRT6B", "KRT16","KRT1", "KRT10", "DSG1", "DSP"), 
              # "HF-IRS" = c("KRT6A", "KRT16"),
              supraspinous = c("SLURP1", "KLK7", "KRT2"),
              grandular = c("FLG", "LOR", "LORICRIN", "SPINK5"), 
              follicular = c("ATP1B3", "GJB2", "MGST1", "S100A2"),
              WNT1 = c("SFRP1", "FRZB"),
              
              # PMID37308489(Nat Commun, Q1): human skin psoriasis
              "KC-S.Corneum" = c("SPRR2G", "LCE3D"),
              "KC-S.Spinosum" = c("CCL20", "NFKBIA"),
              "KC-S.Granulosum" = c("FABP5", "SEC61G"),
              
              Cycling = c("MKI67", "TOP2A", "CDK1","CCND", "PCNA", "TK1"),
              
              SCG = c("DCD", "SCGB2A2", "SCGB1B2P", "SCGB1D2"),# secretory (glandular) cells
              Sweet.Gland = c("KRT18", "KRT19", "AQP5"), # PMID: 30858357
              Sebocyte = c( "PLIN2", "SCD1",  "CIDEA", "ELOVL6", "KRT25", "PPARG"), # "FABP5", "MGST1",
              Sebocyte2 = c("MUCL1",  "AZGP1"),  # PMID: 33053333 

              mix = c("DCN", "COL1A1", "COL3A1", "ACTA2", "MYH11", "GNLY", "NKG7", "CD3D", "CD3E", "CD3G"),
              
              HF = c("SOX9", "LGR5", # hair follicles: PMID: 33053333  , PMID33238152 "KRT6B", ,"SFRP1"
                     "KRT17", "KRT79",  "HFCS"),
              HFSC = c(  "KRT9",   # hair follicles stem cell: "KRT1","KRT6","KRT10","KRT19","KRT14",
                       "CD200", "TFRC","TP63","GJA1","ITGB1", "TCF3",  "NFATC1", "FOXC1", "LHX2",
                       "CD34", "ITGA6","FZD1", "FZD5", "FZD10", "IL31RA", "OSMR"), #  "FRZB", 

              
              #Hair Follico Keratinocyte Cell markers
              "HF_keratinocytes" = c("ITGB8", "KRT7", "RUNX3"),
              
              "HairGerm" = c("CDH3", "CDKN2A", "RUNX1"),
              "Matrix" = c("KRT81", "KRT83", "HOXC13", "LEF1"),
              "Sheath" = c("KRT71", "KRT75")
)
table(unlist(marker))[ table(unlist(marker)) > 1]

DefaultAssay(kc) = "RNA"
Idents(kc) = kc$`RNA_snn_res.0.1`

options(repr.plot.width = 25, repr.plot.height = 5)
DotPlot(kc, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(kc) = "RNA"
Idents(kc) = kc$subcluster

options(repr.plot.width = 25, repr.plot.height = 7)
DotPlot(kc, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(kc) = "RNA"
Idents(kc) = kc$RNA_snn_res.0.6

options(repr.plot.width = 25, repr.plot.height = 10)
DotPlot(kc, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

i = 1
DefaultAssay(kc) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(kc))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 2
DefaultAssay(kc) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(kc))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 3
DefaultAssay(kc) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(kc))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 4
DefaultAssay(kc) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(kc))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 5
DefaultAssay(kc) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(kc))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 6
DefaultAssay(kc) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(kc))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F, order = T)

i = 7
DefaultAssay(kc) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(kc))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 8
DefaultAssay(kc) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(kc))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 9
DefaultAssay(kc) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(kc))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 10
DefaultAssay(kc) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(kc))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)
FeaturePlot(kc, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F, order = T)






# ==========================================
# 5. nFeature, nCount, percent.mt
# ==========================================
# DefaultAssay(kc) <- "RNA"
# s.genes <- cc.genes$s.genes 
# g2m.genes <- cc.genes$g2m.genes 
# kc <- CellCycleScoring(kc, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE) 
# kc$CC.Difference <- kc$S.Score - kc$G2M.Score

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(kc, feature = c("nCount_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(kc, feature = c("nFeature_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(kc, feature = c("percent.mt_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(kc, feature = c("percent.ribo_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(kc, feature = c("nCount_RNA"), group.by = "RNA_snn_res.0.1", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(kc, feature = c("nFeature_RNA"), group.by = "RNA_snn_res.0.1", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(kc, feature = c("percent.mt_RNA"), group.by = "RNA_snn_res.0.1", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(kc, feature = c("percent.ribo_RNA"), group.by = "RNA_snn_res.0.1", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(kc, feature = c("nCount_RNA"), group.by = "RNA_snn_res.0.6", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(kc, feature = c("nFeature_RNA"), group.by = "RNA_snn_res.0.6", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(kc, feature = c("percent.mt_RNA"), group.by = "RNA_snn_res.0.6", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(kc, feature = c("percent.ribo_RNA"), group.by = "RNA_snn_res.0.6", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)



DefaultAssay(kc) = "RNA"
Idents(kc) = kc$subcluster
marker = FindAllMarkers(kc)
marker$diff.pct = marker$pct.1 - marker$pct.2
write.csv(marker, file = "./res05-KC_harmony/res05-KC__FindAllMarkers_res0.1_subcluster.csv", row.names = F)

library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(avg_log2FC)) %>%slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)

head(top50, 2)
write.table(top50, file = "./res05-KC_harmony/res05-KC__FindAllMarkers_res0.1_subcluster_top50.txt", sep = "\t", quote = F, row.names = F, col.names =F)

library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(diff.pct)) %>%slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)

head(top50, 2)
write.table(top50, file = "./res05-KC_harmony/res05-KC__FindAllMarkers_res0.1_subcluster_diff.pct_top50.txt", sep = "\t", quote = F, row.names = F, col.names =F)







# ==========================================
# 6. cell annotation
# ==========================================
Idents(kc) <- kc$subcluster
levels(kc)
sum(table(Idents(kc))) == ncol(kc)

Idents(kc) <- kc$subcluster
new.cluster.id <- c(
  "0_0"   = "Spinous_KC", 
  "0_1_0" = "Supraspinous_KC",  
  "0_1_1" = "Supraspinous_KC",  
  "0_1_2" = "Spinous_KC",  
  "0_1_3" = "Glandular_KC",
  "0_1_4" = "Spinous_KC",  
  "0_1_5" = "Glandular_KC",
  "0_2"   = "Spinous_KC",  
  "0_3"   = "Spinous_KC",  
  "0_4"   = "Spinous_KC",  
  "0_5"   = "Spinous_KC",  
  "0_6"   = "Spinous_KC",  
  "0_7"   = "Spinous_KC",  
  "1"     = "Spinous_KC", 
  "2"     = "Basal_KC", 
  "3"     = "Follicular_KC",  
  "4"     = "Spinous_KC",  
  "5"     = "Cycling_KC", 
  "6"     = "Sebocyte",
  "7"     = "Mix_1"
)
kc <- RenameIdents(kc, new.cluster.id)
Idents(kc) <- factor(
  Idents(kc), 
  levels = c("Basal_KC", "Spinous_KC", "Supraspinous_KC", "Glandular_KC", 
             "Follicular_KC", "Cycling_KC", "Sebocyte", "Mix_1")
)
kc$cellType <- Idents(kc)

cat("Cell sum check:", sum(table(kc$cellType)) == ncol(kc), "\n")
table(kc$cellType)

color = c("#8acc72","#aadbf4", "#caa2f4","#6a3d9a","#4dc2a3", "#1f78b4","#60ae43", "lightgrey") #"#89c8e8",
p = DimPlot(kc, reduction = "umap",label = T,label.size = 4, 
            cols = color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res05-KC_harmony/res05-KC_harmony_cellAnno.pdf", width = 6, height = 5)
options(repr.plot.width = 6, repr.plot.height = 5)
p

# Figure S3G
p = DimPlot(kc, reduction = "umap", split.by = "tissue_grade", label = T,label.size = 4, ncol =3,
            cols = color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res05-KC_harmony/FigS3G-KC_cellAnno_split.grade.pdf", 
       width = 5*2, height = 5*1)
options(repr.plot.width = 5*2, repr.plot.height = 5*1)
p



# Figure S3G
marker = list(basal = c("COL17A1", "DST", "KRT15", "KRT14", "KRT5"), 
              spinous = c("KRT6A", "KRT6B", "KRT16","KRT1", "KRT10"), 
              supraspinous = c("SLURP1", "KLK7", "KRT2","SPINK5"),
              grandular = c("FLG", "LOR", "LORICRIN",  "SPRR2G", "LCE3D"), 
              follicular = c("ATP1B3", "GJB2", "MGST1", "S100A2","SOX9"),
              Cycling = c("MKI67", "TOP2A", "CDK1","CCND", "PCNA", "TK1"),
              Sweet.Gland = c("KRT18", "KRT19", "MUCL1"),  # PMID: 33053333 
              mix = c("CD3D", "CD3E", "CD3G")

)
table(unlist(marker))[ table(unlist(marker)) > 1]
Idents(kc) = factor(kc$cellType, levels = rev(levels(kc$cellType)))
p = DotPlot(kc, features = as.character(unlist(marker))) +
    scale_color_distiller(palette = "RdYlBu") + 
    theme_bw() + labs(x = "", y = "") + 
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 13),
          axis.text.y = element_text(size = 15))
ggsave(p, file = "res05-KC_harmony/FigS3G-KC_cellAnno_marker_VlnPlot.pdf", width = 12, height = 4.5)
options(repr.plot.width = 12, repr.plot.height = 4.5)
p


# ==========================================
# 8. rm doublets
# ==========================================
kc.rm.mix = subset(kc, cellType !="Mix_1")
kc.rm.mix$cellType = factor(kc.rm.mix$cellType, levels = setdiff(levels(kc$cellType), "Mix_1"))
sum(table(kc.rm.mix$cellType)) == ncol(kc.rm.mix)

# Figure 7A
Idents(kc.rm.mix) = kc.rm.mix$cellType
p = DimPlot(kc.rm.mix, reduction = "umap",label = T,label.size = 4, 
            cols = color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res05-KC_harmony/Fig7A-KC_harmony_cellAnno_rm.mix.pdf", width = 6, height = 5)
options(repr.plot.width = 6, repr.plot.height = 5)
p

# ==========================================
# 9. cell porporation
# ==========================================
library(plyr)
library(tidyr)
library(ggplot2)
library(ggalluvial)

# Figure S3G
kc.rm.mix$sample = factor(kc.rm.mix$sample, levels = unique(kc.rm.mix$sample))
kc.rm.mix.stat = as.data.frame(table(kc.rm.mix$cellType, kc.rm.mix$sample))
kc.rm.mix.stat.prop = ddply(kc.rm.mix.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(kc.rm.mix.stat.prop)[1:2] <- c("cluster", "group")
head(kc.rm.mix.stat.prop, 2)
p = ggplot(kc.rm.mix.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = color)+ 
            theme_bw()+
            labs(x="", y = "Percent in kc (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res05-KC_harmony/FigS3G-KC_harmony_cellAnno_barplot_sample.pdf", 
       width = 6, height = 5)

options(repr.plot.width = 6, repr.plot.height = 6)
p


# Figure 7C
kc.rm.mix$tissue_grade = factor(kc.rm.mix$tissue_grade, levels = unique(kc.rm.mix$tissue_grade))
kc.rm.mix.stat = as.data.frame(table(kc.rm.mix$cellType, kc.rm.mix$tissue_grade))
kc.rm.mix.stat.prop = ddply(kc.rm.mix.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(kc.rm.mix.stat.prop)[1:2] <- c("cluster", "group")
head(kc.rm.mix.stat.prop, 2)
p = ggplot(kc.rm.mix.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = color)+ 
            theme_bw()+
            labs(x="", y = "Percent in KC (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res05-KC_harmony/Fig7C-KC_harmony_barplot.pdf", width = 4.5, height = 5)
options(repr.plot.width = 4.5, repr.plot.height = 5)
p


saveRDS(kc, file = "res05-KC_harmony/res05-KC_harmony_cellAnno.rds")
table(kc$orig.ident, kc$cellType)


# ==========================================
# 11. LISI (iLISI and cLISI)
# ==========================================
library(lisi)

all_emb <- Embeddings(kc, reduction = "integrated.harmony")
all_meta <- kc@meta.data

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
skin_df = subset(skin_df, cellType != "Mix")

color = c("#8acc72","#aadbf4", "#caa2f4","#6a3d9a","#4dc2a3", "#1f78b4","#60ae43", "lightgrey") #"#89c8e8",
p1_skin_ilisi <- ggplot(skin_df, aes(x = cellType, y = iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  scale_fill_manual(values = color) +
  theme_classic() +
  labs(title = "Skin: Batch Mixing (iLISI)", x = "", y = "iLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

p1_skin_clisi <- ggplot(skin_df, aes(x = cellType, y = cLISI_type, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  scale_fill_manual(values = color) +
  theme_classic() +
  labs(title = "Skin: Cell Type Purity (cLISI)", x = "", y = "cLISI Score") +
  theme(axis.text = element_text(angle = 45, hjust = 1), legend.position = "none")

combined_plot <- (p1_skin_ilisi | p1_skin_clisi)
ggsave(combined_plot, file = "LISI.pdf", width = 8, height = 4)

options(repr.plot.width = 4*2, repr.plot.height = 4*1)
print(combined_plot)


# ==========================================
# 12. Ro/e
# ==========================================
library(Startrac)
library(pheatmap)
library(Seurat)

skin = subset(kc.rm.mix, tissue == "skin")
table(skin$tissue)

skin$tissue_grade = factor(skin$tissue_grade, levels = intersect(levels(kc$tissue_grade), unique(skin$tissue_grade)))
table(skin$tissue_grade)

skin$cellType = factor(skin$cellType, levels = intersect(levels(kc$cellType), unique(skin$cellType)))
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
write.csv(Roe, file = "res05-KC_harmony//Roe_kc.skin_grade.csv")

options(rerp.plot.width = 5, repr.plot.height = 5)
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

options(rerp.plot.width = 5, repr.plot.height = 5)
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
    filename = "res05-KC_harmony/Roe_kc.skin_grade.pdf", width = 5, height = 5
)

table(kc.rm.mix$cellType, kc.rm.mix$grade)

Roe