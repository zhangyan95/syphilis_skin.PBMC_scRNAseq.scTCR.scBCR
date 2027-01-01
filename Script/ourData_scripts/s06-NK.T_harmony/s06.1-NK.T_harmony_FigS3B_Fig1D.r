library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)

all.cells = readRDS("res01-all.cells_cellAnno/res01-all.cells_cellAnno.rds")
all.cells
head(all.cells, 2)

options(repr.plot.width = 6, repr.plot.height = 5)
DimPlot(all.cells, reduction = "umap", label = T)


# ==========================================
# 1. NK/T
# ==========================================
nk.t <- subset(all.cells, cellType %in% c("NK", "NK/T", "T"))
nk.t

table(nk.t$cellType)
table(nk.t$tissue)
table(nk.t$tissue_grade)
table(nk.t$orig.ident)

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



p1 = VlnPlot(nk.t, feature = c("nCount_RNA"), group.by = "tissue", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
p2 = VlnPlot(nk.t, feature = c("nFeature_RNA"), group.by = "tissue", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
p3 = VlnPlot(nk.t, feature = c("percent.mt_RNA"), group.by = "tissue", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
p4 = VlnPlot(nk.t, feature = c("percent.ribo_RNA"), group.by = "tissue", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 

options(repr.plot.width = 4*4, repr.plot.height = 4*1)
wrap_plots(list(p1, p2, p3, p4), ncol = 4)

options(repr.plot.width = 12, repr.plot.height = 4*1)
VlnPlot(nk.t, feature = c("nCount_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("nFeature_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("percent.mt_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("percent.ribo_RNA"), group.by = "sequencing", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 


# ==========================================
# 2. Check the correlation between PC and nFeature, nCount, and percent
# ==========================================
nk.t <- nk.t %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
    ScaleData() %>%
    RunPCA(npcs = 40, verbose = FALSE) 

### check batch effect
tmp = nk.t %>%
    RunUMAP(dims = 1:30, reduction = "pca", reduction.name = "umap.merge") %>%
    FindNeighbors(reduction = "pca", dims = 1:30) %>%
    FindClusters(resolution = 0.5)

options(repr.plot.width = 5*3, repr.plot.height = 5*6)
DimPlot(tmp, reduction = "umap.merge", split.by = "orig.ident", ncol = 3)

# ==========================================
# 2.1 checking organizational differences vs. technical mixing
# ==========================================
# Check whether the PC space is strongly dominated by tissue of origin (Skin vs PBMC)
p_tissue <- DimPlot(nk.t, reduction = "pca", group.by = "tissue") + 
  theme_classic() + 
  labs(title = "PCA colored by Tissue")
options(repr.plot.width = 5, repr.plot.height = 5)
print(p_tissue)

# Calculate the correlation between the first 20 PCs and QC metrics
pca.emb <- Embeddings(nk.t, "pca")
meta <- nk.t@meta.data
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
options(repr.plot.width =14, repr.plot.height =4)
ggplot(pc.cor.global, aes(x = PC, y = variable, fill = correlation)) +
    geom_tile(color = "white") +
    geom_text(aes(label = round(correlation, 2)), size = 5) +   
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-1, 1)) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, hjust = 0.5), 
          axis.text = element_text(size = 15),
          strip.text = element_text(size = 20)) +
    labs(x = NULL, y = NULL, fill = "Spearman\ncorrelation", title = "Global Correlation (Skin + PBMC)")

pc.cor.global %>%
    select(variable, PC, correlation) %>%
    tidyr::pivot_wider(names_from = PC, values_from = correlation)



# ==========================================
# 2.2 Localized/Segmented Organization Screening—Precisely Identifying Technical Noise
# ==========================================
# Given that skin cells are inherently larger than PBMCs and capture more RNA, examining global correlations directly can be misleading. 
# It is recommended to examine correlations separately within the skin and PBMC groups:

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

skin_cor <- check_qc_per_tissue(nk.t, "skin")
pbmc_cor <- check_qc_per_tissue(nk.t, "PBMC")
local_cor <- rbind(skin_cor, pbmc_cor)
local_cor$PC <- factor(local_cor$PC, levels = paste0("PC_", 1:20))

options(repr.plot.width = 12*2, repr.plot.height =4)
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


samples <- unique(nk.t$orig.ident)

sample_cor_list <- lapply(samples, function(s) {
    check_qc_per_sample(nk.t, s)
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
# 2.4 Loading Genes
# ==========================================
# Examine and visualize PCA results a few different ways
print(nk.t[["pca"]], dims = 1:30, nfeatures = 30)




# ==========================================
# 3. harmony
# ==========================================
nk.t <- nk.t %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
    ScaleData(vars.to.regress = c("percent.mt_RNA")) %>%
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

# nk.t = FindClusters(nk.t, resolution = 0.05)

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.05")

p1 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.1")
p2 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.3")
p3 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.5")
p4 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.8")
p5 = DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.1")
p = wrap_plots(list(p1,p2,p3,p4,p5), ncol = 3)

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p

options(repr.plot.width = 5*2, repr.plot.height = 5)
DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.8", split.by = "tissue")

options(repr.plot.width = 5*6, repr.plot.height = 5)
DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.8", split.by = "tissue_grade")

options(repr.plot.width = 5*6, repr.plot.height = 5*3)
DimPlot(nk.t, reduction = "umap", label = T, group.by = "RNA_snn_res.0.8", split.by = "orig.ident", ncol = 6)

# subcluster
Idents(nk.t) = nk.t$RNA_snn_res.0.8
nk.t <- FindSubCluster(nk.t, cluster = "0", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.3)
Idents(nk.t) = nk.t$subcluster
nk.t <- FindSubCluster(nk.t, cluster = "3", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.1)
Idents(nk.t) = nk.t$subcluster
nk.t <- FindSubCluster(nk.t, cluster = "14", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.1)
Idents(nk.t) = nk.t$subcluster
nk.t <- FindSubCluster(nk.t, cluster = "15", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.2)
nk.t$subcluster <- factor(nk.t$subcluster, levels = c(paste0("0_", 0:3),1:2, paste0("3_", 0:1) , 4:13,
                                                       paste0("14_", 0:1), paste0("15_", 0:1), 16:17))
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
VlnPlot(nk.t, features = gene, stack = T, group.by = "subcluster")

table(nk.t$tissue_grade, nk.t$subcluster)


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
              
              nk.toid =  c("LYZ","C1QB"), # "CD74",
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
Idents(nk.t) = nk.t$`RNA_snn_res.0.8`

options(repr.plot.width = 35, repr.plot.height = 10)
DotPlot(nk.t, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$subcluster

options(repr.plot.width = 35, repr.plot.height = 10)
DotPlot(nk.t, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

marker <- list(imm = c("PTPRC"), 
               T = c("CD3D", "CD3G", "CD3E","TRAC", "IL7R",  "CD4", "CD8A"),# , "IL7R""TRDC",
               NK = c("NCAM1", "NKG7", "FCGR3A", "KLRF1"),
               Naive = c("SELL", "CCR7",  "LEF1", "ZBTB7B", "RUNX3" ), #"THPOK": ZBTB7B
               Cytotoxic = c("GNLY", "PRF1", "GZMK", "GZMB", "GZMA", "EOMES", "PRDM1","CX3CR1"),  # BLIMP1(PRDM1)
               Th1 = c("IL2", "IFNG", "TBX21"),
               Th2 = c("IL4",  "IL13","GATA3"), # "IL5"无
               Th17 = c("IL17A", "IL22", "RORA"), # , "RORC"
               Treg = c("IL2RA", "IL10", "TGFB1", "IL1RL1","FOXP3"), # IL1RL1(ST2, IL33R)
               Tfh = c( "IL21", "CXCR5", "PDCD1","BCL6"),
               Memory = c("S100A4", "ACTN1", "CCL5", "ANXA2"),
               TRM = c("ZNF683", "CXCR6", "ITGA1"),
               MAIT = c("SLC4A10", "ZBTB16", "RORC"),
               Tex = c( "TIGIT", "CTLA4", "HAVCR2" ,"TCF7","TOX"), # ,  "TOX2"
               Prolifer = c("CENPH", "CENPW", "MKI67"),
               other = c("CCR6", "PTGDR2", "TNFRSF1A", "FAS","CD69",  "ITGAE"),# , "ITGA1"
               dying = c("BAG1", "BID", "BAD", "BAX", "BCL2L11"),
               gdT=c("TRDC","TRGV2", "TRGV9")  ,# "ZBTB16"
               #Tfh = c("IL21", "ICOS", "BCL6", "CXCR5", "CXCL13", "PDCD1", "PRDM1")
               #ILC = c("GATA3", "RORC"),  # ILC不表达TRAC（ab T表达）, TRDC（主要是gd T表达）
               # "GZMB","GNLY",
               "PPBP", "HBB"
              )

DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$`RNA_snn_res.0.8`

options(repr.plot.width = 25, repr.plot.height = 8)
DotPlot(nk.t, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$subcluster

options(repr.plot.width = 25, repr.plot.height = 8)
DotPlot(nk.t, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

options(repr.plot.width = 4.5*6, repr.plot.height = 8)
VlnPlot(nk.t, features = unlist(marker), stack = T, group.by = "subcluster")

i = 1
DefaultAssay(nk.t) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(nk.t))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(nk.t, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)

i = 3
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

i = 5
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

gene = c("CD3G", "CD4", "CD8A", "LEF1", "SELL", "IL7R", "S100A4", "CCL5", "ANXA2", "GZMB", "GZMK", 
         "GNLY", "PRF1", "NCAM1", "FCGR3A", "IL21", "CXCR5", "PDCD1", "FOXP3", 
         "TGFB1", "TIGIT", "CTLA4", "HAVCR2", "TCF7", "IFNG", "TNF", "SLC4A10", 
         "ZBTB16", "TRDV2", "TRGV9", "PPBP")

options(repr.plot.width = 4.5*6, repr.plot.height = 8)
VlnPlot(nk.t, features = gene, stack = T, group.by = "RNA_snn_res.0.5")

gene = c("CD3G", "CD4", "CD8A", "LEF1", "SELL", "IL7R", "S100A4", "CCL5", "ANXA2", "GZMB", "GZMK", 
         "GNLY", "PRF1", "NCAM1", "FCGR3A", "IL21", "CXCR5", "PDCD1", "FOXP3", 
         "TGFB1", "TIGIT", "CTLA4", "HAVCR2", "TCF7", "IFNG", "TNF", "SLC4A10", 
         "ZBTB16", "TRDV2", "TRGV9", "PPBP")

options(repr.plot.width = 20, repr.plot.height = 8)
VlnPlot(nk.t, features = gene, stack = T, group.by = "RNA_snn_res.1")



# ==========================================
# 5. nFeature, nCount, percent.mt
# ==========================================
options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(nk.t, feature = c("nCount_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("nFeature_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("percent.mt_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(nk.t, feature = c("percent.ribo_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(nk.t, feature = c("nCount_RNA"), group.by = "RNA_snn_res.0.8", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(nk.t, feature = c("nFeature_RNA"), group.by = "RNA_snn_res.0.8", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(nk.t, feature = c("percent.mt_RNA"), group.by = "RNA_snn_res.0.8", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(nk.t, feature = c("percent.ribo_RNA"), group.by = "RNA_snn_res.0.8", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(nk.t, feature = c("nCount_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(nk.t, feature = c("nFeature_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(nk.t, feature = c("percent.mt_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(nk.t, feature = c("percent.ribo_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)

# DefaultAssay(nk.t) <- "RNA"
# s.genes <- cc.genes$s.genes 
# g2m.genes <- cc.genes$g2m.genes 
# nk.t <- CellCycleScoring(nk.t, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE) 
# nk.t$CC.Difference <- nk.t$S.Score - nk.t$G2M.Score

# options(repr.plot.width = 4.5*3, repr.plot.height = 4*1)
# DimPlot(combined.obj, reduction = "umap",split.by = c("Phase"), raster = F) 


library(plyr)
library(tidyr)
library(ggplot2)
library(ggalluvial)

combined.obj.stat = as.data.frame(table(combined.obj$Phase, combined.obj$`RNA_snn_res.0.5`))
combined.obj.stat.prop = ddply(combined.obj.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(combined.obj.stat.prop)[1:2] <- c("cluster", "group")
tail(combined.obj.stat.prop, 2)

options(repr.plot.width = 8, repr.plot.height = 8)
p = ggplot(combined.obj.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      # scale_fill_manual(values = celltype.color)+ 
            theme_bw()+
            labs(x="", y = "Percent (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  # axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
options(repr.plot.width = 8, repr.plot.height = 6)
p


library(plyr)
library(tidyr)
library(ggplot2)
library(ggalluvial)

combined.obj.stat = as.data.frame(table(combined.obj$Phase, combined.obj$sample))
combined.obj.stat.prop = ddply(combined.obj.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(combined.obj.stat.prop)[1:2] <- c("cluster", "group")
tail(combined.obj.stat.prop, 2)

options(repr.plot.width = 8, repr.plot.height = 8)
p = ggplot(combined.obj.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      # scale_fill_manual(values = celltype.color)+ 
            theme_bw()+
            labs(x="", y = "Percent (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
options(repr.plot.width = 12, repr.plot.height = 6)
p

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(combined.obj, feature = c("pANN"), group.by = "RNA_snn_res.0.5", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)


# ==========================================
# 6. FindAllMarkers
# ==========================================
DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$RNA_snn_res.0.5
marker = FindAllMarkers(nk.t)
marker$diff.pct = marker$pct.1 - marker$pct.2
head(marker, 2)
write.csv(marker, file = "./res03-NK.T_harmony/res03-NK.T_FindAllMarkers_res0.5.csv", row.names = F)


library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(avg_log2FC)) %>%slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)
head(top50, 2)
write.table(top50, file = "./res03-NK.T_harmony/res03-NK.T_FindAllMarkers_res0.5_top50.txt", sep = "\t", quote = F, row.names = F, col.names =F)

DefaultAssay(nk.t) = "RNA"
Idents(nk.t) = nk.t$RNA_snn_res.0.8
marker = FindAllMarkers(nk.t)
marker$diff.pct = marker$pct.1 - marker$pct.2
head(marker, 2)
write.csv(marker, file = "./res03-NK.T_harmony/res03-NK.T_FindAllMarkers_res0.8.csv", row.names = F)


library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(avg_log2FC)) %>%slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)
head(top50, 2)
write.table(top50, file = "./res03-NK.T_harmony/res03-NK.T_FindAllMarkers_res0.8_top50.txt", sep = "\t", quote = F, row.names = F, col.names =F)


# ==========================================
# 6. cell annotation
# ==========================================
Idents(nk.t) <- nk.t$subcluster
new.cluster.id=c("0_0" = "CD8_cyto_GZMB", "0_1" = "CD4_cyto_GZMB", 
                 "0_2" = "CD8_cyto_GZMB", "0_3" = "CD8_cyto_GZMB", 
                 "1" = "CD4_memory", "2" = "gdT", "3_0" = "CD4_naive", "3_1" = "CD4_Tfh", 
                 "4" = "NK_CD16hi", "5" = "CD8_cyto_GZMK",
                 "6" = "CD4_naive", 
                 "7" = "NKT", "8" = "CD8_cyto_GZMK", "9" = "High_MT",
                 "10" = "CD8_naive",
                 "11" = "MAIT", "12" = "Treg", 
                 "13" = "NK_CD16di", "14_0" = "CD8_cyto_GZMB", "14_1" = "CD4_naive",
                 "15_0" = "gdT", "15_1" = "CD8_cyto_GZMB", "16" = "CD4_naive",
                 "17" = "Tex"
                 )   
names(new.cluster.id)=levels(nk.t)
new.cluster.id
nk.t <- RenameIdents(nk.t, new.cluster.id)
table(Idents(nk.t))
Idents(nk.t) <- factor(Idents(nk.t), levels = c("CD4_naive", "CD4_memory", "CD4_cyto_GZMB", "CD4_Tfh", "Treg", 
                                                "CD8_naive","CD8_cyto_GZMB", "CD8_cyto_GZMK", "Tex",
                                                "MAIT", "gdT",
                                                 "NKT", "NK_CD16hi", "NK_CD16di", "High_MT"))

nk.t$cellType = Idents(nk.t)
sum(table(nk.t$cellType)) == ncol(nk.t)

library(paletteer)
color = paletteer_d("ggthemes::Classic_20", n = 20)[c(1, 6, 3:5, 2, 8, 7, 9:10, 20, 12, 18, 14, 13)] 
color = c("#FFBB78FF", "#98DF8AFF", "#1F77B4FF", "#D62728FF", "#AEC7E8FF", 
          "#FF7F0EFF", "#9EDAE5FF","#FF9896FF",  "#9467BDFF",
          "#2CA02CFF","#C5B0D5FF", "#C49C94FF", 
          "#DBDB8DFF", "#F7B6D2FF", "#E377C2FF")
Idents(nk.t) = nk.t$cellType
p = DimPlot(nk.t, reduction = "umap", label = T, pt.size = 2,raster = T) +
    scale_color_manual(values = color) +
    theme_void() +
    labs(title = "") 
ggsave(p, file = "res03-NK.T_harmony//res01-NK.T_harmony_cellAnno.pdf", width = 5.5, height = 5)
options(repr.plot.width = 5.5, repr.plot.height = 5)
p

# Figure S3B
p = DimPlot(nk.t, reduction = "umap", label = F, pt.size = 3,raster = T, split.by = "tissue_grade", ncol = 3) +
    scale_color_manual(values = color) +
    theme_void() +
    labs(title = "") 
ggsave(p, file = "res03-NK.T_harmony//FigS3B-NK.T_harmony_cellAnno_split.grade.pdf", width = 5*3, height = 5*2)

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p

# Figure S3B
gene = c("CD3D","CD3G", "CD3E", "CD4", "CD8A", "LEF1", "SELL", "IL7R", "S100A4", "CCL5", "ANXA2", "GZMB", "GZMK", 
         "GNLY", "PRF1", "NCAM1", "FCGR3A", "IL21", "CXCR5", "PDCD1", "FOXP3", #"EOMES", "TBX21",
         "TGFB1", "TIGIT", "CTLA4", "HAVCR2", "TCF7", "IFNG", "TNF", "SLC4A10", 
         "ZBTB16", "TRDV2", "TRGV9")

Idents(nk.t) = factor(nk.t$cellType, levels = rev(levels(nk.t$cellType)))
p = VlnPlot(nk.t, features = gene, stack  = T, fill = "ident", cols = rev(color) ) + NoLegend() + labs(y = "") +
    theme(strip.text = element_text(hjust = 1))
ggsave(p, file = "res03-NK.T_harmony//FigS3B-NK.T_harmony_cellAnno_VlnPlot.pdf", width = 12, height = 5)

options(repr.plot.width = 12, repr.plot.height = 5)
p

table(nk.t$tissue, nk.t$cellType)
table(nk.t$tissue)
8.36/15

# ==========================================
# 8. rm high-MT cells
# ==========================================
nkt.rm.mix = subset(nk.t, cellType != "High_MT")
nkt.rm.mix$cellType = factor(nkt.rm.mix$cellType, levels = 
                              setdiff(levels(nkt.rm.mix$cellType), c("High_MT")))
sum(table(nkt.rm.mix$cellType)) == ncol(nkt.rm.mix)

# color = c("#FFBB78FF", "#98DF8AFF", "#1F77B4FF", "#D62728FF", "#AEC7E8FF", 
#           "#FF7F0EFF", "#9EDAE5FF","#FF9896FF",  "#9467BDFF",
#           "#2CA02CFF","#C5B0D5FF", "#C49C94FF", 
#           "#DBDB8DFF", "#F7B6D2FF", "#E377C2FF")

# Figure 1D
Idents(nkt.rm.mix) = nkt.rm.mix$cellType
p = DimPlot(nkt.rm.mix, reduction = "umap", label = T, pt.size = 1.5,raster = T) +
    scale_color_manual(values = color) +
    theme_void() +
    labs(title = "") 
ggsave(p, file = "res03-NK.T_harmony//Fig1D-NK.T_harmony_rm.mix_cellAnno.pdf", width = 5, height = 5)
options(repr.plot.width = 5, repr.plot.height = 5)
p


Idents(nkt.rm.mix) = nkt.rm.mix$cellType
p = DimPlot(nkt.rm.mix, reduction = "umap", label = T, pt.size = 1.5,raster = T, split.by = "tissue") +
    scale_color_manual(values = color) +
    theme_void() +
    labs(title = "") 
ggsave(p, file = "res03-NK.T_harmony//Fig1D-NK.T_harmony_rm.mix_cellAnno_split.tissue.pdf", width = 5*2, height = 5)

options(repr.plot.width = 5*2, repr.plot.height = 5)
p


# ==========================================
# 9. cell porporation
# ==========================================
library(plyr)
library(tidyr)
library(ggplot2)
library(ggalluvial)


# Figure S3B
nkt.rm.mix$orig.ident = factor(nkt.rm.mix$orig.ident, levels = unique(nkt.rm.mix$sample))
sum(table(nkt.rm.mix$orig.ident)) == ncol(nkt.rm.mix)

nkt.rm.mix.stat = as.data.frame(table(nkt.rm.mix$cellType, nkt.rm.mix$sample))
nkt.rm.mix.stat.prop = ddply(nkt.rm.mix.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(nkt.rm.mix.stat.prop)[1:2] <- c("cluster", "group")
head(nkt.rm.mix.stat.prop, 2)

p = ggplot(nkt.rm.mix.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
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
ggsave(p, file = "res03-NK.T_harmony//FigS3B-NK.T_rm.mix_cellAnno_barplot_sample.pdf", width = 10, height = 5)
options(repr.plot.width = 10, repr.plot.height = 5)
p



# grade
nkt.rm.mix$tissue_grade = factor(nkt.rm.mix$tissue_grade, levels = unique(nkt.rm.mix$tissue_grade))
sum(table(nkt.rm.mix$tissue_grade)) == ncol(nkt.rm.mix)

nkt.rm.mix.stat = as.data.frame(table(nkt.rm.mix$cellType, nkt.rm.mix$tissue_grade))
nkt.rm.mix.stat.prop = ddply(nkt.rm.mix.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(nkt.rm.mix.stat.prop)[1:2] <- c("cluster", "group")
head(nkt.rm.mix.stat.prop, 2)


p = ggplot(nkt.rm.mix.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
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
ggsave(p, file = "res03-NK.T_harmony//res03-NK.T_c_rm.mix_cellAnno_grade_barplot.pdf", width = 6, height = 5)


options(repr.plot.width = 6, repr.plot.height = 5)
p


# ==========================================
# 11. Skin and PBMC - LISI (iLISI and cLISI)
# ==========================================
library(lisi)
library(patchwork)

all_emb <- Embeddings(nk.t, reduction = "integrated.harmony")
all_meta <- nk.t@meta.data

skin_cells <- rownames(all_meta)[grepl("_skin$", all_meta$orig.ident, ignore.case = T)]
pbmc_cells <- rownames(all_meta)[grepl("_pbmc$", all_meta$orig.ident, ignore.case = T)]
length(skin_cells)
length(pbmc_cells)

### skin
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

### PBMC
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


p1_skin_ilisi <- ggplot(skin_df, aes(x = cellType, y = iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
  theme_classic() +
  labs(title = "Skin: Batch Mixing (iLISI)", x = "", y = "iLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

p1_skin_clisi <- ggplot(skin_df, aes(x = cellType, y = cLISI_type, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
  theme_classic() +
  labs(title = "Skin: Cell Type Purity (cLISI)", x = "", y = "cLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

p2_pbmc_ilisi <- ggplot(pbmc_df, aes(x = cellType, y = iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
  theme_classic() +
  labs(title = "PBMC: Batch Mixing (iLISI)", x = "", y = "iLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

p2_pbmc_clisi <- ggplot(pbmc_df, aes(x = cellType, y = cLISI_type, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
  theme_classic() +
  labs(title = "PBMC: Cell Type Purity (cLISI)", x = "", y = "cLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

combined_plot <- (p1_skin_ilisi | p1_skin_clisi) / (p2_pbmc_ilisi | p2_pbmc_clisi) & scale_fill_manual(values = color)


options(repr.plot.width = 3*2, repr.plot.height = 3*2)
combined_plot 

nk.t$iLISI_batch <- NA
nk.t$cLISI_cellType <- NA
nk.t$iLISI_batch[skin_cells] <- skin_lisi$orig.ident
nk.t$iLISI_batch[pbmc_cells] <- pbmc_lisi$orig.ident
nk.t$cLISI_cellType[skin_cells] <- skin_lisi$cellType
nk.t$cLISI_cellType[pbmc_cells] <- pbmc_lisi$cellType

FeaturePlot(nk.t, features = "iLISI_batch", reduction = "umap", split.by = "tissue") & 
  scale_color_viridis_c(option = "plasma") &
  title("iLISI (Batch Mixing)")

ggplot(nk.t@meta.data, aes(x = cellType, y = iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "iLISI Distribution Across Cell Types", 
       x = "Cell Type", 
       y = "iLISI Score (Higher = Better Batch Mixing)") +
  NoLegend()


# ==========================================
# 11. Skin and PBMC - LISI (iLISI and cLISI)
# ==========================================
library(lisi)
library(Seurat)

immune_cell_barcodes <- colnames(nk.t)

immune_emb <- Embeddings(nk.t, reduction = "integrated.harmony")[immune_cell_barcodes, ]
immune_meta <- nk.t@meta.data[immune_cell_barcodes, c("orig.ident", "tissue", "cellType")]

immune_lisi <- compute_lisi(
  X = immune_emb,
  meta_data = immune_meta,
  label_colnames = c("orig.ident", "tissue", "cellType"),
  perplexity = 30
)

plot_df <- immune_meta
plot_df$shared_iLISI_batch <- immune_lisi$orig.ident
plot_df$shared_iLISI_tissue <- immune_lisi$tissue
plot_df$shared_cLISI_cellType <- immune_lisi$cellType

options(repr.plot.width = 5, repr.plot.height = 4.5)


p1 = ggplot(plot_df, aes(x = cellType, y = shared_iLISI_tissue, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(
    title = "Cross-tissue Integration (Skin vs. PBMC) of Immune Cells",
    subtitle = "Measured by iLISI (Tissue dimension)",
    x = "shared_ Immune Cell Types",
    y = "iLISI Score (Higher = Better Skin-PBMC Alignment)"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  NoLegend()

p2 = ggplot(plot_df, aes(x = cellType, y = shared_iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(
    title = "Batch Integration  of Immune Cells",
    subtitle = "Measured by iLISI",
    x = "shared_ Immune Cell Types",
    y = "iLISI Score"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  NoLegend()

p3 = ggplot(plot_df, aes(x = cellType, y = shared_cLISI_cellType, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(
    title = "Cell Type Purity of shared_ Immune Populations",
    subtitle = "Measured by cLISI (Target close to 1)",
    x = "shared_ Immune Cell Types",
    y = "cLISI Score (Closer to 1 = Clean Boundaries)"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  NoLegend()

options(repr.plot.width = 5*3, repr.plot.height = 3*1)
p1+p2+p3& scale_fill_manual(values = color)



saveRDS(nk.t, file = "res03-NK.T_harmony/res03-NK.T_harmony_cellAnno.rds")


# ==========================================
# 12. skin+PBMC - Ro/e
# ==========================================
library(Startrac)
library(pheatmap)
library(Seurat)

data_use <- nk.t@meta.data
dim(data_use)

Roe <- calTissueDist(data_use, byPatient = F, 
                     colname.patient = "sample", 
                     colname.cluster = "cellType", 
                     colname.tissue = "tissue", 
                     method = "chisq", 
                     min.rowSum = 30 
                    )
write.csv(Roe, file = "res03-NK.T_harmony/Roe_skin.pbmc_tissue.csv")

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
    filename = "res03-NK.T_harmony/Roe_skin.pbmc_tissue.pdf", width = 5, height = 10
)



# ==========================================
# 12. skin - Ro/e
# ==========================================
skin = subset(nk.t, tissue == "skin")
table(skin$tissue)
skin$tissue_grade = factor(skin$tissue_grade, levels = intersect(levels(nk.t$tissue_grade), unique(skin$tissue_grade)))
table(skin$tissue_grade)
skin$cellType = factor(skin$cellType, levels = intersect(levels(nk.t$cellType), unique(skin$cellType)))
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
write.csv(Roe, file = "res03-NK.T_harmony/Roe_NKT.skin_grade.csv")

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
    filename = "res03-NK.T_harmony/Roe_NKT.skin_grade.pdf", width = 5, height = 10
)

# ==========================================
# 12. PBMC - Ro/e
# ==========================================
pbmc = subset(nk.t, tissue == "PBMC")
table(pbmc$tissue)
pbmc$tissue_grade = factor(pbmc$tissue_grade, levels = intersect(levels(nk.t$tissue_grade), unique(pbmc$tissue_grade)))
table(pbmc$tissue_grade)
pbmc$cellType = factor(pbmc$cellType, levels = intersect(levels(nk.t$cellType), unique(pbmc$cellType)))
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
write.csv(Roe, file = "res03-NK.T_harmony/Roe_NKT.pbmc_grade.csv")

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
    filename = "res03-NK.T_harmony/Roe_NKT.pbmc_grade.pdf", width = 5, height = 10
)

