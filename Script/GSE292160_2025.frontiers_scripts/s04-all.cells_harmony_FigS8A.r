library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)
library(lisi)
library(plyr)
library(tidyr)
library(ggalluvial)

#################### load seurat object (after soupx, remove low quality cells, doubletFinder)
sample.list = readRDS("../05-filt/DF_list.rds")
sample.list

############### merge ( no batch correction)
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



################### add meta info
combined.obj$orig.ident = factor(combined.obj$orig.ident, levels = c(names(sample.list) ))
sum(table(combined.obj$orig.ident)) == ncol(combined.obj)

combined.obj$sequencing <- combined.obj$orig.ident
table(combined.obj$sequencing)
combined.obj$SRR_ID <- combined.obj$orig.ident

combined.obj$GSM_ID <- as.character(combined.obj$orig.ident)
combined.obj$GSM_ID [ combined.obj$GSM_ID %in% c("SRR32744363")] = "GSM8851364"
combined.obj$GSM_ID [ combined.obj$GSM_ID %in% c("SRR32744362")] = "GSM8851365"
combined.obj$GSM_ID [ combined.obj$GSM_ID %in% c("SRR32744361")] = "GSM8851366"
combined.obj$GSM_ID [ combined.obj$GSM_ID %in% c("SRR32744360")] = "GSM8851367"
combined.obj$GSM_ID [ combined.obj$GSM_ID %in% c("SRR32744359")] = "GSM8851368"
combined.obj$GSM_ID [ combined.obj$GSM_ID %in% c("SRR32744358")] = "GSM8851369"
combined.obj$GSM_ID [ combined.obj$GSM_ID %in% c("SRR32744357")] = "GSM8851370"
combined.obj$GSM_ID [ combined.obj$GSM_ID %in% c("SRR32744356")] = "GSM8851371"
combined.obj$GSM_ID [ combined.obj$GSM_ID %in% c("SRR32744355")] = "GSM8851372"
table(combined.obj$SRR_ID, combined.obj$GSM_ID)

combined.obj$sample <- as.character(combined.obj$orig.ident)
combined.obj$sample[ combined.obj$sample%in% c("SRR32744363")] = "8325-JF-2"
combined.obj$sample[ combined.obj$sample%in% c("SRR32744362")] = "8821-JF-24"
combined.obj$sample[ combined.obj$sample%in% c("SRR32744361")] = "8821-JF-25"
combined.obj$sample[ combined.obj$sample%in% c("SRR32744360")] = "8821-JF-26"
combined.obj$sample[ combined.obj$sample%in% c("SRR32744359")] = "8821-JF-27"
combined.obj$sample[ combined.obj$sample%in% c("SRR32744358")] = "8911-JF-13"
combined.obj$sample[ combined.obj$sample%in% c("SRR32744357")] = "8911-JF-14"
combined.obj$sample[ combined.obj$sample%in% c("SRR32744356")] = "8911-JF-15"
combined.obj$sample[ combined.obj$sample%in% c("SRR32744355")] = "8911-JF-16"
table(combined.obj$SRR_ID, combined.obj$sample)

combined.obj$group <- as.character(combined.obj$sample)
combined.obj$group[ combined.obj$group%in% c("8325-JF-2", "8821-JF-24", "8821-JF-25", "8821-JF-26", "8821-JF-27")] = "SS"
combined.obj$group[ combined.obj$group%in% c("8911-JF-13", "8911-JF-14", "8911-JF-15","8911-JF-16")] = "Ctrl"
table(combined.obj$sample, combined.obj$group)




##################### PC is affected by nCount, percent.mt, and percent.ribo?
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
options(repr.plot.width = 5*5, repr.plot.height = 5*2)
DimPlot(tmp, reduction = "umap.merge", split.by = "sample", ncol = 5)

# 2. Global correlation between the top 20 PC and QC metrics (Note: this result may be confounded by differences in tissue size/metabolism)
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

options(repr.plot.width = 8, repr.plot.height =4)
ggplot(pc.cor.global, aes(x = PC, y = variable, fill = correlation)) +
    geom_tile(color = "white") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-1, 1)) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, hjust = 0.5), 
          axis.text = element_text(size = 15),
          strip.text = element_text(size = 20)) +
    labs(x = NULL, y = NULL, fill = "Spearman\ncorrelation", title = "Global Correlation")

# ==========================================
# Sample Reproducibility Check — Accurately Identifying Technical Noise
# ==========================================
check_qc_per_sample <- function(obj, sample_name) {
    cells_sub <- WhichCells(obj, expression = sample == sample_name)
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
samples <- unique(combined.obj$sample) 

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
# Loading Genes
# ==========================================
# Examine and visualize PCA results a few different ways
print(combined.obj[["pca"]], dims = 1:30, nfeatures = 30)







########################### harmony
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

##### subcluster
Idents(combined.obj) = combined.obj$RNA_snn_res.0.1
combined.obj <- FindSubCluster(combined.obj, cluster = "8", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.4)
Idents(combined.obj) = combined.obj$subcluster
combined.obj <- FindSubCluster(combined.obj, cluster = "6", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.1)
Idents(combined.obj) = combined.obj$subcluster
combined.obj <- FindSubCluster(combined.obj, cluster = "2", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.1)
combined.obj$subcluster <- factor(combined.obj$subcluster, 
                                  levels = c(0:1, paste0("2_", 0:3),3:5,
                                             paste0("6_", 0:2), 7,paste0("8_", 0:5),9:12))
sum(table(combined.obj$subcluster)) == ncol(combined.obj)
table(combined.obj$subcluster)

# celltype.color <- c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f","#8bc96d","#4dae47","#5c9e43","#b79973","#f38989","#ec5051","#e32427","#ef6a45","#f9b769","#f9a341","#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8","#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28")
options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(combined.obj, reduction = "umap", group.by = "subcluster", label = T,label.size = 5, # cols = celltype.color, 
        raster = F)

i = 3
DefaultAssay(combined.obj) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(combined.obj))
options(repr.plot.width = 4.5*5, repr.plot.height = 4*ceiling(length(gene)/5))
FeaturePlot(subset(combined.obj, RNA_snn_res.0.1 %in% c("8")), reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), ncol = 5, raster = F)

saveRDS(combined.obj, file = "res01-all.cells_harmony.rds")







############################# cell markers
marker = list(## Epidermal-non immune
              basal.kc =  c("KRT14", "KRT5","KRT1", "KRT10","FLG", "KRT2"), # basal spinous granular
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
Idents(combined.obj) = combined.obj$`RNA_snn_res.0.1`

options(repr.plot.width = 35, repr.plot.height = 8)
DotPlot(combined.obj, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(combined.obj) = "RNA"
Idents(combined.obj) = combined.obj$subcluster

options(repr.plot.width = 35, repr.plot.height = 10)
DotPlot(combined.obj, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(combined.obj) = "RNA"
Idents(combined.obj) = combined.obj$subcluster

options(repr.plot.width = 35, repr.plot.height = 10)
DotPlot(combined.obj, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(combined.obj) = "RNA"
Idents(combined.obj) = combined.obj$subcluster

options(repr.plot.width = 35, repr.plot.height = 10)
VlnPlot(combined.obj, features = unlist(marker), stack = T) + NoLegend()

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
# 肌成纤维细胞（Myofibroblasts）
DefaultAssay(combined.obj) = "RNA"

options(repr.plot.width = 4.5*4, repr.plot.height = 4*2)
FeaturePlot(combined.obj, reduction = "umap", features = c("ACTA2", "S100A4", "FAP", "PDGFRB", "CALD1", "MY19", "TAGLN", "POSTN"), 
            cols = c("lightgrey", "red"), raster = F, ncol = 4)

DefaultAssay(combined.obj) = "RNA"
# 平滑肌细胞（Smooth Muscle Cells）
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



########################## kc marker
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

DefaultAssay(combined.obj) = "RNA"
Idents(combined.obj) = combined.obj$`RNA_snn_res.0.5`

options(repr.plot.width = 30, repr.plot.height = 8)
DotPlot(combined.obj, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(combined.obj) = "RNA"
Idents(combined.obj) = combined.obj$subcluster

options(repr.plot.width = 30, repr.plot.height = 8)
DotPlot(combined.obj, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")







######################### cell annotation
levels(combined.obj$subcluster)
Idents(combined.obj) <- combined.obj$subcluster
new.cluster.id=c("0" = "Fibro", "1" = "Myeloid", 
                 "2_0" = "Spinous KC", "2_1" = "Grandular KC", "2_2" = "Spinous KC", 
                 "2_3" = "Spinous KC", 
                 "3" = "Plasma",  "4" = "T", "5" = "Basal KC",
                 "6_0" = "KRT6A+ KC","6_1" = "Cycling KC","6_2" = "Cycling T",
                 "7" = "VEC", "8_0" = "SMC", "8_1" = "SMC", "8_2" = "Melano", "8_3" = "SMC", 
                 "8_4" = "Schwann", "8_5" = "Unknown",
                 "9" =  "HF", "10 " = "Mast", "11" = "LEC", "12" = "SGC"
                 )   
names(new.cluster.id)=levels(combined.obj)
new.cluster.id
combined.obj <- RenameIdents(combined.obj, new.cluster.id)
table(Idents(combined.obj))
Idents(combined.obj) <- factor(Idents(combined.obj), levels = c("Basal KC",  "Spinous KC","Grandular KC",
                                                                "Cycling KC","KRT6A+ KC", "HF",
                                                                "Melano", "Schwann",
                                                                "Fibro", "SMC", "SGC", "VEC","LEC",
                                                                "T", "Cycling T", "Plasma", 
                                                                "Myeloid", "Mast", "Unknown"))

combined.obj$cellType = Idents(combined.obj)
sum(table(combined.obj$cellType)) == ncol(combined.obj)

#  画出celltype umap图
#celltype.color =c( "#bc80bd","#80b1d3", '#6778AE', "#fb8072", "#2E8B57",
#                  "#8dd3c7","#bebada","#b3de69",  '#AA9A59', '#E39A35',
#                 '#C1E6F3',  "gold", '#6778AE',"#fccde5",'lightgrey', "#FFA54F",
#                 '#B53E2B',  '#E63863') # 
celltype.color = c(
'#19ae648e','#74C476','#12e315','#4fb12b8e','#c1f5c2','#519a54',
'#E5C494', "#CDA975", '#E78AC3', '#FCCDE5', 
'#D94801',"#F9A46F",  "#F36A25",'#FFD92F','#FFD92F', '#E6AB02', # '#EF3B2C',
"#E35A04",# "#3B79A2", "#66A0D2",
"#10528C","#66A0D2", "#0F1264","#6B66CC", "#A4A1E7", "lightgrey") 
p = DimPlot(combined.obj, reduction = "umap",label = T,label.size = 4, cols = celltype.color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_cellAnno.pdf", width = 6, height = 5)

options(repr.plot.width = 6, repr.plot.height = 5)
p

##### Figure S8A
Idents(combined.obj) = combined.obj$cellType
p = DimPlot(combined.obj, reduction = "umap", split.by = "group", label = T,label.size = 4, ncol =2,
            cols = celltype.color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res01-all.cells_cellAnno/FigS8A-all.cells_cellAnno_split.group.pdf", width = 5*2, height = 5*1)
options(repr.plot.width = 5*2, repr.plot.height = 5*1)
p

p = DimPlot(combined.obj, reduction = "umap", split.by = "sample", label = T,label.size = 4, ncol =5,
            cols = celltype.color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_cellAnno_split.sample.pdf", width = 5*5, height = 5*3)

options(repr.plot.width = 5*5, repr.plot.height = 5*2)
p

############# Figure S8A - feature DotPlot
marker = list(Basal.KC =  c("COL17A1", "DST", "KRT15","KRT5", "KRT14"), 
              Spinous.KC =  c("KRT1", "KRT10", "DSG1", "DSP"),
              Grandular.KC = c("FLG", "LOR", "LORICRIN", "SPINK5"),
              KRT6A.KC = c("KRT6A", "KRT6B", "KRT16"),
              HF = c("KRT17","SOX9", "LGR5","ATP1B3"),
              Melano =  c("TYRP1","MITF", "MLANA","DCT"),
              Schwann = c("NRXN1","SCN7A","CRY1B","CDH19"),
              Fib =  c("PDGFRA", "COL1A1","COL3A1", "DCN"),
              SMC =  c("ACTA2","MYH11","TPM2","TAGLN"),
              SGC = c("AQP5", "DCD", "SCGB1B2P"),
              VEC =  c("CCL14", "ACKR1","PECAM1"),
              LEC =  c("MMRN1","LYVE1", "CCL21"),
              Imm = c("PTPRC"), 
              NK = c("GNLY","NKG7", "GZMB"), 
              T =  c("CD3D", "CD3G","CD3E"),
              B =  c("CD79A","CD79B", "MS4A1"),
              plasma = c( "IGHM", "IGHG1", "MZB1"),
              Myeloid =  c("LYZ", "C1QB", "CD86", "CD163"),#"CD14", "C5AR1", "CSF3R", "FCER1A",
                          # "CLEC9A","CD1C","CLEC10A","CLEC4C","IL3RA","XCR1",
                          #  "HLA-DRA", "ITGAM", "ITGAX"), 
              Mast = c("CMA1", "IL1RL1","TPSAB1", "CPA3"),
              Cycling = c("MKI67", "CENPH", "CENPW")
             )

all.rm.mix = subset(combined.obj, cellType != "Unknown")
all.rm.mix$cellType = factor(all.rm.mix$cellType, 
                             levels = setdiff(levels(combined.obj$cellType), "Unknown"))
sum(table(all.rm.mix$cellType)) == ncol(all.rm.mix)


Idents(all.rm.mix) = factor(all.rm.mix$cellType, levels = rev(levels(all.rm.mix$cellType)))
p = DotPlot(all.rm.mix, features = unique(unlist(marker))) +
    scale_color_distiller(palette = "RdYlBu") + 
    theme_bw() + labs(x = "", y = "") + 
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    guides(size = guide_legend(title = "Percent\nExpressed"), 
           color = guide_colorbar(title = "Average\nExpression"))
# ggsave(p, file = "Figure1C_features_DotPlot.pdf", width = 10, height = 6)
p = p + theme(axis.text = element_text(size = 15, color = "black"))
ggsave(p, file = "res01-all.cells_cellAnno/FigS8A-all.cells_cellAnno_features_DotPlot.pdf", 
       width = 16, height = 6)

options(repr.plot.width = 16, repr.plot.height = 6)
p



############# nCount, nFeature, percent.mt
options(repr.plot.width = 12, repr.plot.height = 4*1)
VlnPlot(combined.obj, feature = c("nCount_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("nFeature_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("percent.mt_RNA"), group.by = "sample", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)  

options(repr.plot.width = 12, repr.plot.height = 4*1)
VlnPlot(combined.obj, feature = c("nCount_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("nFeature_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("percent.mt_RNA"), group.by = "subcluster", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 

options(repr.plot.width = 12, repr.plot.height = 4*1)
VlnPlot(combined.obj, feature = c("nCount_RNA"), group.by = "cellType", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("nFeature_RNA"), group.by = "cellType", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(combined.obj, feature = c("percent.mt_RNA"), group.by = "cellType", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 





############ remove unknown
all.rm.mix = subset(combined.obj, cellType != "Unknown")
all.rm.mix$cellType = factor(all.rm.mix$cellType, levels = setdiff(levels(all.rm.mix$cellType), "Unknown"))

sum(table(all.rm.mix$cellType)) == ncol(all.rm.mix)

Idents(all.rm.mix) = all.rm.mix$cellType
p = DimPlot(all.rm.mix, reduction = "umap",label = T,label.size = 4, cols = celltype.color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno.pdf", width = 6, height = 5)
options(repr.plot.width = 6, repr.plot.height = 5)
p

Idents(all.rm.mix) = all.rm.mix$cellType
p = DimPlot(all.rm.mix, reduction = "umap",label = T,label.size = 4, cols = celltype.color, 
            repel = F, raster = T, pt.size = 2) + theme_void()
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_v2.pdf", width = 6, height = 5)
options(repr.plot.width = 6, repr.plot.height = 5)
p

p = DimPlot(all.rm.mix, reduction = "umap", split.by = "group", label = T,label.size = 4, ncol =5,
            cols = celltype.color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_split.group.pdf", width = 5*2, height = 5*1)
options(repr.plot.width = 5*2, repr.plot.height = 5*1)
p

p = DimPlot(all.rm.mix, reduction = "umap", split.by = "sample", label = T,label.size = 4, ncol =5,
            cols = celltype.color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_split.sample.pdf", width = 5*5, height = 5*2)
options(repr.plot.width = 5*5, repr.plot.height = 5*2)
p




### Figure S8A  
all.rm.mix$sample = factor(all.rm.mix$sample, levels = c("8911-JF-13", "8911-JF-14", "8911-JF-15", "8911-JF-16", 
                                                         "8325-JF-2", "8821-JF-24", "8821-JF-25","8821-JF-26",  "8821-JF-27"))
sum(table(all.rm.mix$sample)) == ncol(all.rm.mix)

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
ggsave(p, file = "res01-all.cells_cellAnno/FigS8A-all.cells_rm.doublets_cellAnno_sample_barplot.pdf", 
       width = 6, height = 5)
options(repr.plot.width = 6, repr.plot.height = 5)
p




all.rm.mix.stat = as.data.frame(table(all.rm.mix$cellType, all.rm.mix$group))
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
ggsave(p, file = "res01-all.cells_cellAnno/res01-all.cells_rm.doublets_cellAnno_grade_barplot.pdf", width = 4.5, height = 5)

options(repr.plot.width = 4.5, repr.plot.height = 6)
p




combined.obj
table(combined.obj$cellType)
table(combined.obj$group)
table(combined.obj$group, combined.obj$cellType)
table(combined.obj$sample, combined.obj$cellType)



################### iLISI and cLISI
library(lisi)
library(Seurat)

emb <- Embeddings(combined.obj, reduction = "integrated.harmony")
meta <- combined.obj@meta.data

# 4. compute_lisi
lisi <- compute_lisi(
  X = emb,
  meta_data = meta,
  label_colnames = c("sample", "cellType"),
  perplexity = 30
)

plot_df <- meta
plot_df$iLISI_batch <- lisi$sample
plot_df$cLISI_type  <- lisi$cellType
write.csv(plot_df, file = "all.cells_lisi_df.csv")

# Boxplots of iLISI (batch mixing) and cLISI (cell purity) for plot cell subpopulations
p1_plot_ilisi <- ggplot(plot_df, aes(x = cellType, y = iLISI_batch, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "plot: Batch Mixing (iLISI)", x = "", y = "iLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

p1_plot_clisi <- ggplot(plot_df, aes(x = cellType, y = cLISI_type, fill = cellType)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  theme_classic() +
  labs(title = "plot: Cell Type Purity (cLISI)", x = "", y = "cLISI Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

combined_plot <- (p1_plot_ilisi | p1_plot_clisi) & scale_fill_manual(values = celltype.color)
ggsave(combined_plot, file = "all.cells_lisi.pdf", width = 4*2, height = 3)

options(repr.plot.width = 4*2, repr.plot.height = 4*1)
print(combined_plot)


saveRDS(combined.obj, file = "res01-all.cells_cellAnno/res01-all.cells_cellAnno.rds")














