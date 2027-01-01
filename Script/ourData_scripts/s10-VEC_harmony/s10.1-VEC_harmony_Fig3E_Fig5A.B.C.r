library(Seurat)
library(ggplot2)
library(dplyr)
# library(clustree)
library(patchwork)

############ load scRNAseq data
all.cells = readRDS("../res01-all.cells_cellAnno/res01-all.cells_cellAnno.rds")
all.cells
head(all.cells, 2)

options(repr.plot.width = 6, repr.plot.height = 5)
DimPlot(all.cells, reduction = "umap", label = T)

################# VEC cells
vec <- subset(all.cells, cellType %in% c("VEC"))
vec
table(vec$tissue)
table(vec$tissue_grade)
table(vec$orig.ident)


print(vec)
Layers(vec[["RNA"]])

vec <- DietSeurat(
  vec,
  assays = c("RNA", "original.RNA"),
  layers = c("counts"),
  dimreducs = NULL, 
  graphs = NULL    
)

print(vec)
Layers(vec[["RNA"]])
vec[["RNA"]] <- split(vec[["RNA"]], f = vec$orig.ident)
vec
Layers(vec[["RNA"]])



###############   PC is affected by nCount, percent.mt, and percent.ribo?
vec <- vec %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
    ScaleData() %>%
    RunPCA(npcs = 40, verbose = FALSE) 

### check batch effect
tmp = vec %>%
    RunUMAP(dims = 1:30, reduction = "pca", reduction.name = "umap.merge") %>%
    FindNeighbors(reduction = "pca", dims = 1:30) %>%
    FindClusters(resolution = 0.5)

options(repr.plot.width = 5*3, repr.plot.height = 5*6)
DimPlot(tmp, reduction = "umap.merge", split.by = "orig.ident", ncol = 3)

# ==========================================
# identifying technical noise
# ==========================================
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

skin_cor <- check_qc_per_tissue(vec, "skin")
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
# Sample Reproducibility Check — Accurately Identifying Technical Noise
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
samples <- unique(vec$orig.ident) 
sample_cor_list <- lapply(samples, function(s) {
    check_qc_per_sample(vec, s)
})
sample_cor <- do.call(rbind, sample_cor_list)
sample_cor$PC <- factor(sample_cor$PC, levels = paste0("PC_", 1:20))

# Heatmap: 15 sample facets, each with 20 PCs × several QC variables
options(repr.plot.width = 10*3, repr.plot.height = 3*3)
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
# Loading Genes
# ==========================================
# Examine and visualize PCA results a few different ways
print(vec[["pca"]], dims = 1:30, nfeatures = 30)





###################### harmony
vec <- vec %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
    ScaleData(vars.to.regress = c("nCount_RNA")) %>%
    RunPCA(npcs = 40, verbose = FALSE) 

vec <- IntegrateLayers(
  object = vec,
  method = HarmonyIntegration,              
  orig.reduction = "pca",
  new.reduction = "integrated.harmony",
  normalization.method = "LogNormalize",
  verbose = FALSE
)
vec 

# re-join layers after integration
vec[["RNA"]] <- JoinLayers(vec[["RNA"]])
vec

vec <- vec %>%
  FindNeighbors(reduction = "integrated.harmony", dims = 1:30) %>%
  FindClusters(resolution = seq(0.1, 1, by = 0.1)) %>%
  RunUMAP(reduction = "integrated.harmony", dims = 1:30)

# options(repr.plot.width = 5, repr.plot.height = 7)
# clustree(Bcell, prefix = "RNA_snn_res.") 

library(patchwork)

p1 = DimPlot(vec, reduction = "umap", label = T, group.by = "RNA_snn_res.0.1")
p2 = DimPlot(vec, reduction = "umap", label = T, group.by = "RNA_snn_res.0.3")
p3 = DimPlot(vec, reduction = "umap", label = T, group.by = "RNA_snn_res.0.5")
p4 = DimPlot(vec, reduction = "umap", label = T, group.by = "RNA_snn_res.0.8")
p5 = DimPlot(vec, reduction = "umap", label = T, group.by = "RNA_snn_res.1")
p = wrap_plots(list(p1,p2,p3,p4,p5), ncol = 3)

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(vec, reduction = "umap", label = T, group.by = "RNA_snn_res.0.3")

options(repr.plot.width = 5*3, repr.plot.height = 5)
DimPlot(vec, reduction = "umap", label = T, group.by = "RNA_snn_res.0.3", split.by = "tissue_grade")

options(repr.plot.width = 5*6, repr.plot.height = 5*2)
DimPlot(vec, reduction = "umap", label = T, group.by = "RNA_snn_res.0.3", split.by = "orig.ident", ncol = 6)

##### subcluster
Idents(vec) = vec$RNA_snn_res.0.8
vec <- FindSubCluster(vec, cluster = "11", graph.name="RNA_snn", 
                            subcluster.name = "subcluster", resolution = 0.1)
vec$subcluster <- factor(vec$subcluster, levels = c( 0:10, "11_0", "11_1", 12))
sum(table(vec$subcluster)) == ncol(vec)
table(vec$subcluster)

# celltype.color <- c("#a4cde1","#67a4cc","#277fb8","#549da3","#96cb8f","#8bc96d","#4dae47","#5c9e43","#b79973","#f38989","#ec5051","#e32427","#ef6a45","#f9b769","#f9a341","#f48521","#ee8e46","#d4a6a8","#af93c4","#8660a8","#815e99","#c6b598","#f6f28f","#d4a55b","#b05a28")
options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(vec, reduction = "umap", group.by = "subcluster", label = T,label.size = 5, # cols = celltype.color, 
        raster = F)





############## cell markers
marker = list(## Epidermal-non immune
              vec =  c("KRT5", "KRT14", "KRT1", "KRT10", "FLG", "KRT2"), # basal spinous granular
              melanocyte =  c("TYRP1","MITF", "MLANA","DCT","PMEL"),
              ## Dermal-non immune
              Neuron = c("NRXN1","SCN7A"),
              sgc = c("AQP5", "DCD", "SCGB1B2P"), # secretory (glandular) cells
              #smc = c("ACTA2"),
              Schwann =  c("DKK3","PLEKHA4",     "CRY1B","CDH19", "SOX10"),
              Fib =  c("PDGFRA", "COL1A1","COL3A1", "DCN", "SERPINH1","CXCL12"),
              SMC = c("ACTA2","MYH11","TPM2","TAGLN"),
              Pericyte =  c("PDGFRB", "vecNE4", "CPE", "RGS5"),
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

              myeloid =  c("LYZ","C1QB"), # "CD74",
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

DefaultAssay(vec) = "RNA"
Idents(vec) = vec$`RNA_snn_res.0.3`

options(repr.plot.width = 35, repr.plot.height = 10)
DotPlot(vec, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

i = 1
DefaultAssay(vec) = "RNA"
print(paste0("------------------- ", names(marker)[i], " -----------------"))

gene = intersect(marker[[i]], rownames(vec))
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(gene)/6))
FeaturePlot(vec, reduction = "umap", features = marker[[i]], cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)



################# VEC markers
marker = c("SEMA3G", "PLVAP", "SELE", "ACKR1", "FBLN2", "MKI67", "LYVE1", "KRT1", "PTPRC", "PDGFRA", "DCN")

DefaultAssay(vec) = "RNA"
Idents(vec) = vec$`RNA_snn_res.0.8`
options(repr.plot.width = 8, repr.plot.height = 6)
DotPlot(vec, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(vec) = "RNA"
options(repr.plot.width = 8, repr.plot.height = 6)
VlnPlot(vec, features = setdiff(unique(unlist(marker)), "TRAV24"), 
        group.by = "RNA_snn_res.0.8", stack = T) + labs(y = "") + NoLegend()

marker = c("SEMA3G", "PLVAP", "SELE", "ACKR1", "FBLN2", "MKI67", "LYVE1", "KRT1", "PTPRC", "PDGFRA", "DCN")
DefaultAssay(vec) = "RNA"
Idents(vec) = vec$subcluster
options(repr.plot.width = 8, repr.plot.height = 6)
DotPlot(vec, features = marker, cols = c("lightgray", "red")) + 
     theme(axis.text.x = element_text(angle = 90, vjust= 0.5, hjust = 1, size = 15),
           axis.text.y = element_text(size = 20)  ) + labs(x= "", y= "")

DefaultAssay(vec) = "RNA"
options(repr.plot.width = 8, repr.plot.height = 6)
VlnPlot(vec, features = setdiff(unique(unlist(marker)), "TRAV24"), 
        group.by = "subcluster", stack = T) + labs(y = "") + NoLegend()
options(repr.plot.width = 4.5*6, repr.plot.height = 4*ceiling(length(marker)/6))
FeaturePlot(vec, reduction = "umap", features = marker, cols = c("lightgrey", "red"), 
                ncol = 6, raster = F)







################### nFeature, nCount, percent.mt
# DefaultAssay(vec) <- "RNA"
# s.genes <- cc.genes$s.genes 
# g2m.genes <- cc.genes$g2m.genes 
# vec <- CellCycleScoring(vec, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE) 
# vec$CC.Difference <- vec$S.Score - vec$G2M.Score

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(vec, feature = c("nCount_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(vec, feature = c("nFeature_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(vec, feature = c("percent.mt_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 
VlnPlot(vec, feature = c("percent.ribo_RNA"), group.by = "orig.ident", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F) 

options(repr.plot.width = 10, repr.plot.height = 4*1)
VlnPlot(vec, feature = c("nCount_RNA"), group.by = "RNA_snn_res.0.5", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(vec, feature = c("nFeature_RNA"), group.by = "RNA_snn_res.0.5", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(vec, feature = c("percent.mt_RNA"), group.by = "RNA_snn_res.0.5", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)
VlnPlot(vec, feature = c("percent.ribo_RNA"), group.by = "RNA_snn_res.0.5", pt.size = 0, ncol = 1) & geom_boxplot(width = 0.2, outliers = F)

saveRDS(vec, file = "res07-vec_nCount.rds")





################### FindAllMarkers
DefaultAssay(vec) = "RNA"
Idents(vec) = vec$RNA_snn_res.0.5
marker = FindAllMarkers(vec)
marker$diff.pct = marker$pct.1 - marker$pct.2
head(marker, 2)
write.csv(marker, file = "./res02-vec.skin_harmony/res02-vec.skin_FindAllMarkers_res0.5.csv", row.names = F)


library(dplyr)
top50 <-marker %>%group_by(cluster) %>%arrange(desc(avg_log2FC)) %>%slice(1:50) %>%ungroup()
top50 <- top50 %>%group_by(cluster) %>%summarise(genes = paste(gene, collapse = ", ")) %>%
  mutate(cluster = paste0("C", cluster)) %>%
  select(cluster, genes) %>%
  mutate(formatted = paste(cluster, genes, sep = "\t")) %>%
  pull(formatted)
head(top50, 2)
write.table(top50, file = "./res02-vec.skin_harmony/res02-vec.skin_FindAllMarkers_res0.5_top50.txt", sep = "\t", quote = F, row.names = F, col.names =F)









################### cell annotation
levels(vec$subcluster)
Idents(vec) <- vec$subcluster
new.cluster.id=c("0" = "P1", "1" = "P2", "2" = "V", "3" = "C2",  
                 "4" = "C2", "5" = "C1", "6" = "P1",
                 "7" = "A", "8" = "Mix_1", "9" = "Mix_2",
                 "10" = "Mix_3", "11_0" = "Mix_4", "11_1" = "Cycling_VEC", "12" = "Unknown"
                 )   
names(new.cluster.id)=levels(vec)
new.cluster.id
vec <- RenameIdents(vec, new.cluster.id)
table(Idents(vec))
Idents(vec) <- factor(Idents(vec), levels = c("A", "C1", "C2", "P1", "P2", "V", "Cycling_VEC", 
                                              "Unknown", "Mix_1","Mix_2","Mix_3","Mix_4"))

vec$cellType = Idents(vec)
sum(table(vec$cellType)) == ncol(vec)

color = c("#F8766D", "#AB82FF", "#C77CFF","#7CAE00","#90EE90","#00BFC4", 
          '#8DD3C7', '#FFFFB3', '#BEBADA', '#FB8072', '#80B1D3', '#FDB462', '#B3DE69', '#FCCDE5', 
          "grey", "lightgrey","lightgrey", "lightgrey", "lightgrey", "lightgrey")
color = c('#FDB462',  "#C77CFF","#00BFC4", "#7CAE00",'#B3DE69','#80B1D3',
          "brown","lightgrey","lightgrey", "lightgrey", "lightgrey", "lightgrey")
color = c('#FDB462',  "#AB82FF", "#C77CFF","#90EE90","#7CAE00","#00BFC4", "brown", 
          "grey","lightgrey", "lightgrey", "lightgrey", "lightgrey")


p = DimPlot(vec, reduction = "umap",label = T,label.size = 4, 
            cols = color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res07-VEC_harmony/res07-VEC_harmony_cellAnno.pdf", width = 6, height = 5)
options(repr.plot.width = 6, repr.plot.height = 5)
p

# Figure S3E
p = DimPlot(vec, reduction = "umap", split.by = "tissue_grade", label = T,label.size = 4, ncol =3,
            cols = color, repel = F, raster = F) + theme_void() +
            theme(strip.text = element_text(size = 15))
ggsave(p, file = "res07-VEC_harmony/FigS3E-VEC_cellAnno_split.grade.pdf", 
       width = 5*3, height = 5*1)
options(repr.plot.width = 5*3, repr.plot.height = 5*1)
p

# Figure S3E
marker = c("SEMA3G", "PLVAP", "SELE", "ACKR1", "FBLN2", "MKI67", "LYVE1", "PTPRC", "KRT1")
Idents(vec) = factor(vec$cellType, levels = rev(levels(vec$cellType)))
p = VlnPlot(vec, features = marker, stack  = T, fill = "ident", cols = rev(color) ) + NoLegend() + labs(y = "")
ggsave(p, file = "res07-VEC_harmony/FigS3E-VEC_DotPlot_marker_VlnPlot.pdf", width = 8, height = 5)
options(repr.plot.width = 8, repr.plot.height = 5)
p



############# remove mix cells/doublets
vec.rm.mix = subset(vec, cellType %in% c("A", "C1", "C2", "P1", "P2", "V", "Cycling_VEC"))
vec.rm.mix$cellType = factor(vec.rm.mix$cellType, levels = c("A", "C1", "C2", "P1", "P2","V", "Cycling_VEC"))
sum(table(vec.rm.mix$cellType)) == ncol(vec.rm.mix)

# Figure 5A
color = c('#FDB462',  "#AB82FF", "#C77CFF","#90EE90","#7CAE00","#00BFC4", "brown", 
          "grey","lightgrey", "lightgrey", "lightgrey", "lightgrey")
p = DimPlot(vec.rm.mix, reduction = "umap",label = T,label.size = 4, 
            cols = color, repel = F, raster = F) + theme_void()
ggsave(p, file = "res07-VEC_harmony/Fig5A-VEC_harmony_cellAnno_rm.mix.pdf", width = 6, height = 5)
options(repr.plot.width = 6, repr.plot.height = 5)
p



library(plyr)
library(tidyr)
library(ggplot2)
library(ggalluvial)

# Figure S3E
vec.rm.mix$sample = factor(vec.rm.mix$sample, levels = unique(vec.rm.mix$sample))
vec.rm.mix.stat = as.data.frame(table(vec.rm.mix$cellType, vec.rm.mix$sample))
vec.rm.mix.stat.prop = ddply(vec.rm.mix.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(vec.rm.mix.stat.prop)[1:2] <- c("cluster", "group")
head(vec.rm.mix.stat.prop, 2)

p = ggplot(vec.rm.mix.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = color)+ 
            theme_bw()+
            labs(x="", y = "Percent in VEC (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res07-VEC_harmony/FigS3E-VEC_harmony_cellAnno_barplot_sample.pdf", 
       width = 7, height = 5)
options(repr.plot.width = 7, repr.plot.height = 5)
p

# Figure 5B
vec.rm.mix$tissue_grade = factor(vec.rm.mix$tissue_grade, levels = unique(vec.rm.mix$tissue_grade))
vec.rm.mix.stat = as.data.frame(table(vec.rm.mix$cellType, vec.rm.mix$tissue_grade))
vec.rm.mix.stat.prop = ddply(vec.rm.mix.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(vec.rm.mix.stat.prop)[1:2] <- c("cluster", "group")
head(vec.rm.mix.stat.prop, 2)

p = ggplot(vec.rm.mix.stat.prop, aes(x = group, y = Ratio*100, fill = cluster, stratum = cluster, alluvium = cluster))+
      geom_stratum(width = 0.5, color='white')+
      geom_alluvium(alpha = 0.5, width = 0.5, curve_type = "linear") +
      scale_fill_manual(values = color)+ 
            theme_bw()+
            labs(x="", y = "Percent in VEC (%)",  fill = "") + 
            theme(text = element_text(size = 20),
                  axis.text.x = element_text(angle=45, hjust=1, vjust=1),
                  axis.title.y = element_text(size = 20),
                  plot.title = element_text(hjust = 0.5, size = 20),
                  panel.grid = element_blank()
                  )
ggsave(p, file = "res07-VEC_harmony/Fig5B-VEC_harmony_cellAnno_barplot_grade.pdf", width = 4.3, height = 5)
options(repr.plot.width = 4.3, repr.plot.height = 5)
p


saveRDS(vec, file = "res07-VEC_harmony/res07-VEC_cellAnno.rds")
table(vec$orig.ident, vec$cellType)



################## iLISI and cLISI
library(lisi)

all_emb <- Embeddings(vec, reduction = "integrated.harmony")
all_meta <- vec@meta.data
skin_cells <- rownames(all_meta)[grepl("_skin$", all_meta$orig.ident, ignore.case = T)]

cat("Computing LISI for Skin...\n")
skin_emb <- all_emb[skin_cells, ]
skin_meta <- all_meta[skin_cells, c("orig.ident", "cellType")]

skin_lisi <- compute_lisi(
  X = skin_emb,
  meta_data = skin_meta,
  label_colnames = c("orig.ident", "cellType"),
  perplexity = 30

skin_df <- skin_meta
skin_df$iLISI_batch <- skin_lisi$orig.ident
skin_df$cLISI_type  <- skin_lisi$cellType
skin_df$Group <- "Skin"
skin_df = subset(skin_df, cellType %in% c("A", "C1", "C2", "P1", "P2", "V", "Cycling_VEC"))
color = c('#FDB462',  "#AB82FF", "#C77CFF","#90EE90","#7CAE00","#00BFC4", "brown", 
          "grey","lightgrey", "lightgrey", "lightgrey", "lightgrey")

# Boxplots of iLISI (batch heterogeneity) and cLISI (cell purity) for Skin cell subpopulations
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
ggsave(combined_plot, file = "res07-VEC_harmony/res07-LISI.pdf", width = 8, height = 4)
options(repr.plot.width = 4*2, repr.plot.height = 4*1)
print(combined_plot)



##################### Ro/e
library(Startrac)
library(pheatmap)
library(Seurat)

skin = subset(vec.rm.mix, tissue == "skin")
table(skin$tissue)
skin$tissue_grade = factor(skin$tissue_grade, levels = intersect(levels(vec.rm.mix$tissue_grade), unique(skin$tissue_grade)))
table(skin$tissue_grade)
skin$cellType = factor(skin$cellType, levels = intersect(levels(vec.rm.mix$cellType), unique(skin$cellType)))
table(skin$cellType)

data_use <- skin@meta.data
dim(data_use)
Roe <- calTissueDist(data_use, byPatient = F, 
                     colname.patient = "sample", 
                     colname.cluster = "cellType", 
                     colname.tissue = "tissue_grade", 
                     method = "chisq", 
                     min.rowSum = 20 
                    )
write.csv(Roe, file = "res07-VEC_harmony//Fig5C-Roe_vec.skin_grade.csv")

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
    filename = "res07-VEC_harmony//Fig5C-Roe_vec.skin_grade.pdf", width = 5, height = 5
)

Roe = Roe[-7,]

Roe[!is.finite(Roe)] <- NA
rng <- range(Roe, na.rm = TRUE)
n_total <- 100
frac_lo <- (1 - rng[1]) / (rng[2] - rng[1])
n_lo <- round(n_total * frac_lo)
n_hi <- n_total - n_lo
breaks <- c(
  seq(rng[1], 1, length.out = n_lo + 1),
  seq(1, rng[2], length.out = n_hi + 1)[-1]   # 去掉重复的 1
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
    cellheight = 25)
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
    filename = "res07-VEC_harmony//Fig5C-Roe_vec.skin_grade_rm.cyclling.pdf", width = 5, height = 5
)

table(vec.rm.mix$cellType, vec.rm.mix$grade)
Roe
