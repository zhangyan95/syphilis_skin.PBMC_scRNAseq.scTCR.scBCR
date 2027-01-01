library(SoupX)
library(Seurat)
library(ggplot2)
library(DoubletFinder)
library(scales)

############## load RNA assay and soupXcounts assay

sample <- list.dirs("../03-cellranger/",full.names = FALSE, recursive = FALSE)
sample = sample[grep("SRR", sample)]
sample

load_soupXcounts_original.RNA <- function(sample){
  
  soupXcounts =  data.table::fread(paste0("../04-soupX/soupx_res/", sample, "_soupx.txt"), sep = "\t", quote = "")
  colnames(soupXcounts) = gsub("\\.", "-", colnames(soupXcounts))
  rownames(soupXcounts) = NULL
  soupXcounts = tibble::column_to_rownames(soupXcounts, var = "V1")
  soupXcounts = as.sparse(soupXcounts)  
    
  dir = paste0("../03-cellranger/", sample, "/outs/per_sample_outs/", sample)
  FilterMatrix = paste0(dir, "/sample_filtered_feature_bc_matrix")
  count <- Read10X(FilterMatrix,gene.column = 2)     

  print(all.equal(rownames(count), rownames(soupXcounts)))
  print(all.equal(colnames(count), colnames(soupXcounts)))
    
  if (!setequal(rownames(count), rownames(soupXcounts))) {
    stop("Gene names do not match: ", sample)
  }
  if (!setequal(colnames(count), colnames(soupXcounts))) {
    stop("Cell barcodes do not match: ", sample)
  }
  soupXcounts <- soupXcounts[rownames(count), colnames(count), drop = FALSE]  
  
  obj <- CreateSeuratObject(soupXcounts, project = sample) 
  obj[["percent.mt_RNA"]] <- PercentageFeatureSet(obj, pattern = "^MT-", assay = "RNA")
  obj[["percent.ribo_RNA"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]", assay = "RNA")  
  HB.genes <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ")
  HB.genes <- rownames(obj)[match(HB.genes, rownames(obj))]
  HB.genes <- HB.genes[!is.na(HB.genes)] 
  obj[["percent.HB_RNA"]] <- PercentageFeatureSet(obj, features=HB.genes, assay = "RNA") 
   
  obj[["original.RNA"]] = CreateAssay5Object(counts = count)
  obj[["percent.mt_original.RNA"]] <- PercentageFeatureSet(obj, pattern = "^MT-", assay = "original.RNA")
  obj[["percent.ribo_original.RNA"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]", assay = "original.RNA")
  obj[["percent.HB_original.RNA"]] <- PercentageFeatureSet(obj, features = HB.genes, assay = "original.RNA")
  
  return(obj)
}

sample.list = vector("list", length(sample))
for(i in 1:length(sample)){
    
  ps = sample[i]
    
  print(paste0("------------------- ", ps, " ---------------------"))
  obj <- load_soupXcounts_original.RNA(ps)

  sample.list[[i]] = obj
  names(sample.list)[i] = ps 
}

pic_nCount.nFeature_RNA = vector("list", length = length(sample.list))
pic_nCount.nFeature_soupXcounts = vector("list", length = length(sample.list))
for(i in 1:length(sample.list)){
    obj = sample.list[[i]]
    pic_nCount.nFeature_RNA[[i]] = FeatureScatter(obj, feature1 = "nCount_original.RNA", feature2 = "nFeature_original.RNA", 
                                      cols = hue_pal()(length(sample.list))[i]) + 
               NoLegend() + 
               labs(subtitle = names(sample.list)[i]) + 
               theme(plot.subtitle=element_text(hjust = 0.5))
    pic_nCount.nFeature_soupXcounts[[i]] = FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", 
                                      cols = hue_pal()(length(sample.list))[i]) + 
               NoLegend() + 
               labs(subtitle = names(sample.list)[i]) + 
               theme(plot.subtitle=element_text(hjust = 0.5))
}

library(patchwork)
p <- wrap_plots(pic_nCount.nFeature_RNA, byrow = T, ncol = 3)     
ggsave(p, file = "RNA_nCount_precent.mt_scater.pdf", width = 4*3, height = 4*3)

options(repr.plot.width = 4*3, repr.plot.height = 4*3)
p

library(patchwork)
p <- wrap_plots(pic_nCount.nFeature_soupXcounts, byrow = T, ncol = 3)     
ggsave(p, file = "soupXcounts_nCount_nFeature_scater.pdf", height = 4*3, width = 4*3)

options(repr.plot.width = 4*3, repr.plot.height = 4*3)
p

merge = merge(sample.list[[1]], y = sample.list[-1], add.cell.ids = names(sample.list))
merge

table(merge$orig.ident)

p <- VlnPlot(merge, features = c("nFeature_original.RNA", "nCount_original.RNA", "percent.mt_original.RNA", "percent.HB_original.RNA", "percent.ribo_original.RNA"), 
             ncol = 1, group.by = "orig.ident", pt.size = 0) & labs(x="")
ggsave(p, file = "original.RNA_nFeature_nCount_precent.mt.pdf", width = 10, height = 20)

options(repr.plot.width = 10, repr.plot.height = 20)
p

p1 <- VlnPlot(merge, features = c("nFeature_original.RNA"), ncol = 1, group.by = "orig.ident", pt.size = 0) & labs(x="") &
      geom_hline(yintercept = c( 7000), linetype = 'dotted', color = "red") 
p2 <- VlnPlot(merge, features = c("nCount_original.RNA"), ncol = 1, group.by = "orig.ident", pt.size = 0) & labs(x="")
p3 <- VlnPlot(merge, features = c("percent.mt_original.RNA"), ncol = 1, group.by = "orig.ident", pt.size = 0) & labs(x="") & 
      ylim(c(0,25)) & geom_hline(yintercept = c(15,20), linetype = 'dotted', color = "red") 
p = p1/p2/p3
ggsave(p, file = "originalRNA_nFeature_nCount_precent.mt_no_point_v2.pdf", width = 10, height = 4*3)

options(repr.plot.width = 10, repr.plot.height = 12)
p

p <- VlnPlot(merge, features = c("nFeature_RNA", "nCount_RNA", "percent.mt_RNA", 
                                 "percent.HB_RNA", "percent.ribo_RNA"), 
             ncol = 1, group.by = "orig.ident", pt.size = 0) & labs(x="")
ggsave(p, file = "soupXcounts_nFeature_nCount_precent.mt.pdf", width = 10, height = 20)

options(repr.plot.width = 10, repr.plot.height = 20)
p

p1 <- VlnPlot(merge, features = c("nFeature_RNA"), ncol = 1, group.by = "orig.ident", pt.size = 0) & labs(x="") &
      geom_hline(yintercept = c(7000), linetype = 'dotted', color = "red") 
p2 <- VlnPlot(merge, features = c("nCount_RNA"), ncol = 1, group.by = "orig.ident", pt.size = 0) & labs(x="")
p3 <- VlnPlot(merge, features = c("percent.mt_RNA"), ncol = 1, group.by = "orig.ident", pt.size = 0) & labs(x="") & 
      ylim(c(0,25)) & geom_hline(yintercept = c(15,20), linetype = 'dotted', color = "red") 
p = p1/p2/p3
ggsave(p, file = "soupXcounts_nFeature_nCount_precent.mt_no_point_v2.pdf", width = 10, height = 4*3)

options(repr.plot.width = 10, repr.plot.height = 12)
p

###################### removre low quality cells and detect doublets¶

nFeature.min = 200
mito = 10

filt <- subset(merge, subset = nFeature_original.RNA > nFeature.min & percent.mt_original.RNA < mito)
table(filt$orig.ident)

filt <- subset(merge, subset = nFeature_RNA > nFeature.min & percent.mt_RNA < mito)
table(filt$orig.ident)

run_standard_normalize_and_scale <- function(filt, dim.use = 30, res.use = 0.5){
    filt <- NormalizeData(filt, normalization.method = "LogNormalize", scale.factor = 10000, verbose = F)
    filt <- FindVariableFeatures(filt, selection.method = "vst", nfeatures = 3000, verbose = F)
    filt <- ScaleData(filt, verbose = F)
    filt <- RunPCA(filt, npcs = 40, verbose = F)
    filt <- FindNeighbors(filt, dims = 1:dim.use, verbose = F)
    filt <- FindClusters(filt, resolution = res.use, verbose = F)
    filt <- RunUMAP(filt, dims = 1:dim.use, verbose = F)
    return(filt)
}

run_DoubletFinder <- function(filt, sampleName, dim.use = 30){
    
    set.seed(1)
    # pK Identification (no ground-truth)
    sweep.res.list <- paramSweep(filt, PCs = 1:dim.use, sct = F)
    sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
    bcmvn <- find.pK(sweep.stats)
    # Determine the maxi 
    mpK <-as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)]))
    # Make the density plot
    pdf(file = paste0(sampleName, "_DoubletFinder_find.pK_v2.pdf"), width = 6, height = 5)
    tryCatch({                             # 新增：保护设备
        par(mar=c(5,4,4,8)+1, cex.main=1.2, font.main=2)
        plot(as.numeric(as.character(bcmvn$pK)), bcmvn$BCmetric,
             pch=16, type="b", col="blue", lty=1)
        abline(v=mpK, lwd=2, col='red', lty=2)
        title("The BCmvn distributions")
        text(mpK, max(bcmvn$BCmetric), as.character(mpK), pos=4, col="red")
    }, finally = dev.off())
  
    # Homotypic Doublet Proportion Estimate
    homotypic.prop <- modelHomotypic(filt$seurat_clusters) 
    
    DoubletRate = (ncol(filt)/10000)*0.076 ## Assuming 7.6% doublet formation rate for cellraneger v3
    nExp_poi <- round(DoubletRate*ncol(filt)) 
    nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop)) 
    print(paste0("DoubletRate:", DoubletRate))
    print(paste0("nExp_poi: ", nExp_poi))
    print(paste0("nExp_poi.adj: ", nExp_poi.adj))
    
    # Run DoubletFinder with varying classification stringencies
    filt <- doubletFinder(filt, PCs = 1:dim.use, pN = 0.25, pK = mpK, nExp = nExp_poi.adj, reuse.pANN =  NULL, sct = F)
    pann_col <- grep("^pANN_", colnames(filt@meta.data), value = TRUE)
    df_col   <- grep("^DF\\.classifications_", colnames(filt@meta.data), value = TRUE)
    if(length(pann_col)) colnames(filt@meta.data)[match(pann_col, colnames(filt@meta.data))] <- "pANN"
    if(length(df_col))   colnames(filt@meta.data)[match(df_col,   colnames(filt@meta.data))] <- "DF.classifications"
    
    write.table(filt@meta.data, paste0(sampleName,"_DoubletFinder_res.txt"), col.names = T, row.names = T, sep = "\t", quote = F)
    saveRDS(filt, file = paste0(sampleName, "_DoubletFinder_res.rds"))
    
    return(filt)
}

options(repr.plot.width = 6, repr.plot.height = 4)

DF.list = vector("list", length(sample.list))
pic_DF = vector("list", length(sample.list))

for(i in 1:length(sample.list)){
    print(paste0("--------------------- ", names(sample.list)[i], " -----------------------------"))
    obj = sample.list[[i]]
    filt <- subset(obj, subset = nFeature_RNA > nFeature.min  & percent.mt_RNA < mito)
    filt <- run_standard_normalize_and_scale(filt)
    filt <- run_DoubletFinder(filt, sampleName = names(sample.list)[i]) 
    print(table(filt$DF.classifications))
    
    pic_DF[[i]] = DimPlot(filt, group.by = "DF.classifications") + labs(title =  names(sample.list)[i]) + theme(plot.title=element_text(hjust = 0.5))
    
    DF.list[[i]] <- subset(filt, DF.classifications == "Singlet")
    names(DF.list)[i] = names(sample.list)[i]
}

p <- wrap_plots(pic_DF, byrow = T, ncol = 3)     
ggsave(p, file = "DF_UMAP.pdf", height = 5*3, width = 4*3)

options(repr.plot.width = 5*3, repr.plot.height = 4*3)
p

DF.list 
saveRDS(DF.list, file = "DF_list.rds")

merge = merge(DF.list[[1]], y = DF.list[-1], add.cell.ids = names(DF.list))
merge

table(merge$orig.ident, merge$DF.classifications)

p1 <- VlnPlot(merge, features = c("nFeature_RNA"), ncol = 1, group.by = "orig.ident", pt.size = 0) & labs(x="") 
p2 <- VlnPlot(merge, features = c("nCount_RNA"), ncol = 1, group.by = "orig.ident", pt.size = 0) & labs(x="")
p3 <- VlnPlot(merge, features = c("percent.mt_RNA"), ncol = 1, group.by = "orig.ident", pt.size = 0) & labs(x="")
p = p1/p2/p3
ggsave(p, file = "DF_nFeature_nCount_precent.mt.pdf", width = 10, height = 12)

options(repr.plot.width = 10, repr.plot.height = 12)
p

sessionInfo()


