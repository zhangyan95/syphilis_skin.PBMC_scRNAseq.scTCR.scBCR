library(AUCell)
library(ggpubr)
library(Seurat)
library(RColorBrewer)
library(ComplexHeatmap)
library(viridis)


###### load scRNAseq data of fibro
sc = readRDS("res06-fibro_harmony_cellAnno.rds")
sc
options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(sc, label = T, group.by = "cellType")

sc = subset(sc, cellType  %in% c("FNDC1+_Fib","CRABP1+_Fib", "APOC1+_Fib",  "CLDN1+_Fib","CXCL3+_Fib", "Cycling_Fib", "High_MT"))
table(sc$cellType, sc$tissue)

######### load gene sets
show.pathway = c("Fibroblast proliferation", "Focal adhesion", "Adherens junction", "Tight junction", "TGF-beta signaling pathway", 
                 "Type I interferon signaling pathway", "Interferon-gamma-mediated signaling pathway", 
                 "Antigen processing and presentation of endogenous peptide antigen via MHC class I", 
                 "Antigen processing and presentation of peptide antigen via MHC class II", 
                 "NOD-like receptor signaling pathway", "HIF-1 signaling pathway", "Cytokine-cytokine receptor interaction", 
                 "Toll-like receptor signaling pathway", "IL-17 signaling pathway", "TNF signaling pathway", 
                 "JAK-STAT signaling pathway", "NF-kappa B signaling pathway", "ECM-receptor interaction", "PI3K-Akt signaling pathway", 
                 "Glycolysis / Gluconeogenesis", "Glutathione metabolism", "Oxidative phosphorylation")


kegg <- read.table("/mnt/dfc_data2/project/zhangyan/data/signatures/KEGG_pathway_gene/method2/human_kegg_pathway_gene.txt", sep = "\t", header = T)
kegg = kegg[, c("KEGGID", "DESCRPTION", "SYMBOL")]
colnames(kegg) = c("pathway_id", "pathway_name", "gene_name")
go <- read.table("/mnt/dfc_data2/project/zhangyan/data/signatures/GO_term_gene/human_GO_term_gene.txt", sep = "\t", header = T,quote = "")
go = go[, c("ID", "Name", "gene")]
colnames(go) = c("pathway_id", "pathway_name", "gene_name")
substr(go$pathway_name, 1, 1) <- toupper(substr(go$pathway_name, 1, 1))
bg = rbind(go, kegg)

overlap = intersect(show.pathway, bg$pathway_name)
length(show.pathway) == length(overlap)

setdiff(show.pathway, bg$pathway_name)

# data.frame to list
pathway.info = subset(bg, pathway_name %in% show.pathway)
genelist <- split(pathway.info, pathway.info$pathway_name)
genelist <- lapply(genelist, function(x){ unique(x$gene_name)})
print("genelist: ")
print(lengths(genelist))


##### AUCell score
expr_matrix <- GetAssayData(sc, assay = "RNA", layer = "data")
dim(expr_matrix)

options(repr.plot.width = 8, repr.plot.height = 6)
cell_ranking <- AUCell_buildRankings(expr_matrix, plotStats=TRUE) 
cells_AUC <- AUCell_calcAUC(genelist, cell_ranking, aucMaxRank=nrow(cell_ranking)*0.1)
cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist=TRUE, assign=TRUE)

aucs <- as.matrix(getAUC(cells_AUC))
print("table(colnames(sc) == colnames(aucs)): ")
print(table(colnames(sc) == colnames(aucs)))
sc@meta.data <- cbind(sc@meta.data, t(aucs))
saveRDS(sc, file = paste0("Fibro_subpopulation_AUCell_pathway.rds"))


####### peahtmap
pathway = list(
  "Cell adhesion & extracellular matrix" = c(
    "Focal adhesion",
    "Adherens junction",
    "Tight junction",
    "ECM-receptor interaction"
  ),

  "Fibroblast proliferation, signaling & metabolism" = c(
    "Fibroblast proliferation",
    "PI3K-Akt signaling pathway",
    "TGF-beta signaling pathway",
    "HIF-1 signaling pathway",
    "Glycolysis / Gluconeogenesis",
    "Oxidative phosphorylation",
    "Glutathione metabolism"
  ),

  "Immune & inflammatory response" = c(
    "NF-kappa B signaling pathway",
    "Toll-like receptor signaling pathway",
    "NOD-like receptor signaling pathway",
    "TNF signaling pathway",
    "JAK-STAT signaling pathway",
    "Cytokine-cytokine receptor interaction",
    "IL-17 signaling pathway",
    "Interferon-gamma-mediated signaling pathway"
  ),

  "Antigen presentation & interferon-related" = c(
    "Type I interferon signaling pathway",
    "Antigen processing and presentation of endogenous peptide antigen via MHC class I",
    "Antigen processing and presentation of peptide antigen via MHC class II"
  )
)

# mean - scale
all.mean = aggregate(sc@meta.data[, unlist(pathway)], by = list(sc$grade, sc$cellType), FUN = mean)
rownames(all.mean) = paste0(all.mean$Group.2, "-", all.mean$Group.1)
all.mean$Group.1 = NULL; all.mean$Group.2 = NULL
all.mean = t(all.mean)
write.table(all.mean, file = "Fig6C-Fibro_subpopulation_pathway_AUCell_mean.txt", sep = "\t", quote = F)
all.mean[1:5,1:5]


  
category.color = rev(c("#FA7D00", "#C6EFCE", "#FFEB9C", "#FFC7CE", "#FF0000"))
names(category.color) = names(pathway)
all.mean = all.mean[, grep("APOC1|CRABP1|FNDC1", colnames(all.mean))]
        all.mean.scale = t(apply(all.mean, 1, scales::rescale, to = c(-1,1)))
        setdiff(rownames(all.mean.scale), unlist(pathway))
        col.plot = sub("-HC|-PS|-SS$", "", colnames(all.mean.scale))
        col.plot = factor(col.plot, levels = intersect(levels(sc$cellType), col.plot))
        celltype.color =  c("#F5AB5E", "#5F97C6", "#F09496", "#9C9BE9", "#AFC778", "#EFD8B9", "lightgrey")[ 1:length(levels(sc$cellType))]
        names(celltype.color) = levels(sc$cellType)
        column_names <- intersect(levels(sc$cellType), sub("-HC|-PS|-SS$", "", colnames(all.mean.scale))) 
        celltype.color = celltype.color[column_names]
        top_anno = HeatmapAnnotation(celltype = col.plot,
                                     col = list(celltype = celltype.color),
                                     show_annotation_name = F,
                                     annotation_name_side = "left",
                                     annotation_height = unit(0.5, "cm")
                                 )
        row.anno.df = do.call(rbind, lapply(names(pathway), function(cat) {data.frame(pathway = pathway[[cat]],category = cat,stringsAsFactors = FALSE)}))
        df = merge(all.mean.scale, row.anno.df, by.x = "row.names", by.y = "pathway", all.x = T, sort = F) %>% tibble::column_to_rownames(var = "Row.names")
        category.color = rep(category.color[names(table(df$category))], table(df$category))
        category.color = category.color[df$category]
        col_cluster <- setNames(category.color, rownames(df))
        row_info = rowAnnotation(foo = anno_text(rownames(df), 
                              location = 0, 
                              just = "left",
                              gp = gpar(fill = col_cluster, col = "black"),
                              width = max_text_width(rownames(df))*1.2))
        
     pic.list = vector("list",  length(unique(df$category)))
     for(i in 1:length(unique(df$category))){
       sub.df = subset(df, category == unique(df$category)[i])
       sub.col_cluster = col_cluster[ rownames(sub.df)]
       sub.row_info = rowAnnotation(foo = anno_text(rownames(sub.df), 
                              location = 0, 
                              just = "left",
                              gp = gpar(fill = sub.col_cluster, col = "black"),
                              width = max_text_width(rownames(sub.df))*1.2))
       if(i == 1){
         pic.list[[i]] <- Heatmap(sub.df[, -ncol(sub.df)],
                     cluster_rows = T, cluster_columns = F,
                     show_row_names = T, show_column_names = T, 
                     # column_title = "KC",
                     top_annotation =  top_anno, 
                     column_title_gp = gpar(fontsize = 20),
                     heatmap_legend_param = list(title='AUCell'),  # , direction = "horizontal", title_position = "leftcenter-rot"
                     col = colorRampPalette(viridis(8))(101), 
                     border = 'black', #rect_gp = gpar(col = "black", lwd = 1), # top_annotation = top_anno, 
                     row_names_gp = gpar(fontsize = 12),
                     row_labels = stringr::str_wrap(rownames(sub.df), width=100),
                     column_names_gp = gpar(fontsize = 15),
                     column_names_rot = 90,
                     column_names_centered = F,
                     row_names_max_width = unit(8, "cm"),
                     width = ncol(sub.df)*unit(6, "mm"),
                     height = nrow(sub.df)*unit(6, "mm"),
                     #heatmap_width = unit(12, "cm"), 
                     #heatmap_height = unit(12, "cm")
                     right_annotation = sub.row_info  ) 
       } else {
         pic.list[[i]] <- Heatmap(sub.df[, -ncol(sub.df)],
                     cluster_rows = T, cluster_columns = F,
                     show_row_names = T, show_column_names = T, 
                     # column_title = "KC",
                     # top_annotation =  top_anno, 
                     column_title_gp = gpar(fontsize = 20),
                     heatmap_legend_param = list(title='AUCell'),  # , direction = "horizontal", title_position = "leftcenter-rot"
                     col = colorRampPalette(viridis(8))(101), 
                     border = 'black', #rect_gp = gpar(col = "black", lwd = 1), # top_annotation = top_anno, 
                     row_names_gp = gpar(fontsize = 12),
                     row_labels = stringr::str_wrap(rownames(sub.df), width=100),
                     column_names_gp = gpar(fontsize = 15),
                     column_names_rot = 90,
                     column_names_centered = F,
                     row_names_max_width = unit(8, "cm"),
                     width = ncol(sub.df)*unit(6, "mm"),
                     height = nrow(sub.df)*unit(6, "mm"),
                     #heatmap_width = unit(12, "cm"), 
                     #heatmap_height = unit(12, "cm")
                     right_annotation = sub.row_info  ) 
         }
       }
       
        length(pic.list)
        ht_combined <- pic.list[[1]] %v% pic.list[[2]] %v% pic.list[[3]] %v% pic.list[[4]] 
        
        calc_ht_size = function(ht, unit = "inch") { 
          pdf(NULL)
          ht = draw(ht)
          w = ComplexHeatmap:::width(ht)
          w = convertX(w, unit, valueOnly = TRUE)
          h = ComplexHeatmap:::height(ht)
          h = convertY(h, unit, valueOnly = TRUE)
          dev.off()
          c(w, h)
        }            
        size2 = calc_ht_size(ht_combined)
options(repr.plot.width = 20, repe.plot.height = 10)
ComplexHeatmap::draw(ht_combined, heatmap_legend_side = "left", annotation_legend_side = "left") 


pdf(file = paste0("Fig6C-Fibro_subpopulation_pathway_AUCell_mean_APOC1.CRABP1.FNDC1+Fib.pdf"), width = size2[1]+10, height = size2[2])
  ComplexHeatmap::draw(ht_combined, heatmap_legend_side = "left", annotation_legend_side = "left") 
dev.off()






