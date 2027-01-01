library(AUCell)
library(ggpubr)
library(Seurat)
library(RColorBrewer)
library(ComplexHeatmap)
library(viridis)

########### load scRNAseq data of VEC
sc = readRDS("res07-VEC_cellAnno.rds")
sc

options(repr.plot.width = 5, repr.plot.height= 5)
DimPlot(sc, label = T, split.by = "tissue", group.by = "cellType", raster=FALSE)

sc = subset(sc, cellType %in% c("A", "C1", "C2", "P1", "P2", "V", "Cycling_VEC"))
table(sc$cellType, sc$tissue)
table(sc$cellType, sc$tissue_grade)


########### load gene sets
show.pathway = c("Apoptosis", "Mitophagy - animal", "Focal adhesion", "Cardiac muscle contraction", "Tight junction", "Cell adhesion molecules", 
                 "Antigen processing and presentation", "PI3K-Akt signaling pathway", "HIF-1 signaling pathway", "Fc gamma R-mediated phagocytosis", 
                 "NOD-like receptor signaling pathway", "Cellular senescence", "Estrogen signaling pathway", "NF-kappa B signaling pathway", 
                 "TNF signaling pathway", "PD-L1 expression and PD-1 checkpoint pathway in cancer", "IL-17 signaling pathway", 
                 "Inflammatory bowel disease", "Toll-like receptor signaling pathway", "MAPK signaling pathway", "Pyruvate metabolic process", 
                 "Glycolytic process through glucose-6-phosphate", "Purine ribonucleoside monophosphate metabolic process")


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

############## AUCell score
expr_matrix <- GetAssayData(sc, assay = "RNA", layer = "data")
dim(expr_matrix)

options(repr.plot.width = 8, repr.plot.height = 6)
cell_ranking <- AUCell_buildRankings(expr_matrix, plotStats=TRUE) 
cells_AUC <- AUCell_calcAUC(genelist, cell_ranking, aucMaxRank=nrow(cell_ranking)*0.1)
cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist=TRUE, assign=TRUE)

aucs <- as.matrix(getAUC(cells_AUC))
write.csv(aucs, file = "Fig5D-VEC_subpopulation_AUCell_pathway.csv")

print("table(colnames(sc) == colnames(aucs)): ")
print(table(colnames(sc) == colnames(aucs)))
sc@meta.data <- cbind(sc@meta.data, t(aucs))
saveRDS(sc, file = paste0("Fig5D-VEC_subpopulation_AUCell_pathway.rds"))



  
#############  complexHeatmap
pathway = list(  
  "Cell adhesion & barrier function" = c(
    "Focal adhesion",
    "Tight junction",
    "Cell adhesion molecules"
  ),

  "Metabolism & energy" = c(
    "Purine ribonucleoside monophosphate metabolic process",
    "Pyruvate metabolic process",
    "Glycolytic process through glucose-6-phosphate",
    "HIF-1 signaling pathway",
    "Mitophagy - animal"

  "Cell proliferation, senescence & apoptosis" = c(
    "PI3K-Akt signaling pathway",
    "MAPK signaling pathway",
    "Cellular senescence",
    "Apoptosis",
    "Estrogen signaling pathway",
    "Cardiac muscle contraction" 
  ),

  "Immune & inflammatory response" = c(
    "NF-kappa B signaling pathway",
    "TNF signaling pathway",
    "IL-17 signaling pathway",
    "NOD-like receptor signaling pathway",
    "Toll-like receptor signaling pathway",
    "Inflammatory bowel disease",
    "PD-L1 expression and PD-1 checkpoint pathway in cancer",
    "Antigen processing and presentation",
    "Fc gamma R-mediated phagocytosis"
  )
)

# category.color = rev(c("#FA7D00", "#C6EFCE", "#FFEB9C", "#FFC7CE", "#FF0000"))
category.color = c("#F9DCDC", "#F7E8C6", "#D2F9D2", "#F7DCF6")
names(category.color) = names(pathway)

table(colnames(aucs) == colnames(sc))
all.mean = aggregate(t(aucs), by = list(sc$grade, sc$cellType), FUN = mean)
rownames(all.mean) = paste0(all.mean$Group.2, "_", all.mean$Group.1)
all.mean$Group.1 = NULL; all.mean$Group.2 = NULL
all.mean[1:5,1:5]


# remove column with cells < 10
all.mean.scale = t(apply(t(all.mean[c(1:16,18),]), 1, scales::rescale, to = c(-1,1)))
setdiff(rownames(all.mean.scale), unlist(pathway))
all.mean.scale[1:5,]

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

col.plot = sub("_HC|_PS|_SS$", "", colnames(all.mean.scale))
col.plot = factor(col.plot, levels = intersect(levels(sc$cellType), col.plot))
celltype.color = c('#FDB462',  "#AB82FF", "#C77CFF","#90EE90","#7CAE00","#00BFC4", "brown", 
                   "grey","lightgrey", "lightgrey", "lightgrey", "lightgrey")
names(celltype.color) = levels(sc$cellType)
column_names <- intersect(levels(sc$cellType), sub("_HC|_PS|_S$", "", colnames(all.mean.scale))) 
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
col_cluster <- setNames(category.color, rownames(df))#设置对应标签颜色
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
                     row_labels = stringr::str_wrap(rownames(sub.df), width=100), #行名太长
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
                     row_labels = stringr::str_wrap(rownames(sub.df), width=100), #行名太长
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
size2 = calc_ht_size(ht_combined)

options(repr.plot.width = size2[1]+10, repr.plot.height = size2[2])
ComplexHeatmap::draw(ht_combined, heatmap_legend_side = "left", annotation_legend_side = "left") 

pdf(file = paste0("Fig5D-VEC_subpopulation_pathway_AUCell_mean.pdf"), width = size2[1]+10, height = size2[2])
  ComplexHeatmap::draw(ht_combined, heatmap_legend_side = "left", annotation_legend_side = "left") 
dev.off()








