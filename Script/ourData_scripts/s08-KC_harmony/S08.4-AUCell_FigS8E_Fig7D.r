library(AUCell)
library(ggpubr)
library(Seurat)
library(RColorBrewer)
library(ComplexHeatmap)
library(viridis)

############## 1. load scRNAseq data of KC
sc <- readRDS("res05-KC_harmony_cellAnno.rds")
sc <- subset(sc, cellType != "Mix_1")
sc

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(sc, label = T, group.by = "cellType")

############# 2. load genesets (GO)
show.pathway = c("Mismatch repair", "DNA replication", "Metaphase/anaphase transition of cell cycle", "Metaphase/anaphase transition of mitotic cell cycle",
                 "Focal adhesion", "Cell-cell adhesion mediated by integrin", "Tight junction", "Adherens junction", "Keratinocyte differentiation", 
                 "Epidermis development", "Cell-cell junction organization", "Gap junction assembly", "Cell-cell junction assembly", 
                 "NF-kappa B signaling pathway", "Response to interleukin-2", "Positive regulation of interferon-gamma production", 
                 "Interferon-gamma production", "Chemokine signaling pathway", "Antigen processing and presentation", 
                 "NOD-like receptor signaling pathway", "Interferon-gamma-mediated signaling pathway", "Carbon metabolism", "Glycolysis / Gluconeogenesis")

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


############ 3. AUCell score
expr_matrix <- GetAssayData(sc, assay = "RNA", layer = "data")
dim(expr_matrix)

options(repr.plot.width = 8, repr.plot.height = 6)
cell_ranking <- AUCell_buildRankings(expr_matrix, plotStats=TRUE) 

cells_AUC <- AUCell_calcAUC(genelist, cell_ranking, aucMaxRank=nrow(cell_ranking)*0.1)

cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist=TRUE, assign=TRUE)

aucs <- as.matrix(getAUC(cells_AUC))
write.csv(aucs, file = "AUCell/Fig7D-KC_AUCell_FunctionScore_aucs.csv")

table(colnames(sc) == colnames(aucs))
sc@meta.data <- cbind(sc@meta.data, t(aucs))
head(sc, 2)
saveRDS(sc, file = paste0("AUCell/Fig7D-KC_AUCell_FunctionScore.rds"))
write.table(sc@meta.data, file = paste0("AUCell/Fig7D-KC_AUCell_FunctionScore.txt"), sep = "\t", quote = F)



####### 4. vis
pathway = list(
  "Skin barrier & cell-cell junction" = c(
    "Keratinocyte differentiation",
    "Epidermis development",
    "Gap junction assembly",
    "Cell-cell junction organization",
    "Cell-cell junction assembly",
    "Tight junction",
    "Adherens junction",
    "Cell-cell adhesion mediated by integrin",
    "Focal adhesion"
  ),
  
  "Proliferation / differentiation disorder & DNA repair" = c(
    "DNA replication",
    "Mismatch repair",
    "Metaphase/anaphase transition of cell cycle",
    "Metaphase/anaphase transition of mitotic cell cycle"
  ),
  
  "Immune & inflammatory response" = c(
    "Positive regulation of interferon-gamma production",
    "Interferon-gamma production",
    "Response to interleukin-2",
    "Interferon-gamma-mediated signaling pathway",
    "Chemokine signaling pathway",
    "NF-kappa B signaling pathway",
    "Antigen processing and presentation",
    "NOD-like receptor signaling pathway"
  ),
  
  "Metabolic reprogramming" = c(
    "Carbon metabolism",
    "Glycolysis / Gluconeogenesis"
  )
) 
category.color = c("#FA7D00", "#C6EFCE", "#FFEB9C", "#FFC7CE", "#FF0000")
names(category.color) = names(pathway)

table(colnames(aucs) == colnames(sc))
all.mean = aggregate(t(aucs), by = list(sc$grade, sc$cellType), FUN = mean)
rownames(all.mean) = paste0(all.mean$Group.2, "_", all.mean$Group.1)
all.mean$Group.1 = NULL; all.mean$Group.2 = NULL
all.mean[1:5,1:5]


# remove column with cells < 10 
all.mean.scale = t(apply(t(all.mean[ -c(7,9,11,12,13), ]), 1, scales::rescale, to = c(-1,1)))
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

        # column anno
        col.plot = sub("_HC|_PS|_SS$", "", colnames(all.mean.scale))
        col.plot = factor(col.plot, levels = intersect(levels(sc$cellType), col.plot))
        celltype.color = c("#8acc72","#aadbf4", "#caa2f4","#6a3d9a","#4dc2a3", "#1f78b4","#60ae43", "lightgrey")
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
                     #top_annotation =  top_anno, 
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


pdf(file = paste0("AUCell/Fig7D-KC_subpopulation_pathway_AUCell_mean.pdf"), width = size2[1]+10, height = size2[2])
  ComplexHeatmap::draw(ht_combined, heatmap_legend_side = "left", annotation_legend_side = "left") 
dev.off()



################ 6. pathway in GSE292160
# Figure 5C in Characterizing the immune infiltrate in secondary syphilis: implications for transmission and pathology

pwID = list(
  `basal down` = c("GO:0072175", "GO:0002064", "GO:0098773", "GO:0008544", "GO:0043588", 
                   "GO:0045109", "GO:0060429", "GO:0030855", "GO:0045597"),
  `cycling down` = c("GO:0002934", "GO:0030216", "GO:0008544", "GO:0009913", "GO:0043588", "GO:0045109", "GO:0030855", "GO:0045597"),
  `differentiated down` = c("GO:0030216", "GO:0008544", "GO:0009913", "GO:0043588", "GO:0045109", "GO:0045597"),
  `follicle down` = c("GO:0030216", "GO:0008544", "GO:0009913", "GO:0043588", "GO:0045109", "GO:0030855"),
  `keratinized down` = c("GO:0002934", "GO:0061436", "GO:0030216", "GO:0098773", "GO:0008544", "GO:0009913", "GO:0043588", "GO:0045109"),
  `keratinized up` = c("GO:0061436", "GO:0030216", "GO:0098773", "GO:0008544", "GO:0009913", 
                       "GO:0010631", "GO:0043588", "GO:0045109", "GO:0060429", "GO:0030855")
)
lengths(pwID)

show.pathway = unique(unlist(pwID))
length(show.pathway)

go <- read.table("/mnt/dfc_data2/project/zhangyan/data/signatures/GO_term_gene/human_GO_term_gene.txt", sep = "\t", header = T,quote = "")
head(go, 2)
overlap = unique(intersect(show.pathway, go$ID))
length(show.pathway) == length(overlap)

setdiff(show.pathway,  go$ID)

# data.frame to list
pathway.info = subset(go, ID %in% show.pathway)
length(unique(pathway.info$ID))

genelist <- split(pathway.info, pathway.info$Name)
genelist <- lapply(genelist, function(x){ unique(x$gene)})
print("genelist: ")
print(lengths(genelist))


# AUcell score
table(sc$cellType, sc$tissue_grade)
expr_matrix <- GetAssayData(sc, assay = "RNA", layer = "data")
dim(expr_matrix)

options(repr.plot.width = 8, repr.plot.height = 6)
cell_ranking <- AUCell_buildRankings(expr_matrix, plotStats=TRUE) 
cells_AUC <- AUCell_calcAUC(genelist, cell_ranking, aucMaxRank=nrow(cell_ranking)*0.1)
cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist=TRUE, assign=TRUE)
aucs <- as.matrix(getAUC(cells_AUC))
write.csv(aucs, file = "AUCell/FigS8E—KC_AUCell_GSE292160.Fig5C.FunctionScore_aucs.csv")

table(colnames(sc) == colnames(aucs))
sc@meta.data <- cbind(sc@meta.data, t(aucs))
head(sc, 2)
saveRDS(sc, file = paste0("AUCell/FigS8E—KC_AUCell_GSE292160.Fig5C.FunctionScore.rds"))
write.table(sc@meta.data, file = paste0("AUCell/FigS8E—KC_AUCell_GSE292160.Fig5C.FunctionScore.txt"), sep = "\t", quote = F)

pathway <- list(
  C1 = c("epithelial cell development", "epithelium development", "epithelial tube formation", 
         "epidermis development", "skin development", "skin epidermis development"),
  C2 = c("keratinocyte differentiation", "epidermal cell differentiation", 
         "epithelial cell differentiation", "positive regulation of cell differentiation"),
  C3 = c("establishment of skin barrier", "desmosome organization", 
         "intermediate filament organization","epithelial cell migration")
)
lengths(pathway)

category.color = c("#FA7D00", "#C6EFCE", "#FFEB9C", "#FFC7CE", "#FF0000")
names(category.color) = names(pathway)

table(colnames(aucs) == colnames(sc))
all.mean = aggregate(t(aucs), by = list(sc$grade, sc$cellType), FUN = mean)
rownames(all.mean) = paste0(all.mean$Group.2, "_", all.mean$Group.1)
all.mean$Group.1 = NULL; all.mean$Group.2 = NULL
all.mean[1:5,]

# remove column with cells < 10
all.mean.scale = t(apply(t(all.mean[ -c(7, 9 , 11,12,13), ]), 1, scales::rescale, to = c(-1,1)))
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
        celltype.color = c("#8acc72","#aadbf4", "#caa2f4","#6a3d9a","#4dc2a3", "#1f78b4", "#60ae43", "lightgrey") #,
        names(celltype.color) = levels(sc$cellType)
        column_names <- intersect(levels(sc$cellType), sub("_HC|_PS|_SS$", "", colnames(all.mean.scale))) 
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
                     col = colorRampPalette(c("navy", "white", "firebrick3"))(100),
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
                     col = colorRampPalette(c("navy", "white", "firebrick3"))(100),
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
        ht_combined <- pic.list[[1]] %v% pic.list[[2]] %v% pic.list[[3]]            
        size2 = calc_ht_size(ht_combined)

options(repr.plot.width = size2[1]+10, repr.plot.height = size2[2])
ComplexHeatmap::draw(ht_combined, heatmap_legend_side = "left", annotation_legend_side = "left") 


pdf(file = paste0("AUCell/FigS8E-KC_AUCell_GSE292160.Fig5C.FunctionScore.pdf"), width = size2[1]+10, height = size2[2])
  ComplexHeatmap::draw(ht_combined, heatmap_legend_side = "left", annotation_legend_side = "left") 
dev.off()

table(sc$grade, sc$cellType)


