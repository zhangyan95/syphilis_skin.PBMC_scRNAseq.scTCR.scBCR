library(Seurat)
library(ggbeeswarm)
library(dplyr)
library(tidyr)
library(ggrastr)
library(patchwork)
library(ggplot2)

# NK/T
nk.t = readRDS("res03-NK.T_harmony_cellAnno.rds")
nk.t
head(nk.t, 2)

options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(nk.t, label  = T)

options(repr.plot.width = 6*2, repr.plot.height = 5)
DimPlot(nk.t, label  = T, split.by = "tissue")


# AddModuleScore
pw = c(
"T cell mediated cytotoxicity",
"cytokine production"
)

go = read.table("/mnt/dfc_data2/project/zhangyan/data/signatures/GO_term_gene/human_GO_term_gene.txt", sep = "\t", header = T, quote=  "")
head(go, 2)

genelist = subset(go, Name %in% pw)
genelist = split(genelist, genelist$Name)
genelist = lapply(genelist, function(x){ unique(x$gene) })
str(genelist)

score = AddModuleScore(nk.t, features = genelist, name = "score")
head(score, 2)

colnames(score@meta.data) [ grep("score", colnames(score@meta.data) )] = names(genelist)
head(score, 2)

table(nk.t$cellType)


# plot
theme_set(theme_classic(base_size = 12))
metadata <- score@meta.data
target_celltypes <- c("CD4_cyto_GZMB", "CD8_cyto_GZMB", "CD8_cyto_GZMK")
filtered_metadata <- metadata %>% 
  filter(cellType %in% target_celltypes)

skin_data <- filtered_metadata %>% filter(tissue == "skin")
pbmc_data <- filtered_metadata %>% filter(tissue == "PBMC")

create_beeswarm_plot <- function(data, tissue_type, cell_type, score_type, title_suffix) {
  plot_data <- data %>% 
    filter(cellType == cell_type) %>%
    filter(!is.na(grade) & grade %in% c("HC", "PS", "SS"))
  
  if (nrow(plot_data) == 0) {
    return(NULL)
  }

  y_lab <- score_type
  
  my_comparisons3 <- list(c("HC", "PS"), c("HC", "SS"), c("PS","SS"))
  p <- ggplot(plot_data, aes(x = grade, y = .data[[score_type]])) +
    geom_violin(fill = NA) + 
    rasterise(
        geom_quasirandom(size = 1.5, alpha = 0.7, width = 0.3, aes(color = grade)),
        dpi = 300) +
    geom_boxplot(width = 0.3, alpha = 0.3, outlier.shape = NA) +
    scale_color_manual(values = c("#7FC97F", "#BEAED4", "#FDC086")) +
    labs(title = paste0(cell_type, " (", tissue_type, ")"),
         x = "", y = y_lab) +
    theme_classic() + NoLegend() + 
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      legend.position = "none"
    ) + scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
    ggpubr::stat_compare_means(method="wilcox.test",hide.ns = F,                     
                         comparisons = c(my_comparisons3),                     
                         label="p.signif",                     
                         bracket.size=0.8,                     
                         tip.length=0,                     
                         size=6) 
  
  return(p)
}

plots_list <- list()

# Skin - Cytokine production
plots_list[["skin_GZMB_CD4_cytokine"]] <- create_beeswarm_plot(
  skin_data, "skin", "CD4_cyto_GZMB", "cytokine production", "Cytokine Production"
)
plots_list[["skin_GZMB_CD8_cytokine"]] <- create_beeswarm_plot(
  skin_data, "skin", "CD8_cyto_GZMB", "cytokine production", "Cytokine Production"
)
plots_list[["skin_GZMK_CD8_cytokine"]] <- create_beeswarm_plot(
  skin_data, "skin", "CD8_cyto_GZMK", "cytokine production", "Cytokine Production"
)

# PBMC - Cytokine production
plots_list[["pbmc_GZMB_CD4_cytokine"]] <- create_beeswarm_plot(
  pbmc_data, "PBMC", "CD4_cyto_GZMB", "cytokine production", "Cytokine Production"
)
plots_list[["pbmc_GZMB_CD8_cytokine"]] <- create_beeswarm_plot(
  pbmc_data, "PBMC", "CD8_cyto_GZMB", "cytokine production", "Cytokine Production"
)
plots_list[["pbmc_GZMK_CD8_cytokine"]] <- create_beeswarm_plot(
  pbmc_data, "PBMC", "CD8_cyto_GZMK", "cytokine production", "Cytokine Production"
)

# Skin - T cell mediated cytotoxicity
plots_list[["skin_GZMB_CD4_cytotoxicity"]] <- create_beeswarm_plot(
  skin_data, "Skin", "CD4_cyto_GZMB", "T cell mediated cytotoxicity", "T cell mediated cytotoxicity"
)
plots_list[["skin_GZMB_CD8_cytotoxicity"]] <- create_beeswarm_plot(
  skin_data, "Skin", "CD8_cyto_GZMB", "T cell mediated cytotoxicity", "T cell mediated cytotoxicity"
)
plots_list[["skin_GZMK_CD8_cytotoxicity"]] <- create_beeswarm_plot(
  skin_data, "Skin", "CD8_cyto_GZMK", "T cell mediated cytotoxicity", "T cell mediated cytotoxicity"
)

# PBMC - T cell mediated cytotoxicity
plots_list[["pbmc_GZMB_CD4_cytotoxicity"]] <- create_beeswarm_plot(
  pbmc_data, "PBMC", "CD4_cyto_GZMB", "T cell mediated cytotoxicity", "T cell mediated cytotoxicity"
)
plots_list[["pbmc_GZMB_CD8_cytotoxicity"]] <- create_beeswarm_plot(
  pbmc_data, "PBMC", "CD8_cyto_GZMB", "T cell mediated cytotoxicity", "T cell mediated cytotoxicity"
)
plots_list[["pbmc_GZMK_CD8_cytotoxicity"]] <- create_beeswarm_plot(
  pbmc_data, "PBMC", "CD8_cyto_GZMK", "T cell mediated cytotoxicity", "T cell mediated cytotoxicity"
)


# Figure S5
plots_list <- plots_list[!sapply(plots_list, is.null)]
p = wrap_plots(plots_list,  ncol = 6)
ggsave(p, file = "FigS5-skin.pbmc_Tcyto_cytokine.production_cytotoxicity_AddModuleScore.pdf", width = 3*6, height = 4*2)

options(repr.plot.width = 3*6, repr.plot.height = 4*2)
p



