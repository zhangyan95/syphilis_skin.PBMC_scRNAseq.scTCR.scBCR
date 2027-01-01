library(Seurat)
library(ggplot2)
library(RColorBrewer)
library(dplyr)


############ load scRNAseq data of fibro
sc = readRDS("res06-fibro_harmony_cellAnno.rds")
sc

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(sc, label = T)

sc = subset(sc, cellType %in% c("FNDC1+_Fib", "CRABP1+_Fib", "APOC1+_Fib"))
table(sc$cellType)

level = unlist(lapply(levels(sc$cellType), function(x){ paste0(x, "; ", c("HC", "PS", "SS")) }))
Idents(sc) = factor(gsub(paste0("skin-"), "", paste0(sc$cellType, "; ", sc$grade)), levels = level )
table(Idents(sc))




######################### DotPlot
gene.list = c("MMP1", "MMP3", "MMP9", "MMP14", "ADAMTS2", "ADAMTS4", "MMP2", "MMP19",  "ADAMTS1","ADAMTS5")

p = DotPlot(sc, features = gene.list, scale = F) + labs(x = "", y = "")
data = p$data
data$celltype = gsub("; .*", "", data$id)
data$celltype = factor(data$celltype, levels = rev(levels(sc$cellType)))
data$grade = gsub(".*; ", "", data$id)
data$grade = factor(data$grade, levels = c("HC", "PS", "SS"))


scaled = NULL
for(gene in gene.list){
  tmp = subset(data, features.plot == gene)
  tmp = tmp[, c("celltype", "grade", "avg.exp")]
  exp = tidyr::pivot_wider(tmp, names_from = grade, values_from = avg.exp)
  exp = tibble::column_to_rownames(exp, var = "celltype")
  exp = t(apply(exp, 1, scales::rescale, to=c(-1, 1)))
  exp = tibble::rownames_to_column(as.data.frame(exp), var = "celltype")
  exp = tidyr::pivot_longer(exp, cols = !celltype, names_to = "grade", values_to = "avg.exp.row.scaled")
  exp$features.plot = gene
  scaled = rbind(scaled, exp)
}

df = merge(data, as.data.frame(scaled))
dim(df)
head(df, 2)


p = ggplot(df, aes(grade, celltype, size = pct.exp, fill = avg.exp.row.scaled)) + 
    geom_point(color = "#737373", shape=21) +
    scale_size_continuous(range = c(1, 7)) +
    scale_fill_distiller(palette = "PuOr", direction = -1) +
    theme_bw() +
    labs(x = "", y = "") +
    facet_wrap(~features.plot, ncol = 10) +
    theme(panel.grid = element_blank(),
          strip.text = element_text(size = 10),
          strip.background = element_blank())
ggsave(p, file = "Fig6D-Fibro_gene_expr_dotplot.pdf", width = 12, height = 2,limitsize = FALSE)

options(repr.plot.width = 12, repr.plot.height = 2)
p






