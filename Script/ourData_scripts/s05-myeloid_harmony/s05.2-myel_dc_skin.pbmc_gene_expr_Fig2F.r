
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)

# Minimum number of cells for each cellType|grade combination; no plot if below this value
min.cells <- 10

skin = readRDS("./skin/res02-myeloid.skin_harmony/res02-myel.skin_cellAnno.rds")
skin
head(skin, 2)

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(skin, group.by = "cellType", label = T)

pbmc = readRDS("./pbmc//res02-myeloid.pbmc_harmony/res02-myeloid.pbmc_harmony_cellAnno.rds")
pbmc
head(pbmc, 2)

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(pbmc, group.by = "cellType", label = T)

##################### gene expr
genes <- c("TNF", "IFNG", "IL6", "IL1B", "CD86", "CD80", "CD68", "CD40","FCGR1A",
           "TLR9", "TLR8", "TLR7", "TLR2", "TLR1")

skin.cellType = c("pDC", "cDC1", "cDC2", "migDC", "LC")
pbmc.cellType = c("pDC", "cDC")

########## skin
sub = subset(skin, cellType %in% skin.cellType)
sub$grade = gsub("skin-", "", sub$grade)

sub$grp = paste0(sub$cellType, "|", sub$grade)
tab = table(sub$grp)
print(tab)
keep.grp = names(tab)[tab >= min.cells]
cat("remain: \n"); print(keep.grp)
sub = subset(sub, subset = grp %in% keep.grp)
cat("remain celltype_group: \n")
print(split(sub("^.*\\|", "", unique(sub$grp)), sub("\\|.*$", "", unique(sub$grp))))

Idents(sub) = sub$grp
p = DotPlot(sub, features = genes)
skin.data = p$data
skin.data$avg.exp.scaled = NULL

avg.exp <- tidyr::pivot_wider(data = skin.data, names_from = id, values_from = avg.exp,
                              id_cols = features.plot) %>%
           as.data.frame %>% tibble::column_to_rownames(var = "features.plot")
scaled = apply(avg.exp, 1, scales::rescale, to = c(-2, 2)) %>% t() %>% as.data.frame()
avg.exp.scaled <- scaled %>% tibble::rownames_to_column(var = "features.plot") %>%
                  tidyr::pivot_longer(cols = !"features.plot", names_to = "id",
                                      values_to = "scaled.avg.exp") %>% as.data.frame

skin.plot.df = merge(skin.data, avg.exp.scaled, sort = FALSE)
dim(skin.plot.df)
nrow(skin.plot.df) == nrow(skin.data)
nrow(skin.plot.df) == nrow(avg.exp.scaled)
write.csv(skin.plot.df, file = "Fig2F-10cells_skin_dc_gene_expr_CD64.csv")


levels = unique(sub$grp)
levels = levels[order(match(sub("\\|.*$", "", levels), skin.cellType),
                      match(sub("^.*\\|", "", levels), sort(unique(sub$grade))))]
skin.plot.df$id = factor(skin.plot.df$id, levels = levels)
skin.plot.df$features.plot = factor(skin.plot.df$features.plot, levels = genes)


ct = sub("\\|.*$", "", levels)
boundary = cumsum(rle(ct)$lengths) + 0.5
df3 <- data.frame(x = boundary[-length(boundary)],
                  xend = boundary[-length(boundary)],
                  y = -Inf, yend = Inf)

df4 <- data.frame(x = -Inf, xend = Inf,
                  y = seq(1.5, length(unique(skin.plot.df$features.plot)) - 0.5, 3),
                  yend = seq(1.5, length(unique(skin.plot.df$features.plot)) - 0.5, 3))

p1 = ggplot(data = skin.plot.df, aes(x = id, y = features.plot)) +
     geom_point(aes(size = avg.exp, fill = scaled.avg.exp), shape = 21, color = "black", stroke = 0.1) +
     scale_fill_gradientn(colors = c("navy", "white", "firebrick3")) +
     scale_size_continuous(range = c(0.5, 8)) +
     scale_y_discrete(position = "right") +
     theme_linedraw() +
     labs(x = NULL, y = NULL, title = "Skin") +
     geom_segment(data = df3, aes(x = x, xend = xend, y = y, yend = yend), color = "grey", linewidth = 0.5) +
     # geom_segment(data = df4, aes(x = x, xend = xend, y = y, yend = yend), color = "grey", linewidth = 0.5) +
     theme(panel.grid = element_blank(),
           axis.ticks = element_blank(),
           legend.position = "left",
           legend.key.size = unit(0.5, 'cm'),
           plot.title = element_text(hjust = 0.5, size = 15))
ggsave(p1, file = "Fig2F-10cells_skin_dc_gene_expr_CD64.pdf", width = 4, height = 5)


########## pbmc
sub = subset(pbmc, cellType %in% pbmc.cellType)
sub$grade = gsub("pbmc-", "", sub$grade)
sub$grp = paste0(sub$cellType, "|", sub$grade)
tab = table(sub$grp)
print(tab)
keep.grp = names(tab)[tab >= min.cells]
cat("remain: \n"); print(keep.grp)
sub = subset(sub, subset = grp %in% keep.grp)
cat("remain celltype_group: \n")
print(split(sub("^.*\\|", "", unique(sub$grp)), sub("\\|.*$", "", unique(sub$grp))))

Idents(sub) = sub$grp
p = DotPlot(sub, features = genes)
pbmc.data = p$data
pbmc.data$avg.exp.scaled = NULL

avg.exp <- tidyr::pivot_wider(data = pbmc.data, names_from = id, values_from = avg.exp,
                              id_cols = features.plot) %>%
           as.data.frame %>% tibble::column_to_rownames(var = "features.plot")
scaled = apply(avg.exp, 1, scales::rescale, to = c(-2, 2)) %>% t() %>% as.data.frame()
avg.exp.scaled <- scaled %>% tibble::rownames_to_column(var = "features.plot") %>%
                  tidyr::pivot_longer(cols = !"features.plot", names_to = "id",
                                      values_to = "scaled.avg.exp") %>% as.data.frame

pbmc.plot.df = merge(pbmc.data, avg.exp.scaled, sort = FALSE)
dim(pbmc.plot.df)
nrow(pbmc.plot.df) == nrow(pbmc.data)
nrow(pbmc.plot.df) == nrow(avg.exp.scaled)
write.csv(pbmc.plot.df, file = "Fig2F-10cells_pbmc_dc_gene_expr_CD64.csv")


levels = unique(sub$grp)
levels = levels[order(match(sub("\\|.*$", "", levels), pbmc.cellType),
                      match(sub("^.*\\|", "", levels), sort(unique(sub$grade))))]
pbmc.plot.df$id = factor(pbmc.plot.df$id, levels = levels)
pbmc.plot.df$features.plot = factor(pbmc.plot.df$features.plot, levels = genes)


ct = sub("\\|.*$", "", levels)
boundary = cumsum(rle(ct)$lengths) + 0.5
df3 <- data.frame(x = boundary[-length(boundary)],
                  xend = boundary[-length(boundary)],
                  y = -Inf, yend = Inf)
df4 <- data.frame(x = -Inf, xend = Inf,
                  y = seq(1.5, length(unique(pbmc.plot.df$features.plot)) - 0.5, 1),
                  yend = seq(1.5, length(unique(pbmc.plot.df$features.plot)) - 0.5, 1))

p2 = ggplot(data = pbmc.plot.df, aes(x = id, y = features.plot)) +
     geom_point(aes(size = avg.exp, fill = scaled.avg.exp), shape = 21, color = "black", stroke = 0.1) +
     scale_fill_gradientn(colors = c("navy", "white", "firebrick3")) +
     scale_size_continuous(range = c(0.5, 8)) +
     scale_y_discrete(position = "right") +
     theme_linedraw() +
     labs(x = NULL, y = NULL, title = "PBMC") +
     geom_segment(data = df3, aes(x = x, xend = xend, y = y, yend = yend), color = "grey", linewidth = 0.5) +
     # geom_segment(data = df4, aes(x = x, xend = xend, y = y, yend = yend), color = "grey", linewidth = 0.5) +
     theme(panel.grid = element_blank(),
           axis.ticks = element_blank(),
           legend.position = "right",
           legend.key.size = unit(0.5, 'cm'),
           plot.title = element_text(hjust = 0.5, size = 15))
ggsave(p2, file = "Fig2F-10cells_pbmc_dc_gene_expr_CD64.pdf", width = 4, height = 5)


library(patchwork)
n1 = length(unique(skin.plot.df$id))
n2 = length(unique(pbmc.plot.df$id))
total_columns = n1 + n2
width_p1 = n1 / total_columns
width_p2 = n2 / total_columns
cat("skin =", n1, "; pbmc =", n2, "\n")

p = p1 + p2 +
    scale_size_continuous(range = c(0.5, 8),
                          limits = c(min(min(skin.plot.df$avg.exp), min(pbmc.plot.df$avg.exp)),
                                     max(max(skin.plot.df$avg.exp), max(pbmc.plot.df$avg.exp)))) +
    plot_layout(guides = "collect", widths = c(width_p1, width_p2))
ggsave(p, file = "Fig2F-10cells_skin.pbmc_dc_gene_expr_CD64.pdf", width = 8, height = 5)

options(repr.plot.width = 8, repr.plot.height = 5)
p


