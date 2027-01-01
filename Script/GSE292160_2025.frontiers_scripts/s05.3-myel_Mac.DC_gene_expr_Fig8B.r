library(Seurat)
library(ggplot2)
library(dplyr)

################### load myeloid cells
myel = readRDS("res02-myeloid_harmony_cellAnno.rds")
myel
head(myel, 2)

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(myel, group.by = "cellType", label = T)

options(repr.plot.width = 5*2, repr.plot.height = 5)
DimPlot(myel, group.by = "cellType", label = T, split.by = "group")
table(myel$cellType, myel$group)

################ Remove the groups with fewer than 10 cells
min.cells = 10

sub = subset(myel, cellType %in% myel.cellType)
sub$group = gsub("myel-", "", sub$group)

sub$grp = paste0(sub$cellType, "|", sub$group)
tab = table(sub$grp)
print(tab)

keep.grp = names(tab)[tab >= min.cells]
cat("remain: \n"); print(keep.grp)
sub = subset(sub, subset = grp %in% keep.grp)
print(split(sub("^.*\\|", "", unique(sub$grp)), sub("\\|.*$", "", unique(sub$grp))))


### gene expression of Fig2C
genes <- c("TNF", "IFNG", "IL6", "IL1B",  "CD86", "CD80", "CD68",  "CD40", "FCGR1A", "FCGR3A",
           "TLR9", "TLR8",  "TLR7",  "TLR2", "TLR1") 
myel.cellType = c("M1_Mac","M2_Mac", "TREM2_Mac", "cDC1", "cDC2", "migDC", "LC")


Idents(sub) = sub$grp
p = DotPlot(sub, features = genes)
myel.data = p$data
myel.data$avg.exp.scaled = NULL

## scale
avg.exp <- tidyr::pivot_wider(data = myel.data, names_from = id, values_from = avg.exp,
                              id_cols = features.plot) %>%
           as.data.frame %>% tibble::column_to_rownames(var = "features.plot")
scaled = apply(avg.exp, 1, scales::rescale, to = c(-2, 2)) %>% t() %>% as.data.frame()
avg.exp.scaled <- scaled %>% tibble::rownames_to_column(var = "features.plot") %>%
                  tidyr::pivot_longer(cols = !"features.plot", names_to = "id",
                                      values_to = "scaled.avg.exp") %>% as.data.frame

myel.plot.df = merge(myel.data, avg.exp.scaled, sort = FALSE)
dim(myel.plot.df)
head(myel.plot.df, 2)
write.csv(myel.plot.df, file = "Fig2C-myel_DC.Mac_gene_expr_min10cells.csv")

### order
levels = unique(sub$grp)
levels = levels[order(match(sub("\\|.*$", "", levels), myel.cellType),
                      match(sub("^.*\\|", "", levels), sort(unique(sub$group))))]
myel.plot.df$id = factor(myel.plot.df$id, levels = levels)
myel.plot.df$features.plot = factor(myel.plot.df$features.plot, levels = genes)


df4 <- data.frame(x = -Inf, xend = Inf,
                  y = seq(1.5, length(unique(myel.plot.df$features.plot)) - 0.5, 1),
                  yend = seq(1.5, length(unique(myel.plot.df$features.plot)) - 0.5, 1))
-
ct = sub("\\|.*$", "", levels)
boundary = cumsum(rle(ct)$lengths) + 0.5
df3 <- data.frame(x = boundary[-length(boundary)],
                  xend = boundary[-length(boundary)],
                  y = -Inf, yend = Inf)

### Figure 8B
p1 = ggplot(data = myel.plot.df, aes(x = id, y = features.plot)) +
     geom_point(aes(size = avg.exp, color = scaled.avg.exp), shape = 15) +
     scale_color_gradientn(colours = wesanderson::wes_palette("Zissou1", 21, type = "continuous")) +
     scale_size_continuous(range = c(1, 8)) +
     scale_y_discrete(position = "right") +
     theme_linedraw() +
     labs(x = NULL, y = NULL, title = "myel") +
     geom_segment(data = df3, aes(x = x, xend = xend, y = y, yend = yend), color = "grey", linewidth = 0.5) +
     geom_segment(data = df4, aes(x = x, xend = xend, y = y, yend = yend), color = "grey", linewidth = 0.5) +
     theme(panel.grid = element_blank(),
           # panel.border = element_rect(color="grey"),
           axis.ticks = element_blank(),
           axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
           legend.position = "left",
           legend.key.size = unit(0.5, 'cm'),
           plot.title = element_text(hjust= 0.5, size = 15))
ggsave(p1, file = "Fig8B-myel_DC.Mac_gene_expr_min10cells.pdf", width = 5, height = 5)

options(repr.plot.width = 5, repr.plot.height = 5)
p1


