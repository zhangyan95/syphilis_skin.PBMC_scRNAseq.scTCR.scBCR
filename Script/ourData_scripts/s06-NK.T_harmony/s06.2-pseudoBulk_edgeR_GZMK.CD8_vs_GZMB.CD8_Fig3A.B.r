library(Seurat)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(edgeR)
library(dplyr)
library(tibble)
library(tidyr)
library(ReactomePA)
library(rWikiPathways)

nk.t = readRDS("res03-NK.T_harmony_cellAnno.rds")
head(nk.t, 2)

options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(nk.t, label  = T, raster = F)

options(repr.plot.width = 6*2, repr.plot.height = 5)
DimPlot(nk.t, label  = T, split.by = "tissue")


# ==========================================
# 1. pseudo bulk + edegR: CD8_cyto_GZMK vs CD8_cyto_GZMB
# ==========================================
sub = subset(nk.t, cellType %in% c("CD8_cyto_GZMK", "CD8_cyto_GZMB"))
table(sub$tissue)
table(sub$cellType)

df = table(sub$cellType, sub$sample)
df[rowSums(df) > 0, ]

# exclude samples with cells < 30
rm.sample = c("HC28y_skin", "PS1229_skin", "PS602_skin", "SS013_skin")
sub = subset(sub, sample %in% setdiff(unique(sub$sample), rm.sample))
sub
table(sub$sample)
df = table(sub$cellType, sub$sample)
df[rowSums(df) > 0, ]



table(sub$cellType, sub$sample)[ rowSums(table(sub$cellType, sub$sample))> 0, ]

dim(LayerData(sub, layer = "counts"))

# 2.  Pseudo-bulk matrix (Sum)
sub$sample_celltype <- paste0(sub$sample, ";", sub$cellType)
Idents(sub) <- "sample_celltype"

# Count sum
all_groups <- unique(as.character(Idents(sub)))
pseudo_counts <- sapply(all_groups, function(x) {
  cells <- WhichCells(sub, idents = x)
  return(rowSums(LayerData(sub, layer = "counts")[, cells]))
})
dim(pseudo_counts)
pseudo_counts[1:5,1:5]

quantile(pseudo_counts)

range(colSums(pseudo_counts))

# 3. Metadata
metadata <- data.frame(column_name = colnames(pseudo_counts), stringsAsFactors = FALSE) %>%
  separate(column_name, into = c("sample", "group"), sep = ";", 
           extra = "merge", remove = FALSE) %>%
  column_to_rownames(var = "column_name")
metadata

# edegR
y <- DGEList(counts = round(pseudo_counts), group = metadata$group)
keep <- rowSums(y$counts >= 10) >= 2
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
metadata$group <- factor(metadata$group)
metadata$group <- relevel(metadata$group, ref = "CD8_cyto_GZMB")
design <- model.matrix(~ sample + group, data = metadata)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)  
qlf <- glmQLFTest(fit, coef = "groupCD8_cyto_GZMK")
res <- topTags(qlf, n = Inf)$table
write.csv(res, file = "Fig3A.B_pseudoBulk_edegR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR.csv")


show.up = c("GZMK", "CD69", "IL7R", "CD27","TCF7")
show.down = c("GZMB", "CX3CR1", "PRF1", "GZMH", "GNLY")
res[show.up, ]
res[intersect(show.down,rownames(res)), ]

res$regulation <- ifelse(res$logFC > 1 & res$FDR < 0.05, "UP",
                   ifelse(res$logFC < -1 & res$FDR < 0.05, "DOWN", "NS"))
table(res$regulation)

res$regulation <- ifelse(res$logFC > 1 & res$PValue < 0.05, "UP",
                   ifelse(res$logFC < -1 & res$PValue < 0.05, "DOWN", "NS"))
table(res$regulation)

res$regulation <- ifelse(res$logFC > 0.58 & res$FDR < 0.05, "UP",
                   ifelse(res$logFC < -0.58 & res$FDR < 0.05, "DOWN", "NS"))
table(res$regulation)

res$regulation <- ifelse(res$logFC > 0.58 & res$PValue < 0.05, "UP",
                   ifelse(res$logFC < -0.58 & res$PValue < 0.05, "DOWN", "NS"))
table(res$regulation)


# Figure 3A: degs volcano
res$regulation <- ifelse(res$logFC > 1 & res$FDR < 0.05, "UP",
                   ifelse(res$logFC < -1 & res$FDR < 0.05, "DOWN", "NS"))
res$regulation = factor(res$regulation, levels = c("UP", "DOWN", "NS"))
table(res$regulation)

library(ggrepel)
show.up = c("GZMK", "CD69", "IL7R", "CD27","TCF7")
show.down = c("GZMB", "CX3CR1", "PRF1", "GZMH", "GNLY")
res$gene = rownames(res)
show.up = subset(res, gene %in% show.up)
show.up
show.down = subset(res, gene %in% intersect(show.down, rownames(res)))
show.down
p = ggplot(res, aes(y= -log10(FDR),x = logFC, color = regulation)) + 
  geom_point(size=1.2) + 
  scale_color_manual(values=c("tomato" ,"#0d1b46", "grey"))+
  geom_label_repel(data = show.up, 
                  aes(label=gene), 
                  color="tomato",
                  segment.colour = "black",
                  label.padding = 0.2, 
                  segment.size = 0.3,  
                  size=4,
#                   xlim = c(1, 5),
#                   ylim = c(20, 50),
                  max.overlaps = 20) + 
  geom_label_repel(data = show.down, 
                   aes(label=gene), label.padding = 0.2, color="#0d1b46",
                   segment.colour = "black",segment.size = 0.3, size=4,
                   max.overlaps = 20) + 
  geom_vline(xintercept = c(-1, 1),linetype = 2, color = "grey") +
  geom_hline(yintercept = -log10(0.05),linetype = 2, color = "grey") +
  labs()+ # xlim(c(-5,5))+
  labs(y = "-log10(FDR)", x = "Log2(Fold change)", title = paste0("GZMK_CD8 vs GZMB_CD8")) + 
  theme_bw() +
  annotate("text", y = max(-log10(res$FDR))*0.95, x = -4*0.9,
                   colour="tomato", label = paste0("Up in GZMK_CD8: ", table(res$regulation)["UP"]), hjust= 0, size = 5) + 
  annotate("text", y = max(-log10(res$FDR))*0.85, x = -4*0.9,
                   colour="#0d1b46", label = paste0("Up in GZMB_CD8: ", table(res$regulation)["DOWN"]), hjust= 0, size = 5) +
  theme(legend.title = element_blank(), 
        panel.grid = element_blank(), 
        plot.title = element_text(hjust = 0.5,size = 15),
        axis.title = element_text(size = 15),
        axis.text = element_text(size = 12)) 
ggsave(p, file = paste0("Fig3A.B_pseudoBulk_edegR_GZMK.CD8_vs_GZMB.CD8/Fig3A-skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05.pdf"), width = 5, height = 5)

options(repr.plot.width = 5, repr.plot.height = 5)
p


# up: enrichment 
up = subset(res, regulation == "UP")
print("dim(up): ")
print(dim(up))
print("table(up$regulation): ")
print(table(up$regulation))

up.go <- enrichGO(rownames(up), keyType = "SYMBOL", OrgDb = org.Hs.eg.db, ont = "ALL")
print("up.go: ")
print(nrow(up.go))
write.csv(up.go, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_up_enrichGO.csv")

R.utils::setOption("clusterProfiler.download.method","auto")

eg <- bitr(rownames(up), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
up.kegg <- enrichKEGG(eg$ENTREZID, organism = "hsa", keyType = 'kegg')
up.kegg = setReadable(up.kegg, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
print("up.kegg: ")
print(nrow(up.kegg))
write.csv(up.kegg, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_up_enrichKEGG.csv")

up.kegg <- enrichKEGG(eg$ENTREZID, organism = "hsa", keyType = 'kegg', pvalueCutoff = 1)
up.kegg = setReadable(up.kegg, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
print("up.kegg: ")
print(nrow(up.kegg))
write.csv(up.kegg, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_up_enrichKEGG_pval1.csv")

eg <- bitr(rownames(up), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

up.rectome = enrichPathway(eg$ENTREZID, organism = "human")
up.rectome = setReadable(up.rectome, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.rectome)
write.csv(up.rectome, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_up_Reactome.csv")

up.rectome = enrichPathway(eg$ENTREZID, organism = "human", pvalueCutoff = 1)
up.rectome = setReadable(up.rectome, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.rectome)
write.csv(up.rectome, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_up_Reactome_pval1.csv")


eg <- bitr(rownames(up), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

up.wikipathway <- clusterProfiler::enrichWP(eg$ENTREZID,organism = "Homo sapiens")
up.wikipathway = setReadable(up.wikipathway, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.wikipathway)
write.csv(up.wikipathway, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_up_wikipathway.csv")

up.wikipathway <- clusterProfiler::enrichWP(eg$ENTREZID,organism = "Homo sapiens", pvalueCutoff = 1)
up.wikipathway = setReadable(up.wikipathway, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.wikipathway)
write.csv(up.wikipathway, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_up_wikipathway_pval1.csv")


# down: enrichment 
down = subset(res, regulation == "DOWN")
print("dim(down): ")
print(dim(down))
print("table(down$regulation): ")
print(table(down$regulation))

down.go <- enrichGO(rownames(down), keyType = "SYMBOL", OrgDb = org.Hs.eg.db, ont = "ALL")
print("down.go: ")
print(nrow(down.go))
write.csv(down.go, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_down_enrichGO.csv")

eg <- bitr(rownames(down), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
down.kegg <- enrichKEGG(eg$ENTREZID, organism = "hsa", keyType = 'kegg')
down.kegg = setReadable(down.kegg, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
print("down.kegg: ")
print(nrow(down.kegg))
write.csv(down.kegg, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_down_enrichKEGG.csv")

eg <- bitr(rownames(down), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
down.kegg <- enrichKEGG(eg$ENTREZID, organism = "hsa", keyType = 'kegg', pvalueCutoff = 1)
down.kegg = setReadable(down.kegg, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
print("down.kegg: ")
print(nrow(down.kegg))
write.csv(down.kegg, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_down_enrichKEGG_pval1.csv")


library(ReactomePA)
eg <- bitr(rownames(down), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

down.rectome = enrichPathway(eg$ENTREZID, organism = "human")
down.rectome = setReadable(down.rectome, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(down.rectome)
write.csv(down.rectome, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_down_Reactome.csv")

down.rectome = enrichPathway(eg$ENTREZID, organism = "human", pvalueCutoff = 1)
down.rectome = setReadable(down.rectome, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(down.rectome)
down.rectome = as.data.frame(down.rectome)
nrow(subset(down.rectome, pvalue < 0.05))
nrow(subset(down.rectome, p.adjust < 0.05))
write.csv(down.rectome, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_down_Reactome_pval1.csv")

library(rWikiPathways)
eg <- bitr(rownames(down), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

down.wikipathway <- clusterProfiler::enrichWP(eg$ENTREZID,organism = "Homo sapiens")
down.wikipathway = setReadable(down.wikipathway, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(down.wikipathway)
write.csv(down.wikipathway, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_down_wikipathway.csv")

down.wikipathway <- clusterProfiler::enrichWP(eg$ENTREZID,organism = "Homo sapiens", pvalueCutoff = 1)
down.wikipathway = setReadable(down.wikipathway, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(down.wikipathway)
down.wikipathway = as.data.frame(down.wikipathway)
nrow(subset(down.wikipathway, pvalue < 0.05))
nrow(subset(down.wikipathway, p.adjust < 0.05))
write.csv(down.wikipathway, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_down_wikipathway_pval1.csv")


# GSEA
geneList <- data.frame(gene = rownames(res), logFC = res$logFC)
gene = geneList$logFC
names(gene)=geneList$gene
glist <- sort(gene,decreasing = T)
length(glist)
head(glist)

go.gsea <- gseGO(glist, OrgDb = org.Hs.eg.db, ont = "ALL", keyType = "SYMBOL")
nrow(go.gsea)
write.csv(go.gsea, file = paste0("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gseGO.csv"))

go.gsea <- gseGO(glist, OrgDb = org.Hs.eg.db, ont = "ALL", keyType = "SYMBOL", pvalueCutoff = 1)
nrow(go.gsea)
write.csv(go.gsea, file = paste0("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gseGO_pval1.csv"))

geneList <- data.frame(gene = rownames(res), logFC = res$logFC)
eg <- bitr(rownames(res), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
eg <- merge(eg, geneList, by.x = "SYMBOL", by.y = "gene", all = F)
gene = eg$logFC
names(gene)=eg$ENTREZID
glist <- sort(gene,decreasing = T)
length(glist)
head(glist)
  
kegg.gsea <- gseKEGG(glist, organism = "hsa") 
kegg.gsea <- setReadable(kegg.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
write.csv(kegg.gsea, file = paste0("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gseKEGG.csv"))

kegg.gsea <- gseKEGG(glist, organism = "hsa", pvalueCutoff = 1) 
kegg.gsea <- setReadable(kegg.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
write.csv(kegg.gsea, file = paste0("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gseKEGG_pval1.csv"))

geneList <- data.frame(gene = rownames(res), logFC = res$logFC)
eg <- bitr(rownames(res), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
eg <- merge(eg, geneList, by.x = "SYMBOL", by.y = "gene", all = F)
gene = eg$logFC
names(gene)=eg$ENTREZID
glist <- sort(gene, decreasing = T)
length(glist)
head(glist)

reactomePA.gsea <- gsePathway(glist, organism = "human")
reactomePA.gsea <- setReadable(reactomePA.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
nrow(reactomePA.gsea)
write.csv(reactomePA.gsea, file = paste0("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gsePathway.csv"))

reactomePA.gsea <- gsePathway(glist, organism = "human", pvalueCutoff = 1) 
reactomePA.gsea <- setReadable(reactomePA.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
nrow(reactomePA.gsea)
write.csv(reactomePA.gsea, file = paste0("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gsePathway_pval1.csv"))

geneList <- data.frame(gene = rownames(res), logFC = res$logFC)
eg <- bitr(rownames(res), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
eg <- merge(eg, geneList, by.x = "SYMBOL", by.y = "gene", all = F)
gene = eg$logFC
names(gene)=eg$ENTREZID
glist <- sort(gene,decreasing = T)
length(glist)
head(glist)

reactomePA.gsea <- gseWP(glist, organism = "Homo sapiens")
reactomePA.gsea <- setReadable(reactomePA.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
nrow(reactomePA.gsea)
write.csv(reactomePA.gsea, file = paste0("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gseWP.csv"))

reactomePA.gsea <- gseWP(glist, organism = "Homo sapiens", pvalueCutoff = 1) 
reactomePA.gsea <- setReadable(reactomePA.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
nrow(reactomePA.gsea)
write.csv(reactomePA.gsea, file = paste0("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gseWP_pval1.csv"))







# vis
up.kegg = read.csv("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_up_enrichKEGG.csv")
down.kegg = read.csv("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_down_enrichKEGG.csv")
up.kegg$regulation = "up"
down.kegg$regulation = "down"
plot.df = rbind(up.kegg, down.kegg)
plot.df = subset(plot.df, Description != "Chemokine signaling pathway")
dim(plot.df)
table(plot.df$regulation)
table(plot.df$Description)

library(dplyr)
plot.df = plot.df %>% mutate(regulation = factor(regulation,  levels = rev(c('up',  'down')))) %>%
          dplyr::arrange(regulation, rev(p.adjust)) %>%
          mutate(Description = factor(Description, levels = Description),
                 index = 1:nrow(plot.df)) 
           
           
library(dplyr)
library(ggprism)
pal <- c('#eaa052',  '#b74147',  '#90ad5b',  '#23929c')[c(4,1)]
width <- 0.8
xaxis_max <- max(-log10(plot.df$p.adjust)) + 1
rect.data <- group_by(plot.df, regulation) %>%
  summarize(n = n()) %>%
  ungroup() %>%
  mutate(
    xmin = -3 * width,
    xmax = -2 * width,
    ymax = cumsum(n),
    ymin = lag(ymax, default = 0) + 0.6,
    ymax = ymax + 0.4
  )
  p <- plot.df %>%
    ggplot(aes(-log10(p.adjust), y = index, fill = regulation)) +
    geom_col(aes(y = Description), width =0.6, alpha =0.8) +
    geom_text(aes(x =0.05, label = Description),hjust =0, size =5) +
    #geom_text(aes(x =0.1, label = geneID, colour = regulation),hjust =0, vjust =2.6, size =3.5, fontface ='italic',show.legend =FALSE) +
    geom_point(aes(x = -width, size = Count),shape =21) +
    geom_text(aes(x = -width, label = Count)) +
    scale_size_continuous(name ='Count', range = c(5,12)) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = regulation),
                   data = rect.data,inherit.aes =FALSE) + #radius = unit(2,'mm'),
    geom_text(aes(x = (xmin + xmax) /2, y = (ymin + ymax) /2, label = regulation), angle = 90,
              data = rect.data,inherit.aes =FALSE) +
    geom_segment(aes(x =0, y =0, xend = xaxis_max, yend =0),linewidth =1.5,inherit.aes =FALSE) +
    labs(y =NULL, title = "GZMK_CD8 vs GZMB_CD8 (skin+pbmc)") +
    scale_fill_manual(name ='Regulation', values = pal) +
    scale_colour_manual(values = pal) +
    scale_x_continuous(breaks = seq(0, xaxis_max,2), expand = expansion(c(0,0)) ) +
    theme_classic() +
    theme(
      axis.text.y = element_blank(),
      axis.line = element_blank(),
      axis.ticks.y = element_blank(),
      legend.title = element_text(),
      legend.position="none"
    ) 
ggsave(p, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_lfc1_FDR0.05_enrichKEGG.pdf", 
       width = 5, height = 8)

options(repr.plot.width = 5, repr.plot.height = 8)
p

# vis - Figure 3B
show.up = c("Cytokine-cytokine receptor interaction", "Inflammatory bowel disease signaling", 
            "TNFR2 non-canonical NF-kB pathway", "TNFs bind their physiological receptors", 
            "Selective expression of chemokine receptors during T cell polarization",
            "Th17 cell differentiation", "Th1 and Th2 cell differentiation", 
            "JAK-STAT signaling pathway", "Regulation of T cell activation by CD28 family",
            "T cell activation", "Regulation of PD-L1(CD274) transcription")
show.down = c("leukocyte mediated cytotoxicity", "cell killing", "natural killer cell mediated cytotoxicity",
              "immune effector process", "exocytosis", "regulated exocytosis",
              "secretion by cell", "export from cell", "Fc-gamma receptor signaling pathway", 
              "tertiary granule", "secretory granule membrane", "ficolin-1-rich granule membrane",
              "receptor-mediated endocytosis", "Sema4D induced cell migration and growth-cone collapse",
              "cell junction organization", "Cadherin signaling")

gse.go = read.csv("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gseGO.csv")
gse.kegg = read.csv("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gseKEGG.csv")
gse.reactome = read.csv("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gsePathway.csv")
gse.wikipathway = read.csv("Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gseWP.csv")

overlap = Reduce(intersect, list(colnames(gse.go), colnames(gse.kegg), colnames(gse.reactome), colnames(gse.wikipathway)))
plot.df = Reduce(rbind, list(gse.go[, overlap], gse.kegg[, overlap], gse.reactome[, overlap], gse.wikipathway[, overlap]))
plot.df$regulation = ifelse(plot.df$NES > 0, "up", 
                     ifelse(plot.df$NES < 0, "down", "other" ))
plot.df = subset(plot.df, Description %in% c(show.up, show.down))
dim(plot.df)
table(plot.df$regulation)
table(plot.df$Description)

library(dplyr)
plot.df = plot.df %>% mutate(regulation = factor(regulation,  levels = rev(c('up',  'down'))), 
                             NES.abs = abs(NES)) %>%
          dplyr::arrange(regulation, NES.abs) %>%
          mutate(Description = factor(Description, levels = Description),
                 index = 1:nrow(plot.df)) 
           
library(dplyr)
library(ggprism)
pal <- c('#eaa052',  '#b74147',  '#90ad5b',  '#23929c')[c(4,1)]
width <- 0.8
xaxis_max <- max(plot.df$NES.abs) + 2
rect.data <- group_by(plot.df, regulation) %>%
  summarize(n = n()) %>%
  ungroup() %>%
  mutate(
    xmin = -3 * width,
    xmax = -2 * width,
    ymax = cumsum(n),
    ymin = lag(ymax, default = 0) + 0.6,
    ymax = ymax + 0.4
  )
  p <- plot.df %>%
    ggplot(aes(NES.abs, y = index, fill = regulation)) +
    geom_col(aes(y = Description), width =0.7, alpha =0.8) +
    geom_text(aes(x =0.05, label = Description),hjust =0, size =5) +
    #geom_text(aes(x =0.1, label = geneID, colour = regulation),hjust =0, vjust =2.6, size =3.5, fontface ='italic',show.legend =FALSE) +
    geom_point(aes(x = -width, size = setSize),shape =21) +
    geom_text(aes(x = -width, label = setSize)) +
    scale_size_continuous(name ='setSize', range = c(5,12)) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = regulation),
                   data = rect.data,inherit.aes =FALSE) + #radius = unit(2,'mm'),
    geom_text(aes(x = (xmin + xmax) /2, y = (ymin + ymax) /2, label = regulation), angle = 90,
              data = rect.data,inherit.aes =FALSE) +
    geom_segment(aes(x =0, y =0, xend = xaxis_max, yend =0),linewidth =1.5,inherit.aes =FALSE) +
    labs(x = "Normalized enrichment score", y =NULL, title = "GZMK_CD8 vs GZMB_CD8 (skin+pbmc)") +
    scale_fill_manual(name ='Regulation', values = pal) +
    scale_colour_manual(values = pal) +
    scale_x_continuous(breaks = seq(0, xaxis_max,2), expand = expansion(c(0,0)) ) +
    theme_classic() +
    theme(
      axis.text.y = element_blank(),
      axis.line = element_blank(),
      axis.ticks.y = element_blank(),
      legend.title = element_text(),
      legend.position="none"
    ) 
ggsave(p, file = "Fig3A.B_pseudoBulk_edgeR_GZMK.CD8_vs_GZMB.CD8/Fig3B-skin.pbmc_GZMK.CD8_vs_GZMB.CD8_pseudo.bulk_edgeR_gseKEGG.pdf", 
       width = 5, height = 10)

options(repr.plot.width = 5, repr.plot.height = 10)
p


