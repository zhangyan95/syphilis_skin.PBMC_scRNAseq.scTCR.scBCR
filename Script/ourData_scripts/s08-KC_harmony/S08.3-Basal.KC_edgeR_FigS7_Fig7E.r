library(Seurat)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(edgeR)
library(dplyr)
library(tibble)
library(tidyr)

kc = readRDS("res05-KC_harmony_cellAnno.rds")
head(kc, 2)

options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(kc, label  = T, raster = F)

kc = subset(kc, cellType != "Mix_1")

options(repr.plot.width = 7, repr.plot.height = 5)
DimPlot(kc, label  = T, raster = F)



################################  1. basal KC SS vs HC ##########################################
sub = subset(kc, cellType == "Basal_KC")
table(sub$tissue)
table(sub$cellType)

df = table(sub$sample, sub$cellType)
df[rowSums(df)> 0,]

########## 1.1 pesudo bulk + edgeR
df = table(sub$cellType, sub$sample)
df[rowSums(df)> 0, colSums(df)>0]

dim(LayerData(sub, layer = "counts"))

# 2.  Pseudo-bulk matrix
sub$sample_celltype <- paste0(sub$sample, ";", sub$cellType)
Idents(sub) <- "sample_celltype"

all_groups <- unique(as.character(Idents(sub)))
pseudo_counts <- sapply(all_groups, function(x) {
  cells <- WhichCells(sub, idents = x)
  return(rowSums(LayerData(sub, layer = "counts")[, cells]))
})
dim(pseudo_counts)
pseudo_counts[1:5,1:5]
quantile(pseudo_counts)
data.frame(colSums(pseudo_counts))

# 3. Metadata
metadata <- data.frame(column_name = colnames(pseudo_counts), stringsAsFactors = FALSE) %>%
  separate(column_name, into = c("sample", "cellType"), sep = ";", 
           extra = "merge", remove = FALSE) %>%
  column_to_rownames(var = "column_name")
metadata$group = ifelse(metadata$sample %in% c("HC23y_skin", "HC28y_skin"), "HC", "SS")
metadata

# edegR
y <- DGEList(counts = round(pseudo_counts), group = metadata$group)
keep <- rowSums(y$counts >= 10) >= 2
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
metadata$group <- factor(metadata$group)
metadata$group <- relevel(metadata$group, ref = "HC")
design <- model.matrix(~ group, data = metadata)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design) 
qlf <- glmQLFTest(fit, coef = "groupSS")
res <- topTags(qlf, n = Inf)$table
write.csv(res, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR.csv")

dim(res)
head(res, 2)
range(na.omit(res$FDR))

res$regulation <- ifelse(res$logFC > 1 & res$FDR < 0.05, "UP",
                   ifelse(res$logFC < -1 & res$FDR < 0.05, "DOWN", "NS"))
table(res$regulation)

res$regulation <- ifelse(res$logFC > 0.58 & res$FDR < 0.05, "UP",
                   ifelse(res$logFC < -0.58 & res$FDR < 0.05, "DOWN", "NS"))
table(res$regulation)

res$regulation <- ifelse(res$logFC > 1 & res$PValue < 0.05, "UP",
                   ifelse(res$logFC < -1 & res$PValue < 0.05, "DOWN", "NS"))
table(res$regulation)

res$regulation <- ifelse(res$logFC > 0.58 & res$PValue < 0.05, "UP",
                   ifelse(res$logFC < -0.58 & res$PValue < 0.05, "DOWN", "NS"))
table(res$regulation)



############### 1.2 DEGs ( lfc > 1 & PValue < 0.05)
res$regulation <- ifelse(res$logFC > 1 & res$PValue < 0.05, "UP",
                   ifelse(res$logFC < -1 & res$PValue < 0.05, "DOWN", "NS"))
table(res$regulation)

up = subset(res, regulation == "UP")
print(dim(up))
print(table(up$regulation))

up.go <- enrichGO(rownames(up), keyType = "SYMBOL", OrgDb = org.Hs.eg.db, ont = "ALL")
print("up.go: ")
nrow(up.go)
write.csv(up.go, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_lfc1_pval0.05_up_enrichGO.csv")

up.go <- enrichGO(rownames(up), keyType = "SYMBOL", OrgDb = org.Hs.eg.db, ont = "ALL", pvalueCutoff = 1)
print("up.go: ")
nrow(up.go)
up.go = as.data.frame(up.go)
nrow(subset(up.go, pvalue < 0.05))
write.csv(up.go, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_lfc1_pval0.05_up_enrichGO_pval1.csv")

R.utils::setOption("clusterProfiler.download.method","auto")

eg <- bitr(rownames(up), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
up.kegg <- enrichKEGG(eg$ENTREZID, organism = "hsa", keyType = 'kegg')
up.kegg = setReadable(up.kegg, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
print("up.kegg: ")
print(nrow(up.kegg))
write.csv(up.kegg, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_lfc1_pval0.05_up_enrichKEGG.csv")


up.kegg <- enrichKEGG(eg$ENTREZID, organism = "hsa", keyType = 'kegg', pvalueCutoff = 1)
up.kegg = setReadable(up.kegg, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
print("up.kegg: ")
print(nrow(up.kegg))
write.csv(up.kegg, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_lfc1_pval0.05_up_enrichKEGG_pval1.csv")

library(ReactomePA)
eg <- bitr(rownames(up), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

up.rectome = enrichPathway(eg$ENTREZID, organism = "human")
up.rectome = setReadable(up.rectome, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.rectome)
write.csv(up.rectome, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_lfc1_pval0.05_up_Reactome.csv")

up.rectome = enrichPathway(eg$ENTREZID, organism = "human", pvalueCutoff = 1)
up.rectome = setReadable(up.rectome, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.rectome)
up.rectome = as.data.frame(up.rectome)
nrow(subset(up.rectome, pvalue < 0.05))
nrow(subset(up.rectome, p.adjust < 0.05))
write.csv(up.rectome, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_lfc1_pval0.05_up_Reactome_pval1.csv")

library(rWikiPathways)
eg <- bitr(rownames(up), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

up.wikipathway <- clusterProfiler::enrichWP(eg$ENTREZID,organism = "Homo sapiens")
up.wikipathway = setReadable(up.wikipathway, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.wikipathway)
write.csv(up.wikipathway, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_lfc1_pval0.05_up_wikipathway.csv")

up.wikipathway <- clusterProfiler::enrichWP(eg$ENTREZID,organism = "Homo sapiens", pvalueCutoff = 1)
up.wikipathway = setReadable(up.wikipathway, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.wikipathway)
up.wikipathway = as.data.frame(up.wikipathway)
nrow(subset(up.wikipathway, pvalue < 0.05))
nrow(subset(up.wikipathway, p.adjust < 0.05))
write.csv(up.wikipathway, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_lfc1_pval0.05_up_wikipathway_pval1.csv")



################## 1.3 GSEA
# res = read.csv("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_edgeR_SS.vs.HC_pseudo.bulk_edgeR.csv", row.names = 1)
# dim(res)
# head(res, 2)

geneList <- data.frame(gene = rownames(res), logFC = res$logFC)
gene = geneList$logFC
names(gene)=geneList$gene
glist <- sort(gene,decreasing = T)
length(glist)
head(glist)

go.gsea <- gseGO(glist, OrgDb = org.Hs.eg.db, ont = "ALL", keyType = "SYMBOL")
nrow(go.gsea)
write.csv(go.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gseGO.csv"))

go.gsea <- gseGO(glist, OrgDb = org.Hs.eg.db, ont = "ALL", keyType = "SYMBOL", pvalueCutoff = 1)
nrow(go.gsea)
write.csv(go.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gseGO_pval1.csv"))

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
write.csv(kegg.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gseKEGG.csv"))

kegg.gsea <- gseKEGG(glist, organism = "hsa", pvalueCutoff = 1) 
kegg.gsea <- setReadable(kegg.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
write.csv(kegg.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gseKEGG_pval1.csv"))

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
write.csv(reactomePA.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gsePathway.csv"))

reactomePA.gsea <- gsePathway(glist, organism = "human", pvalueCutoff = 1) 
reactomePA.gsea <- setReadable(reactomePA.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
nrow(reactomePA.gsea)
write.csv(reactomePA.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gsePathway_pval1.csv"))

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
write.csv(reactomePA.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gseWP.csv"))

reactomePA.gsea <- gseWP(glist, organism = "Homo sapiens", pvalueCutoff = 1) 
reactomePA.gsea <- setReadable(reactomePA.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
nrow(reactomePA.gsea)
write.csv(reactomePA.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gseWP_pval1.csv"))





################################# 2. basal KC vs other KC #####################################

sub = subset(kc, cellType != "Sebocyte" & cellType != "Cycling_KC" &  cellType != "Follicular_KC")
table(sub$tissue)
table(sub$cellType)

sub$cellType = as.character(sub$cellType)
sub$cellType [ sub$cellType != "Basal_KC" ] = "Other_KC"
table(sub$cellType)

df = table(sub$sample, sub$cellType)
df[rowSums(df)> 0,]

################## 2.1 pesudo bulk + edgeR
table(sub$cellType, sub$sample)[ rowSums(table(sub$cellType, sub$sample))> 0, ]
dim(LayerData(sub, layer = "counts"))

# 2. Pseudo-bulk matrix
sub$sample_celltype <- paste0(sub$sample, ";", sub$cellType)
Idents(sub) <- "sample_celltype"

all_groups <- unique(as.character(Idents(sub)))
pseudo_counts <- sapply(all_groups, function(x) {
  cells <- WhichCells(sub, idents = x)
  return(rowSums(LayerData(sub, layer = "counts")[, cells]))
})
dim(pseudo_counts)
pseudo_counts[1:5,1:5]
quantile(pseudo_counts)
data.frame(colSums(pseudo_counts))

# 3.  Metadata
metadata <- data.frame(column_name = colnames(pseudo_counts), stringsAsFactors = FALSE) %>%
  separate(column_name, into = c("sample", "group"), sep = ";", 
           extra = "merge", remove = FALSE) %>%
  column_to_rownames(var = "column_name")
metadata

y <- DGEList(counts = round(pseudo_counts), group = metadata$group)
keep <- rowSums(y$counts >= 10) >= 2
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
metadata$group <- factor(metadata$group)
metadata$group <- relevel(metadata$group, ref = "Other_KC")
design <- model.matrix(~ sample + group, data = metadata)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design) 
qlf <- glmQLFTest(fit, coef = "groupBasal_KC")
res <- topTags(qlf, n = Inf)$table
write.csv(res, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR.csv")

dim(res)
head(res, 2)

res$regulation <- ifelse(res$logFC > 1 & res$FDR < 0.05, "UP",
                   ifelse(res$logFC < -1 & res$FDR < 0.05, "DOWN", "NS"))
table(res$regulation)

res$regulation <- ifelse(res$logFC > 0.58 & res$FDR < 0.05, "UP",
                   ifelse(res$logFC < -0.58 & res$FDR < 0.05, "DOWN", "NS"))
table(res$regulation)

res$regulation <- ifelse(res$logFC > 1 & res$PValue < 0.05, "UP",
                   ifelse(res$logFC < -1 & res$PValue < 0.05, "DOWN", "NS"))
table(res$regulation)

res$regulation <- ifelse(res$logFC > 0.58 & res$PValue < 0.05, "UP",
                   ifelse(res$logFC < -0.58 & res$PValue < 0.05, "DOWN", "NS"))
table(res$regulation)



############# 2.2 DEGs (lfc > 1 & FDR 0.05)

res$regulation <- ifelse(res$logFC > 1 & res$FDR < 0.05, "UP",
                   ifelse(res$logFC < -1 & res$FDR < 0.05, "DOWN", "NS"))
table(res$regulation)

up = subset(res, regulation == "UP")
print("dim(up): ")
print(dim(up))
print("table(up$regulation): ")
print(table(up$regulation))

up.go <- enrichGO(rownames(up), keyType = "SYMBOL", OrgDb = org.Hs.eg.db, ont = "ALL")
up.go <- as.data.frame(up.go)
up.go$regulation <- "up"
print("up.go: ")
print(nrow(up.go))
write.csv(up.go, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_lfc1_FDR0.05_up_enrichGO.csv")

up.go <- enrichGO(rownames(up), keyType = "SYMBOL", OrgDb = org.Hs.eg.db, ont = "ALL", pvalueCutoff = 1)
up.go <- as.data.frame(up.go)
up.go$regulation <- "up"
print("up.go: ")
print(nrow(up.go))
write.csv(up.go, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_lfc1_FDR0.05_up_enrichGO_pval1.csv")

eg <- bitr(rownames(up), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
up.kegg <- enrichKEGG(eg$ENTREZID, organism = "hsa", keyType = 'kegg')
up.kegg = setReadable(up.kegg, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
print("up.kegg: ")
print(nrow(up.kegg))
write.csv(up.kegg, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_lfc1_FDR0.05_up_enrichKEGG.csv")

up.kegg <- enrichKEGG(eg$ENTREZID, organism = "hsa", keyType = 'kegg', pvalueCutoff = 1)
up.kegg = setReadable(up.kegg, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
print("up.kegg: ")
print(nrow(up.kegg))
write.csv(up.kegg, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_lfc1_FDR0.05_up_enrichKEGG_pval1.csv")

library(ReactomePA)
eg <- bitr(rownames(up), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

up.rectome = enrichPathway(eg$ENTREZID, organism = "human")
up.rectome = setReadable(up.rectome, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.rectome)
write.csv(up.rectome, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_lfc1_FDR0.05_up_Reactome.csv")

up.rectome = enrichPathway(eg$ENTREZID, organism = "human", pvalueCutoff = 1)
up.rectome = setReadable(up.rectome, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.rectome)
up.rectome = as.data.frame(up.rectome)
nrow(subset(up.rectome, pvalue < 0.05))
nrow(subset(up.rectome, p.adjust < 0.05))
write.csv(up.rectome, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_lfc1_FDR0.05_up_Reactome_pval1.csv")

library(rWikiPathways)
eg <- bitr(rownames(up), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

up.wikipathway <- clusterProfiler::enrichWP(eg$ENTREZID,organism = "Homo sapiens")
up.wikipathway = setReadable(up.wikipathway, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.wikipathway)
write.csv(up.wikipathway, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_lfc1_FDR0.05_up_wikipathway.csv")

up.wikipathway <- clusterProfiler::enrichWP(eg$ENTREZID,organism = "Homo sapiens", pvalueCutoff = 1)
up.wikipathway = setReadable(up.wikipathway, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
nrow(up.wikipathway)
up.wikipathway = as.data.frame(up.wikipathway)
nrow(subset(up.wikipathway, pvalue < 0.05))
nrow(subset(up.wikipathway, p.adjust < 0.05))
write.csv(up.wikipathway, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_lfc1_FDR0.05_up_wikipathway_pval1.csv")



################## 2.3 GSEA
# res = read.csv("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_edgeR_vs_other.KC_pseudo.bulk_edgeR.csv", row.names = 1)
# dim(res)
# head(res, 2)

geneList <- data.frame(gene = rownames(res), logFC = res$logFC)
gene = geneList$logFC
names(gene)=geneList$gene
glist <- sort(gene,decreasing = T)
length(glist)
head(glist)

go.gsea <- gseGO(glist, OrgDb = org.Hs.eg.db, ont = "ALL", keyType = "SYMBOL")
nrow(go.gsea)
write.csv(go.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gseGO.csv"))

go.gsea <- gseGO(glist, OrgDb = org.Hs.eg.db, ont = "ALL", keyType = "SYMBOL", pvalueCutoff = 1)
nrow(go.gsea)
write.csv(go.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gseGO_pval1.csv"))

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
write.csv(kegg.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gseKEGG.csv"))

kegg.gsea <- gseKEGG(glist, organism = "hsa", pvalueCutoff = 1) 
kegg.gsea <- setReadable(kegg.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
write.csv(kegg.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gseKEGG_pval1.csv"))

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
write.csv(reactomePA.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gsePathway.csv"))

reactomePA.gsea <- gsePathway(glist, organism = "human", pvalueCutoff = 1) 
reactomePA.gsea <- setReadable(reactomePA.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
nrow(reactomePA.gsea)
write.csv(reactomePA.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gsePathway_pval1.csv"))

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
write.csv(reactomePA.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gseWP.csv"))

reactomePA.gsea <- gseWP(glist, organism = "Homo sapiens", pvalueCutoff = 1) 
reactomePA.gsea <- setReadable(reactomePA.gsea, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
nrow(reactomePA.gsea)
write.csv(reactomePA.gsea, file = paste0("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gseWP_pval1.csv"))






################## 3. GSEA pathway (pvalue < 0.05) overlap

gse.go = read.csv("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gseGO_pval1.csv", row.names = 1)
gse.kegg = read.csv("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gseKEGG_pval1.csv", row.names = 1)
gse.reactome = read.csv("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gsePathway_pval1.csv", row.names = 1)
gse.wikipathway = read.csv("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_pseudo.bulk_edgeR_gseWP_pval1.csv", row.names = 1)
overlap = Reduce(intersect, list(colnames(gse.go), colnames(gse.kegg), colnames(gse.reactome), colnames(gse.wikipathway)))
pw1 = Reduce(rbind, list(gse.go[, overlap], gse.kegg[, overlap], gse.reactome[, overlap], gse.wikipathway[, overlap]))
dim(pw1)
pw1 = subset(pw1, NES > 0 & pvalue < 0.05)
dim(pw1)

gse.go = read.csv("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gseGO_pval1.csv", row.names = 1)
gse.kegg = read.csv("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gseKEGG_pval1.csv", row.names = 1)
gse.reactome = read.csv("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gsePathway_pval1.csv", row.names = 1)
gse.wikipathway = read.csv("Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_vs_other.KC_pseudo.bulk_edgeR_gseWP_pval1.csv", row.names = 1)
overlap = Reduce(intersect, list(colnames(gse.go), colnames(gse.kegg), colnames(gse.reactome), colnames(gse.wikipathway)))
pw2 = Reduce(rbind, list(gse.go[, overlap], gse.kegg[, overlap], gse.reactome[, overlap], gse.wikipathway[, overlap]))
dim(pw2)
pw2 = subset(pw2, NES > 0 & pvalue < 0.05)
dim(pw2)

length(intersect(pw1$Description, pw2$Description))
intersect(pw1$Description, pw2$Description)

library(ggvenn)
list <- list("Basal KC (SS vs HC)" = unique(pw1$Description),
             "Basal KC vs other KC" = unique(pw2$Description))
p <- ggvenn(list, fill_color = c("#6495ED","#FFA500", "#b2e7cb"), show_elements = FALSE, 
                  stroke_color = F, label_sep = "\n",stroke_size = 1.5,set_name_size = 5, text_size = 5)
ggsave(p, file = paste0("./Fig7E-Basal.KC_edgeR/FigS7-Basal.KC_SS.vs.HC_Basal.KC_vs_other.KC_gse_pvalue0.05_veen.pdf"), width = 6, height = 5)

options(repr.plot.width = 6, repr.plot.height = 5)
p

show.pw = list(c1 = c("TNFs bind their physiological receptors", 
                     "miR 509 3p alteration of YAP1 ECM axis", 
                     "Interleukin-15 signaling", 
                      "Cytokine-cytokine receptor interaction"), 
               c2 = c("positive regulation of ERK1 and ERK2 cascade",
                      "positive regulation of MAPK cascade",
                      "positive regulation of phosphatidylinositol 3-kinase/protein kinase B signal transduction",
                      "Assembly of the ORC complex at the origin of replication", 
                      "RNA Polymerase I Promoter Opening"), 
               c3 = c("stem cell development", 
                      "cell maturation",
                      "Meiosis",  
                      "Other semaphorin interaction"), 
               c4 = c("DNA methylation",
                      "HDACs deacetylate histones", 
                      "Defective pyroptosis",
                      "Chromatin modifications during the maternal to zygotic transition (MZT)"))

show.pw = data.frame(category = rep(names(show.pw), lengths(show.pw)),  
                        pw = as.character(unlist(show.pw)))
show.pw

plot.df = subset(pw2, Description %in% unlist(show.pw))
plot.df = merge(plot.df, show.pw, by.y = "pw", by.x = "Description")

library(dplyr)
plot.df = plot.df %>% 
          mutate(category = factor(category, levels = c("c4", "c3", "c2", "c1")))  %>%
          dplyr::arrange(category, NES) %>%
          mutate(Description = factor(Description, levels = Description)) 
plot.df
table(plot.df$Description)

library(dplyr)
library(ggprism)
pal <- rev(c('#eaa052',  '#b74147',  '#90ad5b',  '#23929c'))

p <- plot.df %>%
    ggplot(aes(NES, y = Description, fill = category)) +
    geom_col(aes(y = Description), width =0.7, alpha =0.8) +
    geom_text(aes(x =0.05, label = Description),hjust =0, size =5) +
    #geom_text(aes(x =0.1, label = geneID, colour = regulation),hjust =0, vjust =2.6, size =3.5, fontface ='italic',show.legend =FALSE) +
    labs(x = "Normalized enrichment score", y =NULL, title = "") +
    scale_fill_manual(name ='Regulation', values = pal) +
    scale_colour_manual(values = pal) +
    theme_classic()
ggsave(p, file = "Fig7E-Basal.KC_edgeR/Fig7E-Basal.KC_SS.vs.HC_Basal.KC_vs_other.KC_gse_pvalue0.05_veen.pdf", 
       width = 12, height = 6)

options(repr.plot.width = 12, repr.plot.height = 6)
p

