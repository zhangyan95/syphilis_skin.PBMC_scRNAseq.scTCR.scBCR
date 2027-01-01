library(Seurat)
library(ggplot2)
library(RColorBrewer)

# ==============================================
# 1. load scRNAseq
# ==============================================
Bcell <- readRDS("res04-Bcell_cellAnno.rds")
Bcell

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(Bcell, reduction  = "umap", label = T)

table(gsub("_[ATGC]*-.*", "", colnames(Bcell)))
head(Bcell, 2)

# ==============================================
# 2. tp lesion BCR
# ==============================================
skin.pbmc.scBCR <- read.table("res4.2-tcr_processing/02-skin_pbmc_scBCR_filt_res_clonetype.txt", sep = "\t", header = T)
dim(skin.pbmc.scBCR)
head(skin.pbmc.scBCR, 2)

skin.pbmc.scBCR$barcode = paste0(skin.pbmc.scBCR$sample, "_", skin.pbmc.scBCR$barcode)
table(gsub("_[ATGC]*-.*", "", skin.pbmc.scBCR$barcode))

# ==============================================
# 3. calculate clone size
# ==============================================
skin.pbmc.scBCR <- subset(skin.pbmc.scBCR, barcode %in% colnames(Bcell))
dim(skin.pbmc.scBCR)
table(skin.pbmc.scBCR$sample)
range(table(skin.pbmc.scBCR$barcode)) # 1

levels = c("HC23y_skin", "PS1229_skin", "PS527_skin",  "PS602_skin",  "SS013_skin", "SS523_skin", "SS612_skin",
"HC016_PBMC", "HC017_PBMC", "HC020_PBMC", "PS527_PBMC","PS602_PBMC","SS013_PBMC", "SS523_PBMC","SS620_PBMC")

skin.pbmc.scBCR$patient = skin.pbmc.scBCR$sample
skin.pbmc.scBCR$patient [ skin.pbmc.scBCR$patient %in% c("SS523_dermis_skin", "SS523_epidermis_skin")] = "SS523_skin"
skin.pbmc.scBCR$patient = factor(skin.pbmc.scBCR$patient, levels = levels)
sum(table(skin.pbmc.scBCR$patient)) == nrow(skin.pbmc.scBCR)

######### caculate clonesize
# frequency in patient
freq <- as.data.frame(table(skin.pbmc.scBCR$patient, skin.pbmc.scBCR$cdr3_nt))
colnames(freq) <- c("patient", "cdr3_nt", "cdr3_nt_freq_in_patient")
dim(freq)
freq = subset(freq, cdr3_nt_freq_in_patient > 0)
dim(freq)
head(freq)

length(unique(freq$patient))
length(unique(freq$cdr3_nt))
table(freq$cdr3_nt_freq_in_patient)

intersect(colnames(skin.pbmc.scBCR), colnames(freq))

dim(skin.pbmc.scBCR)
dim(freq)

skin.pbmc.scBCR <- merge(skin.pbmc.scBCR, freq)
dim(skin.pbmc.scBCR) 

table(freq$cdr3_nt_freq_in_patient)

dir.create("res4.3-skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell")
write.table(skin.pbmc.scBCR, file = "./res4.3-skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell/skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell.txt", 
            sep = "\t", quote = F, row.names = F)


# ==============================================
# 4. add scBCR info to scRNAseq
# ==============================================
sc = Bcell
sc$barcode = colnames(sc)
sc$patient = sc$sample
sc$sample = sc$orig.ident

BCR = skin.pbmc.scBCR

length(intersect(BCR$barcode,sc$barcode))
length(intersect(BCR$sample,sc$sample))
length(intersect(BCR$patient,sc$patient))
intersect(colnames(BCR), colnames(sc@meta.data))

meta <- unique(merge(sc@meta.data, BCR, all.x = T))
nrow(meta) == ncol(sc)

table(meta$cdr3_nt_freq_in_patient)

meta$barcode <- factor(meta$barcode, levels = sc$barcode)
meta <- dplyr::arrange(meta, barcode)
table(meta$barcode == sc$barcode)

# add cdr3s_nt and clone_szie
rownames(meta) = colnames(sc)
sc@meta.data = meta
saveRDS(sc, file = "res4.3-skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell/skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell.rds")

# ==============================================
# 5. vis
# ==============================================
############ Figure S6C - clone size on umap 
sc$clone_size = sc$cdr3_nt_freq_in_patient
sc$clone_size [is.na(sc$clone_size)] <- 0
sc$clone_size <- factor(sc$clone_size , levels = sort(unique(sc$clone_size)))
levels(sc$clone_size)

color = c("lightgrey", colorRampPalette(brewer.pal(6, "Reds"))(length(unique(sc$clone_size))-1))
p <- DimPlot(sc, reduction = "umap", group.by = "clone_size", cols = color) & coord_fixed() # & coord_cartesian(xlim = c(-5, 5))
ggsave(p, file = "B_cdr3s.nt.freq.in.patient.pdf", width = 5, height = 5)

options(repr.plot.width = 5, repr.plot.height = 5)
p

p <- DimPlot(sc, reduction = "umap", group.by = "clone_size", label = T, label.size = 3, split.by = "tissue_grade", repel = T , 
             cols = color, ncol = 3) & coord_fixed() # & coord_cartesian(xlim = c(-5, 5))
ggsave(p, file = "B_cdr3s.nt.freq.in.patient_grade_split.pdf", width = 5*3, height = 5*2)

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p

p <- DimPlot(sc, reduction = "umap", group.by = "clone_size", label = F, label.size = 3, split.by = "sample", 
             ncol = 9, repel = T , cols = color) & coord_fixed() # & coord_cartesian(xlim = c(-5, 5))
ggsave(p, file = "B_cdr3s.nt.freq.in.patient_patient_split.pdf", width = 5*9, height = 5*2)


options(repr.plot.width = 5*9, repr.plot.height = 5*2)
p

########### clone size barplot
plot_clonesize_barplot <- function(sc, prefix) {
clone = subset(sc, clone_size !=0)
table(clone$cdr3_nt_freq_in_patient)
library(plyr)
library(tidyr)
imm.stat = as.data.frame(table(clone$cdr3_nt_freq_in_patient, clone$cellType))
imm.stat.prop = ddply(imm.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(imm.stat.prop)[1:2] <- c("clone_size", "celltype")
head(imm.stat.prop)

ratio_res <- spread(imm.stat.prop[,c(1,2,4)],key="celltype",value="Ratio")
write.csv(ratio_res,file= paste0( prefix, "_clone.size_cellType_ratio.csv"))
Freq_res <- spread(imm.stat.prop[,c(1,2,3)],key="celltype",value="Freq")
write.csv(Freq_res, file=paste0(prefix,"_clone.size_cellType_Freq.csv"))

library(ggplot2)
p <- ggplot(na.omit(imm.stat.prop),aes(x=celltype,y=Ratio,fill=clone_size))+geom_bar(stat="identity",width = 0.5)+
            scale_fill_manual(values = c(brewer.pal(8, "Set1"), brewer.pal(8, "Set2"),brewer.pal(8, "Dark2")))+ 
            theme_bw()+
            theme(axis.text.x = element_text(angle=90, hjust=1, vjust=0.5)) +
            labs(x = "")      
ggsave(p, file = paste0(prefix,"_clone.size_cellType_prop.pdf"), width = 7, height = 5)

p <- ggplot(na.omit(imm.stat.prop),aes(x=clone_size,y=Ratio))+
            geom_bar(stat="identity",width = 0.5)+
            # scale_fill_manual(values = c(brewer.pal(8, "Set1"), brewer.pal(8, "Set2"),brewer.pal(8, "Dark2")))+ 
            theme_bw()+
            theme(#axis.text.x = element_text(angle=90, hjust=1, vjust=0.5),
                  strip.text.x = element_text(size = 15),
                  #panel.grid = element_blank(),
                  strip.background = element_blank()
                  ) +
            labs(x = "clone size")  + 
            facet_wrap(~celltype, scale = "free", ncol = 3)    
ggsave(p, file = paste0(prefix,"_clone.size_cellType_prop_barplot.pdf"), width = 3*3, height = 2*3)
}
plot_clonesize_barplot(sc, "./res4.3-skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell//tp")
plot_clonesize_barplot(subset(sc, grade == "PS"), "./res4.3-skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell//ps")
plot_clonesize_barplot(subset(sc, grade == "SS"), "./res4.3-skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell//ss")


########### clone size vlnplot
df <- sc@meta.data[, c("cellType", "tissue", "cdr3_nt_freq_in_patient", "tissue_grade")]
df <- subset(df, cdr3_nt_freq_in_patient != "")
p <- ggplot(df,aes(x=cellType,y=cdr3_nt_freq_in_patient, fill=cellType))+
            geom_violin()+
            #scale_fill_manual(values = c(brewer.pal(8, "Set1"), brewer.pal(8, "Set2"),brewer.pal(8, "Dark2")))+ 
            theme_bw()+
            theme(axis.text.x = element_text(angle=60, hjust=1, vjust=1),
                  #strip.text.x = element_text(size = 15),
                  #panel.grid = element_blank(),
                  #strip.background = element_blank()
                  ) +
            facet_wrap(~tissue, scale = "free") +
            guides(fill = "none") +      
            labs(x = "", y = "clone size")   
ggsave(p, file = paste0("./res4.3-skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell/clone.size_cellType_violin.pdf"), width = 3*3, height = 2*3)

options(repr.plot.width = 5, repr.plot.height = 5)
p

library(ggpubr)
p <- ggplot(df,aes(x=cellType,y=cdr3_nt_freq_in_patient, fill=tissue_grade))+
            geom_violin()+
            #scale_fill_manual(values = c(brewer.pal(8, "Set1"), brewer.pal(8, "Set2"),brewer.pal(8, "Dark2")))+ 
            theme_bw()+
            theme(axis.text.x = element_text(angle=60, hjust=1, vjust=1),
                  #strip.text.x = element_text(size = 15),
                  panel.grid = element_blank(),
                  #strip.background = element_blank()
                  ) +
            #guides(fill = "none") +      
            labs(x = "", y = "clone size")  +
            stat_compare_means(cellType = "p.signif") 
ggsave(p, file = paste0("res4.3-skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell/clone.size_cellType_violin_tissue_grade.pdf"), width = 3*3, height = 2*3)

options(repr.plot.width = 5, repr.plot.height = 5)
p






