library(Seurat)
library(ggplot2)
library(RColorBrewer)

# ====================================
# 1. load scRNAseq
# ====================================
nk.t <- readRDS("res03-NK.T_harmony_cellAnno.rds")
nk.t

options(repr.plot.width = 5, repr.plot.height = 5)
DimPlot(nk.t, reduction  = "umap", label = T)

table(gsub("_[ATGC]*-.*", "", colnames(nk.t)))
head(nk.t, 2)

# ====================================
# 2. tp lesion TCR
# ====================================
skin.pbmc.scTCR <- read.table("res4.2-tcr_processing/02-skin.pbmc_scTCR_filt_res_clonetype.txt", sep = "\t", header = T)
dim(skin.pbmc.scTCR)

head(skin.pbmc.scTCR, 2)

skin.pbmc.scTCR$barcode = paste0(skin.pbmc.scTCR$sample, "_", skin.pbmc.scTCR$barcode)
table(gsub("_[ATGC]*-.*", "", skin.pbmc.scTCR$barcode))


# ====================================
# 3. calculate clone size
# ====================================
skin.pbmc.scTCR <- subset(skin.pbmc.scTCR, barcode %in% colnames(nk.t))
dim(skin.pbmc.scTCR)
table(skin.pbmc.scTCR$sample)
range(table(skin.pbmc.scTCR$barcode)) # 1

levels = c("HC23y_skin", "HC28y_skin", "HC35y_skin", 
           "PS1229_skin", "PS527_skin",  "PS602_skin",  
           "SS013_skin", "SS523_skin", "SS612_skin",
           "HC016_PBMC", "HC017_PBMC", "HC020_PBMC", 
           "PS527_PBMC","PS602_PBMC",
           "SS013_PBMC", "SS523_PBMC","SS620_PBMC")

skin.pbmc.scTCR$patient = skin.pbmc.scTCR$sample
skin.pbmc.scTCR$patient [ skin.pbmc.scTCR$patient %in% c("SS523_dermis_skin", "SS523_epidermis_skin")] = "SS523_skin"
skin.pbmc.scTCR$patient = factor(skin.pbmc.scTCR$patient, levels = levels)
sum(table(skin.pbmc.scTCR$patient)) == nrow(skin.pbmc.scTCR)

######### caculate clonesize
# Calculate the frequency of cdr3s_nt in patients (including VDJ genes)
freq <- as.data.frame(table(skin.pbmc.scTCR$patient, skin.pbmc.scTCR$cdr3_nt))
colnames(freq) <- c("patient", "cdr3_nt", "cdr3_nt_freq_in_patient")
dim(freq)
freq = subset(freq, cdr3_nt_freq_in_patient > 0)
dim(freq)
head(freq)

length(unique(freq$patient))
length(unique(freq$cdr3_nt))
table(freq$cdr3_nt_freq_in_patient)

intersect(colnames(skin.pbmc.scTCR), colnames(freq))

dim(skin.pbmc.scTCR)
dim(freq)

skin.pbmc.scTCR <- merge(skin.pbmc.scTCR, freq)
dim(skin.pbmc.scTCR) 

table(freq$cdr3_nt_freq_in_patient)

dir.create("res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T")
write.table(skin.pbmc.scTCR, file = "./res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/skin.pbmc.scTCR_overlap_with_skin.pbmc.nk.t.txt", 
            sep = "\t", quote = F, row.names = F)



# ====================================
# 4. add scTCR info to scRNAseq
# ====================================
sc = nk.t
sc$barcode = colnames(sc)
sc$patient = sc$sample
sc$sample = sc$orig.ident

TCR = skin.pbmc.scTCR

length(intersect(TCR$barcode,sc$barcode))
length(intersect(TCR$sample,sc$sample))
length(intersect(TCR$patient,sc$patient))
intersect(colnames(TCR), colnames(sc@meta.data))

meta <- unique(merge(sc@meta.data, TCR, all.x = T))
nrow(meta) == ncol(sc)

table(meta$cdr3_nt_freq_in_patient)

meta$barcode <- factor(meta$barcode, levels = sc$barcode)
meta <- dplyr::arrange(meta, barcode)
table(meta$barcode == sc$barcode)

# add cdr3s_nt and clone_szie
rownames(meta) = colnames(sc)
sc@meta.data = meta
saveRDS(sc, file = "res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/skin.pbmc.scTCR_overlap_with_skin.pbmc.nk.t.rds")


# ====================================
# 5. vis
# ====================================
########### the distribution of clone sizes in TCR among subpopulations on the UMAP plot
sc$clone_size = sc$cdr3_nt_freq_in_patient
sc$clone_size [is.na(sc$clone_size)] <- 0
sc$clone_size <- factor(sc$clone_size , levels = sort(unique(sc$clone_size)))
levels(sc$clone_size)

color = c("lightgrey", colorRampPalette(brewer.pal(6, "Reds"))(length(unique(sc$clone_size))-1))
p <- DimPlot(sc, reduction = "umap", group.by = "clone_size", cols = color) & coord_fixed() # & coord_cartesian(xlim = c(-5, 5))
ggsave(p, file = "res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/NK.T_cdr3s.nt.freq.in.patient.pdf", width = 5, height = 5)

options(repr.plot.width = 5, repr.plot.height = 5)
p

p <- DimPlot(sc, reduction = "umap", group.by = "clone_size", label = T, label.size = 3, split.by = "tissue_grade", repel = T , 
             cols = color, ncol = 3) & coord_fixed() # & coord_cartesian(xlim = c(-5, 5))
ggsave(p, file = "res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/NK.T_cdr3s.nt.freq.in.patient_grade_split.pdf", 
       width = 5*3, height = 5*2)

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p

p <- DimPlot(sc, reduction = "umap", group.by = "clone_size", label = F, label.size = 3, split.by = "sample", 
             ncol = 9, repel = T , cols = color) & coord_fixed() # & coord_cartesian(xlim = c(-5, 5))
ggsave(p, file = "res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/NK.T_cdr3s.nt.freq.in.patient_patient_split.pdf", 
       width = 5*9, height = 5*2)


options(repr.plot.width = 5*9, repr.plot.height = 5*2)
p

########### Bar chart of clone size distribution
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
plot_clonesize_barplot(sc, "res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T///tp")
plot_clonesize_barplot(subset(sc, grade == "PS"), "res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T//ps")
plot_clonesize_barplot(subset(sc, grade == "SS"), "res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/ss")


########### Distribution of clone size small extraction diagram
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
ggsave(p, file = paste0("res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/clone.size_cellType_violin.pdf"), width = 3*3, height = 2*3)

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
ggsave(p, file = paste0("res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/clone.size_cellType_violin_tissue_grade.pdf"), width = 3*3, height = 2*3)

options(repr.plot.width = 5, repr.plot.height = 5)
p

#######  Figure 3G. Compare the clone sizes of the three cytotoxic T cell subsets (GZMK-CD8, GZMB-CD8, and GZMB-CD4) in HC, PS, and SS
sub = subset(sc, cellType %in% c("CD4_cyto_GZMB", "CD8_cyto_GZMK", "CD8_cyto_GZMB"))
sub$cellType = factor(sub$cellType, levels = c("CD4_cyto_GZMB", "CD8_cyto_GZMK", "CD8_cyto_GZMB"))
sum(table(sub$cellType)) == ncol(sub)

sub$cdr3_nt_freq_in_patient [ is.na(sub$cdr3_nt_freq_in_patient) ] = 0

Idents(sub) = sub$grade
p1 = VlnPlot(subset(sub, cellType == "CD4_cyto_GZMB"), features = "cdr3_nt_freq_in_patient", fill = "ident", pt.size = 0) & 
    #geom_boxplot(width=.2,col="black") &  
    labs(y = "Clone Size", title ="CD4_cyto_GZMB") 

p2 = VlnPlot(subset(sub, cellType == "CD8_cyto_GZMK"), features = "cdr3_nt_freq_in_patient", fill = "ident", pt.size = 0) & 
    #geom_boxplot(width=.2,col="black") &  
    labs(title ="CD8_cyto_GZMK")
    #geom_jitter(width = 0.1, size = 0.3) & 

p3 = VlnPlot(subset(sub, cellType == "CD8_cyto_GZMB"), features = "cdr3_nt_freq_in_patient", fill = "ident", pt.size = 0) & 
    #geom_boxplot(width=.2,col="black") &  
    labs(title ="CD8_cyto_GZMB") 
    #geom_jitter(width = 0.1, size = 0.3) & 
library(patchwork)
p = wrap_plots(list(p1, p2, p3), ncol = 3) & # geom_jitter(width = 0.1, size = 0.3, color = "lightgrey")  &
    theme(axis.title.x = element_blank(),        
      axis.text.x = element_text(color = 'black',face = "bold", size = 12, angle = 0, hjust = 0.5, vjust = 0.5),        
      axis.text.y = element_text(color = 'black', face = "bold"),        
      axis.title.y = element_text(color = 'black', face = "bold", size = 15),        
      panel.grid.major = element_blank(),        
      panel.grid.minor = element_blank(),        
      panel.border = element_rect(color="black",size = 1.2, linetype="solid"),        
      panel.spacing = unit(0.12, "cm"),        
      plot.title = element_text(hjust = 0.5, face = "bold.italic"),        
      legend.position = 'none')&  
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))&   
    scale_fill_manual(values = c('#7FC97F', '#BEAED4', '#FDC086')) # c("#FF5744","#208A42", "#FCB31A")) 
ggsave(p, file = "./res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/Fig3G-Cyto_clone.size.pdf", width = 3*3, height = 4)
    
options(repr.plot.width = 3*3, repr.plot.height = 4)
p

##################### skin
sub = subset(sc, cellType %in% c("CD4_cyto_GZMB", "CD8_cyto_GZMK", "CD8_cyto_GZMB") & tissue == "skin")
sub$cellType = factor(sub$cellType, levels = c("CD4_cyto_GZMB", "CD8_cyto_GZMK", "CD8_cyto_GZMB"))
sum(table(sub$cellType)) == ncol(sub)

sub$cdr3_nt_freq_in_patient [ is.na(sub$cdr3_nt_freq_in_patient) ] = 0

Idents(sub) = sub$grade
p1 = VlnPlot(subset(sub, cellType == "CD4_cyto_GZMB"), features = "cdr3_nt_freq_in_patient", fill = "ident", pt.size = 0) & 
    #geom_boxplot(width=.2,col="black") &  
    labs(y = "Clone Size", title ="CD4_cyto_GZMB") 

p2 = VlnPlot(subset(sub, cellType == "CD8_cyto_GZMK"), features = "cdr3_nt_freq_in_patient", fill = "ident", pt.size = 0) & 
    #geom_boxplot(width=.2,col="black") &  
    labs(title ="CD8_cyto_GZMK")
    #geom_jitter(width = 0.1, size = 0.3) & 

p3 = VlnPlot(subset(sub, cellType == "CD8_cyto_GZMB"), features = "cdr3_nt_freq_in_patient", fill = "ident", pt.size = 0) & 
    #geom_boxplot(width=.2,col="black") &  
    labs(title ="CD8_cyto_GZMB") 
    #geom_jitter(width = 0.1, size = 0.3) & 
library(patchwork)
p = wrap_plots(list(p1, p2, p3), ncol = 3) & # geom_jitter(width = 0.1, size = 0.3, color = "lightgrey")  &
    theme(axis.title.x = element_blank(),        
      axis.text.x = element_text(color = 'black',face = "bold", size = 12, angle = 0, hjust = 0.5, vjust = 0.5),        
      axis.text.y = element_text(color = 'black', face = "bold"),        
      axis.title.y = element_text(color = 'black', face = "bold", size = 15),        
      panel.grid.major = element_blank(),        
      panel.grid.minor = element_blank(),        
      panel.border = element_rect(color="black",size = 1.2, linetype="solid"),        
      panel.spacing = unit(0.12, "cm"),        
      plot.title = element_text(hjust = 0.5, face = "bold.italic"),        
      legend.position = 'none')&  
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))&   
    scale_fill_manual(values = c('#7FC97F', '#BEAED4', '#FDC086')) 
ggsave(p, file = "./res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/skin_cyto_clone.size.pdf", width = 3*3, height = 4)
    
options(repr.plot.width = 3*3, repr.plot.height = 4)
p

##################### PBMC
sub = subset(sc, cellType %in% c("CD4_cyto_GZMB", "CD8_cyto_GZMK", "CD8_cyto_GZMB") & tissue == "PBMC")
sub$cellType = factor(sub$cellType, levels = c("CD4_cyto_GZMB", "CD8_cyto_GZMK", "CD8_cyto_GZMB"))
sum(table(sub$cellType)) == ncol(sub)

sub$cdr3_nt_freq_in_patient [ is.na(sub$cdr3_nt_freq_in_patient) ] = 0

Idents(sub) = sub$grade
p1 = VlnPlot(subset(sub, cellType == "CD4_cyto_GZMB"), features = "cdr3_nt_freq_in_patient", fill = "ident", pt.size = 0) & 
    #geom_boxplot(width=.2,col="black") &  
    labs(y = "Clone Size", title ="CD4_cyto_GZMB") 

p2 = VlnPlot(subset(sub, cellType == "CD8_cyto_GZMK"), features = "cdr3_nt_freq_in_patient", fill = "ident", pt.size = 0) & 
    #geom_boxplot(width=.2,col="black") &  
    labs(title ="CD8_cyto_GZMK")
    #geom_jitter(width = 0.1, size = 0.3) & 

p3 = VlnPlot(subset(sub, cellType == "CD8_cyto_GZMB"), features = "cdr3_nt_freq_in_patient", fill = "ident", pt.size = 0) & 
    #geom_boxplot(width=.2,col="black") &  
    labs(title ="CD8_cyto_GZMB") 
    #geom_jitter(width = 0.1, size = 0.3) & 
library(patchwork)
p = wrap_plots(list(p1, p2, p3), ncol = 3) & # geom_jitter(width = 0.1, size = 0.3, color = "lightgrey")  &
    theme(axis.title.x = element_blank(),        
      axis.text.x = element_text(color = 'black',face = "bold", size = 12, angle = 0, hjust = 0.5, vjust = 0.5),        
      axis.text.y = element_text(color = 'black', face = "bold"),        
      axis.title.y = element_text(color = 'black', face = "bold", size = 15),        
      panel.grid.major = element_blank(),        
      panel.grid.minor = element_blank(),        
      panel.border = element_rect(color="black",size = 1.2, linetype="solid"),        
      panel.spacing = unit(0.12, "cm"),        
      plot.title = element_text(hjust = 0.5, face = "bold.italic"),        
      legend.position = 'none')&  
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))&   
    scale_fill_manual(values = c('#7FC97F', '#BEAED4', '#FDC086')) 
ggsave(p, file = "./res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/pbmc_cyto_clone.size.pdf", width = 3*3, height = 4)
    
options(repr.plot.width = 3*3, repr.plot.height = 4)
p






