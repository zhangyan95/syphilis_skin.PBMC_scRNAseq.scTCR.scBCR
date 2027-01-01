library(shazam)
library(dplyr)

# ===============================
# Define SHM (mutation analysis)
# https://shazam.readthedocs.io/en/stable/vignettes/Mutation-Vignette/
# ===============================
db <- read.table("res07-10X_clone-pass_germ-pass.tsv", sep = "\t", header = T)
dim(db)
head(db, 2)

# Calculate R and S mutation counts
db_obs <- observedMutations(db, sequenceColumn="sequence_alignment",
                            germlineColumn="germline_alignment_d_mask",
                            regionDefinition=NULL,
                            frequency=TRUE, 
                            nproc=1)
dim(db_obs)
head(db_obs,2)

# Show new mutation count columns
db_obs %>% select(sequence_id, starts_with("mu_")) %>% head(n=4)
print("range(db_obs$mu_freq_seq_r):")
range(db_obs$mu_freq_seq_r) 

db_obs$SHM_group <- NULL
db_obs$SHM_group[ db_obs$mu_freq_seq_r ==0 ] <- "None"
db_obs$SHM_group[ db_obs$mu_freq_seq_r <= 0.03 & db_obs$mu_freq_seq_r > 0  ] <- "Low"
db_obs$SHM_group[ db_obs$mu_freq_seq_r > 0.03 ] <- "High"
table(db_obs$SHM_group)

db_obs$sample <- gsub("_[ATGC]*-.*$", "", db_obs$cell_id)
sum(table(db_obs$sample)) == nrow(db_obs)
table(db_obs$sample)

db_obs$patient <- db_obs$sample
db_obs$patient [ db_obs$patient %in% c("SS523_dermis_skin", "SS523_epidermis_skin")] = "SS523_skin"
sum(table(db_obs$patient)) == nrow(db_obs)
table(db_obs$patient)

table(db_obs$patient, db_obs$SHM_group) 

write.table(db_obs, file = "res08-skin.pbmc_HSM_group.txt", sep = "\t", quote = F, row.names = F)

colnames(db_obs,2)

# ===============================
# vis
# ===============================
library(Seurat)
library(ggplot2)
library(patchwork)

skin.pbmc.SHM = read.csv("res08-skin.pbmc_HSM_group.txt", sep = "\t", header = T, quote = "")
dim(skin.pbmc.SHM)
head(skin.pbmc.SHM, 2)

skin.pbmc.SHM$tissue = gsub(".*_", "", skin.pbmc.SHM$sample)
table(skin.pbmc.SHM$tissue, skin.pbmc.SHM$sample)

skin.pbmc.Bcell = readRDS("../res04-Bcell_cellAnno.rds")
skin.pbmc.Bcell
head

options(repr.plot.width = 5, repr.plot.height= 5)
DimPlot(skin.pbmc.Bcell, label = T, group.by = "cellType")

colnames(skin.pbmc.Bcell@meta.data)

# add SHM info to scRNAseq
SHM = skin.pbmc.SHM
Bcell = skin.pbmc.Bcell
Bcell$cell_id = colnames(Bcell)
iOrd <- intersect(SHM$cell_id,Bcell$cell_id)
length(iOrd)
Bcell.mut <- subset(Bcell, cell_id %in% iOrd)
# SHM按seuratobject cellname排序
SHM.mut <-subset(SHM, cell_id %in% iOrd)
SHM.mut$cell_id <- factor(SHM.mut$cell_id, levels = Bcell.mut$cell_id)
SHM.mut <- dplyr::arrange(SHM.mut, cell_id)
table(SHM.mut$cell_id == Bcell.mut$cell_id)
Bcell.mut$mu_freq_seq_r <- SHM.mut$mu_freq_seq_r
Bcell.mut$SHM_group <- SHM.mut$SHM_group

table(Bcell.mut$cellType)



# Figure 4A
df = subset(Bcell.mut@meta.data, tissue == "skin" & cellType %in% c("Naive_B", "Memory_B", "Plasma"))
df$tissue_grade = gsub("skin-", "", df$tissue_grade)

my_comparisons1 <- list(c("HC", "PS"))
my_comparisons2 <- list(c("HC", "SS"))
my_comparisons3 <- list(c("PS","SS"))
p = ggplot(df, aes(x = grade, y = mu_freq_seq_r*100)) +
  geom_jitter(aes(color = grade), alpha = 0.6, size = 2) + 
  scale_color_brewer(palette = "Accent") +
  stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,geom = 'crossbar', width = 0.3, size = 0.3, color = 'black') + 
  stat_summary(fun.data = function(x) median_hilow(x, 0.5), geom = 'errorbar', width = 0.3, size = 0.3, color = 'black') + 
  labs(x="", y = "% Replacement mutations in BCR V(D)J region") +
  theme_classic() +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(size = 15),
        axis.text = element_text(size = 12))  +
  ggpubr::stat_compare_means(method="wilcox.test",hide.ns = F,                     
                         comparisons = c(my_comparisons1,my_comparisons2,my_comparisons3),                     
                         label="p.signif",                     
                         bracket.size=0.8,                     
                         tip.length=0,                     
                         size=6) &  
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) &
  facet_wrap(~cellType)
ggsave(p, file = "res08-skin.B_cellType_SHM.pdf", width = 8, height = 4.5)

options(repr.plot.width = 8, repr.plot.height = 4.5)
p

# Figure 4A
df = subset(Bcell.mut@meta.data, tissue == "skin" & cellType %in% c("Naive_B", "Memory_B", "Plasma"))
df$tissue_grade = gsub("skin-", "", df$tissue_grade)

my_comparisons1 <- list(c("HC", "PS"))
my_comparisons2 <- list(c("HC", "SS"))
my_comparisons3 <- list(c("PS","SS"))
p = ggplot(df, aes(x = grade, y = mu_freq_seq_r*100)) +
  geom_jitter(aes(color = grade), alpha = 0.6, size = 2) + 
  scale_color_brewer(palette = "Accent") +
  stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,geom = 'crossbar', width = 0.3, size = 0.3, color = 'black') + 
  stat_summary(fun.data = function(x) median_hilow(x, 0.5), geom = 'errorbar', width = 0.3, size = 0.3, color = 'black') + 
  labs(x="", y = "% Replacement mutations in BCR V(D)J region") +
  theme_classic() +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(size = 15),
        axis.text = element_text(size = 12))  +
  ggpubr::stat_compare_means(method="t.test",hide.ns = F,                     
                         comparisons = c(my_comparisons1,my_comparisons2,my_comparisons3),                     
                         label="p.signif",                     
                         bracket.size=0.8,                     
                         tip.length=0,                     
                         size=6) &  
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) &
  facet_wrap(~cellType)
ggsave(p, file = "res08-skin.B_cellType_SHM_ttest.pdf", width = 8, height = 4.5)

options(repr.plot.width = 8, repr.plot.height = 4.5)
p


# Figure 4B
df = subset(Bcell.mut@meta.data, tissue == "PBMC" & cellType %in% c("Naive_B", "Memory_B", "Plasma"))
df$tissue_grade = gsub("PBMC-", "", df$tissue_grade)

my_comparisons1 <- list(c("HC", "PS"))
my_comparisons2 <- list(c("HC", "SS"))
my_comparisons3 <- list(c("PS","SS"))
p = ggplot(df, aes(x = grade, y = mu_freq_seq_r*100)) +
  geom_jitter(aes(color = grade), alpha = 0.6, size = 2) +
  scale_color_brewer(palette = "Accent") +
  stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,geom = 'crossbar', width = 0.3, size = 0.3, color = 'black') + 
  stat_summary(fun.data = function(x) median_hilow(x, 0.5), geom = 'errorbar', width = 0.3, size = 0.3, color = 'black') + 
  labs(x="", y = "% Replacement mutations in BCR V(D)J region") +
  theme_classic() +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(size = 15),
        axis.text = element_text(size = 12))  +
  ggpubr::stat_compare_means(method="wilcox.test",hide.ns = F,                     
                         comparisons = c(my_comparisons1,my_comparisons2,my_comparisons3),                     
                         label="p.signif",                     
                         bracket.size=0.8,                     
                         tip.length=0,                     
                         size=6) &  
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) &
  facet_wrap(~cellType)
ggsave(p, file = "res08-pbmc.B_cellType_SHM.pdf", width = 8, height = 5)

options(repr.plot.width = 8, repr.plot.height = 5)
p

# Figure 4B
df = subset(Bcell.mut@meta.data, tissue == "PBMC" & cellType %in% c("Naive_B", "Memory_B", "Plasma"))
df$tissue_grade = gsub("PBMC-", "", df$tissue_grade)

my_comparisons1 <- list(c("HC", "PS"))
my_comparisons2 <- list(c("HC", "SS"))
my_comparisons3 <- list(c("PS","SS"))
p = ggplot(df, aes(x = grade, y = mu_freq_seq_r*100)) +
  geom_jitter(aes(color = grade), alpha = 0.6, size = 2) +  
  scale_color_brewer(palette = "Accent") +
  stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,geom = 'crossbar', width = 0.3, size = 0.3, color = 'black') + 
  stat_summary(fun.data = function(x) median_hilow(x, 0.5), geom = 'errorbar', width = 0.3, size = 0.3, color = 'black') +  
  labs(x="", y = "% Replacement mutations in BCR V(D)J region") +
  theme_classic() +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(size = 15),
        axis.text = element_text(size = 12))  +
  ggpubr::stat_compare_means(method="t.test",hide.ns = F,                     
                         comparisons = c(my_comparisons1,my_comparisons2,my_comparisons3),                     
                         label="p.signif",                     
                         bracket.size=0.8,                     
                         tip.length=0,                     
                         size=6) &  
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) &
  facet_wrap(~cellType)
ggsave(p, file = "res08-pbmc.B_cellType_SHM_ttest.pdf", width = 8, height = 5)

options(repr.plot.width = 8, repr.plot.height = 5)
p

# Figure S6A
sub = subset(Bcell.mut, tissue == "skin" & cellType %in% c("Memory_B", "Plasma"))
stat = as.data.frame(table(sub$SHM_group, paste0(sub$tissue_grade, "+", sub$cellType)))
stat.prop = plyr::ddply(stat,"Var2", transform, Ratio=Freq/sum(Freq))
stat.prop$Ratio <- stat.prop$Ratio*100
colnames(stat.prop)[1:2] <- c("SHM",  "cellType")
stat.prop$grade = gsub("\\+.*", "", stat.prop$cellType)
stat.prop$cellType = gsub(".*\\+", "", stat.prop$cellType)
stat.prop

my.colors <- c(None="#ffffbf",Low="#74add1",High="#d73027")
p1 = ggplot()+
    geom_bar(data=subset(stat.prop, cellType == "Memory_B"),
             aes(x=grade, y=Ratio,fill=SHM),
             stat = "identity",position = "stack",width=0.7)+
    theme_bw() + 
    scale_fill_manual(values = my.colors) +
    labs(x = "", y = "Fraction of SHM group in Memory_B (%)", title = "Skin") +
    theme(axis.text.x = element_text(angle = 0, vjust = 0.05),
          axis.text = element_text(size = 12),
          axis.title = element_text(size = 15),
          legend.key = element_rect(color = "black") , #legend.spacing.x = unit(1.0, 'cm')
          plot.title = element_text(hjust = 0.5, size = 20),
          plot.margin = unit(c(0,0.5,0.5,0.5), "pt"))
    #coord_cartesian(clip = 'off',ylim = c(-3,103))
    #annotate('text',x=c(1.2,2.2,3.2,4.2,5.2),y=103,label=paste0("p = ", round(pval,digits=3)), size = 3)

p2 = ggplot()+
    geom_bar(data=subset(stat.prop, cellType == "Plasma"),
             aes(x=grade, y=Ratio,fill=SHM),
             stat = "identity",position = "stack",width=0.7)+
    theme_bw() + 
    scale_fill_manual(values = my.colors) +
    labs(x = "", y = "Fraction of SHM group in Plasma (%)", title = "Skin") +
    theme(axis.text.x = element_text(angle = 0, vjust = 0.05),
          axis.text = element_text(size = 12),
          axis.title = element_text(size = 15),
          legend.key = element_rect(color = "black") , #legend.spacing.x = unit(1.0, 'cm')
          plot.title = element_text(hjust = 0.5, size = 20),
          plot.margin = unit(c(0,0.5,0.5,0.5), "pt"))
    #coord_cartesian(clip = 'off',ylim = c(-3,103))
    #annotate('text',x=c(1.2,2.2,3.2,4.2,5.2),y=103,label=paste0("p = ", round(pval,digits=3)), size = 3)
ggsave(p1+p2, file = "res08-skin_SHM_group.pdf", width = 5, height = 5)

options(rerp.plot.width = 5, repr.plot.height = 5)
p1+p2


# Figure S6A
sub = subset(Bcell.mut, tissue == "PBMC" & cellType %in% c("Memory_B", "Plasma"))
stat = as.data.frame(table(sub$SHM_group, paste0(sub$tissue_grade, "+", sub$cellType)))
stat.prop = plyr::ddply(stat,"Var2", transform, Ratio=Freq/sum(Freq))
stat.prop$Ratio <- stat.prop$Ratio*100
colnames(stat.prop)[1:2] <- c("SHM",  "cellType")
stat.prop$grade = gsub("\\+.*", "", stat.prop$cellType)
stat.prop$cellType = gsub(".*\\+", "", stat.prop$cellType)
stat.prop

my.colors <- c(None="#ffffbf",Low="#74add1",High="#d73027")
p1 = ggplot()+
    geom_bar(data=subset(stat.prop, cellType == "Memory_B"),
             aes(x=grade, y=Ratio,fill=SHM),
             stat = "identity",position = "stack",width=0.7)+
    theme_bw() + 
    scale_fill_manual(values = my.colors) +
    labs(x = "", y = "Fraction of SHM group in Memory_B (%)", title = "Skin") +
    theme(axis.text.x = element_text(angle = 0, vjust = 0.05),
          axis.text = element_text(size = 12),
          axis.title = element_text(size = 15),
          legend.key = element_rect(color = "black") , #legend.spacing.x = unit(1.0, 'cm')
          plot.title = element_text(hjust = 0.5, size = 20),
          plot.margin = unit(c(0,0.5,0.5,0.5), "pt"))
    #coord_cartesian(clip = 'off',ylim = c(-3,103))#+ 
    #annotate('text',x=c(1.2,2.2,3.2,4.2,5.2),y=103,label=paste0("p = ", round(pval,digits=3)), size = 3)
p2 = ggplot()+
    geom_bar(data=subset(stat.prop, cellType == "Plasma"),
             aes(x=grade, y=Ratio,fill=SHM),
             stat = "identity",position = "stack",width=0.7)+
    theme_bw() + 
    scale_fill_manual(values = my.colors) +
    labs(x = "", y = "Fraction of SHM group in Plasma (%)", title = "PBMC") +
    theme(axis.text.x = element_text(angle = 0, vjust = 0.05),
          axis.text = element_text(size = 12),
          axis.title = element_text(size = 15),
          legend.key = element_rect(color = "black") , #legend.spacing.x = unit(1.0, 'cm')
          plot.title = element_text(hjust = 0.5, size = 20),
          plot.margin = unit(c(0,0.5,0.5,0.5), "pt"))
    #coord_cartesian(clip = 'off',ylim = c(-3,103))
    #annotate('text',x=c(1.2,2.2,3.2,4.2,5.2),y=103,label=paste0("p = ", round(pval,digits=3)), size = 3)
ggsave(p1+p2, file = "res08-pbmc_SHM_group.pdf", width = 5, height = 5)

options(rerp.plot.width = 5, repr.plot.height = 5)
p1+p2




