library(Seurat)
library(ggplot2)

# ==========================================
# 1. load scTCR
# ==========================================
sc = readRDS("res4.3-skin.pbmc.scTCR_overlap_with_skin.pbmc.NK.T/skin.pbmc.scTCR_overlap_with_skin.pbmc.nk.t.rds")
sc
head(sc, 2)
colnames(sc@meta.data)

tcr = subset(sc@meta.data, cdr3_nt != "NA")
dim(tcr) 

table(tcr$orig.ident)

levels = c("HC23y_skin", "HC28y_skin", "HC35y_skin", 
           "PS1229_skin", "PS527_skin",  "PS602_skin",  
           "SS013_skin", "SS523_skin", "SS612_skin",
           "HC016_PBMC", "HC017_PBMC", "HC020_PBMC", 
           "PS527_PBMC","PS602_PBMC",
           "SS013_PBMC", "SS523_PBMC","SS620_PBMC")

tcr$sample= as.character(tcr$orig.ident)
tcr$sample[ tcr$sample%in% c("SS523_dermis_skin", "SS523_epidermis_skin")] = "SS523_skin"
tcr$sample= factor(tcr$patient, levels = levels)
sum(table(tcr$patient)) == nrow(tcr)

table(tcr$sample)

tcr$patient = gsub("_skin|_PBMC", "", tcr$sample)
sum(table(tcr$patient)) == nrow(tcr)
table(tcr$patient)

lesion.tcr = subset(tcr, tissue == "skin")
dim(lesion.tcr) 
pbmc.tcr = subset(tcr, tissue == "PBMC")
dim(pbmc.tcr) 

# ==========================================
# 2. same cdr3_nt between lesion tcr and pbmc tcr
# ==========================================
t = intersect(lesion.tcr$cdr3_nt,pbmc.tcr$cdr3_nt)
                 
same = intersect(paste0(gsub("skin-", "", lesion.tcr$patient), "_", lesion.tcr$cdr3_nt),
                 paste0(gsub("pbmc-", "", pbmc.tcr$patient), "_", pbmc.tcr$cdr3_nt))
same = data.frame(patient = gsub("_.*", "", same),
                  cdr3_nt = gsub(".*_","", same),
                  same_with_pbmc = "YES")
print("lesion tcr same with pbmc tcr:")
table(same$patient) 

sc$patient = gsub("_.*", "", sc$sample)
table(sc$patient)

####### integrate the same TCR information into the SC metadata
print("intersect(colnames(same cdr3s_nt), colnames(sc@meta.data)):")                
intersect(colnames(same), colnames(sc@meta.data))
meta <- merge(sc@meta.data, same, all.x=T)
dim(meta) 
print("table(meta$same_with_pbmc, meta$patient):")
table(meta$same_with_pbmc, meta$patient)

meta$cell <- factor(meta$barcode, levels = sc$barcode)
meta <- dplyr::arrange(meta, barcode)
table(meta$barcode == sc$barcode)

rownames(meta) <- colnames(sc)
sc@meta.data = meta

sc$same_with_pbmc_patient = as.character(sc$patient)
sc$same_with_pbmc_patient [ is.na(sc$same_with_pbmc)] <- ""
print("sc$same_with_pbmc_patient:")
table(sc$same_with_pbmc_patient)

saveRDS(sc, file = "res4.4-same_clonotype_between_skin_with_pbmc/same_tcr_between_skin_and_pbmc.rds")


# ==========================================
# 3. vis
# ==========================================
##  same cdr3s_nt - umap
library(RColorBrewer)
p <- DimPlot(sc, group.by = "same_with_pbmc_patient", cols = c("lightgrey", brewer.pal(7, "Set1"))) +
     theme_bw() + labs(title = "") +
     theme(panel.grid = element_blank(),
           axis.text = element_blank(),
           axis.title = element_blank(),
           axis.ticks = element_blank())
ggsave(p, file= "res4.4-same_clonotype_between_skin_with_pbmc/same_tcr_between_skin_and_pbmc.pdf", width = 6, height = 5)

options(rerr.plot.width = 6, repr.plot.height = 5)
p


p <- DimPlot(sc, group.by = "same_with_pbmc_patient", cols = c("lightgrey", brewer.pal(7, "Set1")), split.by = "tissue") + 
        labs(title = "")
ggsave(p, file= "res4.4-same_clonotype_between_skin_with_pbmc/same_tcr_between_skin_and_pbmc_split.pdf", width = 6*2, height = 5*1)

options(rerr.plot.width = 6*2, repr.plot.height = 5)
p

table(sc$tissue_grade)

## Figure 3F - shared clonotype between skin and PBMC
sub = subset(sc, tissue_grade == "skin_PS")
p1 <- DimPlot(sub, group.by = "same_with_pbmc", cols = c(brewer.pal(3, "Accent")[2])) + 
      theme_bw()  + labs(y = "skin", title = "PS") +
      theme(panel.grid = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
            axis.title.y = element_text(angle = 90, hjust = 0.5, vjust =  0.5), 
            legend.position = "none", plot.title = element_text(hjust = 0.5, size = 20))

sub = subset(sc, tissue_grade == "skin_SS")
p2 <- DimPlot(sub, group.by = "same_with_pbmc", cols = c(brewer.pal(3, "Accent")[3])) + 
      theme_bw() + labs(title = "SS") +
      theme(panel.grid = element_blank(), axis.text = element_blank(),
            axis.title = element_blank(),axis.ticks = element_blank(),
            legend.position = "none", plot.title = element_text(hjust = 0.5, size = 20))

sub = subset(sc, tissue_grade == "PBMC_PS")
p3 <- DimPlot(sub, group.by = "same_with_pbmc", cols = c(brewer.pal(3, "Accent")[2])) + 
      theme_bw()  + labs(y = "pbmc", title = "") + 
      theme(panel.grid = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
            axis.title.y = element_text(angle = 90, hjust = 0.5, vjust =  0.5), 
            legend.position = "none", plot.title = element_text(hjust = 0.5, size = 20))

sub = subset(sc, tissue_grade == "PBMC_SS")
p4 <- DimPlot(sub, group.by = "same_with_pbmc", cols = c(brewer.pal(3, "Accent")[3])) + 
      theme_bw() + labs(title = "") +
      theme(panel.grid = element_blank(), axis.text = element_blank(),
            axis.title = element_blank(), axis.ticks = element_blank(),
            legend.position = "none", plot.title = element_text(hjust = 0.5, size = 20))

library(patchwork)
p = p1 + p2 + p3 + p4 + plot_layout(ncol = 2, nrow = 2)
ggsave(p, file= "res4.4-same_clonotype_between_skin_with_pbmc/Fig3F-same_tcr_between_skin_and_pbmc_split.grade.pdf", 
       width = 4*2, height = 4*2)

options(rerr.plot.width = 4*2, repr.plot.height = 4*2)
p

table(sc$cellType)

## Figure 3F - shared clonotype between skin and PBMC
sub = subset(sc, tissue_grade == "skin_PS" & cellType != "High_MT")
p1 <- DimPlot(sub, group.by = "same_with_pbmc", cols = c(brewer.pal(3, "Accent")[2])) + 
      theme_bw()  + labs(y = "skin", title = "PS") +
      theme(panel.grid = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
            axis.title.y = element_text(angle = 90, hjust = 0.5, vjust =  0.5), 
            legend.position = "none", plot.title = element_text(hjust = 0.5, size = 20))

sub = subset(sc, tissue_grade == "skin_SS" & cellType != "High_MT")
p2 <- DimPlot(sub, group.by = "same_with_pbmc", cols = c(brewer.pal(3, "Accent")[3])) + 
      theme_bw() + labs(title = "SS") +
      theme(panel.grid = element_blank(), axis.text = element_blank(),
            axis.title = element_blank(),axis.ticks = element_blank(),
            legend.position = "none", plot.title = element_text(hjust = 0.5, size = 20))

sub = subset(sc, tissue_grade == "PBMC_PS" & cellType != "High_MT")
p3 <- DimPlot(sub, group.by = "same_with_pbmc", cols = c(brewer.pal(3, "Accent")[2])) + 
      theme_bw()  + labs(y = "pbmc", title = "") + 
      theme(panel.grid = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
            axis.title.y = element_text(angle = 90, hjust = 0.5, vjust =  0.5), 
            legend.position = "none", plot.title = element_text(hjust = 0.5, size = 20))

sub = subset(sc, tissue_grade == "PBMC_SS" & cellType != "High_MT")
p4 <- DimPlot(sub, group.by = "same_with_pbmc", cols = c(brewer.pal(3, "Accent")[3])) + 
      theme_bw() + labs(title = "") +
      theme(panel.grid = element_blank(), axis.text = element_blank(),
            axis.title = element_blank(), axis.ticks = element_blank(),
            legend.position = "none", plot.title = element_text(hjust = 0.5, size = 20))

library(patchwork)
p = p1 + p2 + p3 + p4 + plot_layout(ncol = 2, nrow = 2)
ggsave(p, file= "res4.4-same_clonotype_between_skin_with_pbmc/Fig3F-same_tcr_between_skin_and_pbmc_split.grade_rm.highMT.pdf", 
       width = 4*2, height = 4*2)

options(rerr.plot.width = 4*2, repr.plot.height = 4*2)
p








