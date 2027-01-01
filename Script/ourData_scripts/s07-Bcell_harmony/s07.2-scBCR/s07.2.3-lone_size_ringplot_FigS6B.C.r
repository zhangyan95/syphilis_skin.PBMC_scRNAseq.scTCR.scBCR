# Figure S7E and F from Neoantigen-specific CD4+ T cells in human melanoma have diverse differentiation states and correlate with CD8+ T cell, macrophage, and B cell function


library(Seurat)
library(ggplot2)
library(dplyr)
library(RColorBrewer)

skin.pbmc.B <- readRDS("res4.3-skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell/skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell.rds")
skin.pbmc.B

# Figure S6C
skin.pbmc.B$clonal_expansion = skin.pbmc.B$cdr3_nt_freq_in_patient
skin.pbmc.B$clonal_expansion [ is.na(skin.pbmc.B$clonal_expansion)] = 0
table(skin.pbmc.B$clonal_expansion)
# Figure S7E: clone size umap
color1 = brewer.pal(9, "YlOrRd")
color2 = brewer.pal(9, "PuBu")
featurePlotCols= c("lightgrey",color2[4:7], color1[c(2,4,5, 8, 9)])
# featurePlotCols=c("lightgrey", "#FCBBA1", "#FC9272", "#FB6A4A", "#ffeda0","#fd8d3c","#e31a1c", "#bd0026","#800026")

p <- DimPlot(skin.pbmc.B, reduction="umap", group.by = "clonal_expansion", cols = featurePlotCols) + 
    theme(axis.line = element_line(arrow = arrow(type = "closed")),
          axis.title.x = element_text(hjust = 0, size = 8),
          axis.title.y = element_text(hjust = 0, size = 8)) +
    theme_void()+
    labs(title = "") +
    scale_x_continuous(breaks = NULL) +
    scale_y_continuous(breaks = NULL) 
dir.create("res4.4-lone_size_ringplot")
ggsave(p, file = "./res4.4-lone_size_ringplot/FigS6C-skin.pbmc.B_scBCR_clonal_expansion.pdf", width = 5, height = 5)

options(repr.plot.width = 5, repr.plot.height =5)
p


##################### clone size proportion of each subpopulation
for(site in c("PBMC", "skin")){
  sub = subset(skin.pbmc.B, tissue == site)
  sub$grade = gsub("pbmc-|skin-", "", sub$grade)
  stat = as.data.frame(table(paste0(sub$cellType, "-", sub$grade), sub$clonal_expansion))
  prop = plyr::ddply(stat,"Var2", transform, Ratio=Freq/sum(Freq))
  colnames(prop)[1:2] <- c("cellType", "clone size")
  prop
  prop$cellType <- factor(prop$cellType, levels = c(paste0("Naive_B-", c("HC", "PS", "SS")),
                                                    paste0("Memory_B-", c("HC", "PS", "SS")),
                                                    paste0("Plasma-", c("HC", "PS", "SS"))))
  p <- ggplot(prop,aes(x=cellType,y=Ratio,fill=`clone size`))+
            geom_bar(stat="identity",position = "fill", width = 0.5)+ 
            theme_bw()+
            theme(axis.text.x = element_text( hjust=0.5, vjust=0.5)) + # angle=90,
            scale_y_continuous(labels = scales::percent) +
            scale_fill_brewer(palette = "Paired") +
            labs(x = "", y = "Percent") +
            theme(#plot.title = element_text(hjust = 0.5),
                  axis.ticks.x = element_blank(),
                  axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
  ggsave(p, file = paste0("./res4.4-lone_size_ringplot/", site, "_label_clone.size_prop.pdf"), width = 5, height = 5)    
}


# Figure S6B
  skin.pbmc.B$patient = factor(skin.pbmc.B$patient, levels = unique(skin.pbmc.B$patient))

  stat = as.data.frame(table(skin.pbmc.B$patient, skin.pbmc.B$clonal_expansion))
  prop = plyr::ddply(stat,"Var2", transform, Ratio=Freq/sum(Freq))
  colnames(prop)[1:2] <- c("cellType", "clone size")
  head(prop, 2)

  p <- ggplot(prop,aes(x=cellType,y=Ratio,fill=`clone size`))+
            geom_bar(stat="identity",position = "fill", width = 0.5)+ 
            theme_bw()+
            theme(axis.text.x = element_text( hjust=0.5, vjust=0.5)) + # angle=90,
            scale_y_continuous(labels = scales::percent) +
            scale_fill_brewer(palette = "Paired") +
            labs(x = "", y = "Percent") +
            theme(#plot.title = element_text(hjust = 0.5),
                  axis.ticks.x = element_blank(),
                  axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
  ggsave(p, file = paste0("./res4.4-lone_size_ringplot/FigS6B-sample_label_clone.size_prop.pdf"), width = 8, height = 5) 

options(repr.plot.width =8, repr.plot.height = 5)
p


