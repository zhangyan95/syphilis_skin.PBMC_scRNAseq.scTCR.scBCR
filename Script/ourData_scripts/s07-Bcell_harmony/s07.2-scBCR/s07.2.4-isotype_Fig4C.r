# Pie chart shows the percentage composition of Ig isotypes in TP patients and healthy controls

library(Seurat)
library(ggplot2)

sc <- readRDS("res4.3-skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell/skin.pbmc.scBCR_overlap_with_skin.pbmc.Bcell.rds")
sc

data = sc@meta.data[, c("barcode", "IGH_c_gene", "tissue", "tissue_grade", "patient", "cellType")]
data <- subset(data, IGH_c_gene != "None")
data$c_gene = data$IGH_c_gene


head(data, 2)

table(data$c_gene)

data = subset(data, c_gene != "")
dim(data)
table(data$c_gene)

######## TP lesion HC, PS, SS: IGH proporation ringplot
library(plyr)
TP.lesion.stat = as.data.frame(table(data$c_gene, data$tissue_grade))
TP.lesion.stat.prop = ddply(TP.lesion.stat,"Var2", transform, Ratio=Freq/sum(Freq))
colnames(TP.lesion.stat.prop)[1:2] <- c("Isotype", "tissue_grade")
head(TP.lesion.stat.prop, 2)
sum(TP.lesion.stat.prop$Ratio)

for(i in 1:length(unique(data$tissue_grade))){
    PS.stat.prop <- subset(TP.lesion.stat.prop, tissue_grade == unique(data$tissue_grade)[i])
    PS.stat.prop$ymax <- cumsum(PS.stat.prop$Ratio)
    PS.stat.prop$ymin <- PS.stat.prop$ymax - PS.stat.prop$Ratio 
    head(PS.stat.prop, 2)
    
    TP_label <- paste0(PS.stat.prop$Isotype, "(", round(PS.stat.prop$Ratio*100,2), "%)")
    TP_label_y <- round(c(0, PS.stat.prop$ymax[-nrow(PS.stat.prop)]) + PS.stat.prop$Ratio/2,2)                   

    p <- ggplot(PS.stat.prop,aes(fill=Isotype,ymax=ymax,ymin=ymin,xmax=5,xmin=3))+ 
      geom_rect()+
      coord_polar(theta = 'y')+
      xlim(c(0,7))+ 
      theme(panel.grid = element_blank(),
            axis.text = element_blank(),
            axis.ticks = element_blank(),
            axis.title = element_blank())+
      scale_fill_brewer(palette = "Set3")+
      annotate("text",x=0,y=0,label=unique(data$tissue_grade)[i],fontface='bold')+
      annotate("text", x= rep(6,length(TP_label)),
               y=TP_label_y,
               label=TP_label)+
      labs(title = '')+theme_void()
    assign(paste0("p", i), p)
}

library(patchwork)
p <- p1 + p2 + p3 + p4 + p5 + p6 + plot_layout(nrow = 2, ncol = 3)
ggsave(p, file = "res4.4-lone_size_ringplot/Fig4C-skin.pbmc.B_isotype_prop_ringplot_HC.PS.SS.pdf", width = 5*3, height = 5*2)

options(repr.plot.width = 5*3, repr.plot.height = 5*2)
p



table(sc$sample)


