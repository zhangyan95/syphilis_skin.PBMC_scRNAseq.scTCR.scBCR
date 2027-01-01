library(AUCell)
library(ggpubr)
library(Seurat)
library(RColorBrewer)
library(ComplexHeatmap)
library(viridis)
library(ggprism)
library(ggpubr)

########## load scRNAseq data of VEC
sc = readRDS("res07-VEC_cellAnno.rds")
sc

options(repr.plot.width = 5, repr.plot.height= 5)
DimPlot(sc, label = T, split.by = "tissue", group.by = "cellType", raster=FALSE)

sub = subset(sc, cellType == "P1")
table(sub$cellType)


######## gene
gene = c( "MMP14","ADAMTS1",  "ADAMTS4", "ADAMTS7", "ADAMTS9",
          "CXCL8", "CX3CL1", "ICAM1", "VCAM1", "SELE", "SELP", "SELL")
# gene = c( "MMP14", "MMP19", "MMP28", "ADAMTS1", "ADAMTS2", "ADAMTS4", "ADAMTS5", "ADAMTS6", "ADAMTS7", "ADAMTS8", "ADAMTS9", "ADAMTS15", 
#          "IL1B", "IL2", "IL4", "IL6", "IL10", "IL13", "IL17A", "IL21", "IL22", "IL23A", "IL36A", "IFNG", "TNF", "TGFB1", "GZMB", "PRF1", 
#          "CXCL3", "CXCL8", "CXCL13", "CCL5", "CX3CL1", "ICAM1", "VCAM1", "SELE", "SELP", "SELL")
length(gene)

my_comparisons1 <- list(c("HC", "PS"))
my_comparisons2 <- list(c("HC", "SS"))
my_comparisons3 <- list(c("PS","SS"))

p = VlnPlot(sub, features = gene, group.by = "grade", ncol = 6, cols = RColorBrewer::brewer.pal(3, "Accent")) &
    stat_compare_means(method="wilcox.test",hide.ns = F,                     
                         comparisons = c(my_comparisons1,my_comparisons2,my_comparisons3),                     
                         label="p.signif",                     
                         bracket.size=0.8,                     
                         tip.length=0,                     
                         size=6) & 
    theme(axis.title.x = element_blank(),        
      axis.text.x = element_text(color = 'black',face = "bold", size = 12, angle = 0, hjust = 0.5, vjust = 0.5),        
      axis.text.y = element_text(color = 'black', face = "bold"),        
      axis.title.y = element_text(color = 'black', face = "bold", size = 15),        
      panel.grid.major = element_blank(),        
      panel.grid.minor = element_blank(),        
      panel.border = element_rect(color="black",size = 1.2, linetype="solid"),        
      panel.spacing = unit(0.12, "cm"),        
      plot.title = element_text(hjust = 0.5, size = 15),        
      legend.position = 'none')  &
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))&   
    # theme_prism(base_size = 10) &
    labs(x = "")
ggsave(p, file = "Fig5F-VEC.P1_gene_expr.pdf", width = 3*6, height = 4*2)
options(repr.plot.width = 3*6, repr.plot.height = 4*2)
p
