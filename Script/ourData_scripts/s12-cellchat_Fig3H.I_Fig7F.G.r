library(Seurat)
library(CellChat)
library(RColorBrewer)
library(ggplot2)
library(ggsci)

packageVersion("CellChat")



####### load scRNAseq data of skin
random = F
population.size = F

sc = readRDS("..//res08-all.cells_secType_v2/skin_secType_rm.mix.rds")
sc

table(sc$tissue_grade)
table(sc$secType)

sc = subset(sc, secType != "Cycling")
sc$secType = factor(sc$secType, levels = setdiff(levels(sc$secType), c("Cycling")))
sum(table(sc$secType)) == ncol(sc)
sc 
table(sc$tissue_grade)
table(sc$secType)

all.secType.level <-  levels(sc$secType)

table(sc$secType, sc$tissue_grade)

######### create CellChatObject
CellChatObject <- function(count_norm, meta_data, cellType_order, species = "human", population.size = FALSE, min.cells = 10){
  library(CellChat)
  # cellchat <- createCellChat(as.matrix(count_norm))
  cellchat <- createCellChat(count_norm)
  cellchat <- addMeta(cellchat, meta = meta_data, meta.name = c("cell","celltype"))
  cellchat <- setIdent(cellchat, ident.use = "celltype", levels = intersect(cellType_order, unique(meta_data$celltype)))

  if(species == "human"){
    CellChatDB <- CellChatDB.human
  } else if (species == "mouse") {
    CellChatDB <- CellChatDB.mouse
  } else { 
    print("Wrong species!") 
  }
  CellChatDB.use <- subsetDB(CellChatDB, search = c("Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"))
  cellchat@DB <- CellChatDB.use
  
  cellchat <- subsetData(cellchat) # subset the expression data of signaling genes for saving computation cost
  # future::plan("multiprocess", workers = 4) # do parallel
  cellchat <- identifyOverExpressedGenes(cellchat) 
  cellchat <- identifyOverExpressedInteractions(cellchat) 
  # cellchat <- projectData(cellchat, PPI.human)  
  if(species == "human"){
    cellchat <- smoothData(cellchat, adj = PPI.human)  
  } else if (species == "mouse") {
    cellchat <- smoothData(cellchat, adj = PPI.mouse) 
  } else { 
      print("Wrong species!") 
  }

  cellchat <- computeCommunProb(cellchat, population.size = population.size)  
  # Filter out the cell-cell communication if there are only few number of cells in certain cell grouintegrate
  cellchat <- filterCommunication(cellchat, min.cells = min.cells)

  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  cellchat@netP$pathways
  head(cellchat@LR$LRsig)
  
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
  return(cellchat)
}

for(gra in unique(sc$tissue_grade)){
  print(paste0("-------------------- ", gra, " ---------------------------"))
  sub <- subset(sc, tissue_grade == gra)
  sub.meta.data = data.frame(cell = colnames(sub), celltype = sub$secType)
  sub.norm = LayerData(sub, assay = "RNA", layer = "data")
  print(dim(sub.norm))  
    
  sub <- CellChatObject(sub.norm, sub.meta.data, all.secType.level, species = "human", population.size, min.cells = 5)
  print("before liftCellChat:")
  print(sub@net$count)
  tmp1 = sub@net$count
  
  sub <- liftCellChat(sub, all.secType.level)
  print("after liftCellChat:")
  print(sub@net$count)
  tmp2 = sub@net$count
  
  # print("before liftCellChat == after liftCellChat:")
  # print(table(tmp1 == tmp2))
  
  save(sub, file = paste0("res1-", gra, "_cellchatObject.RData"))
  assign(gra, sub)
}

HC
PS
SS

list <- list( `HC`, `PS`, `SS`)
names(list) <- c("HC", "PS", "SS")
save(list, file = "res1-group_list_cellcahtObject.RData")
cellchat <- mergeCellChat(list, add.names = names(list), cell.prefix = TRUE)
save(cellchat, file = "res1-group_merge_cellcahtObject.RData")

# extract the relationship between LR pairs and cell types
extract_LR_of_cellType <- function(cellchatObject_grade){
  library(reshape2)
  all_LR_prob <- cellchatObject_grade$prob
  all_LR_pval <- cellchatObject_grade$pval
  d <- dim(all_LR_prob)
  all_LR_prob_pval <- NULL
  for(i in 1:d[3]){
    LR_pval <- all_LR_pval[,,i]
    LR_pval_wide <- melt(LR_pval)
    colnames(LR_pval_wide) <- c("source_cellType", "target_cellType", "pval")
  
    LR_prob <- all_LR_prob[,,i]
    LR_prob_wide <- melt(LR_prob)
    colnames(LR_prob_wide) <- c("source_cellType", "target_cellType", "prob")
  
    LR_prob_pval <- merge(LR_pval_wide, LR_prob_wide, all = F)
  
    all_LR_name <- dimnames(all_LR_prob)[[3]]
    LR_prob_pval$interaction_name <- all_LR_name[i]
  
    all_LR_prob_pval <- rbind(all_LR_prob_pval, LR_prob_pval)
  }  
  return(all_LR_prob_pval)
}

all.res = NULL
for(i in 1:length(cellchat@net)){
  LR.prob.pval <- extract_LR_of_cellType(cellchat@net[[i]])
  # p < 0.05 & prob > 0 ( The communication probability here only represents the interaction strength and is not exactly a probability)
  LR.prob.pval.sig <- subset(LR.prob.pval, pval < 0.05 & prob >0 )
  LR.pathway <- cellchat@LR[[i]]$LRsig
  LR.pathway.cellType <- merge( LR.pathway, LR.prob.pval.sig, all = F, sort= F)
  dim(LR.pathway.cellType)
  LR.pathway.cellType$grade = names(cellchat@net)[i]
  all.res = rbind(all.res, LR.pathway.cellType)
}
all.res <- dplyr::arrange(all.res, source_cellType, target_cellType, pathway_name, interaction_name)
write.csv(all.res, file = "res2-group_lr_info_sig.csv")

colnames(all.res)
colnames(all.res)[31:33]

HC = subset(all.res, grade == "HC")
colnames(HC)[31:33]
colnames(HC)[31:33] = paste0(colnames(HC)[31:33], "_HC")
dim(HC)
PS = subset(all.res, grade == "PS")
colnames(PS)[31:33]
colnames(PS)[31:33] = paste0(colnames(PS)[31:33], "_PS")
dim(PS)
SS = subset(all.res, grade == "SS")
colnames(SS)[31:33]
colnames(SS)[31:33] = paste0(colnames(SS)[31:33], "_SS")
dim(SS)

res.new = merge(HC, PS, all = T, sort = F)
dim(res.new)
res.new = merge(res.new, SS, all = T, sort = F)
dim(res.new)

res.new$prob_HC[is.na(res.new$prob_HC)] = 0
res.new$prob_PS[is.na(res.new$prob_PS)] = 0
res.new$prob_SS[is.na(res.new$prob_SS)] = 0

res.new$max_grade = names(res.new[, c("prob_HC", "prob_PS", "prob_SS")])[
  max.col(res.new[, c("prob_HC", "prob_PS", "prob_SS")], ties.method = "first")
]
write.csv(res.new, file = "res2-group_lr_info_sig_diff.csv")



########## vis: Strength of intercellular interactions under different conditions
load("res1-group_list_cellcahtObject.RData")
load("res1-group_merge_cellcahtObject.RData")

# secType color
kc.levels = c("Basal_KC", "Spinous_KC", "Supraspinous_KC", "Glandular_KC", 
             "Follicular_KC", "Cycling_KC", "Sebocyte")
kc.color = c("#8acc72","#aadbf4", "#caa2f4","#6a3d9a","#4dc2a3", "#1f78b4","#60ae43")
names(kc.color) = kc.levels

melano.color = c('#E5C494',"#CDA975")
names(melano.color) = c("Melano", "Schwann")

fib.color = c("#F5AB5E", "#5F97C6", "#F09496", "#9C9BE9", "#AFC778", "#EFD8B9")
fib.levels = c("FNDC1+_Fib","CRABP1+_Fib", "APOC1+_Fib",  "CLDN1+_Fib","CXCL3+_Fib","Cycling_Fib")
names(fib.color) = fib.levels

smc.color = c('#FCCDE5')
names(smc.color) = c("SMC")

vec.color = c('#FDB462',  "#AB82FF", "#C77CFF","#90EE90","#7CAE00","#00BFC4", "brown")
vec.levels = c("A_VEC", "C1_VEC", "C2_VEC", "P1_VEC", "P2_VEC", "V_VEC", "Cycling_VEC")
names(vec.color) = vec.levels

lec.color = c('#E6AB02')
names(lec.color) = c("LEC")

nkt.color = c("#FFBB78FF", "#98DF8AFF", "#1F77B4FF", "#D62728FF", "#AEC7E8FF", 
          "#FF7F0EFF", "#9EDAE5FF","#FF9896FF",  "#9467BDFF",
          "#2CA02CFF","#C5B0D5FF", "#C49C94FF", 
          "#DBDB8DFF", "#F7B6D2FF", "#E377C2FF")
nkt.levels = c("CD4_naive", "CD4_memory", "CD4_cyto_GZMB", "CD4_Tfh", "Treg", 
               "CD8_naive","CD8_cyto_GZMB", "CD8_cyto_GZMK", "Tex","MAIT", 
               "gdT","NKT", "NK_CD16hi", "NK_CD16di")
names(nkt.color) = nkt.levels

library(ggsci)
Bcell.color = c(pal_npg("nrc", alpha = 0.8)(8)[c( 6,2,5)])
Bcell.levels = c( 'Naive_B', 'Memory_B', 'Plasma')
names(Bcell.color) = Bcell.levels

myel.pbmc.color = as.character(paletteer::paletteer_d("basetheme::clean")[c(1,5,2,4,6,3)])
myel.pbmc.levels = c("cMo",  "ncMo", "cDC", "pDC", "HSPC", "Mega")
names(myel.pbmc.color) = myel.pbmc.levels

myel.skin.color = as.character(paletteer::paletteer_d("basetheme::royal")[c(7,  8, 10, 4, 9,  6, 2, 1,  3, 5)])
myel.skin.levels = c("IL1B+_Mac", "C1QB+_Mac", "FLOR2+_Mac",  "pDC","cDC1", "cDC2", "migDC","LC","Neutrophil","Mast")
names(myel.skin.color) = myel.skin.levels

all.celltype.color = c(kc.color, melano.color , fib.color, smc.color, vec.color,lec.color, nkt.color, Bcell.color, myel.skin.color)
all.celltype.color




####### KC - Fib
source.choose = c("CRABP1+_Fib")
target.choose = c("Basal_KC")

# Figure 7F
pdf("Fig7F-skin_CRABP1.Fib_to_Basal.KC_dotplot.pdf", width = 5, height = 15)
    p <- netVisual_bubble(
      cellchat,
      comparison = c(1, 3),
      sources.use = source.choose,
      targets.use = target.choose,
      max.dataset = 3,
      angle.x = 45,
      remove.isolate = TRUE
    )
    print(p)
dev.off()

pairLR.use = data.frame(interaction_name = c(# "FGF2_FGFR2", "FGF2_FGFR3", 
                                             # "MDK_NCL", "MDK_SDC1", "MDK_SDC4", "PTN_NCL", "PTN_SDC1", 
                                             "PTN_SDC4", "LGALS9_CD44", "APP_CD74", 
                                             "PTN_PTPRZ1_SDC4", "PPIA_BSG",
                                             "CD99 − CD99", "JAM3 − F11R", "MPZL1 − MPZL1",
                                             "TNFSF12_TNFRSF12A",
                                             "COL1A1_ITGA2_ITGB1", "COL1A1_ITGA3_ITGB1", 
                                             "LAMA2_ITGA6_ITGB1", "LAMA2_ITGA6_ITGB4", "LAMA2_ITGA2_ITGB1", "LAMA2_ITGA3_ITGB1",
                                             "FN1_ITGA3_ITGB1", "FN1_ITGAV_ITGB1",
                                             "MIF_CD74_CD44", "THBS1_CD47", "THBS2_CD47", "THBS1_ITGA3_ITGB1", "THBS2_ITGA3_ITGB1"))
pdf(paste0("Fig7F-CRABP1.Fib_to_Basal.KC_circle_increasing.in.SS.pdf"), width = 10, height= 5)
    netVisual_chord_gene(list[[1]], 
                        sources.use = c("CRABP1+_Fib"),
                        targets.use = c("Basal_KC"), 
                        pairLR.use = pairLR.use,
                        color.use = all.celltype.color,
                        lab.cex = 1, title.name = names(list)[1])
    netVisual_chord_gene(list[[3]],  
                        sources.use = c("CRABP1+_Fib"),
                        targets.use = c("Basal_KC"), 
                        pairLR.use = pairLR.use,
                        color.use = all.celltype.color,
                        lab.cex = 1, title.name = names(list)[3])
dev.off()

##### Figure 7G
pdf("Fig7G-Basal.KC_to_CRABP1.Fib_dotplot.pdf", width = 4, height = 5)
    p <- netVisual_bubble(
      cellchat,
      comparison = c(1, 3),
      sources.use = target.choose,
      targets.use = source.choose,
      max.dataset = 3,
      angle.x = 45,
      remove.isolate = TRUE
    )
    print(p)
dev.off()

pairLR.use = data.frame(interaction_name = c("MIF_CD74_CD44", 
                                            "MIF_ACKR3", "NECTIN1_CADM3",
                                            "AREG_EGFR", "CD55_ADGRE5", "HBEGF_EGFR", "IGFBP3_TMEM219", 
                                             "JAG1_NOTCH2", "LAMA3_CD44", "LAMC2_CD44", "MPZL1_MPZL1", "NAMPT_ITGA5_ITGB1", 
                                             "PLAU_PLAUR","SDC1_ADGRA2", 
                                             "SEMA3C_NRP1_PLXNA4", "SEMA3C_PLXND1", "TENM2_ADGRL2", 
                                             "TGFB1_ACVR1_TGFBR1", "TGFB1_TGFBR1_TGFBR2"
                                            )) 
pdf(paste0("Fig7G-Basal.KC_to_CRABP1.Fib_circle_increasing.in.SS.pdf"), width = 10, height= 5)
    netVisual_chord_gene(list[[1]], 
                        sources.use = c("Basal_KC"),
                        targets.use =  c("CRABP1+_Fib"),
                        pairLR.use = pairLR.use,
                        color.use = all.celltype.color,
                        lab.cex = 1, title.name = names(list)[1])
    netVisual_chord_gene(list[[3]],  
                        sources.use = c("Basal_KC"), 
                        targets.use = c("CRABP1+_Fib"),
                        pairLR.use = pairLR.use,
                        color.use = all.celltype.color,
                        lab.cex = 1, title.name = names(list)[3])
dev.off()


######### Mac/DC → NK/Tcyto
source.choose = c("IL1B+_Mac", "C1QB+_Mac", "FLOR2+_Mac", "pDC", "cDC1", "cDC2", "migDC", "LC")
target.choose = c("NK_CD16hi", "NK_CD16di", "CD4_cyto_GZMB", "CD8_cyto_GZMB", "CD8_cyto_GZMK")

### Figure 3H
count.max <- getMaxWeight(list, attribute = c("idents","count"))
pdf("Fig3H-skin_Dc.Mac_NK.Tcyto_circle_count.pdf", width = 5*3, height = 5)
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(list)) {
  netVisual_circle(list[[i]]@net$count, sources.use = source.choose, targets.use = target.choose,
                   remove.isolate = T, arrow.size = 1, color.use  = all.celltype.color, edge.label.cex = 1,
                   weight.scale = T, label.edge= T, edge.weight.max = count.max[2], 
                   edge.width.max = 12, title.name = paste0("Number of interactions - ", names(list)[i]))
}
dev.off()

### Figure 3I
pdf("res3-skin_FCGR3A.mac_NK.Tcyto_dotplot.pdf", width = 5, height = 10)
    p <- netVisual_bubble(
      cellchat,
      comparison = c(1,2,3),
      sources.use = "FCGR3A+_Mac",
      targets.use = target.choose,
      color.text = RColorBrewer::brewer.pal(3, "Accent"),  
      angle.x = 90,
     # color.heatmap = c("viridis"),
      remove.isolate = F
    ) + scale_color_distiller(palette = "PuOr")
    print(p)
dev.off()


