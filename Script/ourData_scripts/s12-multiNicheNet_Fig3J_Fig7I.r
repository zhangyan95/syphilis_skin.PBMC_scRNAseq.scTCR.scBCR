############################################################
## MultiNicheNet condition-specific celltype analysis
## HC vs PS vs SS
##
## Following the official vignette:
## condition_specific_celltype_MISC.Rmd
##
## Focus:
## 1. FCGR3A+_Mac -> CD4/CD8 cytotoxic T and NK
## 2. CRABP1+_Fib -> Basal_KC
## 3. Basal_KC -> CRABP1+_Fib
##
## Seurat object: sc
## Metadata:
##   orig.ident
##   cellType
############################################################



library(SeuratObject)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(dplyr)
library(tibble)
library(ggplot2)
library(nichenetr)
library(multinichenetr)
library(patchwork)
library(RColorBrewer)
library(magrittr)


############################ Load NicheNet ligand-receptor network and ligand-target matrix
organism <- "human"
network_path <- "/mnt/dfc_data1/home/zhangyan/code/scRNA-seq/6-cell_communication/multiNicheNet/Data/lr_network_human_allInfo_30112033.rds"
matrix_path <- "/mnt/dfc_data1/home/zhangyan/code/scRNA-seq/6-cell_communication/multiNicheNet/Data/ligand_target_matrix_nsga2r_final.rds"

## Load ligand-receptor network
lr_network_all <- readRDS(network_path) %>%
  mutate(
    ligand = convert_alias_to_symbols(ligand, organism = organism),
    receptor = convert_alias_to_symbols(receptor, organism = organism))

lr_network_all <- lr_network_all %>%
  mutate(ligand = make.names(ligand), receptor = make.names(receptor))

lr_network <- lr_network_all %>%
  distinct(ligand, receptor)

## Load ligand-target matrix
ligand_target_matrix <- readRDS(matrix_path)
colnames(ligand_target_matrix) <- colnames(ligand_target_matrix) %>% 
  convert_alias_to_symbols(organism = organism) %>% make.names()

rownames(ligand_target_matrix) <- rownames(ligand_target_matrix) %>%
  convert_alias_to_symbols(organism = organism) %>% make.names()

lr_network <- lr_network %>% filter(ligand %in% colnames(ligand_target_matrix))
ligand_target_matrix <- ligand_target_matrix[, lr_network$ligand %>% unique()]

########################### Read in SingleCellExperiment object
sc = readRDS("res08-all.cells_secType/skin_secType_rm.mix.rds")
sc
head(sc, 2)

sc$sample = factor(sc$sample, levels = intersect(levels(sc$sample), unique(sc$sample)))
sum(table(sc$sample)) == ncol(sc)
table(sc$sample)
table(sc$grade)
sum(table(sc$grade)) == ncol(sc)
table(sc$secType)
sum(table(sc$secType)) == ncol(sc)
## Convert Seurat to SingleCellExperiment
sce <- Seurat::as.SingleCellExperiment(sc, assay = "RNA")
## Convert gene aliases to official gene symbols and make gene names syntactically valid.
sce <- alias_to_symbol_SCE(sce, "human") %>% makenames_SCE()
SummarizedExperiment::colData(sce)$sample = SummarizedExperiment::colData(sce)$sample %>% make.names()
SummarizedExperiment::colData(sce)$grade = SummarizedExperiment::colData(sce)$grade %>% make.names()
SummarizedExperiment::colData(sce)$secType = SummarizedExperiment::colData(sce)$secType %>% make.names()


############################### Prepare MultiNicheNet analysis settings
##### Define group, sample, celltype IDs, covariates and batches
sample_id <- "sample"
group_id <- "grade"
celltype_id <- "secType"

covariates <- NA
batches <- NA

# Define contrasts of interest
contrasts_oi <- c("'PS-HC','SS-HC'")
contrast_tbl <- tibble(
  contrast = c("PS-HC", "SS-HC"),
  group = c("PS", "SS"))

# Define sender and receiver cell types of interest
senders_oi = SummarizedExperiment::colData(sce)[,celltype_id] %>% unique()
receivers_oi = SummarizedExperiment::colData(sce)[,celltype_id] %>% unique()

## Check whether all requested cell types exist
celltypes_available <- SummarizedExperiment::colData(sce)[, celltype_id] %>% unique()
print(celltypes_available)

## Continue with the selected sender and receiver cell types
sce <- sce[ , SummarizedExperiment::colData(sce)[ , celltype_id] %in% c(senders_oi, receivers_oi)]

SummarizedExperiment::colData(sce)[, celltype_id] %>% unique()
length(SummarizedExperiment::colData(sce)[, celltype_id] %>% unique())



################################## Running the MultiNicheNet core analysis
##### Cell-type filtering: Determine which cell types are sufficiently present
## Official recommendation:
## min_cells = 10 generally
## min_cells = 5 for several low-abundance cell types of interest
min_cells <- 5
abundance_info <- get_abundance_info(
  sce = sce,
  sample_id = sample_id, group_id = group_id, celltype_id = celltype_id,
  min_cells = min_cells,
  senders_oi = senders_oi, receivers_oi = receivers_oi,
  batches = batches
)
## Inspect abundance plot
p = abundance_info$abund_plot_sample
ggsave(p, filename = "./res10-all.cells_secType_MultiNicheNet/res01-abundance_plot_sample.pdf", 
       width = 3*3,  height = 40)

options(repr.plot.width = 3*3, repr.plot.height = 40)
p

### Cell-type filtering based on abundance information
sample_group_celltype_df = abundance_info$abundance_data %>% 
  filter(n > min_cells) %>% 
  ungroup() %>% 
  distinct(sample_id, group_id) %>% 
  cross_join(
    abundance_info$abundance_data %>% 
      ungroup() %>% 
      distinct(celltype_id)
    ) %>% 
  arrange(sample_id)

abundance_df = sample_group_celltype_df %>% left_join(
  abundance_info$abundance_data %>% ungroup()
  )

abundance_df$n[is.na(abundance_df$n)] = 0
abundance_df$keep[is.na(abundance_df$keep)] = FALSE
abundance_df_summarized = abundance_df %>% 
  mutate(keep = as.logical(keep)) %>% 
  group_by(group_id, celltype_id) %>% 
  summarise(samples_present = sum((keep)))

celltypes_absent_one_condition = abundance_df_summarized %>% 
  filter(samples_present == 0) %>% pull(celltype_id) %>% unique() 
# find truly condition-specific cell types by searching for cell types 
# truely absent in at least one condition

celltypes_present_one_condition = abundance_df_summarized %>% 
  filter(samples_present >= 2) %>% pull(celltype_id) %>% unique() 
# require presence in at least 2 samples of one group so 
# it is really present in at least one condition

condition_specific_celltypes = intersect(
  celltypes_absent_one_condition, 
  celltypes_present_one_condition)

total_nr_conditions = SummarizedExperiment::colData(sce)[,group_id] %>% 
  unique() %>% length() 

absent_celltypes = abundance_df_summarized %>% 
  filter(samples_present < 2) %>% 
  group_by(celltype_id) %>% 
  count() %>% 
  filter(n == total_nr_conditions) %>% 
  pull(celltype_id)
  
print("condition-specific celltypes:")
print(condition_specific_celltypes)
print("absent celltypes:")
print(absent_celltypes)

##### Keep condition-specific cell types
analyse_condition_specific_celltypes <- TRUE
if (analyse_condition_specific_celltypes == TRUE) {
  senders_oi <- senders_oi %>% setdiff(absent_celltypes)
  receivers_oi <- receivers_oi %>% setdiff(absent_celltypes)
} else {
  senders_oi <- senders_oi %>%
    setdiff(union(absent_celltypes, condition_specific_celltypes))
  receivers_oi <- receivers_oi %>%
    setdiff(union(absent_celltypes, condition_specific_celltypes))
}

sce <- sce[ , SummarizedExperiment::colData(sce)[, celltype_id] %in% c(senders_oi, receivers_oi)]

##### Gene filtering: Determine which genes are sufficiently expressed
min_sample_prop <- 0.50
fraction_cutoff <- 0.05

frq_list <- get_frac_exprs(
  sce = sce,
  sample_id = sample_id, celltype_id = celltype_id, group_id = group_id,
  batches = batches,
  min_cells = min_cells,
  fraction_cutoff = fraction_cutoff, min_sample_prop = min_sample_prop)
## Keep genes expressed in at least one cell type
genes_oi <- frq_list$expressed_df %>% filter(expressed == TRUE) %>% pull(gene) %>% unique()
sce <- sce[ genes_oi, ]

##### Pseudobulk expression calculation
abundance_expression_info <- process_abundance_expression_info(
  sce = sce,
  sample_id = sample_id, group_id = group_id, celltype_id = celltype_id,
  min_cells = min_cells,
  senders_oi = senders_oi, receivers_oi = receivers_oi,
  lr_network = lr_network,
  batches = batches,
  frq_list = frq_list,
  abundance_info = abundance_info)

## Inspect pseudobulk expression
head(abundance_expression_info$celltype_info$pb_df)
head(abundance_expression_info$celltype_info$pb_df_group, 2)
head(abundance_expression_info$sender_receiver_info$pb_df, 2)
head(abundance_expression_info$sender_receiver_info$pb_df_group, 2)

##### Differential expression analysis
DE_info <- get_DE_info(
  sce = sce,
  sample_id = sample_id, group_id = group_id, celltype_id = celltype_id,
  batches = batches, covariates = covariates,
  contrasts_oi = contrasts_oi,
  min_cells = min_cells,
  expressed_df = frq_list$expressed_df)
## Inspect DE results
head(DE_info$celltype_de$de_output_tidy)
p = DE_info$hist_pvals
ggsave(p, filename = "./res10-all.cells_secType_MultiNicheNet/res02-DE_pvalue_histogram.pdf", 
       width = 40, height = 8)
options(repr.plot.width = 40, repr.plot.height = 8)
p

## Use regular p-values as in the official example
empirical_pval <- FALSE
if (empirical_pval == TRUE) {
  DE_info_emp <- get_empirical_pvals(DE_info$celltype_de$de_output_tidy)
  celltype_de <- DE_info_emp$de_output_tidy_emp %>% select(-p_val, -p_adj) %>%
    rename(p_val = p_emp, p_adj = p_adj_emp)
} else {
  celltype_de <- DE_info$celltype_de$de_output_tidy
}

##### Combine DE information for sender and receiver
sender_receiver_de <- combine_sender_receiver_de(
  sender_de = celltype_de,
  receiver_de = celltype_de,
  senders_oi = senders_oi,
  receivers_oi = receivers_oi,
  lr_network = lr_network
)
head(sender_receiver_de)

##### Ligand activity prediction
## Define DE thresholds
logFC_threshold <- 0.50
p_val_threshold <- 0.05
p_val_adj <- FALSE

# Assess geneset/background ratios
geneset_assessment <- contrast_tbl$contrast %>%
  lapply(
    process_geneset_data,
    celltype_de, logFC_threshold, p_val_adj, p_val_threshold
  ) %>%
  bind_rows()
geneset_assessment

## Also assess adjusted p-value results, as in official example
geneset_assessment_adjustedPval <- contrast_tbl$contrast %>%
  lapply(
    process_geneset_data,
    celltype_de, logFC_threshold, p_val_adj = TRUE, p_val_threshold
  ) %>%
  bind_rows()
geneset_assessment_adjustedPval

# Perform ligand activity and ligand-target inference
top_n_target <- 250
verbose <- TRUE
cores_system <- 8
n.cores <- min(cores_system, celltype_de$cluster_id %>% unique() %>% length())

ligand_activities_targets_DEgenes <- suppressMessages(suppressWarnings(
      get_ligand_activities_targets_DEgenes(
        receiver_de = celltype_de,
        receivers_oi = intersect(receivers_oi, celltype_de$cluster_id %>% unique()),
        ligand_target_matrix = ligand_target_matrix,
        logFC_threshold = logFC_threshold,
        p_val_threshold = p_val_threshold,
        p_val_adj = p_val_adj,
        top_n_target = top_n_target,
        verbose = verbose,
        n.cores = n.cores
      )
    )
  )
head(ligand_activities_targets_DEgenes$ligand_activities, )


##### Prioritization
ligand_activity_down <- FALSE
sender_receiver_tbl <- sender_receiver_de %>% distinct(sender, receiver)
metadata_combined <- SummarizedExperiment::colData(sce) %>% tibble::as_tibble()

if (!is.na(batches)) {
  grouping_tbl <- metadata_combined[, c(sample_id, group_id, batches)] %>%
    tibble::as_tibble() %>% distinct()
  colnames(grouping_tbl) <- c("sample", "group", batches)
} else {
  grouping_tbl <- metadata_combined[, c(sample_id, group_id)] %>%
    tibble::as_tibble() %>% distinct()
  colnames(grouping_tbl) <- c("sample", "group")
}

prioritization_tables <- suppressMessages(generate_prioritization_tables(
    sender_receiver_info = abundance_expression_info$sender_receiver_info,
    sender_receiver_de = sender_receiver_de,
    ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
    contrast_tbl = contrast_tbl,
    sender_receiver_tbl = sender_receiver_tbl,
    grouping_tbl = grouping_tbl,
    scenario = "regular", # all prioritization criteria will be weighted equally
    fraction_cutoff = fraction_cutoff,
    abundance_data_receiver = abundance_expression_info$abundance_data_receiver,
    abundance_data_sender = abundance_expression_info$abundance_data_sender,
    ligand_activity_down = ligand_activity_down
  )
)
## Inspect group-based prioritization results
head(prioritization_tables$group_prioritization_tbl)


##### Across-samples expression correlation
lr_target_prior_cor <- lr_target_prior_cor_inference(
  receivers_oi = prioritization_tables$group_prioritization_tbl$receiver %>% unique(),
  abundance_expression_info = abundance_expression_info,
  celltype_de = celltype_de,
  grouping_tbl = grouping_tbl,
  prioritization_tables = prioritization_tables,
  ligand_target_matrix = ligand_target_matrix,
  logFC_threshold = logFC_threshold,
  p_val_threshold = p_val_threshold,
  p_val_adj = p_val_adj
)

##### Save regular MultiNicheNet output
multinichenet_output <- list(
  celltype_info = abundance_expression_info$celltype_info,
  celltype_de = celltype_de,
  sender_receiver_info = abundance_expression_info$sender_receiver_info,
  sender_receiver_de = sender_receiver_de,
  ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
  prioritization_tables = prioritization_tables,
  grouping_tbl = grouping_tbl,
  lr_target_prior_cor = lr_target_prior_cor
)
multinichenet_output <- make_lite_output(multinichenet_output)

save = FALSE
if(save == TRUE){
  saveRDS(multinichenet_output, file = "res10-all.cells_secType_MultiNicheNet/resmultinichenet_output_regular.rds")
}




##################### Condition-specificity workflow mode A: Investigating condition-specific SENDER cell types
##### Add interactions involving condition-specific senders
prioritization_tables_with_condition_specific_celltype_sender <- prioritize_condition_specific_sender(
  abundance_info = abundance_info,
  abundance_expression_info = abundance_expression_info,
  condition_specific_celltypes = condition_specific_celltypes,
  grouping_tbl = grouping_tbl,
  fraction_cutoff = fraction_cutoff,
  contrast_tbl = contrast_tbl,
  sender_receiver_de = sender_receiver_de,
  lr_network = lr_network,
  ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
  scenario = "regular",
  ligand_activity_down = FALSE
)
## Inspect all results
head(prioritization_tables_with_condition_specific_celltype_sender$group_prioritization_tbl)

## Specifically inspect condition-specific sender cell types
prioritization_tables_with_condition_specific_celltype_sender$group_prioritization_tbl %>% 
  filter(sender %in% condition_specific_celltypes) %>% head()


#######################  Condition-specificity workflow mode B: Investigating condition-specific RECEIVER cell types
##### Add interactions involving condition-specific receivers
prioritization_tables_with_condition_specific_celltype_receiver <-
  prioritize_condition_specific_receiver(
    abundance_info = abundance_info,
    abundance_expression_info = abundance_expression_info,
    condition_specific_celltypes = condition_specific_celltypes,
    grouping_tbl = grouping_tbl,
    fraction_cutoff = fraction_cutoff,
    contrast_tbl = contrast_tbl,
    sender_receiver_de = sender_receiver_de,
    lr_network = lr_network,
    ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
    scenario = "regular",
    ligand_activity_down = FALSE
  )
## Inspect all resul
head(prioritization_tables_with_condition_specific_celltype_receiver$group_prioritization_tbl)

## Specifically inspect condition-specific receiver cell types
prioritization_tables_with_condition_specific_celltype_receiver$group_prioritization_tbl %>%
  filter(receiver %in% condition_specific_celltypes) %>% head()

########################## Combine condition-specific workflows with regular one
combined_prioritization_tables <- list(
  group_prioritization_tbl = bind_rows(
    prioritization_tables_with_condition_specific_celltype_receiver$group_prioritization_tbl %>% filter(receiver %in% condition_specific_celltypes),
    prioritization_tables_with_condition_specific_celltype_sender$group_prioritization_tbl %>% filter(sender %in% condition_specific_celltypes)
  ) %>%
    bind_rows(prioritization_tables$group_prioritization_tbl) %>% 
    arrange(-prioritization_score) %>%
    distinct()
)

## Inspect combined results
head(combined_prioritization_tables$group_prioritization_tbl)
## Inspect condition-specific interactions
combined_prioritization_tables$group_prioritization_tbl %>%
  filter(sender %in% condition_specific_celltypes | receiver %in% condition_specific_celltypes) %>% head()

table(combined_prioritization_tables$group_prioritization_tbl$sender)
table(combined_prioritization_tables$group_prioritization_tbl$receiver)
head(combined_prioritization_tables$group_prioritization_tbl)


#################### Add condition-specific prioritization tables: to saved MultiNicheNet output
multinichenet_output <- list(
  celltype_info = abundance_expression_info$celltype_info,
  celltype_de = celltype_de,
  sender_receiver_info = abundance_expression_info$sender_receiver_info,
  sender_receiver_de = sender_receiver_de,
  ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
  prioritization_tables = prioritization_tables,
  prioritization_tables_with_condition_specific_celltype_sender = prioritization_tables_with_condition_specific_celltype_sender,
  prioritization_tables_with_condition_specific_celltype_receiver = prioritization_tables_with_condition_specific_celltype_receiver,
  combined_prioritization_tables = combined_prioritization_tables,
  grouping_tbl = grouping_tbl,
  lr_target_prior_cor = lr_target_prior_cor
)
multinichenet_output <- make_lite_output_condition_specific( multinichenet_output)

save = TRUE
if(save == TRUE){
  saveRDS(multinichenet_output, paste0("./res10-all.cells_secType_MultiNicheNet/multinichenet_output_with_condition_specific_celltypes.rds"))

}
save.image("./res10-all.cells_secType_MultiNicheNet/image.RData")





###################### Visualizations
### Fig3J - FCAG3A Mac → Cyto T, NK
table(multinichenet_output$combined_prioritization_tables$group_prioritization_tbl$receiver)
prioritized_tbl_oi_all = get_top_n_lr_pairs(multinichenet_output$combined_prioritization_tables, 
                                            top_n = 50, 
                                            groups_oi = c("PS", "SS"),
                                            senders_oi = c("FCGR3A._Mac"),
                                            receivers_oi = c("CD4_cyto_GZMB","CD8_cyto_GZMK", 
                                                             "CD8_cyto_GZMB", "NK_CD16hi", "NK_CD16di"),
                                            rank_per_group = T)
dim(prioritized_tbl_oi_all)
head(prioritized_tbl_oi_all)

senders_receivers = union(prioritized_tbl_oi_all$sender %>% unique(), prioritized_tbl_oi_all$receiver %>% unique()) %>% sort()
senders_receivers

fac_lev <- c('FCGR3A._Mac','CD8_cyto_GZMB','CD8_cyto_GZMK',"NK_CD16hi", "NK_CD16di")
# ct.cols <- c('#df65b0', '#f1b6da','#addd8e','#41ab5d', 
#              "#807dba", "#9970ab", "#b2abd2", "#bf812d",
#              '#ccebc5', '#b3de69')
ct.cols <- c('#EF7215FF', "#9EDAE5FF","#FF9896FF","#F7B6D2FF", "#E377C2FF") # "#1F77B4FF",
names(ct.cols) <- fac_lev

colors_sender = ct.cols[match(senders_receivers, names(ct.cols))]
colors_sender = colors_sender[order(match(names(colors_sender), fac_lev))]
colors_sender = colors_sender[1]
colors_sender

colors_receiver = ct.cols[match(c("CD8_cyto_GZMB","CD8_cyto_GZMK","NK_CD16hi", "NK_CD16di"), names(ct.cols))]
colors_receiver = colors_receiver[order(match(names(colors_receiver), fac_lev))]
#RColorBrewer::brewer.pal(n = length(senders_receivers), name = 'Spectral') %>% magrittr::set_names(senders_receivers)
colors_receiver


prioritized_tbl_oi <- prioritized_tbl_oi_all %>% dplyr::slice(1:50) 

prioritized_tbl_oi$sender <- factor(prioritized_tbl_oi$sender, levels = names(colors_sender))
prioritized_tbl_oi$receiver <- factor(prioritized_tbl_oi$receiver, levels = names(colors_receiver))


circos_list = make_circos_group_comparison(prioritized_tbl_oi_all, colors_sender, colors_receiver)
pdf(file = "Fig3J-Top50_L_R_pairs_PS.vs.HC_SS.vs.HC_FCGR3A.Mac_cytoT.NK.pdf", 
    height = 8, width = 8, useDingbats = F)
circos_list = make_circos_group_comparison(prioritized_tbl_oi_all, colors_sender, colors_receiver)
dev.off()





### Fig7I - basal Fib → CRBP1+ FIb
prioritized_tbl_oi_all = get_top_n_lr_pairs(multinichenet_output$combined_prioritization_tables, 
                                            top_n = 50, 
                                            groups_oi = c("PS", "SS"),
                                            senders_oi = c("Basal_KC"),
                                            receivers_oi = c("CRABP1._Fib"),
                                            rank_per_group = T)
dim(prioritized_tbl_oi_all)
head(prioritized_tbl_oi_all)

senders_receivers = union(prioritized_tbl_oi_all$sender %>% unique(), prioritized_tbl_oi_all$receiver %>% unique()) %>% sort()
senders_receivers

fac_lev <- c("Basal_KC","CRABP1._Fib")
# ct.cols <- c('#df65b0', #'#f1b6da','#addd8e','#41ab5d', 
#              "#807dba", "#9970ab", "#b2abd2", "#bf812d",
#              '#ccebc5', '#b3de69')[1:2]
ct.cols <- c("#8acc72",  "#5F97C6")
names(ct.cols) <- fac_lev

colors_sender = ct.cols[match(senders_receivers, names(ct.cols))]
colors_sender = colors_sender[order(match(names(colors_sender), fac_lev))]
colors_sender = colors_sender[1]
colors_sender

colors_receiver = ct.cols[match(c("CRABP1._Fib"), names(ct.cols))]
colors_receiver = colors_receiver[order(match(names(colors_receiver), fac_lev))]
#RColorBrewer::brewer.pal(n = length(senders_receivers), name = 'Spectral') %>% magrittr::set_names(senders_receivers)
colors_receiver


prioritized_tbl_oi <- prioritized_tbl_oi_all %>% dplyr::slice(1:50) 

prioritized_tbl_oi$sender <- factor(prioritized_tbl_oi$sender, levels = names(colors_sender))
prioritized_tbl_oi$receiver <- factor(prioritized_tbl_oi$receiver, levels = names(colors_receiver))


circos_list = make_circos_group_comparison(prioritized_tbl_oi_all, colors_sender, colors_receiver)
pdf(file = "Fig7I-Top50_L_R_pairs_PS.vs.HC_SS.vs.HC_basal.KC_CRBP1.Fib_circoscolors_sender.pdf", 
    height = 8, width = 8, useDingbats = F)
circos_list = make_circos_group_comparison(prioritized_tbl_oi_all, colors_sender, colors_receiver)
dev.off()


### Fig7I - CRBP1+ FIb → basal Fib
prioritized_tbl_oi_all = get_top_n_lr_pairs(multinichenet_output$combined_prioritization_tables, 
                                            top_n = 50, 
                                            groups_oi = c("PS", "SS"),
                                            senders_oi = c("CRABP1._Fib"),
                                            receivers_oi = c("Basal_KC"),
                                            rank_per_group = T)
dim(prioritized_tbl_oi_all)
head(prioritized_tbl_oi_all)

senders_receivers = union(prioritized_tbl_oi_all$sender %>% unique(), prioritized_tbl_oi_all$receiver %>% unique()) %>% sort()
senders_receivers

fac_lev <- c("CRABP1._Fib", "Basal_KC")
# ct.cols <- c('#df65b0', #'#f1b6da','#addd8e','#41ab5d', 
#              "#807dba", "#9970ab", "#b2abd2", "#bf812d",
#              '#ccebc5', '#b3de69')[1:2]
ct.cols <- c("#5F97C6", "#8acc72")
names(ct.cols) <- fac_lev

colors_sender = ct.cols[match(senders_receivers, names(ct.cols))]
colors_sender = colors_sender[order(match(names(colors_sender), fac_lev))]
colors_sender = colors_sender[1]
colors_sender

colors_receiver = ct.cols[match(c("Basal_KC"), names(ct.cols))]
colors_receiver = colors_receiver[order(match(names(colors_receiver), fac_lev))]
#RColorBrewer::brewer.pal(n = length(senders_receivers), name = 'Spectral') %>% magrittr::set_names(senders_receivers)
colors_receiver


prioritized_tbl_oi <- prioritized_tbl_oi_all %>% dplyr::slice(1:50) 

prioritized_tbl_oi$sender <- factor(prioritized_tbl_oi$sender, levels = names(colors_sender))
prioritized_tbl_oi$receiver <- factor(prioritized_tbl_oi$receiver, levels = names(colors_receiver))


circos_list = make_circos_group_comparison(prioritized_tbl_oi_all, colors_sender, colors_receiver)
pdf(file = "Fig7I-Top50_L_R_pairs_PS.vs.HC_SS.vs.HC_CRBP1.Fib_basal.KC_circoscolors_sender.pdf", 
    height = 8, width = 8, useDingbats = F)
circos_list = make_circos_group_comparison(prioritized_tbl_oi_all, colors_sender, colors_receiver)
dev.off()








