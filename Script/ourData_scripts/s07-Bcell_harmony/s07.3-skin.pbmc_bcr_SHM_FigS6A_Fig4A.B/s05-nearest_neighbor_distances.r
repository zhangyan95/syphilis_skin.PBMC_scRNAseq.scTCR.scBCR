library(shazam)
library(ggplot2)



#######  Calculating nearest neighbor distances based on heavy chains
heavy_parse <- read.table("./res04-heavy_parse-select.tsv",sep = "\t",header = T,stringsAsFactors = F)
dim(heavy_parse)

colnames(heavy_parse)

head(heavy_parse,2)

heavy_parse$cell_id[1:5]

heavy_parse$sample  <- sub("^([^_]+_[^_]+)_.*$", "\\1", heavy_parse$cell_id)
sum(table(heavy_parse$sample)) == nrow(heavy_parse)
table(heavy_parse$sample)

heavy_parse$patient  <- as.character(heavy_parse$sample)
heavy_parse$patient[ heavy_parse$patient  %in% c("SS523_dermis", "SS523_epidermis")] = "SS523_skin"
sum(table(heavy_parse$patient)) == nrow(heavy_parse)
table(heavy_parse$patient)

heavy_parse$tissue = gsub(".*_", "", heavy_parse$patient)
sum(table(heavy_parse$tissue)) == nrow(heavy_parse)
table(heavy_parse$tissue)

table(heavy_parse$tissue, heavy_parse$sample)

write.table(heavy_parse, file = "./res04-heavy_parse-select.tsv",sep = "\t", quote = F, row.names = F)


# model
dist_ham <- distToNearest(heavy_parse, sequenceColumn="junction", 
                          vCallColumn="v_call", jCallColumn="j_call",
                          model="ham", normalize="len", nproc=1,
                          cellIdColumn = "cell_id",
                          fields = "patient")
output_ham <- findThreshold(dist_ham$dist_nearest, method="density")
# show the threshold
output_ham@threshold

dist_s5f <- distToNearest(heavy_parse, sequenceColumn="junction", 
                          vCallColumn="v_call", jCallColumn="j_call",
                          model="hh_s5f", normalize="none", nproc=1,
                         cellIdColumn = "cell_id",
                          fields = "patient")
output_s5f <- findThreshold(dist_s5f$dist_nearest, method="density")

output_s5f@threshold 

# gmm method
output_gmm <- findThreshold(dist_s5f$dist_nearest, method = "gmm")
output_gmm@threshold

output_gmm <- findThreshold(dist_ham$dist_nearest, method="gmm")
output_gmm@threshold


