# args <- c("DATA/pheno/IMAGE_metadata_traits.csv",
#     "INTERMEDIATE/covar/covar.txt", "INTERMEDIATE/covar/covar_bfmap.csv")

args <- commandArgs(TRUE)
args

library(data.table)

meta <- fread(args[1])
covar <- meta[, .(Patient_ID, Patient_ID, Generation)]


write.table(covar, args[2], sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.csv(covar, args[3], quote = FALSE, row.names = FALSE)
