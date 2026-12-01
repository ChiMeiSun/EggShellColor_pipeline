# for gcta analysis the phenotype file: famID, IID, phenotypes columns

# args <-  c("DATA/pheno/IMAGE_metadata_traits.csv", "DATA/pheno/Lmean.txt", "Lmean")
args <- commandArgs(TRUE)
args

library(data.table)
meta <- fread(args[1])
trait = args[3]
pp <- meta[!is.na(get(trait)), .(Patient_ID, Patient_ID, value = get(trait))]
dim(pp)

write.table(pp, args[2], quote=FALSE, row.names=FALSE, col.names=FALSE, sep="\t")
