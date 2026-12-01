# args <- c("DATA/pheno/IMAGE_metadata_traits.csv", "INTERMEDIATE/covar/covar_gcta_EAV.txt")
# generation x EAV-HP genotype as one discrete covariate, so the insertion effect can differ between generations
args <- commandArgs(TRUE)
args

library(data.table)

meta <- fread(args[1])
meta[, group := fifelse(is.na(EAVHP), NA_character_, paste0(Generation, "_", EAVHP))]
table(meta$group, useNA = "ifany")

write.table(meta[, .(Patient_ID, Patient_ID, group)], args[2], sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
