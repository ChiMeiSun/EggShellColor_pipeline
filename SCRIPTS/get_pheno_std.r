# args <- c("DATA/pheno/IMAGE_metadata_traits.csv", "RESULTS/gcta/bireml_EAV/files/pheno_std.txt")
# week 30 and late colour, standardised to mean 0 and SD 1 within generation x EAV-HP genotype.
# Removes the insertion effect and the different variance of carriers and non-carriers.
# FounderBC1 has no late records, so it is left out, as in the unstandardised pairs.
args <- commandArgs(TRUE)
args

library(data.table)

meta <- fread(args[1])
tt <- c("L30", "Llate", "a30", "alate", "b30", "blate")

hens <- meta[in_array == TRUE & n_records > 0 & Generation != "FounderBC1" & !is.na(EAVHP)]
hens[, group := paste0(Generation, "_", EAVHP)]
hens[, (tt) := lapply(.SD, function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)), by = group, .SDcols = tt]

print(hens[, .(n = .N, sd_a30 = sd(a30, na.rm = TRUE), sd_alate = sd(alate, na.rm = TRUE)), by = group])

selecols <- c("Patient_ID", "Patient_ID", tt)
dir.create(dirname(args[2]), showWarnings = FALSE, recursive = TRUE)
write.table(hens[, ..selecols], args[2], quote = FALSE, row.names = FALSE, col.names = FALSE)
