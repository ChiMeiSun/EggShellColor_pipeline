# args <- c("DATA/pheno/IMAGE_metadata_traits.csv", "RESULTS/gcta/bireml_EAV/files/pheno_std_mean.txt")
# Hen-mean colour (L*mean, a*mean, b*mean) standardised to mean 0 and SD 1 within generation x EAV-HP genotype.
# Removes the insertion effect and the different variance of carriers and non-carriers, so that h2 and rg describe the
# genetic variation within insertion genotypes. Same hens as the unstandardised hen-mean analyses (all genotyped hens with
# colour records and a known EAV-HP genotype).
args <- commandArgs(TRUE)
args

library(data.table)

meta <- fread(args[1])
tt <- c("Lmean", "amean", "bmean")

hens <- meta[in_array == TRUE & n_records > 0 & !is.na(EAVHP)]
hens[, group := paste0(Generation, "_", EAVHP)]
hens[, (tt) := lapply(.SD, function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)), by = group, .SDcols = tt]
print(hens[, .(n = .N, sd_L = sd(Lmean), sd_a = sd(amean), sd_b = sd(bmean)), by = group][order(group)])

selecols <- c("Patient_ID", "Patient_ID", tt)
dir.create(dirname(args[2]), showWarnings = FALSE, recursive = TRUE)
write.table(hens[, ..selecols], args[2], quote = FALSE, row.names = FALSE, col.names = FALSE)
