# args <- c("RESULTS/sigregions/sig_origin.txt",
#           "RESULTS/gcta/mlma_impute/all/Lmean_all.mlma", "RESULTS/gcta/mlma_impute/all/amean_all.mlma",
#           "RESULTS/gcta/mlma_impute/all/bmean_all.mlma",
#           "RESULTS/sigregions/sig_effects.txt", "RESULTS/sigregions/effects_summary.txt")
# Effect of the Araucana allele on L*, a* and b* for every significant variant of the regions, taken from the imputed GWAS
# in all hens (same source for every variant and trait, whichever GWAS the variant was significant in).
# Araucana allele from rule sigregions_origin (allele more frequent in the Araucana than in the White Layer founders).
# GCTA mlma: b is the effect of A1, so the Araucana-allele effect is b if A1 is the Araucana allele, else -b.
args <- commandArgs(TRUE)
args

library(data.table)

orig <- fread(args[1])
mlma <- setNames(args[2:4], c("L", "a", "b"))
out <- args[5]; out_sum <- args[6]

eff <- orig[, .(region, chr, SNP, bp, Araucana_allele = allele)]
for (t in names(mlma)) {
    m <- fread(mlma[[t]], select = c("SNP", "A1", "A2", "b", "se", "p"))[SNP %in% eff$SNP]
    if (nrow(m) != nrow(eff)) stop(t, ": ", nrow(eff) - nrow(m), " significant variants missing from ", mlma[[t]])
    m <- m[eff[, .(SNP, Araucana_allele)], on = "SNP"]
    if (m[A1 != Araucana_allele & A2 != Araucana_allele, .N]) stop(t, ": Araucana allele not among A1/A2")
    m[, ef := fifelse(A1 == Araucana_allele, b, -b)]
    eff[m, on = "SNP", `:=`(e = i.ef, s = i.se, pp = i.p)]
    setnames(eff, c("e", "s", "pp"), paste0(t, c("_effect", "_se", "_p")))
}
setorder(eff, chr, bp)
fwrite(eff, out, sep = "\t")

# per region: how many variants have an Araucana allele that raises L*, a* and b*, and the median effect
summ <- eff[, .(n_sig = .N,
                n_Araucana_raises_L = sum(L_effect > 0), median_L_effect = median(L_effect),
                n_Araucana_raises_a = sum(a_effect > 0), median_a_effect = median(a_effect),
                n_Araucana_raises_b = sum(b_effect > 0), median_b_effect = median(b_effect)), by = region]
print(summ)
fwrite(summ, out_sum, sep = "\t")
