# args <- c("RESULTS/supdata/SupplementaryData4.xlsx", "RESULTS/supdata/h2_rg_colour.txt",
#           "RESULTS/gcta/reml", "RESULTS/gcta/bireml_EAV/Imputed_std_mean", "RESULTS/gcta/bireml/Imputed", "RESULTS/gcta/bireml_EAV/Imputed_std",
#           "RESULTS/gcta/reml_nochr1")
# Supplementary Data 4: h2 and rg of L*mean, a*mean and b*mean (mean over all records of each hen) as measured (generation as
# fixed effect) and standardised (mean 0, SD 1 within generation x EAV-HP genotype), rg between week 30 and late records of the
# same colour, as measured and standardised, and h2 with a GRM without chr 1. GCTA REML with the imputed GRM.
#   h2:  single-trait REML (measured: RESULTS/gcta/reml/<trait>/all.hsq; standardised: <std_mean dir>/<trait>_reml.hsq)
#   rg:  bivariate REML (measured: bireml/Imputed/<t1>_<t2>.hsq; standardised: means <std_mean dir>, ages <std dir>)
#   h2 without chr 1: <nochr1 dir>/<trait>_withinsertion.hsq (measured) and <trait>_std.hsq (standardised)
args <- commandArgs(TRUE)
args

library(data.table)
library(writexl)

out_xlsx <- args[1]; out_txt <- args[2]
d_reml <- args[3]; d_std_mean <- args[4]; d_full <- args[5]; d_std_age <- args[6]; d_nochr1 <- args[7]
lab <- c(Lmean = "L*mean", amean = "a*mean", bmean = "b*mean", L30 = "L* week 30", Llate = "L* late", a30 = "a* week 30",
         alate = "a* late", b30 = "b* week 30", blate = "b* late")
lab2 <- function(t, std) if (is.na(t)) "" else paste0(if (std) "standardised " else "", lab[[t]])
grm_all <- "all chromosomes"; grm_no1 <- "without chr 1"

get <- function(f, src) {
    h <- fread(f, fill = TRUE, header = TRUE)
    r <- h[Source == src]
    if (!nrow(r)) return(c(NA_real_, NA_real_))
    as.numeric(c(r$Variance[1], r$SE[1]))
}
n_of <- function(f) { h <- fread(f, fill = TRUE, header = TRUE); as.numeric(h[Source == "n", Variance][1]) }

res <- list()
add <- function(what, t1, t2, std, f, src, grm = grm_all) {
    v <- if (file.exists(f)) get(f, src) else c(NA, NA)
    res[[length(res) + 1]] <<- data.table(parameter = what, trait1 = lab2(t1, std), trait2 = lab2(t2, std),
        GRM = grm, estimate = v[1], se = v[2], n = if (file.exists(f)) n_of(f) else NA_real_, file = f)
}
# order: L*mean, a*mean, b*mean with the GRM with and without chr 1, then the standardised traits the same way
for (t in c("Lmean", "amean", "bmean")) add("h2", t, NA, FALSE, file.path(d_reml, t, "all.hsq"), "V(G)/Vp")
for (t in c("Lmean", "amean", "bmean")) add("h2", t, NA, FALSE, file.path(d_nochr1, paste0(t, "_withinsertion.hsq")), "V(G)/Vp", grm_no1)
for (t in c("Lmean", "amean", "bmean")) add("h2", t, NA, TRUE, file.path(d_std_mean, paste0(t, "_reml.hsq")), "V(G)/Vp")
for (t in c("Lmean", "amean", "bmean")) add("h2", t, NA, TRUE, file.path(d_nochr1, paste0(t, "_std.hsq")), "V(G)/Vp", grm_no1)
for (p in list(c("Lmean", "amean"), c("Lmean", "bmean"), c("amean", "bmean"))) {
    add("rg", p[1], p[2], FALSE, file.path(d_full, paste0(p[1], "_", p[2], ".hsq")), "rG")
    add("rg", p[1], p[2], TRUE, file.path(d_std_mean, paste0(p[1], "_", p[2], ".hsq")), "rG")
}
for (p in list(c("L30", "Llate"), c("a30", "alate"), c("b30", "blate"))) {
    add("rg", p[1], p[2], FALSE, file.path(d_full, paste0(p[1], "_", p[2], ".hsq")), "rG")
    add("rg", p[1], p[2], TRUE, file.path(d_std_age, paste0(p[1], "_", p[2], ".hsq")), "rG")
}
res <- rbindlist(res)
fwrite(res, out_txt, sep = "\t")
print(res[, .(parameter, trait1, trait2, GRM, estimate = round(estimate, 3), se = round(se, 3), n)])

readme <- data.table(Notes = c(
    "GCTA REML with the genomic relationship matrix (GRM) from imputed variants (GRM_bin_imputed_QC_all). L*mean, a*mean and b*mean: mean over all records of each hen; week 30 and late: see Methods.",
    "L*mean, a*mean, b*mean (and week 30, late): colour as measured, generation as a fixed effect.",
    "standardised: colour standardised to mean 0 and SD 1 within generation x EAV-HP genotype before the analysis, with generation x genotype as a fixed effect. Standardising takes the mean differences between insertion genotypes and the larger variance of carriers out of the phenotype; the insertion itself stays in the genome and in the GRM. h2 and rg of standardised colour describe the genetic variation within insertion genotypes.",
    "h2: single-trait REML. rg between colours: bivariate REML of the means over all records. rg week 30 vs late: bivariate REML of the week 30 and late records of the same colour (based on different measurements, except in IC, where the week 36 record contributed to both).",
    "GRM: 'all chromosomes' = GRM from all imputed variants; 'without chr 1' = GRM from the imputed variants without chr 1 (3,914,516 of 4,868,808 variants).",
    "An rg of 1 lies on the boundary of the parameter space and means not distinguishable from 1. n: number of records in the analysis as reported by GCTA (in bivariate analyses the records of both traits, so about two per hen)."))
out <- copy(res)[, file := NULL]
for (v in c("estimate", "se")) set(out, j = v, value = round(out[[v]], 3))
write_xlsx(list(README = readme, h2_rg = out), out_xlsx)
cat("written", out_xlsx, "\n")
