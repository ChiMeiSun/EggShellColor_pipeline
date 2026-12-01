# args <- c("RESULTS/supdata/SupplementaryData4.xlsx", "RESULTS/supdata/h2_rg_colour.txt",
#           "RESULTS/gcta/reml", "RESULTS/gcta/bireml_EAV/Imputed_std_mean", "RESULTS/gcta/bireml/Imputed", "RESULTS/gcta/bireml_EAV/Imputed_std")
# Supplementary Data 4: h2 and rg of hen-mean colour with the insertion (generation as fixed effect) and without it
# (hen means standardised to mean 0 and SD 1 within generation x EAV-HP genotype), and rg between week 30 and late records
# of the same colour, with and without the insertion. GCTA REML with the imputed GRM.
#   h2:  single-trait REML (full: RESULTS/gcta/reml/<trait>/all.hsq; std: <std_mean dir>/<trait>_reml.hsq)
#   rg:  bivariate REML (full: bireml/Imputed/<t1>_<t2>.hsq; std: hen means <std_mean dir>, ages <std dir>)
args <- commandArgs(TRUE)
args

library(data.table)
library(writexl)

out_xlsx <- args[1]; out_txt <- args[2]
d_reml <- args[3]; d_std_mean <- args[4]; d_full <- args[5]; d_std_age <- args[6]
lab <- c(Lmean = "L*mean", amean = "a*mean", bmean = "b*mean", L30 = "L* week 30", Llate = "L* late", a30 = "a* week 30",
         alate = "a* late", b30 = "b* week 30", blate = "b* late")

get <- function(f, src) {
    h <- fread(f, fill = TRUE, header = TRUE)
    r <- h[Source == src]
    if (!nrow(r)) return(c(NA_real_, NA_real_))
    as.numeric(c(r$Variance[1], r$SE[1]))
}
n_of <- function(f) { h <- fread(f, fill = TRUE, header = TRUE); as.numeric(h[Source == "n", Variance][1]) }

res <- list()
add <- function(what, t1, t2, model, f, src) {
    v <- if (file.exists(f)) get(f, src) else c(NA, NA)
    res[[length(res) + 1]] <<- data.table(parameter = what, trait1 = lab[t1], trait2 = if (is.na(t2)) "" else lab[t2],
        insertion = model, estimate = v[1], se = v[2], n = if (file.exists(f)) n_of(f) else NA_real_, file = f)
}
for (t in c("Lmean", "amean", "bmean")) {
    add("h2", t, NA, "with insertion", file.path(d_reml, t, "all.hsq"), "V(G)/Vp")
    add("h2", t, NA, "insertion removed", file.path(d_std_mean, paste0(t, "_reml.hsq")), "V(G)/Vp")
}
for (p in list(c("Lmean", "amean"), c("Lmean", "bmean"), c("amean", "bmean"))) {
    add("rg", p[1], p[2], "with insertion", file.path(d_full, paste0(p[1], "_", p[2], ".hsq")), "rG")
    add("rg", p[1], p[2], "insertion removed", file.path(d_std_mean, paste0(p[1], "_", p[2], ".hsq")), "rG")
}
for (p in list(c("L30", "Llate"), c("a30", "alate"), c("b30", "blate"))) {
    add("rg", p[1], p[2], "with insertion", file.path(d_full, paste0(p[1], "_", p[2], ".hsq")), "rG")
    add("rg", p[1], p[2], "insertion removed", file.path(d_std_age, paste0(p[1], "_", p[2], ".hsq")), "rG")
}
res <- rbindlist(res)
fwrite(res, out_txt, sep = "\t")
print(res[, .(parameter, trait1, trait2, insertion, estimate = round(estimate, 3), se = round(se, 3), n)])

readme <- data.table(Notes = c(
    "GCTA REML with the genomic relationship matrix from imputed variants (GRM_bin_imputed_QC_all).",
    "with insertion: colour as measured, generation as a fixed effect; the EAV-HP insertion is part of the genetic variance.",
    "insertion removed: colour standardised to mean 0 and SD 1 within generation x EAV-HP genotype before the analysis (generation x genotype also fitted as a fixed effect), which removes the insertion effect and the different variance of carriers and non-carriers; h2 and rg then describe the genetic variation within insertion genotypes.",
    "h2: single-trait REML. rg between colours: bivariate REML of hen means. rg week 30 vs late: bivariate REML of the week 30 and late records of the same colour (based on different measurements, except in IC, where the week 36 record contributed to both).",
    "An rg of 1 lies on the boundary of the parameter space and means not distinguishable from 1. n: number of records in the analysis as reported by GCTA (in bivariate analyses the records of both traits, so about two per hen)."))
out <- copy(res)[, file := NULL]
for (v in c("estimate", "se")) set(out, j = v, value = round(out[[v]], 3))
write_xlsx(list(README = readme, h2_rg = out), out_xlsx)
cat("written", out_xlsx, "\n")
