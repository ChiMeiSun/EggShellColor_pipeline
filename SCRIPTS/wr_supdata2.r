# Supplementary Data 2: loci passing the adjusted Bonferroni threshold in each GWAS, and genomic inflation factors.
# (ported from Scripts/make_supplementary.R, which built this file outside the pipeline)
# args = c("RESULTS/supdata/SupplementaryData2.xlsx", "RESULTS/gcta/lambdaGC.txt", <sigSNP files of rules get_sigSNP_*>)
#   sigSNP files: RESULTS/gcta/sigSNP/{mlma,mlma_impute,metaGWAS}/.../<trait>_<group>.txt (info_sigSNP.r)
# Significant variants of one GWAS on one chromosome less than 5 Mb apart are one signal (one row).
suppressPackageStartupMessages({
    library(data.table)
    library(writexl)
})
args <- commandArgs(TRUE)
out_xlsx <- args[1]; lam_file <- args[2]; sig_files <- args[-(1:2)]

trait_lab <- function(x) ifelse(grepl("^[Lab](mean|30|late)$", x), paste0(substr(x, 1, 1), "*", substring(x, 2)), x)
lab_of <- c(mlma_impute = "Imputed", mlma = "Array", metaGWAS = "metaGWAS")

sig <- rbindlist(lapply(sig_files, function(f) {
    m <- fread(f)
    if (nrow(m) == 0) return(NULL)
    folder <- regmatches(f, regexpr("sigSNP/[^/]+", f))
    parts <- strsplit(sub(".txt", "", basename(f), fixed = TRUE), "_")[[1]]
    m[, c("analysis", "trait", "group") := .(lab_of[[sub("sigSNP/", "", folder)]], parts[1], parts[2])]
    m
}), fill = TRUE)
setorder(sig, analysis, trait, group, Chr, bp)
sig[, region := cumsum(c(TRUE, diff(bp) > 5e6)), by = .(analysis, trait, group, Chr)]
loci <- sig[, {
    i <- which.min(p)
    .(start_bp = min(bp), end_bp = max(bp), n_variants = .N, top_variant = SNP[i], effect_allele = A1[i], other_allele = A2[i],
      freq = round(Freq[i], 3), b = signif(b[i], 3), se = signif(se[i], 3), p = signif(p[i], 3))
}, by = .(analysis, trait, group, Chr, region)][, region := NULL]
loci[analysis == "metaGWAS", c("b", "se") := .(NA_real_, NA_real_)]
loci[, trait := fifelse(trait == "Labmean", "L*a*b*mean", trait_lab(trait))]
loci[, chr := fifelse(Chr == 40, "Z", as.character(Chr))]
loci <- loci[order(match(analysis, c("metaGWAS", "Imputed", "Array")), Chr, trait, group)][,
    .(analysis, trait, group, chr, start_bp, end_bp, n_variants, top_variant, effect_allele, other_allele, freq, b, se, p)]

lam <- fread(lam_file)
lam[, c("pheno", "lambdaGC_arr", "lambdaGC_imp") := .(trait_lab(pheno), round(lambdaGC_arr, 3), round(lambdaGC_imp, 3))]

readme <- data.table(Notes = c(
    "Loci passing the adjusted Bonferroni threshold (0.05 / number of LD-pruned variants; about 4e-7 for imputed data and the metaGWAS and 1.2e-5 for array data). Positions are GRCg6a.",
    "One row per signal: significant variants of a GWAS less than 5 Mb apart are listed as one signal. b and se are per copy of the effect allele for the top variant.",
    "b and se are not given for the metaGWAS because it has no single-trait effect.",
    "freq is calculated by GCTA across the animals kept for the group and may include genotyped animals without colour records.",
    "Chr Z and chr 16 were not imputed. On chr Z, hens are coded as 0 or 2 copies, so hens with and without an allele differ by 2b.",
    "Sheet lambda: genomic inflation factor from LD-pruned variants."))
write_xlsx(lapply(list(README = readme, loci = loci, lambda = lam), as.data.frame), out_xlsx)
cat(nrow(loci), "loci\n")
