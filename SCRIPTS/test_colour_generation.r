# args <- c("DATA/pheno/IMAGE_metadata_traits.csv", "RESULTS/gcta/tests/colour_by_generation.txt")
# Does hen-mean colour differ between generations within the same EAV-HP genotype (Figure 2D-F)?
# Kruskal-Wallis test of BC1, BC2 and IC within Bw and within ww hens (BB occurs in IC only), pairwise Wilcoxon tests with
# Benjamini-Hochberg correction, and, as a check of test year and age, the White Layer founders of the BC1 and BC2 cohorts
# (pure WL, so a difference between them cannot come from Araucana background).
# Generation is confounded with test year and age at measurement, so a difference shows THAT colour changed, not WHY.
args <- commandArgs(TRUE)
args

library(data.table)

meta <- fread(args[1])
d <- meta[n_records > 0 & !is.na(EAVHP)]
traits <- c("Lmean", "amean", "bmean")

res <- list()
add <- function(x, label, geno) {
    for (tr in traits) {
        y <- x[!is.na(get(tr))]
        y[, g := factor(Generation, unique(Generation))]
        kw <- kruskal.test(y[[tr]], y$g)
        pw <- pairwise.wilcox.test(y[[tr]], y$g, p.adjust.method = "BH", exact = FALSE)$p.value
        pw <- as.data.table(as.table(pw))[!is.na(N)]
        med <- y[, .(m = sprintf("%s %.2f (n = %d)", g[1], median(get(tr)), .N)), by = g]
        res[[length(res) + 1]] <<- data.table(comparison = label, EAVHP = geno, trait = tr,
            medians = paste(med$m, collapse = "; "), p_KW = kw$p.value,
            pairwise_BH = paste(sprintf("%s-%s %.2g", pw$V2, pw$V1, pw$N), collapse = "; "))
    }
}
for (geno in c("Bw", "ww")) add(d[EAVHP == geno & Generation %in% c("BC1", "BC2", "IC")][order(match(Generation, c("BC1", "BC2", "IC")))],
                                 "BC1, BC2, IC", geno)
add(meta[n_records > 0 & Generation %in% c("FounderBC1", "FounderBC2")][order(Generation)], "WL founders of BC1 vs BC2 cohort", "ww")
res <- rbindlist(res)
fwrite(res, args[2], sep = "\t")
print(res[, .(comparison, EAVHP, trait, medians, p_KW = signif(p_KW, 2), pairwise_BH)])
