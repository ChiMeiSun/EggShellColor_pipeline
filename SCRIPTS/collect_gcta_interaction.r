# args <- c("INTERMEDIATE/gcta_int", "RESULTS/gcta/tests/gcta_interaction.txt", "RESULTS/gcta/tests/gcta_background.txt")
# Collect the fixed effects of the GCTA runs of run_gcta_interaction.sh (prep_gcta_interaction.r).
# GCTA lists the fixed effects as: mean, then the quantitative covariates in file order (X_2, X_3, ...), then the levels of
# the discrete covariate; the quantitative covariates are therefore X_2 ... X_(k+1).
# Background test: also fitted without the GRM (lm, same fixed effects); effects per 10 percentage points and per
# within-group SD of the Araucana share.
args <- commandArgs(TRUE)
args

library(data.table)

dir <- args[1]
jobs <- fread(file.path(dir, "jobs.txt"))
hens <- fread(file.path(dir, "hens.txt"))

read_job <- function(j) {
    f <- file.path(dir, "out", paste0(j$job, ".log"))
    if (!file.exists(f)) return(NULL)
    l <- readLines(f)
    k <- grep("Estimatesof fixed effects", l)
    if (!length(k)) { warning("no fixed effects in ", f); return(NULL) }
    q <- strsplit(j$qcovar, ",")[[1]]
    h <- k + which(startsWith(l[(k + 1):length(l)], "Source"))[1]   # table header (after an empty line)
    tab <- fread(text = l[h:(h + 1 + length(q))], header = TRUE)       # header line, mean, then the qcovar rows
    tab <- tab[Source %in% paste0("X_", seq_along(q) + 1)]
    hsq <- fread(file.path(dir, "out", paste0(j$job, ".hsq")), fill = TRUE)
    n_obs <- as.integer(sub(" observations.*", "", grep("observations", l, value = TRUE)[1]))
    data.table(j[, .(job, analysis, SNP, subset, scale, param, trait)], term = q, est = tab$Estimate, se = tab$SE,
               n = n_obs, h2 = as.numeric(hsq[Source == "V(G)/Vp", Variance]))
}
res <- rbindlist(lapply(seq_len(nrow(jobs)), function(i) read_job(jobs[i])))
res[, p := 2 * pnorm(-abs(est / se))]
cat("GCTA runs read:", uniqueN(res$job), "of", nrow(jobs), "\n")
if (uniqueN(res$job) != nrow(jobs)) stop("missing GCTA results: ", paste(setdiff(jobs$job, res$job), collapse = ", "))

# 1. carrier x ww -------------------------------------------------------------------------------
lab <- c(A.dose = "effect in ww", A.dose_x_carrier = "carriers minus ww", B.dose = "effect in carriers",
         C.dose_ww = "effect in ww (3 genotypes)", C.dose_Bw = "effect in Bw", C.dose_BB = "effect in BB")
int <- res[analysis %in% c("interaction", "sensitivity")][, key := paste(param, term, sep = ".")][key %in% names(lab)]
int[, variant_set := fifelse(analysis == "interaction", "top variant (b* GWAS in all hens)", "alternative top variant (other GWAS of the region)")]
int[, term := lab[key]][, c("key", "analysis") := NULL]
setcolorder(int, c("SNP", "variant_set", "subset", "scale", "trait", "term", "est", "se", "p", "n", "h2"))
fwrite(int, args[2], sep = "\t")
# separate fits in carriers and ww (S), each with its own h2 and residual variance; difference with independent SEs
sep <- res[analysis == "interaction" & param == "S"]
sep <- dcast(sep, SNP + trait ~ subset, value.var = c("est", "se", "h2", "n"))
sep[, `:=`(diff = est_carriers - est_ww, se_diff = sqrt(se_carriers^2 + se_ww^2))][, p_diff := 2 * pnorm(-abs(diff / se_diff))]
pooled <- int[subset == "offspring" & scale == "raw" & term == "carriers minus ww", .(SNP, trait, diff_pooled = est, se_pooled = se, p_pooled = p)]
sep <- merge(sep, pooled, by = c("SNP", "trait"))
fwrite(sep, file.path(dirname(args[2]), "gcta_separate_fit.txt"), sep = "\t")
cat("\n== carriers and ww fitted separately vs one model with a common residual variance ==\n")
print(sep[, .(SNP, trait, est_ww = round(est_ww, 3), est_carriers = round(est_carriers, 3), h2_ww = round(h2_ww, 2), h2_carriers = round(h2_carriers, 2),
              diff = round(diff, 3), p_diff = signif(p_diff, 2), diff_pooled = round(diff_pooled, 3), p_pooled = signif(p_pooled, 2))])

# residual variance by group: SD of colour around its group mean, and the Brown-Forsythe test of equal variances
# (absolute deviation from the group median, compared between groups by ANOVA)
rv <- list()
for (tr in c("Lmean", "amean", "bmean")) {
    d <- hens[!is.na(get(tr))]
    d[, r := get(tr) - mean(get(tr)), by = group][, dev := abs(get(tr) - median(get(tr))), by = group]
    s <- d[, .(n = .N, sd = sd(r)), by = .(group, carrier)][order(group)]
    s[, c("trait", "p_BF_all_groups", "p_BF_carrier_vs_ww") := .(tr, anova(lm(dev ~ group, d))[1, 5], anova(lm(dev ~ factor(carrier) + group, d))[1, 5])]
    rv[[tr]] <- s
}
rv <- rbindlist(rv)
fwrite(rv, file.path(dirname(args[2]), "resid_sd_by_group.txt"), sep = "\t")
cat("\n== SD around the group mean, and Brown-Forsythe P (all groups equal) ==\n")
print(dcast(rv, group + carrier ~ trait, value.var = "sd")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
print(unique(rv[, .(trait, p_BF_all_groups)]))

cat("\n== carrier x ww, all offspring ==\n")
print(int[subset == "offspring" & param %in% c("A", "B"), .(SNP, scale, trait, term, est = round(est, 3), se = round(se, 3), p = signif(p, 2))])

# 2. Araucana background -------------------------------------------------------------------------
bg <- res[analysis == "background" & term == "ara10"]
bg[, c("share_def", "loci") := tstrsplit(param, "_")]
bg[, model := paste0("GRM, ", ifelse(loci == "alone", "share only", "four top variants added"))]
# same models without the GRM
snps <- unique(na.omit(jobs[analysis == "interaction", SNP]))  # the four top variants only, not the sensitivity variants
D <- as.matrix(hens[, paste0("d_", snps), with = FALSE])
ols <- list()
for (i in which(jobs$analysis == "background")) {
    j <- jobs[i]
    d <- copy(hens)
    d[, y := get(j$trait)][, a := get(paste0("ara10_", sub("_.*", "", j$param)))]
    sel <- switch(j$subset, offspring = rep(TRUE, nrow(d)), carriers = d$carrier == 1, ww = d$carrier == 0)
    X <- if (grepl("withLoci", j$param)) {
        if (j$subset == "offspring") cbind(D * (1 - d$carrier), D * d$carrier) else D
    } else NULL
    fit <- if (is.null(X)) lm(y ~ 0 + factor(group) + a, d, subset = sel) else lm(y ~ 0 + factor(group) + X + a, d, subset = sel)
    co <- summary(fit)$coefficients["a", ]
    ols[[length(ols) + 1]] <- data.table(j[, .(subset, trait)], share_def = sub("_.*", "", j$param), loci = sub(".*_", "", j$param),
        model = paste0("no GRM, ", ifelse(grepl("alone", j$param), "share only", "four top variants added")),
        est = co[1], se = co[2], p = co[4], n = nobs(fit))
}
bg <- rbind(bg[, .(subset, trait, share_def, loci, model, est, se, p, n, h2)], rbindlist(ols), fill = TRUE)
# within-group SD of the share (pooled over the generation x genotype groups of all offspring)
defs <- unique(sub("_.*", "", jobs[analysis == "background", param]))
sdw <- sapply(setNames(paste0("ara10_", defs), defs), function(v) {
    x <- hens[!is.na(get(v)), .(dev = get(v) / 10 - mean(get(v) / 10)), by = group]
    sqrt(sum(x$dev^2) / (nrow(x) - uniqueN(x$group)))
})
bg[, sd_share_within_group := sdw[share_def]]
bg[, c("est_per_sd", "se_per_sd") := .(est * sd_share_within_group * 10, se * sd_share_within_group * 10)]
# relative scales (CIELAB is an interval scale and a* crosses zero, so a % of the colour value is not meaningful):
#   est_std: SD of colour per SD of share, both SDs within generation x genotype (standardised effect)
#   pred_BC1_BC2: colour change predicted by the effect for the observed drop in mean share from BC1 to BC2, against the
#   observed change from BC1 to BC2 (mean of the Bw and ww differences); pct_of_obs = predicted / observed x 100.
#   Generation is confounded with test year and age, so the observed change is not an estimate of the background effect.
sdy <- sapply(setNames(c("Lmean", "amean", "bmean"), c("Lmean", "amean", "bmean")), function(tr) {
    x <- hens[!is.na(get(tr)), .(dev = get(tr) - mean(get(tr))), by = group]
    sqrt(sum(x$dev^2) / (nrow(x) - uniqueN(x$group)))
})
drop <- sapply(setNames(paste0("ara10_", defs), defs), function(v)
    10 * (hens[Generation == "BC1", mean(get(v), na.rm = TRUE)] - hens[Generation == "BC2", mean(get(v), na.rm = TRUE)]))
obs <- sapply(setNames(c("Lmean", "amean", "bmean"), c("Lmean", "amean", "bmean")), function(tr) {
    m <- hens[EAVHP %in% c("Bw", "ww"), .(m = mean(get(tr), na.rm = TRUE)), by = .(Generation, EAVHP)]
    m <- dcast(m, EAVHP ~ Generation, value.var = "m")
    mean(m$BC2 - m$BC1)
})
bg[, sd_colour_within_group := sdy[trait]]
bg[, est_std := est_per_sd / sd_colour_within_group]
bg[, est_per_10pp_in_sd := est / sd_colour_within_group]   # as reported in the paper: effect per 10 pp, as a proportion of the within-group SD of colour
bg[, share_drop_BC1_BC2_pp := drop[share_def]]
bg[, pred_BC1_BC2 := -est * share_drop_BC1_BC2_pp / 10][, obs_BC1_BC2 := obs[trait]][, pct_of_obs := 100 * pred_BC1_BC2 / obs_BC1_BC2]
setnames(bg, c("est", "se"), c("est_per_10pp", "se_per_10pp"))
def_lab <- c(insReg = "without the insertion region", noChr1 = "without chr 1")
bg[, share_def := def_lab[share_def]]
setorder(bg, share_def, subset, trait, model)
fwrite(bg, args[3], sep = "\t")
cat("\n== Araucana background ==\n")
print(bg[, .(trait, share_def, subset, model, est_per_10pp = round(est_per_10pp, 3), est_per_sd = round(est_per_sd, 3), est_std = round(est_std, 3), pred_BC1_BC2 = round(pred_BC1_BC2, 2),
               obs_BC1_BC2 = round(obs_BC1_BC2, 2), pct_of_obs = round(pct_of_obs), p = signif(p, 2), n)])
