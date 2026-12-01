# args <- c("DATA/pheno/IMAGE_metadata_traits.csv", "INTERMEDIATE/FounderDetect/ped.rds", "INTERMEDIATE/FounderDetect/map.rds",
#           "RESULTS/Blocklist/blocklist.rds", "RESULTS/gcta/GRM/GRM_bin_imputed_QC_all", "INTERMEDIATE/tests/chr12.raw",
#           "RESULTS/sigregions/variants.txt", "RESULTS/sigregions/regions.txt", "RESULTS/gcta/tests/robust")
# Robustness checks for the carrier x ww test (test_chr12_dilution.r), on hen means of BC1, BC2 and IC:
# A. scale: is the smaller effect in carriers only a smaller colour scale in carriers?
#    - SD of colour in every generation x genotype group
#    - same model on colour standardised within group (mean 0, SD 1): a pure scale difference gives equal effects here
#    - residual SD in carriers and ww, compared with the ratio of the two allele effects
# B. Araucana background: share computed (1) without chr 1 and chr 12 (as in the manuscript), (2) without chr 1 and the
#    four regions +-2 Mb, (3) without chr 1, chr 12 and the chr 5 region +-2 Mb; each with and without the GRM, and with
#    the doses of all four top variants (separately in ww and carriers) added. Effects per 10 percentage points and per
#    within-group SD of the share.
# C. input files for a GCTA cross-check (run in run_robust.sh): colour ~ group + dose + dose x carrier, GRM;
#    the dose x carrier coefficient is beta_carriers - beta_ww.
args <- commandArgs(TRUE)
args

library(data.table)

meta <- fread(args[1])
ped <- as.data.table(readRDS(args[2]))
map <- as.data.table(readRDS(args[3]))
blocklist <- readRDS(args[4])
grm <- args[5]
raw <- fread(args[6])
variants <- fread(args[7])
reg <- fread(args[8])
outdir <- args[9]
dir.create(file.path(outdir, "gcta"), showWarnings = FALSE, recursive = TRUE)
traits <- c("Lmean", "amean", "bmean")
flank <- 2e6

# GRM and REML, as in test_chr12_dilution.r ---------------------------------------------
gid <- fread(paste0(grm, ".grm.id"), header = FALSE, colClasses = "character")
ids <- gid$V2
n <- length(ids)
K_all <- matrix(0, n, n, dimnames = list(ids, ids))
K_all[upper.tri(K_all, diag = TRUE)] <- readBin(paste0(grm, ".grm.bin"), "numeric", size = 4, n = n * (n + 1) / 2)
K_all[lower.tri(K_all)] <- t(K_all)[lower.tri(K_all)]

fit_lmm <- function(y, X, id) {
    qrX <- qr(X)
    X <- X[, qrX$pivot[seq_len(qrX$rank)], drop = FALSE]
    eig <- eigen(K_all[id, id], symmetric = TRUE)
    d <- pmax(eig$values, 0)
    Uy <- crossprod(eig$vectors, y)
    UX <- crossprod(eig$vectors, X)
    dfree <- length(y) - ncol(X)
    solve_h2 <- function(h2) {
        w <- 1 / (h2 * d + 1 - h2)
        XtWX <- crossprod(UX * sqrt(w))
        b <- solve(XtWX, crossprod(UX * w, Uy))
        r <- Uy - UX %*% b
        s2 <- sum(w * r^2) / dfree
        list(b = b, s2 = s2, XtWX = XtWX,
             ll = -0.5 * (dfree * log(s2) - sum(log(w)) + as.numeric(determinant(XtWX)$modulus)))
    }
    h2 <- optimize(function(h) solve_h2(h)$ll, c(1e-4, 0.9999), maximum = TRUE)$maximum
    s <- solve_h2(h2)
    V <- s$s2 * solve(s$XtWX)
    dimnames(V) <- list(colnames(X), colnames(X))
    list(b = setNames(as.numeric(s$b), colnames(X)), V = V, h2 = h2, n = length(y))
}
contrast <- function(fit, plus, minus = NULL) {
    a <- setNames(numeric(length(fit$b)), names(fit$b))
    a[plus] <- 1
    if (!is.null(minus)) a[minus] <- -1
    est <- sum(a * fit$b)
    se <- sqrt(as.numeric(t(a) %*% fit$V %*% a))
    data.table(est = est, se = se, p = 2 * pnorm(-abs(est / se)))
}
ols_coef <- function(fit, term) {
    co <- summary(fit)$coefficients
    data.table(est = co[term, 1], se = co[term, 2], p = co[term, 4])
}

hens <- meta[n_records > 0 & !is.na(EAVHP) & Patient_ID %in% ids & Generation %in% c("BC1", "BC2", "IC")]
hens[, Patient_ID := as.character(Patient_ID)]
hens[, group := paste0(Generation, "_", EAVHP)]
hens[, carrier := EAVHP %in% c("BB", "Bw")]
group_matrix <- function(d) model.matrix(~ 0 + group, d)

# doses of the top variants, as copies of the Araucana allele (variants.txt, rule sigregions_origin)
raw[, IID := as.character(IID)]
for (s in variants$SNP) {
    col <- names(raw)[startsWith(names(raw), paste0(s, "_"))]
    x <- raw[[col]]
    if (sub(".*_", "", col) != variants[SNP == s, allele]) x <- 2 - x
    dose <- data.table(Patient_ID = raw$IID, x = x)
    setnames(dose, "x", paste0("d_", s))
    hens <- merge(hens, dose, by = "Patient_ID", all.x = TRUE)
}
dcols <- paste0("d_", variants$SNP)

# A. scale -------------------------------------------------------------------------------
sd_group <- melt(hens, id.vars = c("group", "carrier"), measure.vars = traits, variable.name = "trait")[!is.na(value),
    .(n = .N, mean = mean(value), sd = sd(value)), by = .(trait, group, carrier)][order(trait, group)]
fwrite(sd_group, file.path(outdir, "scale_sd_by_group.txt"), sep = "\t")
cat("\n== SD of colour by group ==\n"); print(sd_group)

res_scale <- list()
for (s in variants$SNP) {
    dc <- paste0("d_", s)
    for (tr in traits) {
        d <- hens[!is.na(get(tr)) & !is.na(get(dc))]
        d[, z := (get(tr) - mean(get(tr))) / sd(get(tr)), by = group]   # standardised within group
        d[, c("dww", "dca") := .(get(dc) * !carrier, get(dc) * carrier)]
        X <- cbind(group_matrix(d), dww = d$dww, dca = d$dca)
        for (scale in c("raw", "standardised within group")) {
            y <- if (scale == "raw") d[[tr]] else d$z
            fit <- fit_lmm(y, X, d$Patient_ID)
            ww <- contrast(fit, "dww"); ca <- contrast(fit, "dca"); df <- contrast(fit, "dca", "dww")
            # residual SD by carrier status (fixed part only, without the GRM)
            r <- residuals(lm(y ~ 0 + X))
            vt <- var.test(r[d$carrier], r[!d$carrier])
            res_scale[[length(res_scale) + 1]] <- data.table(SNP = s, trait = tr, scale = scale, n = nrow(d),
                est_ww = ww$est, se_ww = ww$se, est_carrier = ca$est, se_carrier = ca$se,
                diff = df$est, se_diff = df$se, p_diff = df$p, ratio_carrier_ww = ca$est / ww$est,
                resid_sd_ww = sd(r[!d$carrier]), resid_sd_carrier = sd(r[d$carrier]),
                ratio_resid_sd = sd(r[d$carrier]) / sd(r[!d$carrier]), p_equal_resid_var = vt$p.value)
        }
    }
}
res_scale <- rbindlist(res_scale)
fwrite(res_scale, file.path(outdir, "scale_check.txt"), sep = "\t")
cat("\n== carrier x ww on raw and on within-group standardised colour ==\n")
print(res_scale[, .(SNP, trait, scale, est_ww = round(est_ww, 3), est_carrier = round(est_carrier, 3), p_diff = signif(p_diff, 2),
                    ratio_carrier_ww = round(ratio_carrier_ww, 2), ratio_resid_sd = round(ratio_resid_sd, 2), p_equal_resid_var = signif(p_equal_resid_var, 2))])

# B. Araucana background with different exclusions -----------------------------------------
n_Ara <- ped[Generation == "Founder_Araucana", .N] * 2
win <- reg[, .(chr = as.character(chr), start = start - flank, end = end + flank)]
defs <- list(
    "without chr 1 and chr 12" = list(chrs = c("1", "12"), win = win[0]),
    "without chr 1 and the four regions +-2 Mb" = list(chrs = "1", win = win),
    "without chr 1, chr 12 and the chr 5 region +-2 Mb" = list(chrs = c("1", "12"), win = win[chr == "5"]))
ara <- list()
for (gen in c("BC1", "BC2", "IC")) {
    ped_ids <- as.character(ped[Generation == gen]$Patient_ID)
    for (chrom in names(blocklist[[gen]])) {
        m <- blocklist[[gen]][[chrom]]
        if (inherits(m, "try-error")) next
        pos <- map[CHROM == chrom]$POS
        w <- (c(diff(pos), 0) + c(0, diff(pos))) / 2   # each marker stands for half the gap to each neighbour
        for (k in names(defs)) {
            if (chrom %in% defs[[k]]$chrs) next
            wk <- w
            for (j in which(defs[[k]]$win$chr == chrom)) wk[pos >= defs[[k]]$win$start[j] & pos <= defs[[k]]$win$end[j]] <- 0
            ara[[length(ara) + 1]] <- data.table(def = k, Patient_ID = ped_ids[floor((seq_len(ncol(m)) + 1) / 2)],
                                                 ara_bp = colSums((m <= n_Ara) * wk), tot_bp = sum(wk))
        }
    }
}
ara <- rbindlist(ara)[, .(share = sum(ara_bp) / sum(tot_bp)), by = .(def, Patient_ID)]

res_bg <- list()
for (k in names(defs)) {
    d1 <- merge(hens, ara[def == k, .(Patient_ID, share)], by = "Patient_ID")
    d1[, ara10 := share * 10]
    sd_within <- sqrt(sum(d1[, (share - mean(share))^2, by = group]$V1) / (nrow(d1) - uniqueN(d1$group)))
    sets <- list(offspring = d1, carriers = d1[carrier == TRUE], ww = d1[carrier == FALSE])
    for (st in names(sets)) for (tr in traits) {
        dt <- sets[[st]][!is.na(get(tr))]
        X <- group_matrix(dt)
        dd <- dt[complete.cases(dt[, ..dcols])]
        Xd <- cbind(group_matrix(dd), as.matrix(dd[, ..dcols]) * !dd$carrier, as.matrix(dd[, ..dcols]) * dd$carrier)
        colnames(Xd)[(ncol(Xd) - 2 * length(dcols) + 1):ncol(Xd)] <- c(paste0(dcols, "_ww"), paste0(dcols, "_car"))
        out <- rbind(
            data.table(model = "no GRM", ols_coef(lm(dt[[tr]] ~ 0 + X + ara10, dt), "ara10"), n = nrow(dt)),
            data.table(model = "GRM", contrast(fit_lmm(dt[[tr]], cbind(X, ara10 = dt$ara10), dt$Patient_ID), "ara10"), n = nrow(dt)),
            data.table(model = "no GRM, four top variants added", ols_coef(lm(dd[[tr]] ~ 0 + Xd + ara10, dd), "ara10"), n = nrow(dd)),
            data.table(model = "GRM, four top variants added", contrast(fit_lmm(dd[[tr]], cbind(Xd, ara10 = dd$ara10), dd$Patient_ID), "ara10"), n = nrow(dd)))
        out[, c("share_def", "set", "trait", "sd_share_within_group") := .(k, st, tr, sd_within)]
        res_bg[[length(res_bg) + 1]] <- out
    }
}
res_bg <- rbindlist(res_bg)
setnames(res_bg, c("est", "se"), c("est_per_10pp", "se_per_10pp"))
res_bg[, c("est_per_sd", "se_per_sd") := .(est_per_10pp * sd_share_within_group * 10, se_per_10pp * sd_share_within_group * 10)]
setcolorder(res_bg, c("share_def", "set", "trait", "model", "n"))
fwrite(res_bg, file.path(outdir, "background_check.txt"), sep = "\t")
cat("\n== Araucana background, b* ==\n")
print(res_bg[trait == "bmean", .(share_def, set, model, est_per_10pp = round(est_per_10pp, 3), est_per_sd = round(est_per_sd, 3), p = signif(p, 2), sd_share = round(sd_share_within_group, 4))])

# C. GCTA input ------------------------------------------------------------------------------
fam <- gid[match(hens$Patient_ID, V2), .(FID = V1, IID = V2)]
g <- file.path(outdir, "gcta")
fwrite(cbind(fam, hens[, ..traits]), file.path(g, "pheno.txt"), sep = " ", col.names = FALSE, na = "NA", quote = FALSE)
fwrite(cbind(fam, hens[, .(group)]), file.path(g, "covar.txt"), sep = " ", col.names = FALSE, quote = FALSE)
for (s in variants$SNP) {
    x <- hens[[paste0("d_", s)]]
    fwrite(cbind(fam, dose = x, dose_x_carrier = x * hens$carrier), file.path(g, paste0("qcovar_", gsub(":", "_", s), ".txt")),
           sep = " ", col.names = FALSE, na = "NA", quote = FALSE)
}
bg <- merge(hens[, .(Patient_ID)], ara[def == names(defs)[1], .(Patient_ID, ara10 = share * 10)], by = "Patient_ID", all.x = TRUE, sort = FALSE)
fwrite(cbind(fam, bg[match(hens$Patient_ID, Patient_ID), .(ara10)]), file.path(g, "qcovar_background.txt"), sep = " ", col.names = FALSE, na = "NA", quote = FALSE)
# our estimates in the same parametrisation, for comparison with GCTA
cmp <- list()
for (s in variants$SNP) for (tr in traits) {
    d <- hens[!is.na(get(tr)) & !is.na(get(paste0("d_", s)))]
    x <- d[[paste0("d_", s)]]
    fit <- fit_lmm(d[[tr]], cbind(group_matrix(d), dose = x, dose_x_carrier = x * d$carrier), d$Patient_ID)
    cmp[[length(cmp) + 1]] <- data.table(SNP = s, trait = tr, term = c("dose", "dose_x_carrier"),
                                         rbind(contrast(fit, "dose"), contrast(fit, "dose_x_carrier")), h2 = fit$h2)
}
fwrite(rbindlist(cmp), file.path(outdir, "custom_reml_for_gcta.txt"), sep = "\t")
cat("\nGCTA input written to", g, "\n")
