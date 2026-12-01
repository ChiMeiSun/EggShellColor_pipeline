# args <- c("DATA/pheno/IMAGE_metadata_traits.csv", "INTERMEDIATE/FounderDetect/ped.rds", "INTERMEDIATE/FounderDetect/map.rds",
#     "RESULTS/Blocklist/blocklist.rds", "RESULTS/gcta/GRM/GRM_bin_imputed_QC_all",
#     "INTERMEDIATE/tests/chr12.raw", "INTERMEDIATE/tests/chrZ.raw", "RESULTS/gcta/tests", "RESULTS/chr12/variants.txt")
# Three checks on hen means, with generation x EAV-HP as fixed effect and the imputed GRM as random effect:
# 1. does the chr12 allele act differently in insertion carriers and non-carriers?
# 2. within a generation x genotype group, do hens with more Araucana background have different colour?
# 3. how are chr Z genotypes coded in hens and cocks?
args <- commandArgs(TRUE)
args

library(data.table)

meta <- fread(args[1])
ped <- as.data.table(readRDS(args[2]))
map <- as.data.table(readRDS(args[3]))
blocklist <- readRDS(args[4])
grm <- args[5]
raw12 <- fread(args[6])
rawZ <- fread(args[7])
outdir <- args[8]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

traits <- c("Lmean", "amean", "bmean")
# top variant of each significant b* region with its Araucana allele (rule sigregion_origin), ordered by P;
# the first (strongest, chr 12) is used as the chr 12 allele in the Araucana background test
variants <- fread(args[9])
ref_allele <- setNames(variants$allele, variants$SNP)
print(variants)
snpZ <- "rs317760676"

# GRM ---------------------------------------------------------------------------------
ids <- as.character(fread(paste0(grm, ".grm.id"), header = FALSE)$V2)
n <- length(ids)
K_all <- matrix(0, n, n, dimnames = list(ids, ids))
K_all[upper.tri(K_all, diag = TRUE)] <- readBin(paste0(grm, ".grm.bin"), "numeric", size = 4, n = n * (n + 1) / 2)
K_all[lower.tri(K_all)] <- t(K_all)[lower.tri(K_all)]

# mixed model: y = X b + g + e, g ~ N(0, h2 K s2), e ~ N(0, (1 - h2) s2), fitted by REML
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
    data.table(est = est, se = se, z = est / se, p = 2 * pnorm(-abs(est / se)))
}

# hens with colour, genotype and GRM
hens <- meta[n_records > 0 & !is.na(EAVHP) & Patient_ID %in% ids & Generation %in% c("BC1", "BC2", "IC")]
hens[, group := paste0(Generation, "_", EAVHP)]
hens[, carrier := EAVHP %in% c("BB", "Bw")]
group_matrix <- function(d) model.matrix(~ 0 + group, d)

# 1. chr12 x insertion ----------------------------------------------------------------
dose_of <- function(raw, snp) {
    col <- names(raw)[startsWith(names(raw), paste0(snp, "_"))]
    if (length(col) != 1) stop("no single column for ", snp)
    allele <- sub(".*_", "", col)
    x <- raw[[col]]
    if (allele != ref_allele[[snp]]) x <- 2 - x
    x
}

res_int <- list()
freq <- list()
for (snp in names(ref_allele)) {
    dose <- data.table(Patient_ID = as.character(raw12$IID), dose = dose_of(raw12, snp))

    # frequency in every generation, to see where the allele comes from
    fped <- merge(dose, ped[, .(Patient_ID = as.character(Patient_ID), Generation)], by = "Patient_ID")
    fhen <- merge(dose, hens[, .(Patient_ID, Generation = group)], by = "Patient_ID")
    freq[[snp]] <- rbind(
        fped[!is.na(dose), .(set = "all genotyped", n = .N, freq = mean(dose) / 2, n_with_allele = sum(dose > 0)), by = Generation],
        fhen[!is.na(dose), .(set = "hens with colour", n = .N, freq = mean(dose) / 2, n_with_allele = sum(dose > 0)), by = Generation])
    freq[[snp]][, SNP := snp]

    d0 <- merge(hens, dose, by = "Patient_ID")[!is.na(dose)]
    d0[, c("dose_ww", "dose_carrier") := .(dose * !carrier, dose * carrier)]
    d0[, c("dose_Bw", "dose_BB") := .(dose * (EAVHP == "Bw"), dose * (EAVHP == "BB"))]

    for (subset_name in c("offspring", "BC1", "BC2", "IC")) {
        d <- if (subset_name == "offspring") d0 else d0[Generation == subset_name]
        for (tr in traits) {
            dt <- d[!is.na(get(tr))]
            fit <- fit_lmm(dt[[tr]], cbind(group_matrix(dt), dose_ww = dt$dose_ww, dose_carrier = dt$dose_carrier), dt$Patient_ID)
            out <- rbind(
                data.table(term = "effect in ww", contrast(fit, "dose_ww")),
                data.table(term = "effect in carriers", contrast(fit, "dose_carrier")),
                data.table(term = "carriers minus ww", contrast(fit, "dose_carrier", "dose_ww")))
            if (subset_name %in% c("offspring", "IC")) {
                fit3 <- fit_lmm(dt[[tr]], cbind(group_matrix(dt), dose_ww = dt$dose_ww, dose_Bw = dt$dose_Bw, dose_BB = dt$dose_BB), dt$Patient_ID)
                out <- rbind(out,
                    data.table(term = "effect in Bw", contrast(fit3, "dose_Bw")),
                    data.table(term = "effect in BB", contrast(fit3, "dose_BB")))
            }
            out[, c("SNP", "allele", "subset", "trait", "n", "h2") := .(snp, ref_allele[[snp]], subset_name, tr, fit$n, fit$h2)]
            res_int[[length(res_int) + 1]] <- out
        }
    }
}
res_int <- rbindlist(res_int)
setcolorder(res_int, c("SNP", "allele", "subset", "trait", "term", "est", "se", "z", "p", "n", "h2"))
fwrite(res_int, file.path(outdir, "chr12_interaction.txt"), sep = "\t")
fwrite(rbindlist(freq), file.path(outdir, "chr12_origin.txt"), sep = "\t")

# 2. Araucana background and colour ---------------------------------------------------
# blocklist: one matrix per generation and chromosome, markers in rows, offspring haplotypes in columns,
# values are the founder haplotype; values up to n_Ara are Araucana
n_Ara <- ped[Generation == "Founder_Araucana", .N] * 2
ara <- list()
for (gen in c("BC1", "BC2", "IC")) {
    ped_ids <- as.character(ped[Generation == gen]$Patient_ID)
    for (chrom in names(blocklist[[gen]])) {
        m <- blocklist[[gen]][[chrom]]
        if (inherits(m, "try-error")) next
        # weight each marker by half of the distance to both neighbours
        pos <- map[CHROM == chrom]$POS
        w <- (c(diff(pos), 0) + c(0, diff(pos))) / 2
        ara[[length(ara) + 1]] <- data.table(
            Patient_ID = ped_ids[floor((seq_len(ncol(m)) + 1) / 2)],
            chrom = chrom, ara_bp = colSums((m <= n_Ara) * w), tot_bp = sum(w))
    }
}
ara <- rbindlist(ara)
# background leaves out chr1 (insertion) and chr12 (the second locus)
ara_bg <- ara[!chrom %in% c("1", "12"), .(ara_bg = sum(ara_bp) / sum(tot_bp)), by = Patient_ID]

d1 <- merge(hens, ara_bg, by = "Patient_ID")
dose1 <- data.table(Patient_ID = as.character(raw12$IID), dose12 = dose_of(raw12, names(ref_allele)[1]))
d1 <- merge(d1, dose1, by = "Patient_ID", all.x = TRUE)
# effect per 10 percentage points more Araucana genome
d1[, ara10 := ara_bg * 10]

means <- d1[, c(list(n = .N, ara_bg_mean = mean(ara_bg), ara_bg_sd = sd(ara_bg)),
                lapply(.SD, mean, na.rm = TRUE)), by = .(Generation, EAVHP), .SDcols = traits][order(Generation, EAVHP)]
fwrite(means, file.path(outdir, "dilution_means.txt"), sep = "\t")

sets <- c(list(offspring = d1, carriers = d1[carrier == TRUE], ww = d1[carrier == FALSE]),
          split(d1, by = "group", sorted = TRUE))
res_dil <- list()
for (s in names(sets)) {
    for (tr in traits) {
        dt <- sets[[s]][!is.na(get(tr))]
        X <- if (uniqueN(dt$group) > 1) group_matrix(dt) else matrix(1, nrow(dt), 1, dimnames = list(NULL, "mean"))
        # with and without the GRM: the GRM also captures Araucana background, so the two bracket the effect
        ols <- lm(dt[[tr]] ~ 0 + X + dt$ara10)
        co <- summary(ols)$coefficients
        res_dil[[length(res_dil) + 1]] <- data.table(set = s, trait = tr, model = "no GRM", est = co[nrow(co), 1], se = co[nrow(co), 2], p = co[nrow(co), 4], n = nrow(dt))
        fit <- fit_lmm(dt[[tr]], cbind(X, ara10 = dt$ara10), dt$Patient_ID)
        res_dil[[length(res_dil) + 1]] <- data.table(set = s, trait = tr, model = "GRM", contrast(fit, "ara10")[, .(est, se, p)], n = fit$n)
        # does the chr12 allele account for the effect?
        dc <- dt[!is.na(dose12)]
        Xc <- if (uniqueN(dc$group) > 1) group_matrix(dc) else matrix(1, nrow(dc), 1, dimnames = list(NULL, "mean"))
        Xc <- cbind(Xc, dose12 = dc$dose12 * !dc$carrier, dose12c = dc$dose12 * dc$carrier)
        ols2 <- lm(dc[[tr]] ~ 0 + Xc + dc$ara10)
        co2 <- summary(ols2)$coefficients
        res_dil[[length(res_dil) + 1]] <- data.table(set = s, trait = tr, model = "no GRM, chr12 allele added", est = co2[nrow(co2), 1], se = co2[nrow(co2), 2], p = co2[nrow(co2), 4], n = nrow(dc))
    }
}
fwrite(rbindlist(res_dil), file.path(outdir, "dilution_test.txt"), sep = "\t")

# 3. chr Z coding ---------------------------------------------------------------------
geno <- as.matrix(rawZ[, -(1:6)])
het <- data.table(Patient_ID = as.character(rawZ$IID), het_rate = rowMeans(geno == 1, na.rm = TRUE))
het <- merge(het, meta[, .(Patient_ID, Sex)], by = "Patient_ID")
z_sum <- het[, .(n = .N, mean_het = mean(het_rate), median_het = median(het_rate), max_het = max(het_rate)), by = Sex]
col <- names(rawZ)[startsWith(names(rawZ), paste0(snpZ, "_"))]
z_top <- merge(data.table(Patient_ID = as.character(rawZ$IID), geno = rawZ[[col]]), meta[, .(Patient_ID, Sex, Generation, bmean)], by = "Patient_ID")
z_counts <- z_top[, .(n = .N, bmean = mean(bmean, na.rm = TRUE)), by = .(Sex, Generation, geno)][order(Sex, Generation, geno)]
z_counts[, counted_allele := sub(".*_", "", col)]
fwrite(z_sum, file.path(outdir, "chrZ_het_by_sex.txt"), sep = "\t")
fwrite(z_counts, file.path(outdir, "chrZ_top_snp.txt"), sep = "\t")

print(res_int[subset == "offspring" & SNP == names(ref_allele)[1]])
print(means)
print(rbindlist(res_dil)[set %in% c("offspring", "carriers", "ww")])
print(z_sum)
