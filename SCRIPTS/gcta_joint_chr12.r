# args <- c("INTERMEDIATE/gcta_int", "RESULTS/sigregions/regions.txt", "RESULTS/gcta/GRM/GRM_bin_imputed_QC_all",
#           "INTERMEDIATE/gcta_joint_chr12", "RESULTS/gcta/tests/gcta_joint_chr12.txt", "4")
# Are the two chr 12 regions independent? Both top variants, each with its dose and dose x carrier, fitted in one model of
# all offspring hens (same model as the carrier x ww test of prep_gcta_interaction.r: GCTA --reml --reml-est-fix, imputed
# GRM, generation x genotype fixed). Each variant is fitted once as the target with design A (dose, dose x carrier: effect
# in ww and carriers minus ww) and once with design B (dose, dose x ww: effect in carriers), with the other variant's
# dose and dose x carrier added. Also writes the r2 between the two doses in the phenotyped offspring hens.
args <- commandArgs(TRUE)
args

library(data.table)

dir <- args[1]; grm <- args[3]; out <- args[4]; threads <- args[6]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
reg <- fread(args[2])[chr == 12][order(start)]
if (nrow(reg) != 2) stop("expected two chr 12 regions, found ", nrow(reg))
snps <- reg$top_SNP
rname <- setNames(paste0("chr 12_", 1:2), snps)
tag <- function(s) gsub(":", "-", s)
qf <- function(s, p) fread(file.path(dir, "files", paste0("qcovar_", tag(s), "_", p, ".txt")), header = FALSE)

# r2 between the two doses in the phenotyped offspring hens of the test
hens <- fread(file.path(dir, "hens.txt"))
keep <- fread(file.path(dir, "files", "keep_offspring.txt"), header = FALSE)
h <- hens[Patient_ID %in% keep$V2 & !is.na(bmean)]
x <- h[[paste0("d_", snps[1])]]; y <- h[[paste0("d_", snps[2])]]
r2 <- cor(x, y, use = "complete")^2
cat("phenotyped offspring:", sum(complete.cases(x, y)), " r2 =", round(r2, 3), "\n")
print(table(chr12_1 = x, chr12_2 = y))

res <- list()
for (t in snps) {
    cnd <- setdiff(snps, t)
    for (p in c("A", "B")) {
        q <- merge(qf(t, p), qf(cnd, "A"), by = c("V1", "V2"))
        if (nrow(q) != nrow(qf(t, p))) stop("hens differ between the qcovar files")
        f <- file.path(out, paste0("qcovar_", tag(t), "_", p, "_joint.txt"))
        fwrite(q, f, sep = " ", col.names = FALSE, quote = FALSE)
        for (k in 1:3) {
            job <- paste0("joint_", tag(t), "_", p, "_", c("Lmean", "amean", "bmean")[k])
            st <- system2("gcta64", c("--reml", "--grm", grm, "--pheno", file.path(dir, "files", "pheno_raw.txt"), "--mpheno", k,
                                      "--keep", file.path(dir, "files", "keep_offspring.txt"), "--covar", file.path(dir, "files", "covar.txt"),
                                      "--qcovar", f, "--reml-est-fix", "--thread-num", threads, "--out", file.path(out, job)),
                          stdout = FALSE, stderr = FALSE)
            if (st != 0) stop("GCTA failed: ", job)
            l <- readLines(file.path(out, paste0(job, ".log")))
            i <- grep("Estimatesof fixed effects", l)
            tab <- fread(text = l[(i + 2):(i + 4 + 2)], header = TRUE)[Source %in% c("X_2", "X_3")]
            hsq <- fread(file.path(out, paste0(job, ".hsq")), fill = TRUE)
            n <- as.integer(sub(" observations.*", "", grep("observations", l, value = TRUE)[1]))
            term <- if (p == "A") c("effect in ww", "carriers minus ww") else c("effect in carriers", NA)
            res[[job]] <- data.table(region = rname[t], SNP = t, adjusted_for = paste0(rname[cnd], " (", cnd, ")"),
                                     trait = c("L*", "a*", "b*")[k], term = term, est = tab$Estimate, se = tab$SE, n = n,
                                     h2 = as.numeric(hsq[Source == "V(G)/Vp", Variance]))[!is.na(term)]
        }
    }
}
res <- rbindlist(res)
res[, p := 2 * pnorm(-abs(est / se))]
res[, term := factor(term, c("effect in ww", "effect in carriers", "carriers minus ww"))]
setorder(res, region, trait, term)
res[, term := as.character(term)][, r2_between_top_variants := r2]
setcolorder(res, c("region", "SNP", "adjusted_for", "trait", "term", "est", "se", "p", "n", "h2"))
fwrite(res, args[5], sep = "\t")
print(res[, .(region, trait, term, est = round(est, 3), se = round(se, 3), p = signif(p, 2), n)])
