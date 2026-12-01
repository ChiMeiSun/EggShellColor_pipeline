# args <- c("DATA/pheno/IMAGE_metadata_traits.csv", "INTERMEDIATE/FounderDetect/ped.rds", "INTERMEDIATE/FounderDetect/map.rds",
#           "RESULTS/Blocklist/blocklist.rds", "RESULTS/gcta/GRM/GRM_bin_imputed_QC_all", "INTERMEDIATE/tests/chr12.raw",
#           "RESULTS/sigregions/variants.txt", "RESULTS/sigregions/regions.txt", "INTERMEDIATE/gcta_int",
#           "RESULTS/gcta/tests/insertion_region.txt", "RESULTS/sigregions/alt_top_variants.txt", "INTERMEDIATE/sigregions/regions.raw",
#           "RESULTS/gcta/sigSNP/mlma_impute/all/amean_all.txt",
#           "RESULTS/gcta/sigSNP/mlma_impute/all/Lmean_all.txt", "RESULTS/gcta/sigSNP/metaGWAS/Labmean_all.txt")
# Input files for the GCTA models of the carrier x ww test and the Araucana background test (run in run_gcta_interaction.sh,
# collected by collect_gcta_interaction.r). Hen means of BC1, BC2 and IC; generation x EAV-HP genotype (group) is the discrete
# covariate in every model, the imputed GRM the random effect (gcta64 --reml --reml-est-fix).
# 1. top variant of each significant b* region, dose = copies of the Araucana allele:
#    A: dose + dose x carrier        -> dose = effect in ww, dose x carrier = carriers minus ww (Wald test of the difference)
#    B: dose + dose x ww             -> dose = effect in carriers
#    C: dose in ww, Bw and BB        -> effect in each genotype (offspring and IC)
#    in all offspring and within BC1, BC2 and IC; A and B also on colour standardised within group (scale check)
#    S: dose only, fitted separately in carriers and in ww hens (own h2 and residual variance in each)
#    sensitivity: A and B in all offspring at the top variants of the other GWAS of a region (alt_top_variants.txt, rule
#    region_sources), where they differ from the top variant used (lowest P in the b* GWAS in all hens)
# 2. Araucana share of the genome (founder detection; each marker weighted by half the distance to its two neighbours),
#    per 10 percentage points (ara10), in all offspring (carriers and ww hens both carry Araucana background):
#      insReg_alone:    share without the insertion region (rest of chr 1 kept)
#      noChr1_alone:    share without chr 1
#      noChr1_withLoci: share without chr 1, plus the doses of the four top variants (separately in ww and in carriers)
#    Insertion region: chr 1 regions (variants > 1 Mb apart start a new region) significant in each of the imputed GWAS
#    of a* and L* in all hens and the L*a*b* metaGWAS in all hens, and overlapping a region in the other two;
#    from the first start to the last end of these regions, extended by 1 Mb on each side (written to the insertion region file).
#    The same models without the GRM are fitted with lm() in collect_gcta_interaction.r.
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
out <- args[9]
out_ins <- args[10]
alt <- fread(args[11])
rraw_file <- args[12]
sig_ins <- args[13:length(args)]
unlink(file.path(out, "files"), recursive = TRUE)   # start clean, so no file of an earlier run is left over
dir.create(file.path(out, "files"), showWarnings = FALSE, recursive = TRUE)
traits <- c("Lmean", "amean", "bmean")
flank <- 2e6

gid <- fread(paste0(grm, ".grm.id"), header = FALSE, colClasses = "character")
hens <- meta[n_records > 0 & !is.na(EAVHP) & Patient_ID %in% gid$V2 & Generation %in% c("BC1", "BC2", "IC")]
hens[, Patient_ID := as.character(Patient_ID)]
hens[, FID := gid$V1[match(Patient_ID, gid$V2)]]
hens[, group := paste0(Generation, "_", EAVHP)]
hens[, carrier := as.integer(EAVHP %in% c("BB", "Bw"))]
# colour standardised within group (mean 0, SD 1)
for (tr in traits) hens[, paste0(tr, "_z") := (get(tr) - mean(get(tr), na.rm = TRUE)) / sd(get(tr), na.rm = TRUE), by = group]

# doses of the top variants as copies of the Araucana allele (allele from rule sigregions_origin)
raw[, IID := as.character(IID)]
snps <- variants$SNP
for (s in snps) {
    col <- names(raw)[startsWith(names(raw), paste0(s, "_"))]
    x <- raw[[col]]
    if (sub(".*_", "", col) != variants[SNP == s, allele]) x <- 2 - x
    hens[, paste0("d_", s) := x[match(Patient_ID, raw$IID)]]
}

# doses of the alternative top variants (sensitivity check), from the genotypes of all variants in the regions
if (nrow(alt)) {
    h <- names(fread(rraw_file, nrows = 0))
    cols <- unname(sapply(alt$SNP, function(s) h[startsWith(h, paste0(s, "_"))]))
    rr <- fread(rraw_file, select = c("IID", cols))[, IID := as.character(IID)]
    for (k in seq_len(nrow(alt))) {
        x <- rr[[cols[k]]]
        if (sub(".*_", "", cols[k]) != alt$allele[k]) x <- 2 - x
        hens[, paste0("d_", alt$SNP[k]) := x[match(Patient_ID, rr$IID)]]
    }
}

# Araucana share --------------------------------------------------------------------------
n_Ara <- ped[Generation == "Founder_Araucana", .N] * 2
win <- reg[, .(chr = as.character(chr), start = start - flank, end = end + flank)]
# insertion region from the GWAS whose chr 1 signal follows the insertion
ireg <- rbindlist(lapply(sig_ins, function(f) {
    d <- fread(f)[Chr == 1][order(bp)]
    d[, g := cumsum(c(1, diff(bp) > 1e6))][, .(start = min(bp), end = max(bp), n = .N), by = g][, gwas := f]
}))
ireg[, n_overlap := sapply(seq_len(.N), function(i)
    uniqueN(ireg[gwas != ireg$gwas[i] & start <= ireg$end[i] & end >= ireg$start[i], gwas]))]
keep <- ireg[n_overlap == length(sig_ins) - 1]
ins_flank <- 1e6   # extended by 1 Mb on each side (conservative)
ins <- data.table(chr = "1", start = min(keep$start) - ins_flank, end = max(keep$end) + ins_flank)
cat("chr 1 regions of the insertion GWAS:\n"); print(ireg)
cat("insertion region: chr 1", ins$start, "-", ins$end, "\n")
fwrite(cbind(ins, regions = paste(keep[, sprintf("%s:%d-%d", basename(gwas), start, end)], collapse = "; ")), out_ins, sep = "\t")

# share definitions (names without "_"): which chromosomes and windows are left out
defs <- list(insReg = list(chrs = character(0), win = ins),
             noChr1 = list(chrs = "1", win = win[0]))
ara <- list()
for (gen in c("BC1", "BC2", "IC")) {
    ped_ids <- as.character(ped[Generation == gen]$Patient_ID)
    for (chrom in names(blocklist[[gen]])) {
        m <- blocklist[[gen]][[chrom]]
        if (inherits(m, "try-error")) next
        pos <- map[CHROM == chrom]$POS
        w <- (c(diff(pos), 0) + c(0, diff(pos))) / 2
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
for (k in names(defs)) hens[, paste0("ara10_", k) := ara[def == k][match(hens$Patient_ID, Patient_ID), share * 10]]

# files ----------------------------------------------------------------------------------------
fw <- function(d, f) fwrite(d, file.path(out, "files", f), sep = " ", col.names = FALSE, na = "NA", quote = FALSE)
# colour centred on its group mean: group is a fixed effect in every model, so the estimates do not change, but GCTA's
# starting values (taken from the total variance, which for a* is mostly the carrier vs ww difference) become sensible
for (tr in traits) hens[, paste0(tr, "_c") := get(tr) - mean(get(tr), na.rm = TRUE), by = group]
fw(hens[, c("FID", "Patient_ID", paste0(traits, "_c")), with = FALSE], "pheno_raw.txt")
fw(hens[, c("FID", "Patient_ID", paste0(traits, "_z")), with = FALSE], "pheno_z.txt")
fw(hens[, .(FID, Patient_ID, group)], "covar.txt")
subsets <- list(offspring = hens, BC1 = hens[Generation == "BC1"], BC2 = hens[Generation == "BC2"], IC = hens[Generation == "IC"],
                carriers = hens[carrier == 1], ww = hens[carrier == 0])
for (s in names(subsets)) fw(subsets[[s]][, .(FID, Patient_ID)], paste0("keep_", s, ".txt"))

jobs <- list()
# one qcovar file per variant and design (all hens; the subset is chosen with --keep, the trait with --mpheno), named by
# content, e.g. qcovar_12-3374069-C-T_A.txt; the job name says what the run is, e.g.
# interaction_offspring_raw_A_12-3374069-C-T_bmean, so names do not depend on the order in which jobs are added
add_job <- function(analysis, snp, subset, scale, param, qnames, qdata) {
    tag <- if (is.na(snp)) "share" else gsub(":", "-", snp)
    qfile <- paste0("qcovar_", tag, "_", param, ".txt")
    if (!file.exists(file.path(out, "files", qfile))) fw(cbind(hens[, .(FID, Patient_ID)], qdata), qfile)
    for (tr in traits) jobs[[length(jobs) + 1]] <<- data.table(job = paste(analysis, subset, scale, param, tag, tr, sep = "_"),
        qfile = qfile, analysis = analysis, SNP = snp, subset = subset, scale = scale, param = param, trait = tr,
        mpheno = match(tr, traits), pheno = paste0("pheno_", scale, ".txt"), keep = paste0("keep_", subset, ".txt"),
        qcovar = paste(qnames, collapse = ","))
}
# one GCTA run per job line (trait)
for (s in snps) {
    x <- hens[[paste0("d_", s)]]; car <- hens$carrier
    for (sub in c("offspring", "BC1", "BC2", "IC")) {
        for (sc in if (sub == "offspring") c("raw", "z") else "raw") {
            add_job("interaction", s, sub, sc, "A", c("dose", "dose_x_carrier"), data.table(x, x * car))
            add_job("interaction", s, sub, sc, "B", c("dose", "dose_x_ww"), data.table(x, x * (1 - car)))
        }
        if (sub %in% c("offspring", "IC"))
            add_job("interaction", s, sub, "raw", "C", c("dose_ww", "dose_Bw", "dose_BB"),
                    data.table(x * (hens$EAVHP == "ww"), x * (hens$EAVHP == "Bw"), x * (hens$EAVHP == "BB")))
    }
    # S: carriers and ww fitted separately, each with its own h2 and residual variance (check of the common residual variance)
    for (sub in c("carriers", "ww")) add_job("interaction", s, sub, "raw", "S", "dose", data.table(x))
}
for (s in alt$SNP) {   # sensitivity: alternative top variants, all offspring
    x <- hens[[paste0("d_", s)]]; car <- hens$carrier
    add_job("sensitivity", s, "offspring", "raw", "A", c("dose", "dose_x_carrier"), data.table(x, x * car))
    add_job("sensitivity", s, "offspring", "raw", "B", c("dose", "dose_x_ww"), data.table(x, x * (1 - car)))
}
D <- as.matrix(hens[, paste0("d_", snps), with = FALSE])
add_job("background", NA, "offspring", "raw", "insReg_alone", "ara10", data.table(hens$ara10_insReg))
add_job("background", NA, "offspring", "raw", "noChr1_alone", "ara10", data.table(hens$ara10_noChr1))
add_job("background", NA, "offspring", "raw", "noChr1_withLoci", c("ara10", paste0("ww_", snps), paste0("car_", snps)),
        data.table(hens$ara10_noChr1, D * (1 - hens$carrier), D * hens$carrier))
jobs <- rbindlist(jobs)
fwrite(jobs, file.path(out, "jobs.txt"), sep = "\t", na = "NA", quote = FALSE)   # no empty fields: bash read merges consecutive tabs
# hen-level data for the models without the GRM and for the SD of the share
fwrite(hens, file.path(out, "hens.txt"), sep = "\t")
cat(nrow(jobs), "GCTA runs written to", out, "\n")
