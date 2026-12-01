# Imputation quality in the significant b* regions, and array vs imputed GWAS at the array variants.
# Run from ~/ms-ag-labwei/EggShellColor_Snakemake with the IMAGE_SCM environment (needs bcftools and plink).
# args <- c("../FineMapping_Snakemake/Snakemake_Liftover_Impute/Output/Imputed/bcftools_lifted_imputed_gt.vcf.gz", "RESULTS/sigregions/regions.txt",
#           "RESULTS/sigregions/sig_origin.txt", "INTERMEDIATE/FounderDetect/ped.rds", "RESULTS/sigregions/impqc")
# Outputs in the out dir:
#   dr2_variants.txt   every variant of the unfiltered imputed VCF within 0.5 Mb of a region: DR2, AF, imputed or genotyped
#   dr2_summary.txt    per region: number of variants, share imputed, DR2 of imputed variants, share passing DR2 >= 0.8
#   array_vs_imp.txt   every array variant in the windows: in the imputed data?, DR2, array and imputed GWAS P (b*, L*)
#   concordance.txt    array vs imputed genotype per array variant (all hens and Araucana founders)
args <- commandArgs(TRUE)
args
library(data.table)

vcf <- args[1]
reg <- fread(args[2])
sig <- fread(args[3])
ped <- as.data.table(readRDS(args[4]))
out <- args[5]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
pad <- 5e5
arr <- "INTERMEDIATE/ori/IMAGE_QC"
imp <- "INTERMEDIATE/beagleimpute/bcftools_lifted_imputed_gt_QC"

reg[, `:=`(ws = pmax(1, start - pad), we = end + pad)]
win <- reg[, .(region, chr, start, end, ws, we)]
inwin <- function(d) {
    d <- copy(d)[, `:=`(p1 = pos, p2 = pos)]
    win[d, on = .(chr, ws <= p1, we >= p2), nomatch = 0L][, `:=`(ws = NULL, we = NULL)]
}

# 1. DR2 of all variants before the DR2 filter
q <- fread(cmd = sprintf("bcftools query -r %s -f '%%CHROM\\t%%POS\\t%%REF\\t%%ALT\\t%%INFO/DR2\\t%%INFO/AF\\t%%INFO/IMP\\n' %s",
                         paste(win[, sprintf("%d:%d-%d", chr, ws, we)], collapse = ","), vcf),
           col.names = c("chr", "pos", "ref", "alt", "DR2", "AF", "IMP"), na.strings = ".", colClasses = list(character = c("IMP", "AF", "DR2")))
q[, `:=`(chr = as.integer(chr), DR2 = as.numeric(sub(",.*", "", DR2)), AF = as.numeric(sub(",.*", "", AF)))]
q[, imputed := IMP %in% c("1", "true", "IMP")]
q[, maf := pmin(AF, 1 - AF)]
q <- inwin(q)
q[, inside := pos >= start & pos <= end]
q[, sig := paste(chr, pos) %in% sig[, paste(chr, bp)]]
fwrite(q, file.path(out, "dr2_variants.txt"), sep = "\t")

s <- q[, .(n = .N, n_imputed = sum(imputed), median_DR2_imputed = median(DR2[imputed]),
           pass_DR2_0.8 = round(mean(DR2[imputed] >= 0.8), 3),
           pass_DR2_0.8_maf05 = round(mean(DR2[imputed & maf >= 0.05] >= 0.8), 3),
           n_sig = sum(sig), median_DR2_sig = median(DR2[sig]), min_DR2_sig = min(DR2[sig])),
       by = .(region, part = fifelse(inside, "region", "flank 0.5 Mb"))][order(region, part != "region")]
cat("\n== DR2 per region (imputed = not on the array) ==\n"); print(s)
fwrite(s, file.path(out, "dr2_summary.txt"), sep = "\t")

# 2. array variants in the windows, and the GWAS P of the array and imputed data at the same position
bim <- fread(paste0(arr, ".bim"), col.names = c("chr", "SNP", "cm", "pos", "A1", "A2"))[, cm := NULL]
bim <- inwin(bim)
bim <- merge(bim, q[, .(chr, pos, DR2, imputed_flag = imputed)], by = c("chr", "pos"), all.x = TRUE)
impbim <- fread(paste0(imp, ".bim"), col.names = c("chr", "SNP_imp", "cm", "pos", "B1", "B2"))[, cm := NULL]
bim <- merge(bim, impbim[chr %in% win$chr], by = c("chr", "pos"), all.x = TRUE)
bim[, status := fifelse(is.na(DR2), "not in imputed VCF", fifelse(is.na(SNP_imp), "removed (DR2 < 0.8 or QC)", "in imputed data"))]
cat("\n== array variants in the windows ==\n"); print(bim[, .N, by = .(region, status)][order(region)])

thr <- c(array = 0.05 / as.numeric(system("wc -l < RESULTS/PCA/array/IMAGE_QC.prune.in", intern = TRUE)),
         imputed = 0.05 / as.numeric(system("wc -l < RESULTS/PCA/impute/bcftools_lifted_imputed_gt_QC.prune.in", intern = TRUE)))
cat("\n== significance thresholds ==\n"); print(signif(thr, 3))

gw <- CJ(trait = c("bmean", "Lmean"), gen = c("all", "offspring", "Bw"))
awk_reg <- paste(win[, sprintf("($1==%d && $3>=%d && $3<=%d)", chr, ws, we)], collapse = " || ")
readm <- function(f) fread(cmd = sprintf("awk 'NR==1 || %s' %s", awk_reg, f))[, .(chr = Chr, pos = bp, p)]
for (k in seq_len(nrow(gw))) {
    tg <- paste0(gw$trait[k], "_", gw$gen[k])
    a <- readm(sprintf("RESULTS/gcta/mlma/%s/%s.mlma", gw$gen[k], tg)); setnames(a, "p", paste0("pArr_", tg))
    b <- readm(sprintf("RESULTS/gcta/mlma_impute/%s/%s.mlma", gw$gen[k], tg))[, .(p = min(p)), by = .(chr, pos)]
    setnames(b, "p", paste0("pImp_", tg))
    bim <- merge(merge(bim, a, by = c("chr", "pos"), all.x = TRUE), b, by = c("chr", "pos"), all.x = TRUE)
}
setorder(bim, chr, pos)
fwrite(bim, file.path(out, "array_vs_imp.txt"), sep = "\t")
pc <- grep("^p(Arr|Imp)_", names(bim), value = TRUE)
cat("\n== array variants with array P < 1e-4 in any b*/L* GWAS: array P vs imputed P at the same position ==\n")
minArr <- suppressWarnings(apply(bim[, grep("^pArr_", pc, value = TRUE), with = FALSE], 1, min, na.rm = TRUE))
top <- bim[minArr < 1e-4]
print(top[, c("region", "SNP", "pos", "status", "DR2", pc), with = FALSE][, (pc) := lapply(.SD, signif, 2), .SDcols = pc])

# 3. genotype concordance array vs imputed at the array variants kept in the imputed data
keep <- bim[status == "in imputed data"]
fwrite(keep[, .(SNP)], file.path(out, "arr.snps"), col.names = FALSE)
fwrite(keep[, .(SNP_imp)], file.path(out, "imp.snps"), col.names = FALSE)
system(sprintf("plink --bfile %s --chr-set 40 --allow-extra-chr --extract %s/arr.snps --recode A --out %s/arr > /dev/null", arr, out, out))
system(sprintf("plink --bfile %s --chr-set 40 --allow-extra-chr --extract %s/imp.snps --recode A --out %s/imp > /dev/null", imp, out, out))
ra <- fread(file.path(out, "arr.raw")); ri <- fread(file.path(out, "imp.raw"))
ids <- intersect(as.character(ra$IID), as.character(ri$IID))
ara <- intersect(ids, as.character(ped[Generation == "Founder_Araucana", Patient_ID]))
ra <- ra[match(ids, as.character(IID))]; ri <- ri[match(ids, as.character(IID))]
conc <- rbindlist(lapply(seq_len(nrow(keep)), function(v) {
    ca <- grep(paste0("^", keep$SNP[v], "_"), names(ra), value = TRUE)
    ci <- grep(paste0("^", keep$SNP_imp[v], "_"), names(ri), value = TRUE)
    if (length(ca) != 1 || length(ci) != 1) return(NULL)
    x <- ra[[ca]]; y <- ri[[ci]]
    if (sub(".*_", "", ca) != sub(".*_", "", ci)) y <- 2 - y   # count the same allele
    ia <- ids %in% ara
    data.table(region = keep$region[v], SNP = keep$SNP[v], pos = keep$pos[v], n = sum(!is.na(x) & !is.na(y)),
               concordance = mean(x == y, na.rm = TRUE), r = suppressWarnings(cor(x, y, use = "complete.obs")),
               concordance_Araucana = mean(x[ia] == y[ia], na.rm = TRUE))
}))
fwrite(conc, file.path(out, "concordance.txt"), sep = "\t")
cat("\n== genotype concordance, array vs imputed data, at the array variants ==\n")
print(conc[, .(n_variants = .N, mean_conc = round(mean(concordance), 4), min_conc = round(min(concordance), 4),
               min_r = round(min(r, na.rm = TRUE), 3), mean_conc_Araucana = round(mean(concordance_Araucana, na.rm = TRUE), 4)), by = region])
cat("Araucana founders in both data sets:", length(ara), "\n")
