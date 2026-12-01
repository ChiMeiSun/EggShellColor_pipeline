# args <- c("RESULTS/sigregions/regions.txt", "RESULTS/sigregions/regions.range",
#           "RESULTS/gcta/sigSNP/mlma_impute/all/bmean_all.txt",
#           "RESULTS/gcta/sigSNP/mlma_impute/ww/bmean_ww.txt", ... , "RESULTS/gcta/sigSNP/metaGWAS/Labmean_ww.txt")
# Significant regions to follow up, from
#   - the imputed b* GWAS in all hens (primary; b* is barely affected by the insertion), and
#   - the imputed L*, a* and b* GWAS and the metaGWAS within BB, Bw and ww hens, where the insertion is constant.
# The L*/a* GWAS and the metaGWAS in all hens are not used: there, chr 1 is dominated by the insertion and its linked segment.
# Significant variants of all sources are pooled; variants more than 1 Mb apart start a new region.
# Top variant of a region: lowest P in the primary GWAS; if the region is not significant there, lowest P in the
# within-genotype single-trait GWAS, and otherwise in the within-genotype metaGWAS
# (ties, i.e. variants in complete LD with the same P: lowest position).
args <- commandArgs(TRUE)
args

library(data.table)

out_reg <- args[1]
out_rng <- args[2]
files <- args[3:length(args)]
primary <- files[1]
gap <- 1e6

sig <- rbindlist(lapply(files, function(f) {
    s <- fread(f)
    if (!nrow(s)) return(NULL)
    src <- sub("\\.txt$", "", sub(".*sigSNP/", "", f))   # e.g. mlma_impute/ww/bmean_ww, metaGWAS/Labmean_Bw
    s[, .(Chr, SNP, bp, p, source = src,
          rank = fifelse(f == primary, 1L, fifelse(grepl("metaGWAS", f), 3L, 2L)))]
}))
cat("significant variants per source:\n"); print(sig[, .N, by = source])

u <- unique(sig[, .(Chr, bp)])
setorder(u, Chr, bp)
u[, region_id := cumsum(c(1, diff(bp) > gap | diff(Chr) != 0))]
sig <- merge(sig, u, by = c("Chr", "bp"))

reg <- sig[, {
    best <- .SD[rank == min(rank)]
    tied <- best[p == min(p)][order(bp)]
    .(start = min(bp), end = max(bp), n_sig = uniqueN(SNP), sources = paste(sort(unique(source)), collapse = ","),
      top_source = tied$source[1], top_SNP = tied$SNP[1], top_pos = tied$bp[1], top_p = tied$p[1],
      n_tied = nrow(tied), tied_start = min(tied$bp), tied_end = max(tied$bp))
}, by = .(Chr, region_id)]
reg[, region := sprintf("%d:%d-%d", Chr, start, end)]
setnames(reg, "Chr", "chr")
setcolorder(reg, c("region", "chr", "start", "end"))
reg[, region_id := NULL]
print(reg)

dir.create(dirname(out_reg), showWarnings = FALSE, recursive = TRUE)
fwrite(reg, out_reg, sep = "\t")
fwrite(reg[, .(chr, start, end, region)], out_rng, sep = "\t", col.names = FALSE)
