# args <- c("RESULTS/sigregions/regions.txt", "RESULTS/sigregions/sig_origin.txt", "RESULTS/sigregions/region_sources.txt",
#           "RESULTS/sigregions/alt_top_variants.txt", <sigSNP files of rule sigregions>)
# For every significant region and every GWAS it was significant in: number of significant variants, their span, and the
# top variant of that GWAS in the region (lowest P; ties: lowest position), next to the top variant used in the analyses
# (rule sigregions_origin: lowest P in the b* GWAS in all hens, which includes carriers and non-carriers and so does not
# favour either group). Top variants of other GWAS that differ from it are written to alt_top_variants.txt and tested
# with the same carrier x ww model as a sensitivity check (prep_gcta_interaction.r).
args <- commandArgs(TRUE)
args

library(data.table)

reg <- fread(args[1])
orig <- fread(args[2])
sig <- args[5:length(args)]
src_of <- function(f) sub("\\.txt$", "", sub(".*/sigSNP/", "", f))

out <- list()
for (i in seq_len(nrow(reg))) {
    r <- reg[i]
    for (s in strsplit(r$sources, ",")[[1]]) {
        f <- sig[src_of(sig) == s]
        if (length(f) != 1) stop("no sigSNP file for ", s)
        d <- fread(f)[Chr == r$chr & bp >= r$start & bp <= r$end][order(p, bp)]
        out[[length(out) + 1]] <- data.table(region = r$region, chr = r$chr, gwas = s, n_sig = nrow(d), from_bp = min(d$bp), to_bp = max(d$bp),
                                             top_SNP = d$SNP[1], top_p = d$p[1], n_tied = sum(d$p == d$p[1]), region_top_SNP = r$top_SNP)
    }
}
out <- rbindlist(out)
out[, top_is_region_top := top_SNP == region_top_SNP]
fwrite(out, args[3], sep = "\t")
print(out)

alt <- unique(out[top_is_region_top == FALSE, .(SNP = top_SNP, region, gwas = paste(gwas, collapse = ",")), by = top_SNP][, top_SNP := NULL])
alt <- merge(alt, orig[, .(SNP, allele)], by = "SNP", sort = FALSE)
fwrite(alt, args[4], sep = "\t")
cat("alternative top variants:\n"); print(alt)
