# args <- c("INTERMEDIATE/sigregions/regions.raw", "INTERMEDIATE/FounderDetect/ped.rds", "RESULTS/sigregions/regions.txt",
#           "DATA/geno/ensembl_genes_GRCg6a.txt",
#           "RESULTS/sigregions/variants.txt", "RESULTS/sigregions/sig_origin.txt", "RESULTS/sigregions/origin_summary.txt",
#           "RESULTS/sigregions/genes.txt",
#           <the significant-variant files used in define_regions.r>)
# Allele origin of every significant variant in the regions:
#   Araucana allele = the allele more frequent in the Araucana founders than in the White Layer founders;
#   is it absent from the White Layer founders, and (for variants significant for b*) is the b*-raising allele the Araucana allele?
# variants.txt: the top variant of each region with its Araucana allele, for the carrier x non-carrier test.
# genes.txt: Ensembl genes overlapping each region.
args <- commandArgs(TRUE)
args

library(data.table)

raw <- fread(args[1])
ped <- as.data.table(readRDS(args[2]))
reg <- fread(args[3])
genes <- fread(args[4], header = TRUE, na.strings = "")
out_var <- args[5]
out_origin <- args[6]
out_sum <- args[7]
out_genes <- args[8]
files <- args[9:length(args)]

raw[, IID := as.character(IID)]
ara_ids <- as.character(ped[Generation == "Founder_Araucana", Patient_ID])
wl_ids <- as.character(ped[Generation %in% c("Founder", "FounderBC1", "FounderBC2"), Patient_ID])
cat("Araucana founders genotyped:", sum(raw$IID %in% ara_ids), "| White Layer founders genotyped:", sum(raw$IID %in% wl_ids), "\n")

founder_freq <- function(snp) {
    col <- names(raw)[startsWith(names(raw), paste0(snp, "_"))]
    if (length(col) != 1) stop("no single column for ", snp)
    a1 <- sub(".*_", "", col)
    parts <- strsplit(snp, ":")[[1]]   # chr:pos:REF:ALT
    a2 <- setdiff(parts[3:4], a1)
    f_ara <- mean(raw[IID %in% ara_ids][[col]], na.rm = TRUE) / 2
    f_wl <- mean(raw[IID %in% wl_ids][[col]], na.rm = TRUE) / 2
    if (f_ara >= f_wl) data.table(allele = a1, freq_Araucana = f_ara, freq_WL = f_wl)
    else data.table(allele = a2, freq_Araucana = 1 - f_ara, freq_WL = 1 - f_wl)
}

# all significant variants, with the GWAS that found them
sig <- rbindlist(lapply(files, function(f) {
    s <- fread(f)
    if (!nrow(s)) return(NULL)
    s[, .(chr = Chr, SNP, bp, A1, A2, b, p, source = sub("\\.txt$", "", sub(".*sigSNP/", "", f)))]
}))
sig <- reg[, .(region, chr, start, end)][sig, on = .(chr, start <= bp, end >= bp), nomatch = 0L]
setnames(sig, c("start", "end"), c("bp", "bp_end"))[, bp_end := NULL]

# one row per variant: sources, and the b* direction from its strongest single-trait b* result
var_sig <- sig[, .(sources = paste(sort(unique(source)), collapse = ","), min_p = min(p)), by = .(region, chr, SNP, bp)]
bdir <- sig[grepl("mlma_impute/.*/bmean_", source)][order(p)][, .SD[1], by = SNP][, .(SNP, b_star = b, b_up_allele = ifelse(b > 0, A1, A2))]
orig <- merge(var_sig, bdir, by = "SNP", all.x = TRUE)
orig <- cbind(orig, rbindlist(lapply(orig$SNP, founder_freq)))
orig[, b_up_is_Araucana := ifelse(is.na(b_up_allele), NA, b_up_allele == allele)]
orig[, origin := fifelse(freq_WL == 0, "Araucana allele absent from WL founders",
                 fifelse(freq_Araucana > freq_WL, "Araucana allele more frequent than in WL founders", "no Araucana excess"))]
setorder(orig, chr, bp)
dir.create(dirname(out_origin), showWarnings = FALSE, recursive = TRUE)
fwrite(orig, out_origin, sep = "\t")

summ <- orig[, .(n_sig = .N, absent_in_WL = sum(freq_WL == 0), median_freq_WL = median(freq_WL), max_freq_WL = max(freq_WL),
                 min_freq_Araucana = min(freq_Araucana), max_freq_Araucana = max(freq_Araucana),
                 n_b_tested = sum(!is.na(b_up_is_Araucana)), b_up_Araucana = sum(b_up_is_Araucana, na.rm = TRUE)), by = region]
summ <- merge(reg[, .(region, chr, start, end, sources, top_source, top_SNP, top_p, n_tied)], summ, by = "region", sort = FALSE)
print(summ)
fwrite(summ, out_sum, sep = "\t")

# top variant of each region, with its Araucana allele; ordered by P (the first is used in the Araucana background test)
var <- merge(reg[, .(region, SNP = top_SNP, pos = top_pos, Pval = top_p, top_source, n_tied, tied_start, tied_end)],
             orig[, .(SNP, allele, freq_Araucana, freq_WL, b_up_is_Araucana)], by = "SNP", sort = FALSE)
setorder(var, Pval)
print(var)
fwrite(var, out_var, sep = "\t")

# genes overlapping each region
setnames(genes, 1:6, c("chr", "start", "end", "gene_id", "gene_id_ver", "gene_name"))
genes[, chr := suppressWarnings(as.integer(chr))]
g <- unique(genes[!is.na(chr), .(chr, start, end, gene_id, gene_name)], by = "gene_id")
g <- reg[, .(region, chr, rs = start, re = end)][g, on = .(chr), allow.cartesian = TRUE, nomatch = 0L][end >= rs & start <= re]
g <- g[, .(region, chr, start, end, gene_id, gene_name)][order(chr, start)]
print(g[, .(n_genes = .N, named = paste(na.omit(gene_name), collapse = " ")), by = region])
fwrite(g, out_genes, sep = "\t")
