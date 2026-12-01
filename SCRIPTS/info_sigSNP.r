# args = c("RESULTS/gcta/mlma/ww/a30_ww.mlma", "RESULTS/PCA/array/IMAGE_QC.prune.in", "RESULTS/gcta/sigSNP/mlma/ww/a30_ww.txt")
args <- commandArgs(TRUE)
args

library(data.table)
m = fread(args[1], header=TRUE)
dim(m)
pruneinp <- args[2]
nsnp_ind <- as.integer(system(sprintf("wc -l < %s", pruneinp), intern = TRUE))

outxt <- args[3]
# methods: c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none")
# "BH" same as "FDR" -> Benjamini-Hochberg
# "BY" -> Benjamini-Yekutieli

# adjust p-value
# m$adjp = (p.adjust(m$p, method="bonferroni"))
# sig_m = m[m$adjp < 0.05,]
# sig_m = sig_m[order(sig_m$adjp),]

bonf = 0.05/nrow(m)
adjbonf <- 0.05 / nsnp_ind

# sig_m = m[p < bonf,]
sig_m = m[p < adjbonf,]
sig_m = sig_m[order(p),]
dim(sig_m)

# no significant variant gives a file with only the header, which is a valid result
write.table(sig_m, outxt, quote=FALSE, row.names=FALSE, col.names=TRUE, sep="\t")

if (nrow(sig_m) != 0) {
    print(
        sig_m[, .(
        N = .N,
        minbp = min(bp),
        maxbp = max(bp)
        ), by = Chr][order(Chr)]
    )
}
