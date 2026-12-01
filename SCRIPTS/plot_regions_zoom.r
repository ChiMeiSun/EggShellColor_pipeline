# args <- c("RESULTS/sigregions/regions.txt", "RESULTS/sigregions/variants.txt", "DATA/geno/ensembl_genes_GRCg6a.txt",
#           "RESULTS/PCA/impute/bcftools_lifted_imputed_gt_QC.prune.in", "PLOTS/sigregions/regions_zoom.png",
#           "RESULTS/gcta/mlma_impute/all/bmean_all.mlma", "RESULTS/metaGWAS/Labmean_Bw.txt")
# Supplementary Figure 5: zoom-in on the four significant regions. -log10 P against position (region +- 0.5 Mb) from the GWAS
# the top variant was taken from (imputed b* GWAS in all hens for chr 1 and chr 12, L*a*b* metaGWAS in Bw hens for chr 5),
# with the region shaded, the top variant marked, the adjusted Bonferroni threshold, and the genes below.
args <- commandArgs(TRUE)
args

library(data.table)
library(ggplot2)
library(patchwork)

reg <- fread(args[1])[order(chr, start)]
reg[, name := if (.N > 1) paste0(chr, "_", seq_len(.N)) else as.character(chr), by = chr]   # chr 12_1 and 12_2, as in the text
var <- fread(args[2])
genes <- fread(args[3], select = 1:6, col.names = c("chr", "start", "end", "gene_id", "gene_version", "gene_name"))
genes <- unique(genes[gene_name != "" & !grepl("^gga-", gene_name) & chr %in% as.character(1:40), .(chr = as.integer(chr), start, end, gene_name)])   # microRNAs left out   # one row per named gene (the file has one row per GO term)
thr <- 0.05 / as.numeric(system(paste("wc -l <", args[4]), intern = TRUE))
out <- args[5]
gwas_files <- args[6:length(args)]
pad <- 5e5
lab_src <- c("mlma_impute/all/bmean_all" = "imputed GWAS, b*, all hens", "metaGWAS/Labmean_Bw" = "metaGWAS (L*, a*, b*), Bw hens")

read_win <- function(f, chr, from, to) {   # only the window, read with awk (the files are large)
    h <- names(fread(f, nrows = 0))
    cc <- match(intersect(c("Chr", "CHR", "chr"), h)[1], h); bc <- match(intersect(c("bp", "BP", "pos", "POS"), h)[1], h)
    d <- fread(cmd = sprintf("awk 'NR==1 || ($%d==%d && $%d>=%d && $%d<=%d)' %s", cc, chr, bc, from, bc, to, f))
    setnames(d, c(h[cc], h[bc]), c("chr", "bp"))
    d[, .(chr, SNP, bp, p)]
}
pack <- function(g, w) {   # rows for the gene track so that bars and labels do not overlap
    g <- g[order(start)]; g[, lab_end := pmax(end, start + nchar(gene_name) * w)]
    ends <- numeric(0); g[, row := 0L]
    for (i in seq_len(nrow(g))) {
        r <- which(ends < g$start[i])[1]; if (is.na(r)) { ends <- c(ends, 0); r <- length(ends) }
        ends[r] <- g$lab_end[i] + w; g$row[i] <- r
    }
    g
}

plots <- list()
for (i in seq_len(nrow(reg))) {
    r <- reg[i]; from <- max(1, r$start - pad); to <- r$end + pad
    f <- gwas_files[sapply(gwas_files, function(x) grepl(sub(".*/", "", r$top_source), basename(x), fixed = TRUE) &&
                                                     grepl(sub("/.*", "", r$top_source), x, fixed = TRUE))]
    if (length(f) != 1) stop("no GWAS file for ", r$top_source)
    d <- read_win(f, r$chr, from, to)
    top <- d[SNP == r$top_SNP]
    ttl <- sprintf("chr %s: %.2f–%.2f Mb (%s)", r$name, r$start / 1e6, r$end / 1e6, lab_src[r$top_source])
    pa <- ggplot(d, aes(bp / 1e6, -log10(p))) +
        annotate("rect", xmin = r$start / 1e6, xmax = r$end / 1e6, ymin = -Inf, ymax = Inf, fill = "orange", alpha = 0.15) +
        geom_hline(yintercept = -log10(thr), colour = "orange3", linetype = "dashed") +
        geom_point(size = 0.6, colour = ifelse(d$p < thr, "grey15", "grey60")) +
        geom_point(data = top, colour = "blue", size = 2.4, shape = 18) +
        geom_text(data = top, aes(label = SNP), colour = "blue", size = 2.8, vjust = -0.9) +
        scale_x_continuous(limits = c(from, to) / 1e6) +
        scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
        labs(x = NULL, y = expression(-log[10](P)), subtitle = ttl) +
        theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), axis.text.x = element_blank())
    g <- genes[chr == r$chr & end >= from & start <= to]
    g[, `:=`(start = pmax(start, from), end = pmin(end, to))]
    g <- pack(g, (to - from) / 34)
    pg <- ggplot(g) +
        geom_segment(aes(x = start / 1e6, xend = end / 1e6, y = -row, yend = -row), linewidth = 2.2, colour = "grey35") +
        geom_text(aes(x = start / 1e6, y = -row + 0.42, label = gene_name), hjust = 0, size = 2.3) +
        scale_x_continuous(limits = c(from, to) / 1e6) +
        scale_y_continuous(limits = c(-max(c(g$row, 1)) - 0.5, 0.2), breaks = NULL) +
        labs(x = sprintf("chr %d position (Mb, GRCg6a)", r$chr), y = "genes") +
        theme_bw(base_size = 9) + theme(panel.grid = element_blank())
    nrow_g <- max(c(g$row, 1))
    plots[[i]] <- list(pa, pg, nrow_g)
}
# the gene track gets more height where there are more gene rows; both regions of a row share the same heights
hg <- sapply(plots, `[[`, 3)
col <- function(i, h) plots[[i]][[1]] / plots[[i]][[2]] + plot_layout(heights = c(3, h))
h12 <- 0.4 + 0.3 * max(hg[1:2]); h34 <- 0.4 + 0.3 * max(hg[3:4])
p <- (col(1, h12) | col(2, h12)) / (col(3, h34) | col(4, h34)) +
    plot_annotation(caption = sprintf("shaded: region; dashed line: adjusted Bonferroni threshold (P = %.1e); blue: top variant; dark points: P below the threshold", thr))
ggsave(out, p, width = 12, height = 11, dpi = 300, bg = "white")
cat("written", out, "\n")
