# args <- c("INTERMEDIATE/FounderDetect/ped.rds", "INTERMEDIATE/FounderDetect/map.rds", "RESULTS/Blocklist/blocklist.rds",
#           "RESULTS/gcta/tests/insertion_region.txt", "PLOTS/FounderDetect/sup_founder_content.png",
#           "RESULTS/gcta/tests/founder_content_chr1.txt")
# Supplementary figure of the founder detection (HaploBlocker founder_detection, same blocklist as Figure 3):
#   A. observed Araucana and White Layer content along chr 1 in F1, BC1, BC2 and IC; dashed lines: expected content;
#      red line: EAV-HP insertion; shaded: insertion region (GWAS-defined, prep_gcta_interaction.r), left out of the
#      Araucana share in the background test
#   B. White Layer content per individual on chr 1 and on the other chromosomes (as FounderContribution_original.png)
#   C. length of the Araucana and White Layer segments (as length_founderSegments_Mbp.png)
args <- commandArgs(TRUE)
args

library(data.table)
library(ggplot2)
library(patchwork)

ped <- as.data.table(readRDS(args[1]))
map <- as.data.table(readRDS(args[2]))
blocklist <- readRDS(args[3])
ins <- fread(args[4])
gens <- c("F1", "BC1", "BC2", "IC")
n_Ara <- ped[Generation == "Founder_Araucana", .N] * 2
posin <- 65159477 / 1e6
cols <- c(Araucana = "turquoise4", WL = "grey55")
expA <- c(F1 = 0.5, BC1 = 0.25, BC2 = 0.125, IC = 0.125)

# A. founder content along chr 1 ------------------------------------------------------------------
pos1 <- map[CHROM == "1"]$POS
fc <- rbindlist(lapply(gens, function(g) {
    m <- blocklist[[g]][["1"]]
    a <- rowSums(m <= n_Ara) / ncol(m)
    data.table(gen = g, pos = pos1, Araucana = a, WL = 1 - a, n_haplotypes = ncol(m))
}))
fwrite(fc, args[6], sep = "\t")
fcl <- melt(fc, id.vars = c("gen", "pos", "n_haplotypes"), variable.name = "origin", value.name = "content")
fcl[, gen := factor(gen, gens)]
ex <- data.table(gen = factor(rep(gens, 2), gens), origin = rep(c("Araucana", "WL"), each = 4), y = c(expA, 1 - expA))
lab <- fc[, .(n = n_haplotypes[1] / 2), by = gen][, gen := factor(gen, gens)]
pA <- ggplot(fcl, aes(pos / 1e6, content, colour = origin)) +
    annotate("rect", xmin = ins$start / 1e6, xmax = ins$end / 1e6, ymin = -Inf, ymax = Inf, fill = "orange", alpha = 0.15) +
    geom_hline(data = ex, aes(yintercept = y, colour = origin), linetype = 2) +
    geom_line() +
    geom_vline(xintercept = posin, linetype = 2, colour = "red") +
    geom_text(data = lab, aes(x = Inf, y = Inf, label = paste(n, "animals")), inherit.aes = FALSE, hjust = 1.1, vjust = 1.5, size = 3) +
    facet_wrap(~gen, ncol = 1) +
    scale_colour_manual(NULL, values = cols) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Chromosome 1 position [Mb]", y = "Founder content", subtitle = "A. Observed founder content on chromosome 1") +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom")

# segments (runs of the same founder haplotype) for B and C --------------------------------------
map[, row_idx := seq_len(.N), by = CHROM]
seg <- list()
for (g in gens) for (chrom in names(blocklist[[g]])) {
    m <- blocklist[[g]][[chrom]]
    if (inherits(m, "try-error")) next
    p <- map[CHROM == chrom]$POS
    for (i in seq_len(ncol(m))) {
        r <- rle(m[, i]); e <- cumsum(r$lengths); s <- e - r$lengths + 1
        seg[[length(seg) + 1]] <- data.table(gen = g, chrom = chrom, id = i, value = r$values, length_bp = p[e] - p[s])
    }
}
seg <- rbindlist(seg)
seg[, origin := fifelse(value <= n_Ara, "Araucana", "WL")][, gen := factor(gen, gens)][, ind := floor((id + 1) / 2)]

# B. White Layer content per individual, chr 1 and the other chromosomes
wl <- seg[, .(bp = sum(length_bp)), by = .(gen, chr = fifelse(chrom == "1", "chr 1", "other chromosomes"), origin, ind)]
wl[, tot := sum(bp), by = .(gen, chr, ind)]
wl <- wl[origin == "WL", .(gen, chr, ind, WL = bp / tot)]
pB <- ggplot(wl, aes(gen, WL, fill = chr)) +
    geom_violin(scale = "width", position = position_dodge(0.9)) +
    geom_boxplot(aes(group = interaction(gen, chr)), width = 0.1, position = position_dodge(0.9), fill = "white", outlier.size = 0.3) +
    geom_hline(yintercept = c(0.5, 0.75, 0.875), linetype = 2) +
    scale_fill_manual(NULL, values = c("chr 1" = "blue", "other chromosomes" = "dodgerblue")) +
    labs(x = "Generation", y = "White Layer content per individual", subtitle = "B. White Layer content (expected: dashed)") +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom")

# C. segment length
pC <- ggplot(seg, aes(gen, length_bp / 1e6, fill = origin)) +
    geom_violin(scale = "width", position = position_dodge(0.9)) +
    geom_boxplot(aes(group = interaction(gen, origin)), width = 0.1, position = position_dodge(0.9), fill = "white", outlier.shape = NA) +
    coord_cartesian(ylim = c(0, 25)) +
    scale_fill_manual(NULL, values = cols) +
    labs(x = "Generation", y = "Segment length [Mb]", subtitle = "C. Length of founder segments") +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom")

p <- pA | (pB / pC)
ggsave(args[5], p, width = 12, height = 9, dpi = 300, bg = "white")
cat("written", args[5], "\n")
