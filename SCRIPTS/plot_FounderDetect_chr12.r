# args <- c(
# "INTERMEDIATE/FounderDetect/ped.rds",
# "INTERMEDIATE/FounderDetect/map.rds",
# "RESULTS/Blocklist/blocklist.rds",
# "INTERMEDIATE/tests/chr12_FD.raw",
# "PLOTS/FounderDetect/Haplotypes_chr12_combine.png",
# "RESULTS/gcta/tests/chr12_origin_by_haplotype.txt",
# "RESULTS/sigregions/variants.txt",
# "RESULTS/sigregions/regions.txt"
# )
# Founder content on chr 12 (supplementary figure):
# A. haplotype origin along chr 12 in F1, BC1, BC2 and IC; shaded: the significant b* regions
# B. Araucana content along chr 12 per generation, against the backcross expectation
# C. number of Araucana haplotypes at the reported variant against the number of Araucana alleles,
#    to check that the allele sits on Araucana haplotypes

args <- commandArgs(TRUE)
args

library(data.table)
library(ggplot2)
library(patchwork)
options(scipen = 999)

in_rds_ped <- args[1]
in_rds_map <- args[2]
in_blocklist <- args[3]
in_raw <- args[4]
out_png <- args[5]
out_txt <- args[6]

ped <- as.data.table(readRDS(in_rds_ped))
map <- as.data.table(readRDS(in_rds_map))
blocklist <- readRDS(in_blocklist)
raw <- fread(in_raw)

chrom <- "12"
variants <- fread(args[7])
variants <- variants[sub(":.*", "", SNP) == chrom][order(Pval)]   # strongest chr 12 top variant
regions <- fread(args[8])[chr == as.integer(chrom)]   # every significant chr 12 region is shaded
# the strongest top variant is used for the allele vs haplotype check (panel C)
snp <- variants$SNP[1]
snp_pos <- variants$pos[1]
ara_allele <- variants$allele[1]
shade <- regions[, .(start, end)]

gens <- c("F1", "BC1", "BC2", "IC")
expected <- c(F1 = 0.5, BC1 = 0.25, BC2 = 0.125, IC = 0.125)

# values up to n_Ara are Araucana founder haplotypes (as in plot_FounderDetect.r)
n_Ara <- ped[Generation == "Founder_Araucana", .N] * 2
map12 <- map[CHROM == chrom]
stopifnot(nrow(map12) > 0)

blocks <- list()
content <- list()
origin_at_snp <- list()
idx_snp <- which.min(abs(map12$POS - snp_pos))
message("marker nearest to ", snp, ": ", map12$ID[idx_snp], " at ", map12$POS[idx_snp])

for (gen in gens) {
    m <- blocklist[[gen]][[chrom]]
    if (is.null(m) || inherits(m, "try-error")) { message("no blocks for ", gen); next }
    stopifnot(nrow(m) == nrow(map12))
    ara <- m <= n_Ara
    ids <- as.character(ped[Generation == gen]$Patient_ID)
    stopifnot(ncol(m) == 2 * length(ids))

    # runs of the same origin per haplotype
    for (i in seq_len(ncol(m))) {
        r <- rle(ara[, i])
        end <- cumsum(r$lengths)
        start <- end - r$lengths + 1
        blocks[[length(blocks) + 1]] <- data.table(gen = gen, haplo = paste(gen, i),
            start_bp = map12$POS[start], end_bp = map12$POS[end], ara = r$values)
    }
    content[[gen]] <- data.table(gen = gen, pos = map12$POS, ara = rowMeans(ara))
    origin_at_snp[[gen]] <- data.table(Generation = gen, Patient_ID = ids,
        n_ara_haplo = ara[idx_snp, seq(1, ncol(m), 2)] + ara[idx_snp, seq(2, ncol(m), 2)])
}
blocks <- rbindlist(blocks)
content <- rbindlist(content)
origin_at_snp <- rbindlist(origin_at_snp)

# Araucana allele dose at the reported variant (plink --recode A counts the allele in the column name)
col <- names(raw)[startsWith(names(raw), paste0(snp, "_"))]
stopifnot(length(col) == 1)
dose <- raw[[col]]
if (sub(".*_", "", col) != ara_allele) dose <- 2 - dose
dose <- data.table(Patient_ID = as.character(raw$IID), T_dose = dose)
cross <- merge(origin_at_snp, dose, by = "Patient_ID")[!is.na(T_dose)]
tab <- cross[, .N, by = .(Generation, n_ara_haplo, T_dose)][order(Generation, n_ara_haplo, T_dose)]
fwrite(tab, out_txt, sep = "\t")
print(tab)
# share of T alleles that sit on an Araucana haplotype is not known per haplotype (unphased dose),
# so report hens with T but no Araucana haplotype, which would contradict an Araucana origin
print(cross[, .(n = .N, T_without_Ara = sum(T_dose > n_ara_haplo)), by = Generation])

# plots ----------------------------------------------------------------------------------
blocks[, gen := factor(gen, levels = gens)]
content[, gen := factor(gen, levels = gens)]
blocks[, origin := factor(ifelse(ara, "Araucana", "WL"), levels = c("Araucana", "WL"))]
# order haplotypes by their Araucana length within generation
ord <- blocks[, .(ara_len = sum((end_bp - start_bp) * ara)), by = .(gen, haplo)][order(gen, ara_len)]
blocks[, haplo := factor(haplo, levels = ord$haplo)]
cols <- c("Araucana" = "turquoise4", "WL" = "grey")
xlim <- range(map12$POS) / 1e6

# Araucana content within the GWAS region per generation, against the backcross expectation (for the facet labels)
in_regions <- Reduce(`|`, lapply(seq_len(nrow(shade)), function(i) content$pos >= shade$start[i] & content$pos <= shade$end[i]))
reg_content <- content[in_regions, .(ara = mean(ara)), by = gen]
reg_content[, label := sprintf("%s\n%.0f %% Araucana\n(expected %.1f %%)", gen, 100 * ara, 100 * expected[as.character(gen)])]
print(reg_content)
gen_lab <- setNames(reg_content$label, as.character(reg_content$gen))

# supplementary figure: haplotype origin along chr 12
blocks[, origin := factor(ifelse(ara, "Araucana", "White Layer"), levels = c("Araucana", "White Layer"))]
blocks[, lw := pmax(0.5, 80 / uniqueN(haplo)), by = gen]   # line width in mm: F1 has few haplotypes, so thicker lines make its rows touch
gghaplo <- ggplot(blocks) +
    geom_segment(aes(x = start_bp / 1e6, xend = end_bp / 1e6, y = haplo, yend = haplo, colour = origin, linewidth = lw)) +
    scale_linewidth_identity() +
    annotate("rect", xmin = shade$start / 1e6, xmax = shade$end / 1e6, ymin = -Inf, ymax = Inf, fill = "red", alpha = 0.2) +
    scale_colour_manual(values = c("Araucana" = "turquoise4", "White Layer" = "grey"), name = "haplotype origin") +
    scale_x_continuous(breaks = seq(0, 25, 2.5)) +
    coord_cartesian(xlim = xlim) +
    facet_wrap(~gen, ncol = 1, scales = "free_y", strip.position = "left", labeller = as_labeller(gen_lab)) +
    labs(x = "chr 12 position (Mb, GRCg6a)", y = "haplotypes of each generation",
         title = "Chromosome 12: haplotype origin",
         subtitle = sprintf("shaded: significant b* GWAS regions (%s Mb)",
                            paste(sprintf("%.2f-%.2f", shade$start / 1e6, shade$end / 1e6), collapse = ", "))) +
    theme_minimal(base_size = 14) +
    theme(axis.text.y = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), legend.position = "bottom",
          strip.text.y.left = element_text(angle = 0, hjust = 1)) +
    guides(colour = guide_legend(override.aes = list(linewidth = 4)))

exp_dt <- data.table(gen = factor(gens, levels = gens), ara = expected[gens])
ggfc <- ggplot(content) +
    aes(x = pos / 1e6, y = ara, color = gen) +
    geom_hline(data = exp_dt, aes(yintercept = ara, color = gen), linetype = 2) +
    geom_line() +
    geom_vline(xintercept = snp_pos / 1e6, linetype = 2, color = "red") +
    scale_y_continuous(limits = c(0, 1)) +
    coord_cartesian(xlim = xlim) +
    scale_color_manual(values = c(F1 = "#1b9e77", BC1 = "#d95f02", BC2 = "#7570b3", IC = "#e7298a")) +
    labs(y = "Araucana content", x = "position [Mb]", color = "generation",
         subtitle = "B. Araucana content per generation (dashed: expected)") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "bottom")

ggcross <- ggplot(tab) +
    aes(x = factor(T_dose), y = factor(n_ara_haplo), label = N) +
    geom_tile(aes(fill = N), color = "white") +
    geom_text() +
    scale_fill_gradient(low = "grey95", high = "turquoise4", guide = "none") +
    facet_wrap(~factor(Generation, levels = gens), nrow = 1) +
    labs(x = paste0("copies of ", ara_allele, " at ", snp), y = "Araucana haplotypes",
         subtitle = "C. Araucana allele against haplotype origin (number of animals)") +
    theme_minimal(base_size = 14)

# supplementary figure: haplotype origin only; content (B) and allele vs origin (C) as a check figure
# white background (theme_minimal has none, so the png would otherwise be transparent and look black in some viewers)
ggsave(out_png, gghaplo, width = 11, height = 9, dpi = 300, bg = "white")
check <- ggfc / ggcross + plot_layout(heights = c(1.3, 1))
ggsave(sub("\\.png$", "_check.png", out_png), check, width = 10, height = 8, dpi = 200, bg = "white")
message("done")
