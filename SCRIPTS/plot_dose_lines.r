# args <- c("INTERMEDIATE/gcta_int/hens.txt", "RESULTS/gcta/tests/gcta_interaction.txt", "PLOTS/sigregions/dose_lines","RESULTS/gcta/tests/slope_by_generation.txt")
# Draw the carrier x ww mixed model (prep_gcta_interaction.r, run_gcta_interaction.sh) as lines: colour against the dose of
# the Araucana allele at each top variant, per generation (columns) and colour trait (rows), coloured by EAV-HP genotype.
#   points: hen means (small) and the mean +- SE per dose (large)
#   solid line: model fitted to all offspring (one slope for ww, one for carriers, common to all generations)
#   dashed line: the same model fitted within that generation only
# The intercept of each line is set so that it passes through the group's mean dose and mean colour (generation x genotype
# is a fixed effect in the model, so only the slopes come from GCTA).
# Also tests whether the slopes change between generations: Cochran's Q (are BC1, BC2 and IC equal), BC1 against BC2 + IC
# (BC2 and IC have the same expected Araucana share) and a linear trend over BC1, BC2, IC; estimates weighted by 1/SE^2.
args <- commandArgs(TRUE)
args

library(data.table)
library(ggplot2)

hens <- fread(args[1])
gi <- fread(args[2])
dir.create(args[3], showWarnings = FALSE, recursive = TRUE)
traits <- c(Lmean = "L*", amean = "a*", bmean = "b*")
gens <- c("BC1", "BC2", "IC")
cols <- c(ww = "grey35", Bw = "#2a9d8f", BB = "#1d4e89")

# slopes: effect in ww (param A) and effect in carriers (param B), raw colour
sl <- gi[scale == "raw" & term %in% c("effect in ww", "effect in carriers") & subset %in% c("offspring", gens)]
sl[, carrier := as.integer(term == "effect in carriers")]

for (s in unique(sl$SNP)) {
    dcol <- paste0("d_", s)
    long <- melt(hens[, c("Patient_ID", "Generation", "EAVHP", "carrier", dcol, names(traits)), with = FALSE],
                 measure.vars = names(traits), variable.name = "trait", value.name = "y")
    setnames(long, dcol, "dose")
    long <- long[!is.na(y) & !is.na(dose)]
    long[, trait := factor(traits[as.character(trait)], traits)][, EAVHP := factor(EAVHP, names(cols))]
    raw_long <- copy(long)
    for (ver in c("raw", "centred")) {
    long <- copy(raw_long)
    # centred: colour minus the mean of the generation x genotype group, which is what the model compares (slopes only)
    if (ver == "centred") long[, y := y - mean(y), by = .(Generation, EAVHP, trait)]
    mn <- long[, .(y = mean(y), se = sd(y) / sqrt(.N), n = .N), by = .(Generation, EAVHP, trait, dose)]
    # fitted lines: offspring slope and generation-specific slope, anchored at the group means
    anc <- long[, .(mx = mean(dose), my = mean(y), xmin = min(dose), xmax = max(dose)), by = .(Generation, EAVHP, carrier, trait)]
    lines <- rbindlist(lapply(c("offspring", "generation"), function(m) {
        b <- sl[SNP == s][if (m == "offspring") subset == "offspring" else subset != "offspring"]
        b[, trait := factor(traits[trait], traits)]
        if (m == "offspring") b <- b[, .(Generation = gens), by = .(trait, carrier, est)] else b[, Generation := subset]
        l <- merge(anc, b[, .(Generation, trait, carrier, est)], by = c("Generation", "trait", "carrier"))
        l[, .(Generation, EAVHP, trait, x = c(xmin, xmax), yhat = my + est * (c(xmin, xmax) - mx),
              model = if (m == "offspring") "all offspring (common slopes)" else "this generation only"), by = seq_len(nrow(l))]
    }))
    p <- ggplot(long, aes(dose, y, colour = EAVHP)) +
        geom_point(position = position_jitter(width = 0.08, height = 0), size = 0.5, alpha = 0.25) +
        geom_line(data = lines, aes(x, yhat, linetype = model, group = interaction(EAVHP, model)), linewidth = 0.7) +
        geom_pointrange(data = mn, aes(y = y, ymin = y - se, ymax = y + se), size = 0.35,
                        position = position_dodge(width = 0.25)) +
        geom_text(data = mn, aes(y = y, label = n), size = 2.3, vjust = -1.2, position = position_dodge(width = 0.25), show.legend = FALSE) +
        facet_grid(trait ~ Generation, scales = "free_y") +
        scale_colour_manual("EAV-HP", values = cols) +
        scale_linetype_manual(NULL, values = c("all offspring (common slopes)" = "solid", "this generation only" = "dashed")) +
        scale_x_continuous("Copies of the Araucana allele", breaks = 0:2) +
        labs(y = if (ver == "raw") "Hen-mean colour" else "Hen-mean colour minus generation x genotype mean",
             title = paste("Top variant", s),
             subtitle = "small points: hens; large points: mean +- SE (n hens above)\nlines: mixed model slopes (GCTA with GRM)") +
        theme_bw(base_size = 10) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
    f <- file.path(args[3], paste0("dose_lines_", gsub(":", "_", s), if (ver == "centred") "_centred", ".png"))
    ggsave(f, p, width = 8, height = 7.5, dpi = 200)
    cat("written", f, "\n")
    }
}

# do the slopes change between generations? -------------------------------------------------------------
pg <- gi[scale == "raw" & subset %in% gens & param %in% c("A", "B")]
pg[, gen_i := match(subset, gens)]
tr <- pg[, {
    w <- 1 / se^2
    m <- sum(w * est) / sum(w)
    Q <- sum(w * (est - m)^2)
    late <- sum((w * est)[gen_i > 1]) / sum(w[gen_i > 1])
    d <- est[gen_i == 1] - late
    sd_d <- sqrt(se[gen_i == 1]^2 + 1 / sum(w[gen_i > 1]))
    fit <- summary(lm(est ~ gen_i, weights = w))$coefficients
    .(BC1 = est[gen_i == 1], BC2 = est[gen_i == 2], IC = est[gen_i == 3],
      se_BC1 = se[gen_i == 1], se_BC2 = se[gen_i == 2], se_IC = se[gen_i == 3],
      pooled = m, p_Q = pchisq(Q, 2, lower.tail = FALSE),
      BC1_minus_later = d, p_BC1_vs_later = 2 * pnorm(-abs(d / sd_d)),
      trend_per_generation = fit["gen_i", 1], p_trend = 2 * pnorm(-abs(fit["gen_i", 1] / (fit["gen_i", 2] / summary(lm(est ~ gen_i, weights = w))$sigma))))
}, by = .(SNP, trait, term)]
# trend SE: the regression is weighted by known 1/SE^2, so its SE is rescaled to a residual SD of 1 (fixed-effect meta-regression)
fwrite(tr, args[4], sep = "\t")
print(tr[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 2) else x)])
