# args <- c("RESULTS/supdata/SupplementaryData4.xlsx", "RESULTS/supdata/SupplementaryData5.xlsx",
#           "RESULTS/sigregions/regions.txt", "RESULTS/sigregions/variants.txt", "RESULTS/sigregions/origin_summary.txt",
#           "RESULTS/sigregions/sig_origin.txt", "RESULTS/sigregions/genes.txt", "RESULTS/gcta/tests/chr12_origin.txt",
#           "RESULTS/gcta/tests/gcta_interaction.txt", "RESULTS/gcta/tests/gcta_separate_fit.txt",
#           "RESULTS/gcta/tests/insertion_region.txt", "RESULTS/gcta/tests/gcta_background.txt",
#           "INTERMEDIATE/gcta_int/hens.txt", "RESULTS/gcta/tests/colour_by_generation.txt",
#           "RESULTS/sigregions/region_sources.txt", "RESULTS/sigregions/alt_top_variants.txt",
#           "RESULTS/sigregions/sig_effects.txt", "RESULTS/sigregions/effects_summary.txt",
#           "RESULTS/gcta/tests/gcta_joint_chr12.txt")
# Supplementary Data 4 (significant regions, origin of the alleles, carrier x ww test) and Supplementary Data 5 (colour across
# generations, Araucana background test). GWAS sources are written out in words, e.g. "mlma_impute/ww/bmean_ww" ->
# "imputed GWAS, b*, ww hens", "metaGWAS/Labmean_Bw" -> "metaGWAS (L*, a*, b*), Bw hens".
args <- commandArgs(TRUE)
args

library(data.table)
library(writexl)

f <- args[3:length(args)]
names(f) <- c("regions", "variants", "origin_summary", "sig_origin", "genes", "freq", "gi", "sep",
              "ins", "bg", "hens", "colgen", "rsrc", "alt", "eff", "effsum", "joint")
d <- lapply(f, fread)

tr_lab <- c(Lmean = "L*", amean = "a*", bmean = "b*")
src_lab1 <- function(s) {   # one source path -> words
    s <- sub("\\.txt$", "", s)
    if (grepl("^metaGWAS/", s)) {
        g <- sub(".*_", "", s)
        return(paste0("metaGWAS (L*, a*, b*), ", ifelse(g == "all", "all hens", paste(g, "hens"))))
    }
    g <- sub("^mlma_impute/([^/]+)/.*", "\\1", s)
    t <- sub("^mlma_impute/[^/]+/([A-Za-z]+)_.*", "\\1", s)
    paste0("imputed GWAS, ", tr_lab[t], ", ", ifelse(g == "all", "all hens", paste(g, "hens")))
}
src_lab <- function(x) sapply(x, function(s) paste(sapply(strsplit(s, ",")[[1]], src_lab1), collapse = "; "), USE.NAMES = FALSE)
r3 <- function(dt) { for (v in names(dt)) if (is.double(dt[[v]])) set(dt, j = v, value = signif(dt[[v]], 4)); dt }

# ---- Supplementary Data 4 -------------------------------------------------------------------------
# region names as in the text: chr 1, chr 5, chr 12_1, chr 12_2 (regions on the same chromosome numbered by position)
rn <- d$regions[order(chr, start), .(region, name = if (.N > 1) paste0("chr ", chr, "_", seq_len(.N)) else paste("chr", chr)), by = chr]
rname <- setNames(rn$name, rn$region)
for (k in c("regions", "origin_summary", "sig_origin", "genes", "rsrc", "alt", "eff", "effsum")) {
    if (any(!d[[k]]$region %in% names(rname))) stop(k, ": unknown region")
    d[[k]][, region := rname[region]]
}
reg <- merge(d$regions, d$origin_summary[, .(region, absent_in_WL, median_freq_WL, max_freq_WL, min_freq_Araucana, max_freq_Araucana)],
             by = "region", sort = FALSE)
reg <- merge(reg, d$effsum[, !"n_sig"], by = "region", sort = FALSE)
reg[, `:=`(sources = src_lab(sources), top_source = src_lab(top_source))]
reg <- merge(reg, d$variants[, .(top_SNP = SNP, Araucana_allele = allele)], by = "top_SNP", sort = FALSE)
setcolorder(reg, c("region", "chr", "start", "end", "n_sig", "sources", "top_source", "top_SNP", "Araucana_allele"))
setorder(reg, chr, start)

vo <- copy(d$sig_origin)[, sources := src_lab(sources)][, c("b_star", "b_up_allele", "b_up_is_Araucana") := NULL]
setnames(vo, "allele", "Araucana_allele")
vo <- merge(vo, d$eff[, !c("region", "chr", "bp", "Araucana_allele")], by = "SNP", sort = FALSE)
setorder(vo, chr, bp)

al <- rbind(d$variants[, .(SNP, Araucana_allele = allele)], d$alt[, .(SNP, Araucana_allele = allele)])
snp_region <- rbind(d$regions[, .(SNP = top_SNP, region)], d$alt[, .(SNP, region)])
# top variants, all offspring: one model (common h2 and residual variance) and separate fits in carriers and in ww hens
# (gcta_interaction also has fits within BC1, BC2 and IC, and in IC for BB/Bw/ww; these are not reported)
# (the model with separate effects for BB and Bw hens, design C, is also in gcta_interaction but not reported)
gi <- d$gi[subset == "offspring" & param != "C"]
if (!nrow(gi)) stop("no offspring results in gcta_interaction")
gi[variant_set %like% "^top variant", variant_set := "top variant used"]
gi[, `:=`(model = "one model", scale = fifelse(scale == "raw", "colour", "colour standardised within group"))]
sp <- d$sep
sp <- rbind(sp[, .(SNP, trait, term = "effect in carriers", est = est_carriers, se = se_carriers, n = n_carriers, h2 = h2_carriers)],
            sp[, .(SNP, trait, term = "effect in ww", est = est_ww, se = se_ww, n = n_ww, h2 = h2_ww)],
            sp[, .(SNP, trait, term = "carriers minus ww", est = diff, se = se_diff, n = n_carriers + n_ww, h2 = NA_real_)])
sp[, `:=`(p = 2 * pnorm(-abs(est / se)), model = "separate fits", scale = "colour")]
sp <- merge(sp, unique(gi[, .(SNP, variant_set)]), by = "SNP", sort = FALSE)
gi <- rbind(gi, sp, fill = TRUE)
gi <- merge(gi, al, by = "SNP", sort = FALSE)[snp_region, on = "SNP", nomatch = NULL]
gi[, trait := factor(tr_lab[trait], tr_lab)]
gi[, term := factor(term, c("effect in ww", "effect in carriers", "carriers minus ww"))]
if (anyNA(gi$term)) stop("unexpected term in top_variants")
gi[, region := factor(region, rn$name)]
setorder(gi, region, -variant_set, SNP, model, scale, trait, term)
gi <- gi[, .(region = as.character(region), SNP, variant_set, Araucana_allele, model, scale, trait = as.character(trait),
             term = as.character(term), est, se, p, n, h2)]
rsrc <- copy(d$rsrc)[, gwas := src_lab(gwas)]
setnames(rsrc, c("gwas", "top_SNP", "top_p", "region_top_SNP", "top_is_region_top"),
         c("GWAS", "top_variant_in_this_GWAS", "P", "top_variant_used", "same_as_used"))

# both chr 12 top variants in one model (gcta_joint_chr12.r); region names are already chr 12_1 / chr 12_2
joint <- copy(d$joint)
joint[, term := factor(term, c("effect in ww", "effect in carriers", "carriers minus ww"))][, trait := factor(trait, c("L*", "a*", "b*"))]
setorder(joint, region, trait, term)
joint[, `:=`(term = as.character(term), trait = as.character(trait))]

freq <- merge(d$freq, al, by = "SNP", sort = FALSE)[, .(SNP, Araucana_allele, set, Generation, n, freq, n_with_allele)]
# F1 is left out: some heterozygous F1 genotypes were miscalled as homozygous (array SNPs inconsistent with the pedigree,
# e.g. all 31 F1 called as the White Layer homozygote at rs315951783 near 12:4650992 although their Araucana sires carry the allele)
freq <- freq[Generation != "F1"]

readme5 <- data.table(Notes = c(
    "Significant regions followed up in this study: significant variants (adjusted Bonferroni threshold) of the imputed b* GWAS in all hens and of the imputed L*, a* and b* GWAS and the L*a*b* metaGWAS within BB, Bw and ww hens (insertion genotype constant), grouped into regions (new region at gaps > 1 Mb). The L* and a* GWAS in all hens were not used.",
    "regions: one row per region (chr 1, chr 5, chr 12_1, chr 12_2; regions on the same chromosome numbered by position). sources: all GWAS in which the region had significant variants; top_source: GWAS from which the top variant was taken (lowest P in the b* GWAS in all hens where the region is significant there, else in the within-genotype GWAS); n_tied variants share the lowest P (complete LD), the one with the lowest position is the top variant. Araucana_allele: allele more frequent in the 6 Araucana founders than in the 139 White Layer founders; absent_in_WL: number of significant variants whose Araucana allele is absent from the White Layer founders. n_Araucana_raises_L/a/b: number of significant variants whose Araucana allele raises L*, a* or b* in the imputed GWAS in all hens, with the median effect (see variant_origin).",
    "region_sources: for each region and each GWAS it was significant in: number of significant variants, their span, and the top variant of that GWAS in the region (lowest P; n_tied variants share it), next to the top variant used in the analyses. The region extent is the span of all its GWAS together (e.g. chr 12_2 at 4.65-6.17 Mb comes from the b* GWAS in ww hens). The top variant used is the one given in sheet regions (top_source).",
    "variant_origin: every significant variant of the regions, with the frequency of its Araucana allele in the Araucana and White Layer founders and the effect (SE, P) per copy of the Araucana allele on L*, a* and b* in the imputed GWAS in all hens. ",
    "genes: Ensembl genes (GRCg6a) overlapping each region.",
    "top_variants: all offspring hens (BC1, BC2, IC). model 'one model': mixed model (GCTA --reml --reml-est-fix, imputed GRM) of colour on generation x genotype (fixed), the Araucana allele dose at the top variant, and dose x carrier. 'effect in ww' and 'effect in carriers' are per copy of the Araucana allele; 'carriers minus ww' is their difference (Wald test). Carriers: BB and Bw hens together. 'colour standardised within group' = colour scaled to mean 0, SD 1 within generation x genotype (scale check). model 'separate fits': the allele effect fitted separately in carriers and in ww hens, each with its own h2 and residual variance; the SE of the difference is the square root of the sum of the two squared SEs. variant_set: top variant used, or alternative top variant of another GWAS of the same region (sensitivity check).",
    "chr12_joint: the top variants of chr 12_1 and chr 12_2 fitted together in one model of all offspring hens (same model as top_variants, one model, colour), each with its dose and dose x carrier; the rows of each region give its effects adjusted for the other region. r2_between_top_variants: squared correlation between the Araucana allele doses at the two top variants in these hens.",
    "top variant AF: frequency of the Araucana allele at the four top variants by generation, in all genotyped animals and in phenotyped hens by EAV-HP genotype."))
write_xlsx(list(README = readme5, regions = r3(reg), region_sources = r3(rsrc), variant_origin = r3(vo), genes = d$genes, top_variants = r3(gi), chr12_joint = r3(joint),
                `top variant AF` = r3(freq)), path = args[1])

# ---- Supplementary Data 5 -------------------------------------------------------------------------
cg <- copy(d$colgen)[, trait := tr_lab[trait]]
setnames(cg, c("EAVHP", "medians", "p_KW", "pairwise_BH"), c("genotype", "median (n)", "P Kruskal-Wallis", "pairwise Wilcoxon P (BH)"))
bg <- copy(d$bg)
bg[, `:=`(model_no = fifelse(share_def == "without the insertion region", "1",
                             fifelse(loci == "alone", "2", "3")),
          GRM = fifelse(grepl("^GRM", model), "yes", "no"), trait = tr_lab[trait])]
bg[, model := c("1" = "1. share without the insertion region", "2" = "2. share without chr 1",
                "3" = "3. share without chr 1, four top variants added")[model_no]]
bg <- bg[order(model_no, factor(trait, tr_lab), GRM == "no"),
         .(model, GRM, trait, est_per_10pp, se_per_10pp, p, est_in_SD_of_trait = est_per_10pp_in_sd,
           SD_of_trait_within_group = sd_colour_within_group, n, h2)]
h <- d$hens
share <- h[, .(n = .N, share_without_insertion_region = mean(ara10_insReg) / 10, sd_without_insertion_region = sd(ara10_insReg) / 10,
               share_without_chr1 = mean(ara10_noChr1) / 10, sd_without_chr1 = sd(ara10_noChr1) / 10), by = .(generation = Generation, genotype = EAVHP)]
share <- share[order(match(generation, c("BC1", "BC2", "IC")), match(genotype, c("BB", "Bw", "ww")))]
# insertion region: one row per significant chr 1 segment of each GWAS, then the region itself
gwas_lab <- c(amean_all.txt = "imputed GWAS a*, all hens", Lmean_all.txt = "imputed GWAS L*, all hens",
              Labmean_all.txt = "metaGWAS (L*, a*, b*), all hens")
if (nrow(d$ins) != 1) stop("expected one insertion region")
seg <- data.table(part = strsplit(d$ins$regions, "; ", fixed = TRUE)[[1]])
seg[, `:=`(GWAS = gwas_lab[sub(":.*", "", part)], start = as.numeric(sub(".*:([0-9]+)-.*", "\\1", part)),
           end = as.numeric(sub(".*-", "", part)))]
if (anyNA(seg)) stop("cannot read the insertion region segments")
ins <- rbind(seg[, .(row = "significant segment", GWAS, chr = d$ins$chr, start, end)],
             data.table(row = "insertion region", GWAS = "first start to last end, extended by 1 Mb on each side",
                        chr = d$ins$chr, start = d$ins$start, end = d$ins$end))
readme6 <- data.table(Notes = c(
    "colour_by_generation: hen-mean colour of phenotyped hens compared between BC1, BC2 and IC within Bw and within ww hens (Kruskal-Wallis test, pairwise Wilcoxon tests with Benjamini-Hochberg correction), and between the White Layer founders of the BC1 and BC2 cohorts (no Araucana genome).",
    "insertion_region: significant chr 1 segments of the imputed a* and L* GWAS and the L*a*b* metaGWAS in all hens (a new segment starts where significant variants are more than 1 Mb apart), each overlapping a segment of the other two GWAS; last row: the insertion region, from the first start to the last end, extended by 1 Mb on each side.",
    "background: colour regressed on the Araucana share in all offspring hens (BC1, BC2, IC) with generation x genotype as a fixed effect, with the imputed GRM as a random effect (GCTA --reml --reml-est-fix; GRM = yes) or without it (linear model; GRM = no). Araucana share: share of each hen's genome assigned to Araucana founders by founder detection (HaploBlocker), each marker weighted by half the distance to its two neighbours. Model 1: share without the insertion region; model 2: share without chr 1; model 3: share without chr 1, with the Araucana allele doses at the four top variants added, each with its own effect in carriers and in ww hens. Mean and SD of the share per generation x genotype: check sheet share_by_group.",
    "est_per_10pp: change in hen-mean colour per 10 percentage points more Araucana share; est_in_SD_of_trait: the same as a proportion of the SD of the trait within generation x genotype (pooled over groups, SD_of_trait_within_group). P values are not corrected for multiple testing.",
    "share_by_group: mean and SD of the Araucana share (proportion) per generation x genotype of the offspring hens in the background test, without the insertion region (model 1) and without chr 1 (models 2 and 3)."))
write_xlsx(list(README = readme6, colour_by_generation = cg, insertion_region = ins, background = r3(bg), share_by_group = r3(share)),
           path = args[2])
cat("written", args[1:2], "\n")
