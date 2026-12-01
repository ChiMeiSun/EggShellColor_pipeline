# args <- c("DATA/pheno/IMAGE_metadata_traits.csv",
#     "PLOTS/PCA/Lab.png", "PLOTS/publish/PhenoCor.png", "PLOTS/manplot/metaGWAS/Labmean_all.png",
#     "PLOTS/publish/figx.png")

args = commandArgs(TRUE)
args

library(magick)
library(data.table)
library(ggplot2)

pheno <- fread(args[1])
ppcap <- args[2]
pcorp <- args[3]
pmgwasp <- args[4]
outp <- args[5]

tt = c('Lmean','amean','bmean')
color_gen = c("FounderBC1"="darkorange", "BC1"="chocolate4", "FounderBC2"="darkolivegreen3", "BC2"="azure4", "IC"="antiquewhite3",
              "BB" = "royalblue3", "Bw" = "lightblue1", "ww" = "ivory1",
              "Lmean" = "black", "amean" = "red", "bmean" = "yellow")
gens = c("FounderBC1","FounderBC2","BC1","BC2","IC")

#
pheno <- pheno[n_records > 0]
setnames(pheno, "EAVHP", "Genotype")

tab <- pheno[, c("Patient_ID", "Generation", "Genotype", tt), with = FALSE]
tab <- melt(tab, id.var = c("Patient_ID", "Generation", "Genotype"), measure.vars = tt,
            variable.name = "trait", value.name = "value")
tab$Generation <- factor(tab$Generation, levels = gens)


# ── Helper: add whitespace border around image ────────────────────────────────
add_border <- function(img, border = 40) {
  image_border(img, color = "white", geometry = paste0(border, "x", border))
}
# ── Helper: save ggplot to magick image ──────────────────────────────────────
gg_to_magick <- function(gg, width = 1800, height = 1400) {
  tmp <- tempfile(fileext = ".png")
  ggsave(tmp, gg, width = width/300, height = height/300, dpi = 300, bg = "white")
  image_read(tmp)
}

# ── Helper: add label (A, B, C...) to magick image ───────────────────────────
add_label <- function(img, label, size = 80) {
  image_annotate(img, label, size = size, weight = 700,
                font = "sans",
                 gravity = "NorthWest", location = "+10+10", color = "black")
}

# ── Row 1: read existing images, resize to same height ───────────────────────
target_h <- 1400

img_pca  <- image_read(ppcap)  |> image_resize(paste0("x", target_h))
img_cor  <- image_read(pcorp)  |> image_resize(paste0("x", target_h))
# cut pmgwasp in half, take manplot only (discard qq plot)
img_mgwa <- image_read(pmgwasp)
mgwa_info <- image_info(img_mgwa)
img_mgwa <- image_crop(img_mgwa, paste0(mgwa_info$width, "x", floor(mgwa_info$height / 2), "+0+0"))
img_mgwa <- image_resize(img_mgwa, paste0("x", target_h))

img_pca  <- add_label(img_pca,  "A") |> add_border()
img_cor  <- add_label(img_cor,  "B") |> add_border()
img_mgwa <- add_label(img_mgwa, "C") |> add_border()

row1 <- image_append(image_join(img_pca, img_cor, img_mgwa), stack = FALSE)

# ── Helper: extract legend as magick image ────────────────────────────────────
get_legend_magick <- function(gg, width = 400, height = 1400) {
  gg_leg <- gg + theme(legend.position = "right")
  tmp <- tempfile(fileext = ".png")
  # extract legend only using cowplot trick without cowplot
  ggsave(tmp, gg_leg, width = width/300, height = height/300, dpi = 300, bg = "white")
  image_read(tmp)
}

# ── Row 2: all plots WITHOUT legend, same size ────────────────────────────────
target_w2 <- 1600  # fix width too
gglist <- list()

# L*, a*, b* in titles; small text along the y axis gives the meaning of low and high values
trait_lab <- c("Lmean" = "L*mean", "amean" = "a*mean", "bmean" = "b*mean")
axis_ends <- list("Lmean" = c("dark", "light"), "amean" = c("green", "red"), "bmean" = c("blue", "yellow"))

for (i in seq_along(tt)) {
  t <- tt[i]
  gglist[[i]] <- ggplot(tab[trait == t]) +
    geom_boxplot(aes(x = Generation, y = value, fill = Genotype)) +
    # geom_violin(aes(x = Generation, y = value, fill = Genotype)) +
    annotate("text", x = -Inf, y = -Inf, label = axis_ends[[t]][1], angle = 90, hjust = -0.1, vjust = 1.4, size = 3, colour = "grey25") +
    annotate("text", x = -Inf, y = Inf, label = axis_ends[[t]][2], angle = 90, hjust = 1.1, vjust = 1.4, size = 3, colour = "grey25") +
    scale_fill_manual(values = color_gen) +
    labs(title = trait_lab[[t]], x = "", y = "Value") +
    theme(legend.position = "none")  # no legend on any
}

# save legend from any of the plots (they all share same fill)
gg_for_legend <- gglist[[1]] + labs(title = NULL) + theme(legend.position = "right")
img_legend <- gg_to_magick(gg_for_legend, width = 600, height = target_h) 

# crop to just the legend area (right portion)
leg_info <- image_info(img_legend)
leg_w <- floor(leg_info$width * 0.5)  # approx legend width, adjust if needed
img_legend <- image_crop(img_legend, 
                          paste0(leg_w, "x", leg_info$height, 
                                 "+", leg_info$width - leg_w, "+0"))

img_d <- gg_to_magick(gglist[[1]], width = target_w2, height = target_h)
img_e <- gg_to_magick(gglist[[2]], width = target_w2, height = target_h)
img_f <- gg_to_magick(gglist[[3]], width = target_w2, height = target_h)

img_d <- add_label(img_d, "D") |> add_border()
img_e <- add_label(img_e, "E") |> add_border()
img_f <- add_label(img_f, "F") |> add_border()
img_legend <- add_border(img_legend)

row2 <- image_append(image_join(img_d, img_e, img_f, img_legend), stack = FALSE)

# ── Make rows same width before stacking ─────────────────────────────────────
w1 <- image_info(row1)$width
w2 <- image_info(row2)$width
target_w <- max(w1, w2)

row1 <- image_resize(row1, paste0(target_w, "x"))
row2 <- image_resize(row2, paste0(target_w, "x"))

# ── Stack rows and save ───────────────────────────────────────────────────────
final <- image_append(image_join(row1, row2), stack = TRUE)
image_write(final, path = outp, format = "png")

