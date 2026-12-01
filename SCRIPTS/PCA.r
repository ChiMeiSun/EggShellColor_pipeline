
# args <- c("DATA/pheno/IMAGE_metadata_traits.csv",
#           "PLOTS/PCA/Lab.pdf")

args <- commandArgs(TRUE)
args

library(data.table)
library(ggplot2)

# eigenvec <- fread(args[1])
# eigenval <- unlist(fread(args[2]))
# var_explained <- eigenval/sum(eigenval)*100
# var_explained

pheno <- fread(args[1])
outpdf <- args[2]

color_gen = c("FounderBC1"="darkorange", "BC1"="chocolate4", "FounderBC2"="darkolivegreen3", "BC2"="azure4", "IC"="antiquewhite3",
              "BB" = "royalblue3", "Bw" = "lightblue1", "ww" = "ivory1",
              "L*mean" = "black", "a*mean" = "red", "b*mean" = "yellow")
gens = c("FounderBC1","FounderBC2","BC1","BC2","IC")
phenames <- c("Lmean", "amean", "bmean")
gyps <- c("BB", "Bw", "ww")

#
setnames(pheno, "EAVHP", "Genotype")
tab <- pheno[, c("Patient_ID", phenames, "Genotype", "Generation"), with = FALSE]
tab <- tab[!is.na(Lmean)]
# L*, a*, b* in the plot labels
setnames(tab, phenames, c("L*mean", "a*mean", "b*mean"))
phenames <- c("L*mean", "a*mean", "b*mean")

pca_result <- prcomp(tab[, phenames, with = FALSE], scale = TRUE, center = TRUE)
loadings <- as.data.table(pca_result$rotation, keep.rownames = "Variable")
long_loadings <- melt(loadings, id.vars = "Variable", variable.name = "PC", value.name = "Loading")
top_contrib <- long_loadings[, .(Top_Variable = Variable[which.max(abs(Loading))], 
                                Top_Loading = round(Loading[which.max(abs(Loading))], 2)), 
                            by = PC]


var_explained <- (pca_result$sdev)^2
prop_variance <- var_explained / sum(var_explained)
perc_variance <- round(prop_variance * 100, 2)
variance <- data.table(PC = paste0("PC", seq_along(perc_variance)),
                        perc_var = perc_variance)

var = variance[top_contrib, on = .(PC = PC)]

ggvar = ggplot(var, aes(x = PC, y = perc_var, fill = PC)) +
    geom_bar(stat = "identity", position = "identity", show.legend = FALSE) +
    geom_text(aes(label = paste(Top_Variable, Top_Loading)), vjust = -0.5, size = 4) + # Add top contributor names
    labs(x = "Principal Component (PC)", y = "Variance Explained (%)") +
    theme_minimal() +
    labs(title = paste0("PCA of Egg Shell Color (L*, a*, b*): Var% by PCs, Top contributor, loadings")) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

pca_scores <- data.table(cbind(tab, pca_result$x))
pp1 = paste0("PC1 (", var$perc_var[1],"%)")
pp2 = paste0("PC2 (",var$perc_var[2],"%)")
pp3 = paste0("PC3 (",var$perc_var[3],"%)")


rotation <- as.data.frame(pca_result$rotation)
rotation$var <- rownames(rotation)

gg1 = ggplot() +
    geom_point(data = pca_scores,
                aes(x = PC1, y = PC2, color = Generation, shape = Genotype), 
                alpha = 0.7, size = 2) +
    geom_segment(data = rotation, 
                aes(x = 0, y = 0, xend = PC1, yend = PC2, color = var),
                linewidth = 1, arrow = arrow(length = unit(0.15, "inches"))) +
    labs(title = paste0("PCA of Egg Shell Color (L*, a*, b*)"), x = pp1, y = pp2) +
    theme_minimal() +
    scale_color_manual(values = color_gen, name = "",
                        breaks = c(phenames, gens))
#     scale_shape_manual(name = "", guide = "none", values = c() +
#     guides(color = guide_legend(override.aes = list(
#         shape = c(16, 17, 18, NA, NA, NA), 
#         linetype = c(0, 0, 0, 1, 1, 1))))

gg2 = ggplot() +
    geom_point(data = pca_scores,
                aes(x = PC2, y = PC3, color = Generation, shape = Genotype), 
                alpha = 0.7, size = 2) +
    geom_segment(data = rotation, 
                aes(x = 0, y = 0, xend = PC2, yend = PC3, color = var),
                linewidth = 1, arrow = arrow(length = unit(0.15, "inches"))) +
    labs(title = paste0("PCA of Egg Shell Color (L*, a*, b*)"), x = pp2, y = pp3) +
    theme_minimal() +
    scale_color_manual(values = color_gen, name = "",
                        breaks = c(phenames, gens))


gg3 = ggplot() +
    geom_point(data = pca_scores,
                aes(x = PC1, y = PC2, color = Genotype), 
                alpha = 0.7, size = 2) +
    geom_segment(data = rotation, 
                aes(x = 0, y = 0, xend = PC1, yend = PC2, color = var),
                linewidth = 1, arrow = arrow(length = unit(0.15, "inches"))) +
    labs(title = paste0("PCA of Egg Shell Color (L*, a*, b*)"), x = pp1, y = pp2) +
    scale_color_manual(values = color_gen, name = "",
                        breaks = c(phenames, gyps)) +
    theme_dark() +
    theme(panel.background = element_rect(fill = "grey40"))


gg4 = ggplot() +
    geom_point(data = pca_scores,
                aes(x = PC2, y = PC3, color = Genotype), 
                alpha = 0.7, size = 2) +
    geom_segment(data = rotation, 
                aes(x = 0, y = 0, xend = PC2, yend = PC3, color = var),
                linewidth = 1, arrow = arrow(length = unit(0.15, "inches"))) +
    labs(title = paste0("PCA of Egg Shell Color (L*, a*, b*)"), x = pp2, y = pp3) +
    scale_color_manual(values = color_gen, name = "",
                        breaks = c(phenames, gyps)) +
    theme_dark() +
    theme(panel.background = element_rect(fill = "grey40"))
    

pdf(outpdf, height=5, width=7)
print(ggvar)
print(gg1)
print(gg2)
print(gg3)
print(gg4)
dev.off()

png("PLOTS/PCA/Lab.png", height=5, width=7, units = "in", res = 300)
print(gg1)
dev.off()
