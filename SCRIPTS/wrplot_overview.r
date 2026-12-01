# args <- c("DATA/pheno/IMAGE_metadata_traits.csv",
# "RESULTS/publish/pheno_descriptive.txt", "PLOTS/supdata/pheno_descriptive.pdf", "RESULTS/supdata/SupplementaryData1.txt",
# "DATA/pheno/production_traits.csv", "RESULTS/supdata/genotype_tests.txt")
args <- commandArgs(TRUE)
args

library(data.table)
library(ggplot2)
library(patchwork) 

pheno <- fread(args[1], colClasses = c(Patient_KM = "character"))
production <- fread(args[5], colClasses = c(kml = "character"))

color_gen = c("FounderBC1"="darkorange", "BC1"="chocolate4", "FounderBC2"="darkolivegreen3", "BC2"="azure4", "IC"="antiquewhite3",
              "BB" = "royalblue3", "Bw" = "lightblue1", "ww" = "ivory1")
gens = c("FounderBC1","FounderBC2","BC1","BC2","IC")
phenames <- c("Lmean","amean","bmean","L30","a30","b30","Llate","alate","blate")

setnames(pheno, "EAVHP", "Genotype")

# production traits, linked by kml, with the names of the companion paper (the raw file has EZ, KGW, EG_, BF_)
prodnames <- c('EN1','EN2','EN3','EN4','EN5','EN6','EN7','EN8','EN10','EN11','EN12','EN13','BW32','EW30','EW40','EW50','EW70',
  'BF40','BF45','BF50','BF70','BF75')
setnames(production,
  c(paste0('EZ', c(1:8, 10:13)), 'KGW', 'EG_30', 'EG_40', 'EG_50', 'EG_70', 'BF_40', 'BF_45', 'BF_50', 'BF_70', 'BF_75'),
  prodnames, skip_absent = TRUE)
selprod <- c("kml", prodnames)
testdat <- merge(pheno, production[, ..selprod], by.x = "Patient_KM", by.y = "kml")
testdat <- testdat[Generation %in% c("BC1","BC2","IC") & !is.na(Genotype)]

pheno <- pheno[n_records > 0]

tab <- pheno[, c("Patient_ID", "Generation", "Genotype", phenames), with = FALSE]
tab <- melt(tab, id.var = c("Patient_ID", "Generation", "Genotype"), measure.vars = phenames,
            variable.name = "trait", value.name = "value")
tab <- tab[!is.na(value)]
tab$Generation <- factor(tab$Generation, levels = gens)



#### EAV-HP genotype tests in the offspring generations ####
# colour is tested on hen means only, for comparison with the production traits
tt <- c(prodnames, c("Lmean", "amean", "bmean"))
# check normality per trait
shapiro <- rbindlist(lapply(tt, function(t) {
  data.table(trait = t,
            testdat[!is.na(get(t)), .(pval = shapiro.test(get(t))$p.value), by = .(Generation)]
  )
}))
shapiro[pval < 0.05]

# test difference between genotypes within generations
results <- rbindlist(lapply(tt, function(t) {
  rbindlist(lapply(c("BC1","BC2","IC"), function(gen) {
    sub <- testdat[Generation == gen & !is.na(get(t))]

    # need at least 2 genotypes with data
    groups <- sub[, .N, by = Genotype][N > 0]
    if (nrow(groups) < 2) return(NULL)
    
    # choose test: kruskal if >2 genotypes, wilcox if 2
    n_geno <- nrow(groups)
    
    if (n_geno == 2) {
      test <- wilcox.test(get(t) ~ Genotype, data = sub)
      test_used <- "wilcox"
    } else {
      test <- kruskal.test(get(t) ~ Genotype, data = sub)
      test_used <- "kruskal"
    }
    
    data.table(
      trait      = t,
      Generation = gen,
      test       = test_used,
      n_geno     = n_geno,
      n          = nrow(sub),
      p_value    = test$p.value,
      median_BB  = sub[Genotype == "BB", median(get(t))],
      median_Bw  = sub[Genotype == "Bw", median(get(t))],
      median_ww  = sub[Genotype == "ww", median(get(t))]
    )
  }))
}))
# BH correction within each production trait type (EN, EW, BF, BW: all ages and generations of that type) and within the
# colour traits (L*, a*, b* hen means, three generations); each trait type is treated as its own question
results[, family := ifelse(trait %in% prodnames, "production", "colour")]
results[, trait_type := fifelse(family == "production", sub("[0-9]+$", "", trait), "colour")]
results[, p_BH := p.adjust(p_value, method = "BH"), by = trait_type]
results[, trait_type := NULL]
results[p_value < 0.05]
write.table(results, args[6], quote=FALSE, col.names=TRUE, row.names=FALSE, sep = "\t")

#### pheno statstics table ####
num_cols <- c("N", "Mean", "SD", "Min", "Max", "Median", "CV")
stat = tab[, .(
            N = .N,
            Mean = mean(value, na.rm = TRUE),
            Median = median(value, na.rm = TRUE),
            Min = min(value, na.rm = TRUE),
            Max = max(value, na.rm = TRUE),
            SD = sd(value, na.rm=TRUE)
          ), by = .(trait, Generation, Genotype)][
            , CV := (SD / Mean) *100][
            , lapply(.SD, function(x) round(x, 2)), .SDcols = num_cols, by = .(trait, Generation, Genotype)][
            , Generation := factor(Generation, levels = gens)][
            order(trait, Genotype, Generation)]

write.table(stat, args[2], quote=FALSE, col.names=TRUE, row.names=FALSE, sep = "\t")

####   ####
tab = pheno[,c(phenames, "Genotype", "Generation"), with = FALSE]

write.table(tab, args[4], quote=FALSE, col.names=TRUE, row.names=FALSE, sep="\t")


mu <- tab[, lapply(.SD, function(x) mean(x, na.rm = TRUE)), by = .(Genotype, Generation)]
longmu <- melt(mu, id.vars = c("Genotype", "Generation"), variable.name = "pheno", value.name = "mean")

pdf("PLOTS/supdata/pheno_mu.pdf", width = 20, height = 8)
longmu$Generation = factor(longmu$Generation, levels = gens)
longmu$Genotype = factor(longmu$Genotype, levels = c("BB","Bw","ww"))
gg1 <- ggplot(longmu, aes(x = pheno, y = mean, color = Generation, shape = Genotype)) + 
  geom_point(size = 4, position = position_dodge(width = 0.5)) +
  scale_color_manual(values = color_gen)
print(gg1)
dev.off()

## percentage NA
perc_na <- function(x){
  round(sum(is.na(x))/length(x)*100)
}
tab_percna = tab[, lapply(.SD, perc_na), by = Generation, .SDcols = phenames]
tab_percna = melt(tab_percna, id.vars = "Generation", variable.name = "pheno", value.name = "perc_NA")
get_na_label = function(x) {
  return(data.frame(y = x+0.1, 
                    label = paste(x)))
}


pdf(args[3], width = 20, height = 8)

# # Percentage of NAs for each phenotype
# g1 = ggplot(tab_percna, aes(x = pheno, y = perc_NA, fill = Generation)) + 
#   geom_point(shape = 21, size = 4, position = position_dodge(width = 0.5))+ 
#   ggtitle("Percentage of NAs")+
#   scale_fill_manual(values = color_gen)+
#   stat_summary(fun.data = get_na_label, geom = "text", hjust = 0, size = 3.5) +
#   theme(text = element_text(size = 16), axis.text = element_text(size = 10), 
#   axis.title.x = element_text(vjust = -1)) +
#   theme(plot.margin = unit(c(0.5,0.5,1,1), "cm")) # trbl
  
# print(g1)

# by each generation
tab$Generation = factor(tab$Generation, levels = gens)
tab$Genotype = factor(tab$Genotype, levels = c("BB","Bw","ww"))
tab = melt(tab, id.vars = c("Genotype", "Generation"),
  measure.vars = phenames, variable.name="trait")

for (t in phenames) {
  ggv = ggplot(tab[trait == t], aes(x = Generation, y = value, fill = Genotype)) +
        geom_boxplot(position = position_dodge(width = 0.8), na.rm = TRUE) +
        scale_fill_manual(values = color_gen) +
        labs(y = t, text = element_text(size = 16)) +
        theme(plot.margin = unit(c(0.5,0.5,1,1), "cm")) # trbl


  print(ggv)

}
dev.off()
