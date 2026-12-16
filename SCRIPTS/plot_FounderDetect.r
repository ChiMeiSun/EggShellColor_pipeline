# args <- c(
# "INTERMEDIATE/FounderDetect/ped.rds",
# "INTERMEDIATE/FounderDetect/map.rds",  
# "RESULTS/Blocklist/blocklist.rds",
# "PLOTS/FounderDetect/selectMapuce/FounderContent_chr1_IC.rds",
# "PLOTS/FounderDetect/Haplotypes_chr1_combine.png",
# "PLOTS/FounderDetect/selectRecomb/FounderContent_chr1_IC.rds"
# )


args <- commandArgs(TRUE)
args


library(data.table)
library(ggplot2)
library(patchwork)
library(stringr)
options(scipen=999)

# set arguments -----------------------------------------------------------------------
in_rds_ped <- args[1]
in_rds_map <- args[2]
in_blocklist <- args[3]
in_sim <- args[4]
out1 <- args[5]
in_sim2 <- args[6]   # simulation with selection for recombination close to the insertion (selectRecomb)


# read data
ped <- readRDS(in_rds_ped)
map <- readRDS(in_rds_map)
blocklist <- readRDS(in_blocklist)
sim <- readRDS(in_sim)
sim2 <- readRDS(in_sim2)

# def functions
block_collapse <- function(runs){
    runs <- rle(runs)
    end_pos <- cumsum(runs$lengths)
    # Calculate the start position of each run
    start_pos <- end_pos - runs$lengths + 1
    # Combine into a final data frame
    result_dt <- data.table(
        value = runs$values,
        start = start_pos,
        end = end_pos
    )
    return(result_dt)
}


# calc founder contribution
n_Ara <- table(ped$Generation)["Founder_Araucana"]*2
contribution <- list()
for(gen in names(blocklist)){
    contribution[[gen]] <- list()
    for(chrom in names(blocklist[[gen]])){
        if(class(blocklist[[gen]][[chrom]])[1] == "try-error"){
            next
        }
        #tmp_blocks <- blocklist[[gen]][[chrom]] <= n_Ara
        #dim(tmp_blocks) <- dim(blocklist[[gen]][[chrom]])
        tmp_short <- list()
        for(i in 1:ncol(blocklist[[gen]][[chrom]])){
            tmp_short[[i]] <- data.table(
                id = i,
                block_collapse(blocklist[[gen]][[chrom]][,i])        
            )
        }
        tmp_short <- rbindlist(tmp_short)
        contribution[[length(contribution)+1]] <- data.table(
            gen = gen,
            chrom = chrom,
            tmp_short
        )
    }
}
contribution <- rbindlist(contribution)
contribution[,length := end - start]
contribution[,gen:=factor(gen,levels = c("F1","BC1","BC2","IC"))]
contribution[,origin:="Ara"]
contribution[value > n_Ara,origin:="WL"]
contribution[,origin:=factor(origin,levels =c("Ara","WL"))]

# add a within-chromosome row index to map
map[, row_idx := seq_len(.N), by = CHROM]

# start/end = row index in map
contribution[map, on = .(chrom = CHROM, start = row_idx), start_bp := i.POS]
contribution[map, on = .(chrom = CHROM, end = row_idx),   end_bp := i.POS]

contribution[,length_bp := end_bp - start_bp]
contribution[,ind:=floor((id+1)/2)]

# contribution_sum <- contribution[,.(length_bp = sum(length_bp)), by = .(gen,chrom,origin)]
# contribution_sum[,length_tot := sum(length_bp),by=.(gen,chrom)]
contribution_sum_split <- contribution[,.(length_bp = sum(length_bp)), by = .(gen,chrom == 1,origin, ind)]
contribution_sum_split[chrom == TRUE,chrom2 := "1"]
contribution_sum_split[chrom == FALSE,chrom2 := "other"]
contribution_sum_split[,length_tot := sum(length_bp),by=.(gen,chrom2,ind)]
contribution_sum_split[,length_rel := length_bp/length_tot]



# plot
png("PLOTS/FounderDetect/length_founderSegments_SNPs.png", width = 15, height = 15, units = "cm",res=400)
ggplot(contribution)+
    aes(x = gen, y = length, group = interaction(gen,origin))+
    geom_violin(aes(fill = origin), scale = "width")+
    geom_boxplot(position = position_dodge(width=0.9),width = 0.1)+
    #scale_y_log10()+
    scale_fill_manual(values=c("Ara" = "turquoise4","WL" = "grey"))+
    coord_cartesian(ylim=c(0,2000))+
    labs(y = "length [SNPS]", x = "generation", fill = "origin")+
    theme_minimal(base_size = 18)+
    theme(legend.position = "bottom")
dev.off()

png("PLOTS/FounderDetect/length_founderSegments_Mbp.png", width = 20, height = 15, units = "cm",res=400)
ggplot(contribution)+
    aes(x = gen, y = length_bp/1e6, group = interaction(gen,origin))+
    geom_violin(aes(fill = origin), scale = "width")+
    geom_boxplot(position = position_dodge(width=0.9),width = 0.1)+
    #scale_y_log10()+
    scale_fill_manual(values=c("Ara" = "turquoise4","WL" = "grey"))+
    coord_cartesian(ylim=c(0,25))+
    labs(y = "length [Mbp]", x = "generation", fill = "origin")+
    theme_minimal(base_size = 18)+
    theme(legend.position = "bottom")
dev.off()

png("PLOTS/FounderDetect/FounderContribution_original.png", width = 20, height = 15, units = "cm",res=400)
tmp_anno = data.table(
    length_rel = c(0.5,0.75,0.875), label = c("F1","BC1","BC2 / IC"), gen = rep("IC",3)
)
ggplot(contribution_sum_split[origin == "WL"])+
    aes(x = gen, y = length_rel)+
    geom_violin(aes( fill = chrom2, group = interaction(gen,chrom2)),scale = "width")+
    geom_boxplot(aes(group = interaction(gen,chrom2)),position = position_dodge(width=0.9),width = 0.1, fill = "white")+
    scale_fill_manual(values = c("blue","dodgerblue"))+
    geom_hline(yintercept = c(0.5,0.75,0.875), linetype = 2)+
    geom_label(aes(label=label), data = tmp_anno, nudge_x = 1)+
    labs(y = "white layer content\nper individual", x = "generation", fill = "chromosome")+
    coord_cartesian(ylim = c(0.4,NA), clip = "off", expand = TRUE)+
    theme_minimal(base_size = 18)+
    theme(legend.position = "bottom")+
    theme(plot.margin = unit(c(1,3,1,1), "lines"))
dev.off()


# visualize blocks

tmp_blocklist <- blocklist[["IC"]][["1"]]
tmp_WL_cont <- data.table(
    pos = rep(map[CHROM == 1]$POS,2),
    cont = c(rowSums(tmp_blocklist > n_Ara) / ncol(tmp_blocklist),1-(rowSums(tmp_blocklist > n_Ara) / ncol(tmp_blocklist))),
    origin = rep(c("WL","Ara"),each = nrow(tmp_blocklist))
)

tmp <- contribution[chrom==1]
tmp[,haplo := interaction(gen,id)]
tmp_haplo <- tmp[origin=="WL",.(length = sum(length_bp)),by = haplo]
setorder(tmp_haplo,length)
tmp[,haplo := factor(haplo, levels = tmp_haplo$haplo)]

posin <- 65159477/1e6
expfc <- c(.125,.875)

gghaplo <- ggplot(tmp)+
    aes(y = haplo,yend=haplo, color = origin)+
    geom_segment(aes(x = start_bp/1e6,xend=end_bp/1e6))+
    geom_vline(xintercept = posin, linetype = 2, color = "red")+
    scale_color_manual(values=c("Ara" = "turquoise4","WL" = "grey"))+
    facet_wrap(~gen, ncol=1, scales = "free_y", strip.position = "left")+
    labs(y = "haplotype", x = "position [Mb]", color = "origin", 
        title = "Chromosome 1",
        subtitle = "A. Haplotype Structure")+
    theme_minimal(base_size = 14)+
    theme(axis.text.y = element_blank(),axis.text.x = element_blank(), axis.title.x=element_blank())+
    guides(color = guide_none())

ggfc <- ggplot(tmp_WL_cont)+
    aes(x = pos/1e6, y = cont, color = origin, group = origin)+
    geom_line()+
    geom_hline(yintercept = expfc,color = c("turquoise4","grey"),linetype = 2)+
    geom_vline(xintercept = posin, linetype = 2, color = "red")+
    scale_color_manual(values=c("Ara" = "turquoise4","WL" = "grey"))+
    scale_y_continuous(limits = c(0, 1)) +  # Fixed y-axis
    theme_minimal(base_size = 14)+
    labs(y = "Founder Content", x = "", subtitle = "B. Observed Data (IC)")+
    theme(legend.position = "none")


# C: Araucana content in IC, observed vs mean of the two simulations (random selection among carriers,
# selection for recombination close to the insertion); bands: 10-90 % range over the replicates
obs <- tmp_WL_cont[origin == "Ara", .(what = "obs", POS = pos / 1e6, fc = cont)]
sims <- rbindlist(list(random = sim[origin == "Araucana"], recomb = sim2[origin == "Araucana"]), idcol = "what")
# an Araucana piece absent at a SNP in a replicate has no row there but is truly 0 %: add these zeros before averaging
reps_all <- list(random = unique(sim$rep), recomb = unique(sim2$rep))
full <- rbindlist(lapply(names(reps_all), function(w) CJ(what = w, rep = reps_all[[w]], POS = unique(sims[what == w, POS]))))
sims <- sims[, .(what, rep, POS, fc)][full, on = .(what, rep, POS)]
sims[is.na(fc), fc := 0]
sumsim <- sims[, .(fc = mean(fc), lo = quantile(fc, 0.1), hi = quantile(fc, 0.9)), by = .(what, POS)]

labs_what <- c(obs = "Observed (IC)",
               random = "Simulation, random selection among carriers",
               recomb = "Simulation, selection for recombination close to the insertion")
cols <- c(obs = "turquoise4", random = "firebrick", recomb = "#5E3C99")

ggsim <- ggplot() +
    geom_ribbon(data = sumsim, aes(x = POS, ymin = lo, ymax = hi, fill = what), alpha = 0.07) +
    geom_line(data = sumsim, aes(x = POS, y = fc, colour = what), linewidth = 0.5) +   # 0.5 = ggplot default, as in panel B
    geom_line(data = obs, aes(x = POS, y = fc, colour = what), linewidth = 0.5) +
    geom_hline(yintercept = expfc[1], linetype = 2, colour = "grey40") +
    geom_vline(xintercept = posin, linetype = 2, color = "red") +
    scale_colour_manual(values = cols, labels = labs_what, breaks = names(labs_what)) +
    scale_fill_manual(values = cols, guide = "none") +
    coord_cartesian(ylim = c(0, 0.6)) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(linewidth = 1.5))) +
    theme_minimal(base_size = 14) +
    labs(y = "Araucana content", x = "position [Mb]", colour = NULL,
         subtitle = "C. Observed and simulated Araucana content (IC)") +
    theme(legend.position = "bottom")

combined <- (gghaplo / ggfc / ggsim) + plot_layout(heights = c(1, 1, 1.15))
ggsave(out1, combined, width = 10, height = 11, dpi = 300)



