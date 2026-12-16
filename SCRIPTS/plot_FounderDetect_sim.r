

# args <- c(
# "INTERMEDIATE/FounderDetect/map.rds",
# "PLOTS/FounderDetect/selectMapuce/FounderContent_chr1.png",
# "PLOTS/FounderDetect/selectMapuce/FounderContent_chr1_IC.rds",
# paste0("INTERMEDIATE/FounderDetect/sim/selectMapuce/founderSegments_", 1:20, ".rds")   # the replicates to average
# )


args <- commandArgs(TRUE)
args


library(data.table)
library(ggplot2)
library(patchwork)
library(stringr)
options(scipen=999)

# set arguments -----------------------------------------------------------------------
pmap <- args[1]
out1 <- args[2]
out2 <- args[3]
rep_files <- args[4:length(args)]   # only the replicates given by the rule, not every file in the folder
pfs <- dirname(rep_files[1])
cat(length(rep_files), "replicates\n")

# data
map <- readRDS(pmap)
blockmap <- map[, .(M = max(POS_M)), by = CHROM][, end := cumsum(M)][, start := shift(end, type = "lag")]
blockmap[CHROM == 1, start := 0]
map[blockmap, cumPOSM := i.start + POS_M, on = .(CHROM = CHROM)]



# --- per-rep function ---
get_snp_contribution <- function(fs_path, map) {
  fs <- readRDS(fs_path)
  
    # foverlaps requires both tables to have start/end interval columns
    # for a point (SNP), set both start and end to the same value
    map[, cumPOSM_end := cumPOSM]

    setkey(fs, start, end)

    hits <- foverlaps(map, fs,
                    by.x = c("cumPOSM", "cumPOSM_end"),
                    by.y = c("start", "end"),
                    type = "within",
                    nomatch = NULL)

    result <- hits[, .N, by = .(CHROM, ID, POS, cumPOSM, generation, origin)
               ][, fc := N / sum(N), by = .(CHROM, ID, generation)]

    map[, cumPOSM_end := NULL]  # clean up temp column
    result[, N := NULL]  # N no longer needed after fc computed
    result
}

# sum_reps <- Reduce(
#   f = function(acc, fs_path) {
#     rep_result <- get_snp_contribution(fs_path, map[CHROM == "1"])

#     if (is.null(acc)) {
#       rep_result  # first rep, just return as-is
#     } else {
#       # add fc from this rep onto running sum
#       acc[rep_result, on = .(CHROM, ID, POS, cumPOSM, generation, origin),
#           fc := fc + i.fc]
#     }
#   },
#   x    = rep_files,
#   init = NULL
# )

# sum_reps[, mean_fc := fc / length(rep_files)]
# sum_reps[, fc := NULL]
# sum_reps[, POS := POS / 1e6]

sum_reps <- lapply(rep_files, get_snp_contribution, map = map[CHROM == "1"])
sum_reps <- rbindlist(sum_reps, idcol = "rep")
sum_reps[, POS := POS / 1e6]

# an origin absent at a SNP in a replicate has no row there but is truly 0 %, so divide by the number of replicates
mean_reps <- sum_reps[, .(mean_fc = sum(fc) / length(rep_files)), 
                      by = .(generation, POS, origin)]

# visualize fs on chr 1 by generation

pos_ins <- map[ID == "MAPUCE_INS", POS / 1e6]
# flexible gens parameters
gens <- levels(sum_reps$generation) # preserve the factor level order
nic <- length(grep("IC", gens))
nbc <- length(gens) - nic

exp_fc <- data.table(
    generation = gens,
    aru = c(0.5^(1:nbc), rep(0.5^(1:nbc)[nbc], nic))
)
exp_fc[, wl := 1 - aru]

# check
if (nrow(exp_fc[generation == "F1" & aru != wl]) > 0) stop("exp_fc generation order is wrong")

yn <- ifelse(grepl("select", pfs), "with", "without")
scentitle <- sprintf("Founder content (simulation %s selection)", yn)

plot_list <- list()
for (i in seq_along(gens)) {
    gen <- gens[i]
    exp_aru <- exp_fc[generation == gen, aru]
    exp_wl <- exp_fc[generation == gen, wl]
    
    # Check if it's the last plot
    is_last <- (i == length(gens))
    
    gg <- ggplot(sum_reps[generation == gen]) +
        aes(x = POS, y = fc, color = origin, group = interaction(origin, rep)) +
        geom_line(alpha = 0.15) +
        geom_line(
          data = mean_reps[generation == gen],
          aes(x = POS, y = mean_fc, color = origin, group = origin),
          alpha = 1) +
        geom_hline(yintercept = c(exp_aru, exp_wl), 
                   color = c("turquoise4", "grey"), 
                   linetype = 2) +
        geom_vline(xintercept = pos_ins, linetype = 2, color = "red") +
        scale_color_manual(values = c("Araucana" = "turquoise4", "WL" = "grey")) +
        scale_y_continuous(limits = c(0, 1)) +  # Fixed y-axis
        theme_minimal(base_size = 14) +
        labs(y = sprintf("%s", gen), x = "") +
        theme(legend.position = "none")

    if (i == 1) {
        gg <- gg + labs(title = scentitle)
    }

    if (is_last) {
        gg <- gg + labs(x = "position [Mb]") +
            theme(legend.position = "bottom")
    }

    plot_list[[i]] <- gg

}

combined_plot <- wrap_plots(plot_list, ncol = 1)
# ggsave(out1, combined_plot, width = 10, height = 5, dpi = 300)
ggsave(out1, combined_plot, width = 10, height = 5 * length(gens), dpi = 300)

saveRDS(sum_reps[generation == "IC1"], out2)
