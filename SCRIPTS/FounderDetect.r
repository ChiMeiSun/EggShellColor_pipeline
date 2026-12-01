# install.packages(
#   "https://github.com/tpook92/HaploBlocker/raw/master/RandomFieldsUtils_1.5.1.1.tar.gz",
#   repos = NULL,
#   type = "source"
# )

# install.packages(
#   "https://github.com/tpook92/HaploBlocker/raw/master/HaploBlocker_1.7.2.tar.gz",
#   repos = NULL,
#   type = "source"
# )


# args <- c("INTERMEDIATE/FounderDetect/gt.rds",
# "INTERMEDIATE/FounderDetect/ped.rds",
# "INTERMEDIATE/FounderDetect/map.rds",  
# "RESULTS/Blocklist/blocklist.rds",
# 20)

args <- commandArgs(TRUE)
args

library(data.table)
library(parallel)
library(HaploBlocker)
packageVersion("HaploBlocker")
# block_calculation()
# HaploBlocker:::founder_detection()

in_rds_gt <- args[1]
in_rds_ped <- args[2]
in_rds_map <- args[3]
out_blocklist <- args[4]
n_cores <- args[5]
HB_merging_error <- 0.025

gt <- readRDS(in_rds_gt)
ped <- readRDS(in_rds_ped)
map <- readRDS(in_rds_map)



# run haploblocker
blocks <- list()
chroms <- unique(map$CHR)

for (gen in c("F1","BC1","BC2","IC")) {
    gt_Ara <- gt[,paste0(rep(ped[Generation %in% c("Founder_Araucana")]$Patient_ID,each=2),rep(c("_1","_2"),nrow(ped[Generation %in% c("Founder_Araucana")])))]
    if(gen == "F1"){
        gt_WL <- gt[,paste0(rep(ped[Generation %in% c("Founder")]$Patient_ID,each=2),rep(c("_1","_2"),nrow(ped[Generation %in% c("Founder")])))]
    }else if(gen == "BC1"){
        gt_WL <- gt[,paste0(rep(ped[Generation %in% c("Founder","FounderBC1")]$Patient_ID,each=2),rep(c("_1","_2"),nrow(ped[Generation %in% c("Founder","FounderBC1")])))]
    }else{
        gt_WL <- gt[,paste0(rep(ped[Generation %in% c("Founder","FounderBC1","FounderBC2")]$Patient_ID,each=2),rep(c("_1","_2"),nrow(ped[Generation %in% c("Founder","FounderBC1","FounderBC2")])))]
    }
    gt_off <- gt[,paste0(rep(ped[Generation %in% gen]$Patient_ID,each=2),rep(c("_1","_2"),nrow(ped[Generation %in% gen])))]
    gt_found <- cbind(gt_Ara,gt_WL)
    ind <- list()
    for(chrom in chroms){
        ind[[as.character(chrom)]] <- which(map$CHROM == chrom)
    }
    tmprun <- function(ind){
        out <- try({
        HaploBlocker:::founder_detection(
            dhm_founder = gt_found[ind,],
            dhm_off = gt_off[ind,],
            plot_overview = FALSE,
            big_output = FALSE,
            err = HB_merging_error
        )
        })
        return(out)
    }
    blocks[[gen]] <- mcmapply(tmprun, ind = ind, mc.cores = n_cores)
    print(gen)
}

# save whole blocklist
saveRDS(blocks,out_blocklist)
