library(data.table)
library(MoBPS)
library(HaploBlocker)
library(stringr)
library(doParallel)
library(foreach)
options(scipen=999)
# MoBPS simulation of the IMAGE backcross (from Johannes Geibel, simScripsJG/scripts/simulations/baseline.R)
# set arguments -----------------------------------------------------------------------
# args <- c("INTERMEDIATE/FounderDetect/gt.rds",
#     "INTERMEDIATE/FounderDetect/ped.rds",
#     "INTERMEDIATE/FounderDetect/map.rds",
#     "INTERMEDIATE/FounderDetect/sim/selectMapuce/population_1.rds",
#     "INTERMEDIATE/FounderDetect/sim/selectMapuce/founderSegments_1.rds",
#     "selectMapuce", 1, 1
# )
args <- commandArgs(TRUE)
args

in_rds_gt <- args[1]
in_rds_ped <- args[2]
in_rds_map <- args[3]
out_rds_population <- args[4]
out_rds_founderSegments <- args[5]
scenario <- args[6]
seed <- as.integer(args[7])
threads <- as.integer(args[8])

set.seed(seed*1000)

# Johannes's own copy of founder_detection() (used in the selectHB scenarios)
source("SCRIPTS/founder_detection_own.R")
founder_detection_own <- founder_detection

# generations
gens <- c("F1","BC1","BC2",paste0("IC",1:5))
# generation numbers

N_Founder_Araucana <- 6
N_Founder <- 10
N_F1_m <- 31
N_FounderBC1 <- 64
N_BC1_f <- 229
N_BC1_m <- 137
N_FounderBC2 <- 65
N_BC2_f <- 234
N_BC2_m <- 115
N_IC_f <- 424
N_IC_m <- 327

n_F1_M_sel <- 16
n_BC1_M_sel <- 14
n_BC2_M_sel <- 20
n_BC2_F_sel <- 96

# other fixed parameters
position_mapuce <- c(1,65159477) # EAV-HP insertion, same as prep_FounderDetect.r

message(Sys.time(), " start, scenario ", scenario, ", seed ", seed)
# load data

PED <- readRDS(in_rds_ped)
gt_3 <- readRDS(in_rds_gt)
tmp_map <- readRDS(in_rds_map)

# the insertion position is taken from map.rds (written by prep_FounderDetect.r); stop if it disagrees
stopifnot(tmp_map[ID == "MAPUCE_INS", CHROM == as.character(position_mapuce[1]) & POS == position_mapuce[2]])

# reduce map to positions without 33 and 40 ---------------------------------------
tmp_remove <- which(tmp_map$CHROM %in% c("33","40"))
tmp_map <- tmp_map[-tmp_remove]
gt_3 <- gt_3[-tmp_remove,]

# change share of markers to be separated between founder populations --------------
# originally separated SNPs
sum((rowSums(gt_3[,which(rep(PED$Generation,each=2) == "Founder_Araucana")]) == 0 & rowMeans(gt_3[,which(rep(PED$Generation,each=2) %in% c("Founder","FounderBC1","FounderBC2"))]) > 0.95) | (rowMeans(gt_3[,which(rep(PED$Generation,each=2) == "Founder_Araucana")]) == 1 & rowMeans(gt_3[,which(rep(PED$Generation,each=2) %in% c("Founder","FounderBC1","FounderBC2"))]) < 0.05) )
sum((rowSums(gt_3[,which(rep(PED$Generation,each=2) == "Founder_Araucana")]) == 0 & rowMeans(gt_3[,which(rep(PED$Generation,each=2) %in% c("Founder","FounderBC1"))]) > 0.95) | (rowMeans(gt_3[,which(rep(PED$Generation,each=2) == "Founder_Araucana")]) == 1 & rowMeans(gt_3[,which(rep(PED$Generation,each=2) %in% c("Founder","FounderBC1"))]) < 0.05) )
sum((rowSums(gt_3[,which(rep(PED$Generation,each=2) == "Founder_Araucana")]) == 0 & rowMeans(gt_3[,which(rep(PED$Generation,each=2) %in% c("Founder"))]) > 0.95) | (rowMeans(gt_3[,which(rep(PED$Generation,each=2) == "Founder_Araucana")]) == 1 & rowMeans(gt_3[,which(rep(PED$Generation,each=2) %in% c("Founder"))]) < 0.05) )

# introduce differentiated SNPs ----------------------------------------------------
if(grepl("^selectSNP[2]{0,1}_",scenario)){
    n_SNPs_sep <- as.integer(str_extract(scenario,"(?<=selectSNP[2]{0,1}_)[[:digit:]]+"))    
}else if(startsWith(scenario,"selectHB_")){
    n_SNPs_sep <- as.integer(str_extract(scenario,"(?<=selectHB_)[[:digit:]]+"))
    # get merging_error parameter
    if(grepl("^selectHB_[[:digit:]]+_me[[:digit:]]+",scenario)){
        HB_merging_error <- as.integer(str_extract(scenario,"(?<=me)[[:digit:]]+"))
        HB_merging_error <- 0.1
    }else{
        HB_merging_error <- 0.025
    }
}else{
    n_SNPs_sep <- 1000
    HB_merging_error <- 0.025
}
SNPs_sep <- sample(1:nrow(gt_3),n_SNPs_sep)
# ensure that MAPUCE is not included!
SNPs_sep <- SNPs_sep[which(SNPs_sep != which(tmp_map$ID == "MAPUCE_INS"))]
SNPs_sep <- sort(SNPs_sep)
n_SNPs_sep <- length(SNPs_sep)
if(startsWith(scenario,"selectSNP2_")){
    for(i in 1:n_SNPs_sep){
        AF <- sample(seq(0,0.1,by=0.01),1)
        n_ara <- length(which(rep(PED$Generation,each=2) == "Founder_Araucana"))
        n_WL <- length(which(rep(PED$Generation,each=2)  %in% c("Founder","FounderBC1","FounderBC2")))
        gt_3[SNPs_sep[i],which(rep(PED$Generation,each=2) == "Founder_Araucana")] <- sample(0:1,n_ara,TRUE,c(1-AF,AF))
        gt_3[SNPs_sep[i],which(rep(PED$Generation,each=2) %in% c("Founder","FounderBC1","FounderBC2"))] <- sample(0:1,n_WL,TRUE,c(AF,1-AF))
    }
}else{
    gt_3[SNPs_sep,] <- 1
    gt_3[SNPs_sep,which(rep(PED$Generation,each=2) == "Founder_Araucana")] <- 0
}
if(grepl("^selectSNP[2]{0,1}_[[:digit:]]+_[[:digit:]]+$",scenario) | grepl("^selectHB_[[:digit:]]+",scenario)){
    SNPs_err <- sort(sample(1:length(SNPs_sep),min(n_SNPs_sep,as.integer(str_remove(str_extract(scenario,"[[:digit:]]+(_me2)?$"),"_me2$")))))
}else{
    SNPs_err <- c()
}


# TODO:
#   - add litters
#   - adapt better recombination rate

# selectRecomb: choose carriers with the shortest Araucana segment over the insertion ----------
# get.recombi() gives, per animal and haplotype, the breakpoints on a genome-wide Morgan scale (chr 1 first,
# from 0) and the origin of each piece (column 2: 1 = Araucana founders, 2 = WL founders)
ins_M <- tmp_map[ID == "MAPUCE_INS", POS_M]
chr1_end_M <- tmp_map[CHROM == "1", max(POS_M)]

# length (Morgan) of the Araucana segment(s) that contain the insertion; 0 if no haplotype carries Araucana there
ara_len_at_ins <- function(pop, db) {
    rec <- get.recombi(pop, database = db)
    len <- sapply(rec, function(r) {
        sum(sapply(1:2, function(n) {
            pos <- r[[n]]; ori <- r[[n + 2]][, 2]
            k <- findInterval(ins_M, pos, rightmost.closed = TRUE)
            if (ori[k] != 1) return(0)
            a <- k; while (a > 1 && ori[a - 1] == 1) a <- a - 1
            b <- k; while (b < length(ori) && ori[b + 1] == 1) b <- b + 1
            min(pos[b + 1], chr1_end_M) - max(pos[a], 0)
        }))
    })
    names(len) <- sapply(rec, function(r) names(r[[5]]))
    len
}

# database rows of the n carriers with the shortest Araucana segment over the insertion
select_short <- function(pop, cohort, n) {
    db <- get.database(pop, cohort = cohort)
    geno <- get.geno(pop, database = db)
    len <- ara_len_at_ins(pop, db)
    stopifnot(identical(names(len), colnames(geno)))
    car <- which(geno["MAPUCE_INS", ] >= 1)
    sel <- car[order(len[car])][seq_len(n)]
    message(cohort, ": ", length(car), " carriers, selected ", n, ", mean segment ",
            round(mean(len[sel]) * 100, 1), " cM (all carriers ", round(mean(len[car]) * 100, 1), " cM)")
    sel <- db[1, 3] + sel - 1
    cbind(db[1, 1], db[1, 2], sel, sel)
}

message(Sys.time(), " data loaded")
# create founder populations in MoBPS ------------------------------------------
pop <- creating.diploid(
    name.cohort = "Founder_Araucana",
    map = tmp_map,
    dataset = gt_3[,which(rep(PED$Generation,each=2) == "Founder_Araucana")],
    sex.s = rep(1,N_Founder_Araucana)
)
pop <- creating.diploid(
    pop,
    name.cohort = "Founder",
    #map = tmp_map,
    dataset = gt_3[,which(rep(PED$Generation,each=2) == "Founder")],
    sex.s = rep(2,N_Founder)
)
pop <- creating.diploid(
    pop,
    name.cohort = "FounderBC1",
    #map = tmp_map,
    dataset = gt_3[,which(rep(PED$Generation,each=2) == "FounderBC1")],
    sex.s = rep(2,N_FounderBC1)
)
pop <- creating.diploid(
    pop,
    name.cohort = "FounderBC2",
    #map = tmp_map,
    dataset = gt_3[,which(rep(PED$Generation,each=2) == "FounderBC2")],
    sex.s = rep(2,N_FounderBC2)
)

summary(pop)
get.cohorts(pop)


message(Sys.time(), " founders created")
# generate F1 -----------------------------------------------------------

pop <- breeding.diploid(
    pop,
    name.cohort = "F1_m",
    selection.m.cohorts = "Founder_Araucana",
    selection.f.cohorts = "Founder",
    breeding.size = c(N_F1_m,0)
)

message(Sys.time(), " F1 done")
# generate BC1 ----------------------------------------------------------
## select individuals from F1
if(scenario %in% c("baseline","selectMapuce","selectRecomb") | startsWith(scenario,"selectHB") | startsWith(scenario,"selectSNP")){

    db <- get.database(pop,cohort="F1_m")
    db <- cbind(db[,1],db[,2],db[,3]:db[,4],db[,3]:db[,4])
    db <- db[sample(1:nrow(db),n_F1_M_sel),]

}else{
    stop(paste0("scenario ",scenario," missing"))
}

## enter via selection.m.database
pop <- breeding.diploid(
    pop,
    name.cohort = "BC1_m",
    selection.m.database = db,
    selection.f.cohorts = "FounderBC1",
    breeding.size = c(N_BC1_m,0)
)
pop <- breeding.diploid(
    pop,
    name.cohort = "BC1_f",
    selection.m.database = db,
    selection.f.cohorts = "FounderBC1",
    breeding.size = c(0,N_BC1_f)
)


message(Sys.time(), " BC1 done")
# generate BC2 ----------------------------------------------------------
## select individuals from BC1
if(scenario == "baseline"){

    db <- get.database(pop,cohort="BC1_m")
    db <- cbind(db[,1],db[,2],db[,3]:db[,4],db[,3]:db[,4])
    db <- db[sample(1:nrow(db),n_BC1_M_sel),]

}else if(scenario %in% c("selectMapuce")){

    db <- get.database(pop,cohort="BC1_m")
    tmp_geno <- get.geno(pop,database=db)
    tmp_sel <- which(tmp_geno["MAPUCE_INS",] >= 1)
    db <- cbind(db[,1],db[,2],tmp_sel,tmp_sel)
    db <- db[sample(1:nrow(db),n_BC1_M_sel),]

}else if(scenario == "selectRecomb"){

    db <- select_short(pop, "BC1_m", n_BC1_M_sel)

}else if(startsWith(scenario,"selectHB")){
    db <- get.database(pop,cohort="BC1_m")
    tmp_geno <- get.geno(pop,database=db)
    tmp_haplo <- get.haplo(pop,database=db)
    if(length(SNPs_err) > 0){
        for(index in 1:length(SNPs_err)){
            prob <- runif(1)
            tmp_haplo[SNPs_sep[SNPs_err[index]],] <- sample(0:1,ncol(tmp_haplo),TRUE,c(prob,1-prob))
        }
        
    }
    
    mcoptions <- list(preschedule=FALSE, silent = FALSE)
    cl <- makeForkCluster(threads)
    registerDoParallel(cl)
    # skip chr33, as too few SNPs
    lookup_founder <- c("Founder_Araucana"=1,"Founder"=0,"FounderBC1"=0,"FounderBC2"=0)[rep(PED[Generation %in% c("Founder_Araucana","Founder","FounderBC1","FounderBC2")]$Generation,each=2)]
    tmp_founder <- foreach(chr = unique(tmp_map$CHROM)[1:28]) %dopar% {
        x <- founder_detection_own(
            dhm = cbind(gt_3[,paste0(rep(PED[Generation %in% c("Founder_Araucana","Founder","FounderBC1","FounderBC2")]$Patient_ID,each=2),"_",c(1,2))],tmp_haplo)[which(tmp_map$CHROM == chr),], #[1:min(100,table(tmp_map$CHROM)[chr]),]
            founding = nrow(PED[Generation %in% c("Founder_Araucana","Founder","FounderBC1","FounderBC2")])*2,
            plot_overview = FALSE,
            big_output = FALSE,
            err = HB_merging_error
        )
        #   user  system elapsed 
        # 167.523  10.969 178.896
        #    user  system elapsed 
        #     114.936   0.357 115.557 
        x2 <- lookup_founder[x]
        dim(x2) <- dim(x)
        tmp_len <- c(0,diff(tmp_map[CHROM==chr]$POS))
        tmp_len <- tmp_len %*% x2 
        tmp_len <- tmp_len[c(TRUE,FALSE)] +  tmp_len[c(FALSE,TRUE)]
        # tmp_len[,] / (tmp_map[CHROM == chr,POS[.N]-POS[1]]*2)
        tmp_len
    }
    stopCluster(cl)
    tmp_founder <- colSums(do.call(rbind,tmp_founder))

    # tmp_recombi <- get.recombi(pop,database=db)
    #     founder_segments <- list()
    #     for(i in 1:length(tmp_recombi)){
    #         tmp <- list()
    #         for(n in c(1:2)){
    #             tmp_dat <- data.table(
    #                 origin = tmp_recombi[[i]][[n+2]][,2],
    #                 start = tmp_recombi[[i]][[n]][-length(tmp_recombi[[i]][[n]])],
    #                 end = tmp_recombi[[i]][[n]][-1],
    #                 haplo = n,
    #                 anim = tmp_recombi[[i]][[5]]
    #             )
    #             tmp_start <- 1
    #             tmp[[n]] <- list()
    #             for(tmp_end in 1:nrow(tmp_dat)){
    #                 if(tmp_end == nrow(tmp_dat) || tmp_dat$origin[tmp_start] != tmp_dat$origin[tmp_end+1]){
    #                     tmp[[n]][[length(tmp[[n]])+1]] <- tmp_dat[tmp_start:tmp_end,.(origin = origin[1],start=min(start),end=max(end),haplo = haplo[1],anim = anim[1])]
    #                     tmp_start <- tmp_end+1
    #                 }
    #             }
    #             tmp[[n]] <- do.call(rbind,tmp[[n]])
    #         }
    #     founder_segments[[length(founder_segments)+1]] <- do.call(rbind,tmp)
    #     }
    #     founder_segments <- do.call(rbind,founder_segments)
    #     founder_segments[,length := end-start]
    #     cor(founder_segments[origin == 1, .(length = sum(length)), by = anim]$length,tmp_founder)
    tmp_sel <- which(tmp_geno["MAPUCE_INS",] >= 1)
    tmp_founder <- tmp_founder[tmp_sel]
    tmp_sel <- tmp_sel[order(tmp_founder)]
    db <- cbind(db[,1],db[,2],tmp_sel[1:n_BC1_M_sel],tmp_sel[1:n_BC1_M_sel])
    #db <- db[sample(1:nrow(db),n_BC1_M_sel),]

}else if(startsWith(scenario,"selectSNP")){
    db <- get.database(pop,cohort="BC1_m")
    tmp_geno <- get.geno(pop,database=db)
    if(length(SNPs_err) > 0){
        for(index in 1:length(SNPs_err)){
            prob <- runif(3)
            prob <- prob/sum(prob)    
            tmp_geno[SNPs_sep[SNPs_err[index]],] <- sample(0:2,ncol(tmp_geno),TRUE,prob)
            #tmp_geno[SNPs_sep[SNPs_err[index]],] <- 2
        }
        
    }
    
    # data.table(err=colSums(tmp_geno[SNPs_sep[SNPs_err],]),noerr=colSums(tmp_geno[SNPs_sep[-SNPs_err],]),all=colSums(tmp_geno[SNPs_sep,]))
    # count separated markers for each individual
    tmp_WL_cont <- colSums(tmp_geno[SNPs_sep,])
    
    tmp_sel <- which(tmp_geno["MAPUCE_INS",] >= 1)
    tmp_founder <- tmp_WL_cont[tmp_sel]
    tmp_sel <- tmp_sel[order(tmp_founder, decreasing=TRUE)]
    db <- cbind(db[,1],db[,2],tmp_sel[1:n_BC1_M_sel],tmp_sel[1:n_BC1_M_sel])
    #db <- db[sample(1:nrow(db),n_BC1_M_sel),]

}else{
    stop(paste0("scenario ",scenario," missing"))
}

## enter via selection.m.database
pop <- breeding.diploid(
    pop,
    name.cohort = "BC2_m",
    selection.m.database = db,
    selection.f.cohorts = "FounderBC2",
    breeding.size = c(N_BC2_m,0)
)
pop <- breeding.diploid(
    pop,
    name.cohort = "BC2_f",
    selection.m.database = db,
    selection.f.cohorts = "FounderBC2",
    breeding.size = c(0,N_BC2_f)
)

message(Sys.time(), " BC2 done")
# generate INTERCROSS generations---------------------
## select individuals from BC2 or previous intercross
for(gen_ic in gens[startsWith(gens,"IC")]){
    prev_gen <- gens[which(gens == gen_ic)-1]
    if(scenario == "baseline"){

        db <- get.database(pop,cohort= paste0(prev_gen,"_m"))
        db <- cbind(db[,1],db[,2],db[,3]:db[,4],db[,3]:db[,4])
        db_m <- db[sample(1:nrow(db),n_BC2_M_sel),]

        # female
        db <- get.database(pop,cohort=paste0(prev_gen,"_f"))
        db <- cbind(db[,1],db[,2],db[,3]:db[,4],db[,3]:db[,4])
        db_f <- db[sample(1:nrow(db),n_BC2_F_sel),]

    }else if(scenario == "selectMapuce"){

        db <- get.database(pop,cohort=paste0(prev_gen,"_m"))
        tmp_geno <- get.geno(pop,database=db)
        tmp_sel <- which(tmp_geno["MAPUCE_INS",] >= 1)
        db <- cbind(db[,1],db[,2],tmp_sel,tmp_sel)
        db_m <- db[sample(1:nrow(db),n_BC2_M_sel),]

        ## female
        db <- get.database(pop,cohort=paste0(prev_gen,"_f"))
        tmp_geno <- get.geno(pop,database=db)
        tmp_sel <- which(tmp_geno["MAPUCE_INS",] >= 1)
        db <- cbind(db[,1],db[,2],tmp_sel,tmp_sel)
        db_f <- db[sample(1:nrow(db),n_BC2_F_sel),]

    }else if(scenario == "selectRecomb"){

        db_m <- select_short(pop, paste0(prev_gen, "_m"), n_BC2_M_sel)
        db_f <- select_short(pop, paste0(prev_gen, "_f"), n_BC2_F_sel)

    }else if(startsWith(scenario,"selectHB")){
        db <- get.database(pop,cohort=paste0(prev_gen,"_m"))
        tmp_geno <- get.geno(pop,database=db)
        tmp_haplo <- get.haplo(pop,database=db)
        if(length(SNPs_err) > 0){
            for(index in 1:length(SNPs_err)){
                prob <- runif(1)
                tmp_haplo[SNPs_sep[SNPs_err[index]],] <- sample(0:1,ncol(tmp_haplo),TRUE,c(prob,1-prob))
            }
            
        }
        
        mcoptions <- list(preschedule=FALSE, silent = FALSE)
        cl <- makeForkCluster(threads)
        registerDoParallel(cl)
        # skip chr33, as too few SNPs
        lookup_founder <- c("Founder_Araucana"=1,"Founder"=0,"FounderBC1"=0,"FounderBC2"=0)[rep(PED[Generation %in% c("Founder_Araucana","Founder","FounderBC1","FounderBC2")]$Generation,each=2)]
        tmp_founder <- foreach(chr = unique(tmp_map$CHROM)[1:28]) %dopar% {
            x <- founder_detection_own(
                dhm = cbind(gt_3[,paste0(rep(PED[Generation %in% c("Founder_Araucana","Founder","FounderBC1","FounderBC2")]$Patient_ID,each=2),"_",c(1,2))],tmp_haplo)[which(tmp_map$CHROM == chr),], #[1:min(100,table(tmp_map$CHROM)[chr]),]
                founding = nrow(PED[Generation %in% c("Founder_Araucana","Founder","FounderBC1","FounderBC2")])*2,
                plot_overview = FALSE,
                big_output = FALSE,
                err = HB_merging_error
            )
            x2 <- lookup_founder[x]
            dim(x2) <- dim(x)
            tmp_len <- c(0,diff(tmp_map[CHROM==chr]$POS))
            tmp_len <- tmp_len %*% x2 
            tmp_len <- tmp_len[c(TRUE,FALSE)] +  tmp_len[c(FALSE,TRUE)]
            # tmp_len[,] / (tmp_map[CHROM == chr,POS[.N]-POS[1]]*2)
            tmp_len
        }
        stopCluster(cl)
        tmp_founder <- colSums(do.call(rbind,tmp_founder))

        tmp_sel <- which(tmp_geno["MAPUCE_INS",] >= 1)
        tmp_founder <- tmp_founder[tmp_sel]
        tmp_sel <- tmp_sel[order(tmp_founder)]
        db_m <- cbind(db[,1],db[,2],tmp_sel[1:n_BC2_M_sel],tmp_sel[1:n_BC2_M_sel])
        
        ## female
        db <- get.database(pop,cohort=paste0(prev_gen,"_f"))
        tmp_geno <- get.geno(pop,database=db)
        tmp_haplo <- get.haplo(pop,database=db)
        if(length(SNPs_err) > 0){
            for(index in 1:length(SNPs_err)){
                prob <- runif(1)
                tmp_haplo[SNPs_sep[SNPs_err[index]],] <- sample(0:1,ncol(tmp_haplo),TRUE,c(prob,1-prob))
            }
            
        }
        
        
        mcoptions <- list(preschedule=FALSE, silent = FALSE)
        cl <- makeForkCluster(threads)
        registerDoParallel(cl)
        # skip chr33, as too few SNPs
        lookup_founder <- c("Founder_Araucana"=1,"Founder"=0,"FounderBC1"=0,"FounderBC2"=0)[rep(PED[Generation %in% c("Founder_Araucana","Founder","FounderBC1","FounderBC2")]$Generation,each=2)]
        tmp_founder <- foreach(chr = unique(tmp_map$CHROM)[1:28]) %dopar% {
            x <- founder_detection_own(
                dhm = cbind(gt_3[,paste0(rep(PED[Generation %in% c("Founder_Araucana","Founder","FounderBC1","FounderBC2")]$Patient_ID,each=2),"_",c(1,2))],tmp_haplo)[which(tmp_map$CHROM == chr),], #[1:min(100,table(tmp_map$CHROM)[chr]),]
                founding = nrow(PED[Generation %in% c("Founder_Araucana","Founder","FounderBC1","FounderBC2")])*2,
                plot_overview = FALSE,
                big_output = FALSE,
                err = HB_merging_error
            )
            x2 <- lookup_founder[x]
            dim(x2) <- dim(x)
            tmp_len <- c(0,diff(tmp_map[CHROM==chr]$POS))
            tmp_len <- tmp_len %*% x2 
            tmp_len <- tmp_len[c(TRUE,FALSE)] +  tmp_len[c(FALSE,TRUE)]
            # tmp_len[,] / (tmp_map[CHROM == chr,POS[.N]-POS[1]]*2)
            tmp_len
        }
        stopCluster(cl)
        tmp_founder <- colSums(do.call(rbind,tmp_founder))

        tmp_sel <- which(tmp_geno["MAPUCE_INS",] >= 1)
        tmp_founder <- tmp_founder[tmp_sel]
        tmp_sel <- tmp_sel[order(tmp_founder)]
        db_f <- cbind(db[,1],db[,2],tmp_sel[1:n_BC2_F_sel],tmp_sel[1:n_BC2_F_sel])
        

    }else if(startsWith(scenario,"selectSNP")){
        db <- get.database(pop,cohort=paste0(prev_gen,"_m"))
        tmp_geno <- get.geno(pop,database=db)
        if(length(SNPs_err) > 0){
            for(index in 1:length(SNPs_err)){
                prob <- runif(3)
                prob <- prob/sum(prob)    
                tmp_geno[SNPs_sep[SNPs_err[index]],] <- sample(0:2,ncol(tmp_geno),TRUE,prob)
            }
            
        }
        
        # count separated markers for each individual
        tmp_WL_cont <- colSums(tmp_geno[SNPs_sep,])
        
        tmp_sel <- which(tmp_geno["MAPUCE_INS",] >= 1)
        tmp_founder <- tmp_WL_cont[tmp_sel]
        tmp_sel <- tmp_sel[order(tmp_founder, decreasing=TRUE)]
        db_m <- cbind(db[,1],db[,2],tmp_sel[1:n_BC2_M_sel],tmp_sel[1:n_BC2_M_sel])
        
        ## female
        db <- get.database(pop,cohort=paste0(prev_gen,"_f"))
        tmp_geno <- get.geno(pop,database=db)
        if(length(SNPs_err) > 0){
            for(index in 1:length(SNPs_err)){
                prob <- runif(3)
                prob <- prob/sum(prob)    
                tmp_geno[SNPs_sep[SNPs_err[index]],] <- sample(0:2,ncol(tmp_geno),TRUE,prob)
            }
            
        }
        
        # count separated markers for each individual
        tmp_WL_cont <- colSums(tmp_geno[SNPs_sep,])
        
        tmp_sel <- which(tmp_geno["MAPUCE_INS",] >= 1)
        tmp_founder <- tmp_WL_cont[tmp_sel]
        tmp_sel <- tmp_sel[order(tmp_founder, decreasing=TRUE)]
        db_f <- cbind(db[,1],db[,2],tmp_sel[1:n_BC2_F_sel],tmp_sel[1:n_BC2_F_sel])
        
    }else{
        stop(paste0("scenario ",scenario," missing"))
    }

    ## enter via selection.m.database
    pop <- breeding.diploid(
        pop,
        name.cohort = paste0(gen_ic,"_m"),
        selection.m.database = db_m,
        selection.f.database = db_f,
        breeding.size = c(N_IC_m,0)
    )
    pop <- breeding.diploid(
        pop,
        name.cohort = paste0(gen_ic,"_f"),
        selection.m.database = db_m,
        selection.f.database = db_f, # was selection.f.cohorts = db_f
        breeding.size = c(0,N_IC_f) # was N_BC2_f; this is the number of IC hens produced
    )

    message(Sys.time(), " ", gen_ic, " done")
    summary(pop)
}
message(Sys.time(), " extracting founder segments")
# extract recombination and calculate founder content --------------------------------
founder_segments <- list()

for(gen in gens){
    tmp_recombi <- get.recombi(pop,cohorts = paste0(gen,c("_m","_f")))
    # separation easy, as founders_Araucana are male and founder WL are female
    for(i in 1:length(tmp_recombi)){
        tmp <- list()
        for(n in c(1:2)){
            tmp_dat <- data.table(
                origin = tmp_recombi[[i]][[n+2]][,2],
                start = tmp_recombi[[i]][[n]][-length(tmp_recombi[[i]][[n]])],
                end = tmp_recombi[[i]][[n]][-1],
                haplo = n,
                anim = tmp_recombi[[i]][[5]],
                generation = gen
            )
            tmp_start <- 1
            tmp[[n]] <- list()
            for(tmp_end in 1:nrow(tmp_dat)){
                if(tmp_end == nrow(tmp_dat) || tmp_dat$origin[tmp_start] != tmp_dat$origin[tmp_end+1]){
                    tmp[[n]][[length(tmp[[n]])+1]] <- tmp_dat[tmp_start:tmp_end,.(origin = origin[1],start=min(start),end=max(end),haplo = haplo[1],anim = anim[1],generation=generation[1])]
                    tmp_start <- tmp_end+1
                }
            }
            tmp[[n]] <- do.call(rbind,tmp[[n]])
        }
        founder_segments[[length(founder_segments)+1]] <- do.call(rbind,tmp)
    }
}
founder_segments <- do.call(rbind,founder_segments)
lookup_breed <- c("Araucana","WL")
founder_segments[,origin:=..lookup_breed[origin]]
founder_segments[,length := end-start]
founder_segments[,generation := factor(generation,levels = gens)]

# png()
# ggplot(founder_segments[,sum(length),by=.(origin,anim,generation)])+aes(x=generation,color=origin,y=V1,goup=interaction(origin,generation))+geom_violin()+geom_boxplot(width=0.1)
# dev.off()

# save results -----------------------------------------------
saveRDS(pop,out_rds_population)
saveRDS(founder_segments,out_rds_founderSegments)
message(Sys.time(), " finished")

