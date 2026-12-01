library(data.table)
library(stringr)
# VCF is read with data.table (zcat) instead of VariantAnnotation

options(scipen=999)


# args <- c("INTERMEDIATE/beaglephased/IMAGE_QC.vcf.gz",
#     "DATA/geno/2024-04-19_IMAGEcomplete_CR_SCM_GGA6_Ref0_Alt1.RData",
#     "DATA/geno/chicken_recombination_map.csv",
#     "INTERMEDIATE/FounderDetect/gt.rds",
#     "INTERMEDIATE/FounderDetect/ped.rds",
#     "INTERMEDIATE/FounderDetect/map.rds"  
# )

args <- commandArgs(TRUE)
args

vcf_in <- args[1]
meta_in <- args[2]
map_recombi <- args[3]
out_rds_gt <- args[4]
out_rds_ped <- args[5]
out_rds_map <- args[6]


# other fixed parameters
position_mapuce <- c(1,65159477)
# fac_recomb <- 3e7 # --> correct??? include actual map
tmp_fac_recombi <- fread(map_recombi)
tmp_fac_recombi[,M_bp := Recombination_Rate_cM_Mb / 100 / 1e6]
fac_recombi <- tmp_fac_recombi$M_bp
names(fac_recombi) <- tmp_fac_recombi$Chromosome

# create dataset

load(meta_in)
PED <- as.data.table(PED)
PED[1:6,Generation:="Founder_Araucana"]

# read phased VCF fast: the shell splits "0|1" into two columns, so fread reads integers directly
t0 <- Sys.time()
hdr <- strsplit(system(paste("zcat -f", shQuote(vcf_in), "| grep -m1 '^#CHROM'"), intern = TRUE), "\t")[[1]]
stopifnot(hdr[9] == "FORMAT")
vcf_samples <- hdr[-(1:9)]
vcf <- fread(cmd = paste("zcat -f", shQuote(vcf_in), "| grep -v '^#' | cut -f1,2,9- | sed 's/|/\\t/g'"),
             sep = "\t", header = FALSE)
stopifnot(all(vcf[[3]] == "GT"))                          # FORMAT must be GT only
stopifnot(ncol(vcf) == 3 + 2*length(vcf_samples))         # every genotype phased (a|b)
gt_all <- as.matrix(vcf[, -(1:3)])
stopifnot(is.numeric(gt_all), all(gt_all %in% c(0L,1L)))  # no missing or unphased calls
colnames(gt_all) <- paste0(rep(vcf_samples, each = 2), c("_1","_2"))
cat("VCF read:", nrow(gt_all), "SNPs,", length(vcf_samples), "samples,", format(Sys.time()-t0), "\n")

# keep PED animals in the VCF, columns in PED order (haplotype 1 and 2 per animal)
PED <- PED[as.character(Patient_ID) %in% vcf_samples]
idx <- match(as.character(PED$Patient_ID), vcf_samples)
gt_3 <- gt_all[, as.vector(rbind(2*idx-1, 2*idx))]
rm(gt_all)

tmp_map <- data.table(seqnames = as.character(vcf[[1]]), start = as.integer(vcf[[2]]))
rm(vcf)
tmp_map <- tmp_map[,.(as.character(seqnames),paste0("SNP_",1:.N),start*..fac_recombi[as.character(seqnames)],start)]
colnames(tmp_map) <- c("CHROM","ID","POS_M","POS")

# remove chr40 (Z)
table(tmp_map$CHROM)
tmp_remove <- which(tmp_map$CHROM == "40")
tmp_map <- tmp_map[-tmp_remove]
gt_3 <- gt_3[-tmp_remove,]

# add mapuce insertion marker
which_split <- which(tmp_map$CHROM == as.character(position_mapuce[1]) & tmp_map$POS >= position_mapuce[2])[1]
tmp_map <- rbind(
    tmp_map[1:(which_split-1)],
    data.table(CHROM=as.character(position_mapuce[1]), ID="MAPUCE_INS", POS_M = position_mapuce[2]*fac_recombi[as.character(position_mapuce[1])], POS=position_mapuce[2]),
    tmp_map[which_split:.N])

tmp_gt <- rep(0,ncol(gt_3))
tmp_gt[which(rep(PED$Generation,each=2) == "Founder_Araucana")] <- 1
gt_3 <- rbind(
    gt_3[1:(which_split-1),],
    t(tmp_gt),
    gt_3[which_split:nrow(gt_3),]
)

# write results --------------------------------------
saveRDS(PED, out_rds_ped)
saveRDS(gt_3, out_rds_gt)
saveRDS(tmp_map, out_rds_map)

