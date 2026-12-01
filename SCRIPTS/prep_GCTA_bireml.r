# args = c("DATA/pheno/IMAGE_metadata_traits.csv",
# "RESULTS/gcta/GRM/GRM_bin_IMAGE_QC_all","RESULTS/gcta/GRM/GRM_bin_imputed_QC_all",
# "RESULTS/gcta/bireml/files/pheno.txt","RESULTS/gcta/bireml/files/filehsq.txt","RESULTS/gcta/bireml/files/commands.txt",
# "INTERMEDIATE/covar/covar_gcta.txt")

args = commandArgs(TRUE)
args
# need binary grm
# gcta --bfile INTERMEDIATE/ori/IMAGE_QC --make-grm-bin --out grm --autosome-num 40

library(data.table)

pheno <- fread(args[1])
grmar = args[2]
grmimp = args[3]
outphep <- args[4]
outfp <- args[5]
outcp <- args[6]
covar = args[7]

tt = c('Lmean','amean','bmean','L30','a30','b30','Llate','alate','blate')

selecols = c("Patient_ID", "Patient_ID", tt)
write.table(pheno[, ..selecols], outphep, row.names=FALSE, col.names=FALSE, quote=FALSE)

# gcta fits generation for each trait, so a generation with no records for one of the two traits
# makes the model singular. Such a pair uses only the generations where both traits were recorded.
hens = pheno[in_array == TRUE]
gens_with = function(t) hens[!is.na(get(t)), unique(Generation)]
keepdir = file.path(dirname(outcp), "keep")
dir.create(keepdir, showWarnings = FALSE)

# every pair of colour traits once
pairs = as.data.table(t(combn(tt, 2)))

cmd = data.table()
files = data.table()

for ( p in seq_len(nrow(pairs)) ){
    t1 = pairs$V1[p]
    t2 = pairs$V2[p]

    tn = paste0(t1,"_",t2)
    pathar = paste0("RESULTS/gcta/bireml/IMAGE/",tn)
    pathimp = paste0("RESULTS/gcta/bireml/Imputed/",tn)

    i <- which(tt == t1)
    j <- which(tt == t2)

    gens1 = gens_with(t1)
    gens2 = gens_with(t2)
    keep = ""
    if (!setequal(gens1, gens2)) {
        gens = intersect(gens1, gens2)
        cat(tn, "uses only:", gens, "\n")
        ids = hens[Generation %in% gens, Patient_ID]
        keepfile = paste0(keepdir, "/", tn, ".txt")
        write.table(cbind(ids, ids), keepfile, row.names=FALSE, col.names=FALSE, quote=FALSE)
        keep = paste0(" --keep ", keepfile)
    }

    cmd = rbind(cmd, sprintf("gcta --reml-bivar %s %s --grm %s --covar %s --pheno %s%s --out %s",
        i, j, grmar, covar, outphep, keep, pathar))

    cmd = rbind(cmd, sprintf("gcta --reml-bivar %s %s --grm %s --covar %s --pheno %s%s --out %s",
        i, j, grmimp, covar, outphep, keep, pathimp))
    files = rbind(files, paste0(pathar,".hsq"))
    files = rbind(files, paste0(pathimp,".hsq"))
}

write.table(files, outfp, row.names=FALSE, col.names=FALSE, quote=FALSE)
write.table(cmd, outcp, row.names=FALSE, col.names=FALSE, quote=FALSE)
