# args <- c("RESULTS/metaGWAS/Labmean_all.txt","all",
# "RESULTS/gcta/mlma_impute/all/Lmean_all.mlma", 
# "RESULTS/gcta/mlma_impute/all/amean_all.mlma", 
# "RESULTS/gcta/mlma_impute/all/bmean_all.mlma")

args <- commandArgs(TRUE)
args

library(data.table)

output <- args[1]
gen <- args[2]
phenos <- sub("_.*", "", basename(args[grep("mlma", args)]))

fgwa <- list()
files <- args[grep("mlma", args)]
save <- tryCatch(fread(files[1]), error = function(e) return(NULL))
save <- save[,-c("p")]

for (i in seq_along(files) ) {
    file <- files[i]
    dt <- tryCatch(fread(file, select = c("SNP","b","se")), error = function(e) return(NULL))

    if (!is.null(dt)) {
        dt[, t := b / se]
        fgwa[[i]] <- dt[,.(SNP, t)]
    }
}

snps <- fgwa[[1]]$SNP
tmat <- do.call(cbind, lapply(fgwa, function(x) x[match(snps, x$SNP), t]))
rownames(tmat) <- snps
invV <- solve(cor(tmat, use = "pairwise.complete.obs"))

chisq_vals <- rowSums((tmat %*% invV) * tmat) # get only diagonals
pvals <- pchisq(chisq_vals, df = ncol(tmat), lower.tail = FALSE)
if (length(pvals) != nrow(save)) warning("Num of SNPs do not match!")

metagwas <- cbind(save, p = pvals)
write.table(metagwas, output, row.names=FALSE, col.names=TRUE, quote=FALSE, sep='\t')

