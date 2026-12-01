# {input.meta} {output.out} {wildcards.gen0}
args <- commandArgs(TRUE)
args

library(data.table)
meta <- fread(args[1])
outp <- args[2]
grp <- args[3]

table(meta$Generation)
meta <- meta[in_array == TRUE]

gtypes <- c("BB", "Bw", "ww")

if (grp == "all") {
    tem = meta$Patient_ID
} else if (grp == "offspring") {
    tem = meta[Generation %in% c("F1", "BC1", "BC2", "IC"), Patient_ID]
} else if (grp == "Araucana") {
    tem = meta[Breed == "Araucana", Patient_ID]
} else if (grp == "WLfounders") {
    tem = meta[Generation == "Founder", Patient_ID]
} else if (grp %in% gtypes) {
    tem = meta[EAVHP == grp, Patient_ID]
} else {
    tem = meta[Generation == grp, Patient_ID]
}
write.table(cbind(tem, tem), outp, quote = FALSE, row.names = FALSE, col.names = FALSE, sep="\t")
