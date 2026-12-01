# snakemake --dag | dot -Tsvg > dag.svg
# snakemake --rulegraph | dot -Tsvg > rulegraph.svg
# snakemake --filegraph | dot -Tsvg > filegraph.svg
# conda environments used by the rules: envs/*.yaml (conda env export --no-builds)

# traits and groups of the GWAS (h2 and rg use all 9 colour traits)
gwas_phenos = ['Lmean','amean','bmean']
gwas_gens = ['all','offspring','FounderBC1','BC1','FounderBC2','BC2','IC','BB','Bw','ww']

include: "Snakefiles/Snakefile_preps"
include: "Snakefiles/Snakefile_GWAS"
include: "Snakefiles/Snakefile_GP"
include: "Snakefiles/Snakefile_FD"
include: "Snakefiles/Snakefile_publish"

phenos = ['Lmean','amean','bmean','L30','a30','b30','Llate','alate','blate']
gen0 = ['all', 'Founder', 'F1', 'FounderBC1','BC1','FounderBC2','BC2','IC','offspring','Araucana','WLfounders']
gens2 = ['all','offspring','FounderBC1','BC1','FounderBC2','BC2','IC','BB','Bw','ww']

wildcard_constraints:
    gen0  = "|".join(gen0)



rule all:
    input:
        # Table 1: descriptive statistics of hen-mean colour; Supplementary Data 3: tests between insertion genotypes
        "RESULTS/publish/pheno_descriptive.txt",
        "RESULTS/supdata/genotype_tests.txt",
        # Supplementary Data 1: colour records per hen and week (exported without animal IDs by Scripts/make_supplementary.R)
        "RESULTS/supdata/SupplementaryData1.txt",

        # Figure 2: PCA, phenotypic and genetic correlations and h2, metaGWAS in all hens, colour by generation and genotype
        "PLOTS/publish/fig2.png",
        # Figure 3: haplotypes and founder content on chr 1, observed and simulated
        "PLOTS/FounderDetect/Haplotypes_chr1_combine.png",

        # Supplementary Figure 1: Manhattan plots of the array and imputed GWAS in all groups
        expand("PLOTS/manplot/combine/arrimp/{pheno}.png", pheno=gwas_phenos),
        # Supplementary Figure 2: metaGWAS within BB, Bw and ww hens
        "PLOTS/publish/sup1.png",
        # Supplementary Figure 4: haplotypes on chr 12
        "PLOTS/FounderDetect/Haplotypes_chr12_combine.png",
        # Supplementary Figure 5: the four significant regions
        "PLOTS/sigregions/regions_zoom.png",
        # Supplementary Figure 6: founder detection on chr 1
        "PLOTS/FounderDetect/sup_founder_content.png",
        # (Supplementary Figure 3, raw colour records over age, is drawn outside the pipeline by Scripts/overview_rawdata.R)

        # Supplementary Data 2: variants passing the thresholds in each GWAS and genomic inflation (table built by
        # Scripts/make_supplementary.R)
        expand("RESULTS/gcta/sigSNP/mlma/{gen}/{pheno}_{gen}.txt", pheno=gwas_phenos, gen=gwas_gens),
        expand("RESULTS/gcta/sigSNP/mlma_impute/{gen}/{pheno}_{gen}.txt", pheno=gwas_phenos, gen=gwas_gens),
        expand("RESULTS/gcta/sigSNP/metaGWAS/Labmean_{gen}.txt", gen=['all','BB','Bw','ww']),
        "RESULTS/gcta/lambdaGC.txt",
        # Supplementary Data 4: h2 and rg with and without the insertion effect
        "RESULTS/supdata/SupplementaryData4.xlsx",
        # Supplementary Data 5 and Table 2: significant regions, allele origin, carrier x ww test at the top variants
        "RESULTS/supdata/SupplementaryData5.xlsx",
        # Supplementary Data 6 and Table 3: colour by generation, Araucana background test
        "RESULTS/supdata/SupplementaryData6.xlsx",
        # Results text: imputation quality in the significant regions
        "RESULTS/sigregions/impqc/dr2_summary.txt",

        # checks not reported in the manuscript (kept in case reviewers ask): carrier x ww test within each generation
        # and with separate effects for BB and Bw hens (in gcta_interaction.txt), dose plots and slopes by generation,
        # robustness checks of the carrier x ww test, first chr 12 test
        "RESULTS/gcta/tests/slope_by_generation.txt",
        "RESULTS/gcta/tests/robust/scale_check.txt",
        "RESULTS/gcta/tests/chr12_interaction.txt",
