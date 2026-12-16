# EggShellColor pipeline

Snakemake pipeline for the analyses of eggshell colour (L\*, a\*, b\*) in the Araucana × White Layer backcross
(IMAGE project): GWAS and metaGWAS, heritability and genetic correlations, significant regions and their
insertion-dependent effects, founder detection and simulation of the backcross, and the Araucana background test.

`rule all` in `Snakefile` lists the files behind every table, figure and supplementary file of the manuscript,
grouped by manuscript item. Checks that are not reported in the manuscript are listed at the end of `rule all`.

## Layout

- `Snakefile`: settings and `rule all`
- `Snakefiles/`: rules, by analysis step
  - `Snakefile_preps`: genotype and phenotype preparation, PCA
  - `Snakefile_GWAS`: GWAS, metaGWAS, significant regions, carrier × non-carrier test, Araucana background test
  - `Snakefile_GP`: GRMs, heritability and genetic correlations
  - `Snakefile_FD`: founder detection (HaploBlocker) and simulation of the backcross (MoBPS)
  - `Snakefile_publish`: figures and tables of the manuscript
- `SCRIPTS/`: R scripts called by the rules; `SCRIPTS/packages/`: Beagle 5.4 (22Jul22.46e)
- `envs/`: conda environments used by the rules (`conda env export --no-builds`)
- `docs/rulegraph.dot`, `docs/rulegraph.pdf`, `docs/rulegraph.png`: rule graph of the pipeline

Data (`DATA/`) and results (`INTERMEDIATE/`, `RESULTS/`, `PLOTS/`) are not part of the repository.

## Software

- `envs/snakemake.yaml`: environment that runs Snakemake (Snakemake 7.32.4)
- `envs/IMAGE_SCM.yaml`: most rules (R, GCTA, PLINK, bcftools)
- `envs/HaploBlocker.yaml`: founder detection and simulation; MoBPS 1.15.29, miraculix 1.6.0.4 and
  RandomFieldsUtils 1.6.0.4 were installed into this environment from their source packages (not included here)

The rules refer to the environments by name (`conda: "IMAGE_SCM"`, `conda: "HaploBlocker"`). To recreate them:

```
conda env create -f envs/IMAGE_SCM.yaml
conda env create -f envs/HaploBlocker.yaml
conda env create -f envs/snakemake.yaml
```

## Running

The pipeline was run on a SLURM cluster with a Snakemake profile named `slurm`:

```
snakemake --profile slurm
snakemake --rulegraph > docs/rulegraph.dot
dot -Tpdf docs/rulegraph.dot > docs/rulegraph.pdf
dot -Tpng docs/rulegraph.dot > docs/rulegraph.png
```

The imputed genotypes come from a separate imputation pipeline; rules `QC_impute` and `bfile_beagle_impute` document
how they were filtered (DR2 >= 0.8) and converted; their input is not part of this repository, so they do not
appear in the rule graph.

## License

The code in this repository is released under the MIT License (see `LICENSE`).
`SCRIPTS/packages/beagle.22Jul22.46e.jar` (Beagle, B. L. Browning) is included unchanged and is distributed
under its own license (GNU General Public License v3).
