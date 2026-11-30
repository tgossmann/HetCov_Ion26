# Replicated downsampling pipeline (revision)

Pipeline used for all replicated analyses in the revised manuscript: each coverage level
is generated 100 times on chromosome 1 (NC_031768.1) with `samtools view -s <seed>.<fraction>`
(seed = replicate number, same fraction for every individual of a group), and every
replicate is analysed with the same downstream steps.

## Software
- samtools (>= 1.10)
- ANGSD 0.941 (commit 6b5d906), incl. realSFS, thetaStat and NGSadmix
- PCAngsd
- R (>= 4.4) with ggplot2 and dplyr

## Configuration
- `config.sh`: paths, region (NC_031768.1), number of replicates (`NREP=100`), threads,
  SNP p-value (1e-6), theta/F_ST windows (50 kb, 10 kb step). Paths are those of the
  LiDO3 cluster (TU Dortmund) and need to be adapted.
- `design.tsv`: one row per experiment (population, coverage level, fraction of reads,
  reference experiment, F_ST partner, PCA set), including the uniform, combined, balanced
  and within-population designs.
- `bamlists/`: BAM file lists per group.

## Order of steps
1. `fetch_bams.sh` – copy chromosome 1 of the full-coverage BAMs and the reference
   (GCF_001522545.3) to the cluster (set host and port of the source machine first).
2. `00_prepare.sh` – prepare reference files and full-coverage (reference) experiments.
3. `02_run_all.sh` (local) or `submit_lido.sh` with `runjob.sh` / `runjob_multi.sh` (SLURM) –
   runs `01_run_replicate.sh` for every experiment x replicate: downsampling, ANGSD SAF ->
   folded SFS (realSFS -fold 1), theta and Tajima's D (saf2theta -fold 1, thetaStat,
   50 kb windows, 10 kb steps), Beagle genotype likelihoods -> PCAngsd and NGSadmix,
   2D-SFS -> F_ST against the full-coverage partner population.
4. `fst_ref_eur.sh` – full-coverage F_ST reference between European high-coverage
   P. major and P. m. intermedius.
5. `03_summarise.R` – summary metrics and statistical tests (one-sample Wilcoxon vs. full
   coverage, Kruskal-Wallis across levels, paired Wilcoxon vs. previous level,
   Benjamini-Hochberg), SFS total variation distance, Procrustes correlation, depth-PC2
   correlation.
6. `07_plot_same_pipeline.R` and the scripts in `../figures/` – figures and tables.

`04_plot_paper.R`, `05_fig6_theta.R`, `08_fig_heterogeneous.R` and `09_fig_admixture.R`
produce summary tables and earlier figure versions; they are called by
`../figures/12_tables_and_figs.sh`.
