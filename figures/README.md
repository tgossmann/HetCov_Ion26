# Figures and tables of the revised manuscript

Run from the project directory after the pipeline (see `../pipeline/README.md`).
`12_tables_and_figs.sh` builds the summary tables and runs the pipeline plotting scripts.

| Figure / table | Script |
|---|---|
| Fig. 2, Fig. S1 (genome-wide coverage) | `../scripts/make_coverage_tables.sh` (data in `../data/coverage/`) |
| Fig. 3a-c, Fig. S2b, Fig. S3, Table S1 (SFS) | `../pipeline/07_plot_same_pipeline.R` |
| Fig. S2a | `15_fig_s2a.R` |
| Fig. 4 (PCA) | `21_fig4_adina_style.R` (a, c), `22_fig4b_levels.R` (b), `25_fig4_assemble.R` |
| Fig. 5 (admixture) | `26_fig5_admixture.R` (`Fig5a_admixture_replicates`) |
| Fig. 6 (F_ST) | `28_fig6_fst.R` |
| Fig. 7 (theta, Tajima's D) | `30_fig7_boxplots.R` |
| Tables S2-S4 (tests for theta and Tajima's D) | `31_tableS_theta_tests.R` (input from `../pipeline/03_summarise.R`) |
| Fig. S9 (balanced PCA) | `27_figS_pca_balanced.R` |
| Fig. S10 (replicate agreement, Procrustes) | `23_fig4d_similarity.R` |
| Procrustes correlations reported in the text | `20_fig_pca_similarity.R` |
| Table 5 / heterogeneous designs (values in text) | `../pipeline/03_summarise.R` |
| Figs. S4-S8, S11, S12 (single runs on chromosome 1: higher PCs, PCmaps, pairwise and asymmetric PCA, Evanno) | `32_supp_chr1.sh` (ANGSD, PCAngsd, NGSadmix; SLURM job) then `33_supp_chr1_plots.R` |

`10_fig_theta.R` and `11_fig_fst_profile.R` produce earlier versions of the theta and
F_ST figures and are kept because `12_tables_and_figs.sh` calls them.
