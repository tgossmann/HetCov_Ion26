#!/bin/bash
# 12_tables_and_figs.sh — after Step 8 (summary): result tables (Step 9) and all revised figures (10, 10b)
# Run from /work/msahjava/hetcov_revision after: conda activate /work/msahjava/hetcov_revision/env
set -e
cd /work/msahjava/hetcov_revision
d=run/summary
echo "== Step 9b/9c: tables"
Rscript -e '
suppressMessages({library(dplyr); library(tidyr)})
d <- "run/summary"; o <- file.path(d, "tables"); dir.create(o, showWarnings = FALSE)
f <- c(SFS="sfs_tests.csv", Theta="theta_tests.csv", FST="fst_tests.csv", PCA="pca_tests.csv", Admixture="admix_tests.csv")
x <- bind_rows(lapply(names(f), function(a) {
  t <- read.csv(file.path(d, f[[a]]), stringsAsFactors = FALSE)
  t$set <- if ("comparison" %in% names(t)) t$comparison else if ("spec" %in% names(t)) t$spec else ""
  t$analysis <- a; t }))
x <- x %>% filter(!is.na(median)) %>%
  select(analysis, set, metric, panel, exp_id, cov_label, n_rep, median, lo95, hi95,
         ref_value, pct_change, ref_outside_interval, p_vs_ref_BH, p_KW_panel_BH, p_vs_previous_level_BH)
write.csv(x, file.path(d, "all_results.csv"), row.names = FALSE)
design <- read.delim("pipeline/design.tsv", stringsAsFactors = FALSE)[, c("exp_id", "panel", "cov_label")]
for (a in unique(x$analysis)) {
  s <- x[x$analysis == a, ]
  write.csv(s, file.path(o, paste0(a, "_summary.csv")), row.names = FALSE)
  w <- s %>% select(set, panel, exp_id, cov_label, metric, median) %>% pivot_wider(names_from = metric, values_from = median)
  write.csv(w, file.path(o, paste0(a, "_summary_wide.csv")), row.names = FALSE)
}
rf <- c(SFS = "sfs_replicates.csv", Theta = "theta_chr_replicates.csv", FST = "fst_replicates.csv",
        PCA = "pca_replicates.csv", Admixture = "admix_replicates.csv")
for (a in names(rf)) {
  r <- merge(design, read.csv(file.path(d, rf[[a]]), stringsAsFactors = FALSE), by = "exp_id")
  write.csv(r, file.path(o, paste0(a, "_replicates.csv")), row.names = FALSE)
}
cat("rows in all_results.csv:", nrow(x), "\n")'
echo "== replicates per new level"
for e in Int_5.5x Int_3.3x Comb_11x; do
  printf "%-10s %s replicates\n" $e $(awk -F, -v e="\"$e\"" '$1==e' $d/theta_chr_replicates.csv | wc -l)
done
echo "== figures"
# each script may sit in pipeline/ or in the main folder
R() { local f=$1; shift; [ -f pipeline/$f ] && f=pipeline/$f; [ -f $f ] || { echo "missing $f"; return 0; }; echo "-- $f"; Rscript $f "$@"; }
R 04_plot_paper.R        $d/tables pipeline/design.tsv
R 07_plot_same_pipeline.R $d/tables pipeline/design.tsv 3
R 08_fig_heterogeneous.R $d/tables
R 09_fig_admixture.R     $d/tables
R 10_fig_theta.R          $d/tables pipeline/design.tsv
R 11_fig_fst_profile.R    run/results pipeline/design.tsv
echo "== new singleton rows (intermedius)"
grep -E "Int_" $d/paper_figs_same_pipeline/tableS_sfs_singletons.csv | head -20
echo "ALL DONE"
