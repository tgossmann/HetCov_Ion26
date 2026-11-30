#!/usr/bin/env Rscript
# =====================================================================
# 04_plot_paper.R [TABLE_DIR] [DESIGN]
#   Paper figures from the per-analysis tables written to
#   run/summary/tables/ (SFS, Theta, FST, PCA, Admixture: *_summary.csv
#   and *_replicates.csv). Output: TABLE_DIR/../paper_figs/*.pdf + *.png
#
#   Fig 1  SFS with 95% replicate intervals              (replaces Fig. 3)
#   Fig 2  thetaW, thetaPi per site, Tajima's D          (replaces Fig. 6)
#   Fig 3  F_ST: global, peak, window rho, top 1% recall (replaces Fig. 5b-c)
#   Fig 4  PCA agreement with the full-coverage PCA      (R2 Q4, Q6)
#   Fig 5  Admixture split index, every replicate        (Fig. 5a / S9)
#   Fig 6  Heterogeneous coverage: Combined, Balanced, WithinMix (R1, R2 Q1b)
# =====================================================================
suppressMessages({ library(ggplot2); library(dplyr); library(tidyr) })
args <- commandArgs(trailingOnly = TRUE)
TAB    <- if (length(args) >= 1) args[1] else "run/summary/tables"
DESIGN <- if (length(args) >= 2) args[2] else "pipeline/design.tsv"
OUT <- file.path(dirname(TAB), "paper_figs"); dir.create(OUT, showWarnings = FALSE)

rd <- function(f) read.csv(file.path(TAB, f), stringsAsFactors = FALSE)
design <- read.delim(DESIGN, stringsAsFactors = FALSE)
cov_num <- function(x) as.numeric(sub("^([0-9.]+)x.*$", "\\1", x))   # "2.2x" -> 2.2
PANEL_LAB <- c(EurHigh = "Europe, high coverage", EurLow = "Europe, low coverage",
               Intermedius = "P. m. intermedius")
refs <- design %>% filter(ref_exp == "-", panel %in% names(PANEL_LAB)) %>%
  transmute(panel, ref_cov = cov_num(cov_label))
OKABE <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00")
theme_paper <- theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
        legend.position = "bottom", panel.grid.major.y = element_line(colour = "grey92"))
xcov <- scale_x_continuous(trans = c("log10", "reverse"), breaks = c(55, 22, 11, 5.5, 2.2, 1.1, 0.55, 0.22, 0.07),
                           labels = function(b) paste0(b, "x"))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("wrote", file.path(OUT, name), "(.pdf, .png)\n")
}

# ---- Fig 1: SFS --------------------------------------------------------------
sfs <- rd("SFS_replicates.csv") %>% filter(panel %in% names(PANEL_LAB))
s1 <-sfs %>% group_by(panel, exp_id, cov_label, bin) %>%
  summarise(lo = quantile(prop, 0.025), hi = quantile(prop, 0.975), prop = mean(prop), .groups = "drop") %>%
  mutate(cov = cov_num(cov_label), is_ref = exp_id %in% design$exp_id[design$ref_exp == "-"])
s1$cov_f <- factor(paste0(s1$cov, "x"), levels = paste0(sort(unique(s1$cov), decreasing = TRUE), "x"))
s1$panel <- factor(PANEL_LAB[s1$panel], levels = PANEL_LAB)
p1 <- ggplot(s1, aes(factor(bin), prop, fill = cov_f)) +
  geom_col(position = position_dodge(0.85), width = 0.8) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.85), width = 0, linewidth = 0.4, colour = "grey20") +
  scale_fill_viridis_d(option = "D", end = 0.92, direction = 1, name = "Coverage") +
  facet_wrap(~panel, ncol = 1, scales = "free_y") +
  labs(x = "Minor allele count (folded SFS)", y = "Proportion of SNPs",
       caption = "Bars: mean of 100 replicates; error bars: 2.5-97.5% of replicates; darkest bar per panel: full-coverage data") +
  theme_paper + guides(fill = guide_legend(nrow = 2))
save_fig(p1, "fig1_sfs", 8, 9)

# ---- Fig 2: theta and Tajima's D --------------------------------------------
th <- rd("Theta_summary.csv") %>%
  filter(panel %in% names(PANEL_LAB), metric %in% c("thetaW_per_site", "thetaPi_per_site", "TajimaD")) %>%
  mutate(cov = cov_num(cov_label)) %>% left_join(refs, by = "panel")
MET_LAB <- c(thetaW_per_site = "theta[W]~per~site", thetaPi_per_site = "theta[pi]~per~site", TajimaD = "Tajima*\"'s D\"")
th_ref <- th %>% distinct(panel, metric, ref_value, ref_cov)
lab2 <- function(d) d %>% mutate(metric = factor(MET_LAB[metric], levels = MET_LAB),
                                 panel = factor(PANEL_LAB[panel], levels = PANEL_LAB))
p2 <- ggplot(lab2(th), aes(cov, median)) +
  geom_hline(data = lab2(th_ref), aes(yintercept = ref_value), linetype = "dashed", colour = "grey50") +
  geom_line(colour = OKABE[1]) +
  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0, colour = OKABE[1], linewidth = 0.6) +
  geom_point(colour = OKABE[1], size = 2) +
  geom_point(data = lab2(th_ref), aes(ref_cov, ref_value), shape = 18, size = 3.5, colour = "black") +
  facet_grid(metric ~ panel, scales = "free", switch = "y", labeller = labeller(metric = label_parsed)) + xcov +
  labs(x = "Mean coverage per individual", y = NULL,
       caption = "Blue: median of 100 replicates with 2.5-97.5% interval; black diamond and dashed line: full-coverage value") +
  theme_paper + theme(strip.placement = "outside", axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p2, "fig2_theta_tajima", 10, 8)

# ---- Fig 3: F_ST ----------------------------------------------------------
fst <- rd("FST_summary.csv") %>% filter(metric %in% c("global_weighted", "peak_max", "rho_to_ref", "top_recall")) %>%
  mutate(cov = cov_num(cov_label),
         contrast = case_when(set == "fst_vs_EurHigh_ref" ~ "Intermedius vs Europe high",
                              set == "fst_vs_EurLow_ref" & panel == "Intermedius" ~ "Intermedius vs Europe low",
                              set == "fst_vs_EurLow_ref" & panel == "EurHigh" ~ "Europe high vs Europe low (weak)",
                              set == "fst_split_dargaz_ortokand" ~ "Dargaz vs Ortokand (within Iran)",
                              TRUE ~ set))
# relative change for global and peak; raw value for rho and recall
fst <- fst %>% mutate(
  y = ifelse(metric %in% c("global_weighted", "peak_max"), 100 * (median - ref_value) / ref_value,
             ifelse(metric == "top_recall", 100 * median, median)),
  ylo = ifelse(metric %in% c("global_weighted", "peak_max"), 100 * (lo95 - ref_value) / ref_value,
               ifelse(metric == "top_recall", 100 * lo95, lo95)),
  yhi = ifelse(metric %in% c("global_weighted", "peak_max"), 100 * (hi95 - ref_value) / ref_value,
               ifelse(metric == "top_recall", 100 * hi95, hi95)),
  metric = factor(c(global_weighted = "Global F_ST, % change", peak_max = "Peak height (50-80 Mb), % change",
                    rho_to_ref = "Window F_ST, Spearman rho to reference",
                    top_recall = "Top 1% windows recovered (%)")[metric],
                  levels = c("Global F_ST, % change", "Peak height (50-80 Mb), % change",
                             "Window F_ST, Spearman rho to reference", "Top 1% windows recovered (%)")))
fst_zero <- data.frame(metric = levels(fst$metric)[1:2], y = 0)
p3 <- ggplot(fst, aes(cov, y, colour = contrast)) +
  geom_hline(data = fst_zero, aes(yintercept = y), linetype = "dashed", colour = "grey50") +
  geom_line(position = position_dodge(0.04)) +
  geom_errorbar(aes(ymin = ylo, ymax = yhi), width = 0, position = position_dodge(0.04)) +
  geom_point(size = 1.8, position = position_dodge(0.04)) +
  facet_wrap(~metric, scales = "free_y", ncol = 2) + xcov +
  scale_colour_manual(values = OKABE, name = NULL) +
  labs(x = "Mean coverage of the downsampled group", y = NULL,
       caption = "Median of 100 replicates with 2.5-97.5% interval; 50-kb non-overlapping windows") +
  theme_paper + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + guides(colour = guide_legend(nrow = 2))
save_fig(p3, "fig3_fst", 10, 7.5)

# ---- Fig 4: PCA ----------------------------------------------------------
pca <- rd("PCA_summary.csv") %>% filter(panel == "Intermedius", metric %in% c("procrustes_r_to_ref", "rel_dispersion_downsampled")) %>%
  mutate(cov = cov_num(cov_label),
         set = c(pca_eurhigh_eurlow = "Intermedius with 20 European birds (strong structure)",
                 pca_self = "Intermedius alone (weak structure)")[set],
         metric = factor(c(procrustes_r_to_ref = "Agreement with full-coverage PCA (Procrustes r)",
                           rel_dispersion_downsampled = "Spread of downsampled birds (relative)")[metric],
                         levels = c("Agreement with full-coverage PCA (Procrustes r)", "Spread of downsampled birds (relative)")))
pca_ref <- pca %>% filter(!is.na(ref_value)) %>% distinct(set, metric, ref_value)
p4 <- ggplot(pca, aes(cov, median, colour = set)) +
  geom_hline(data = pca_ref, aes(yintercept = ref_value, colour = set), linetype = "dashed") +
  geom_line() + geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0) + geom_point(size = 2) +
  facet_wrap(~metric, scales = "free_y", ncol = 2) + xcov +
  scale_colour_manual(values = OKABE[c(1, 2)], name = NULL) +
  labs(x = "Mean coverage of P. m. intermedius", y = NULL,
       caption = "Median of 100 replicates with 2.5-97.5% interval; dashed: full-coverage value") +
  theme_paper + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + guides(colour = guide_legend(nrow = 2))
save_fig(p4, "fig4_pca", 10, 4.8)

# ---- Fig 5: admixture, every replicate --------------------------------------
adm <- rd("Admixture_replicates.csv") %>% filter(panel == "Intermedius", spec == "pca_eurhigh_eurlow") %>%
  mutate(cov = cov_num(cov_label))
adm$cov_f <- factor(paste0(adm$cov, "x"), levels = paste0(sort(unique(adm$cov), decreasing = TRUE), "x"))
p5 <- ggplot(adm %>% filter(rep > 0), aes(cov_f, admix_split_index)) +
  geom_boxplot(outlier.shape = NA, fill = "grey92", width = 0.6) +
  geom_jitter(width = 0.18, height = 0, size = 0.9, alpha = 0.6, colour = OKABE[1]) +
  geom_point(data = adm %>% filter(rep == 0), shape = 18, size = 4, colour = "black") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Mean coverage of P. m. intermedius", y = "Europe-Iran split in NGSadmix K = 2\n(1 = complete separation)",
       caption = "Dots: each of 100 replicates; black diamond: full coverage (22x)") +
  theme_paper
save_fig(p5, "fig5_admixture", 7, 4.5)

# ---- Fig 6: heterogeneous coverage ---------------------------------------
EXP_LAB <- c(Int_2.2x = "Intermedius alone, 2.2x", Comb_2.2x = "Combined: Int 2.2x + Europe 55x",
             Mix_2.2x = "Within: 5 at 2.2x + 5 at 22x",
             Int_0.22x = "Intermedius alone, 0.22x", Comb_0.22x = "Combined: Int 0.22x + Europe 55x",
             Mix_0.22x = "Within: 5 at 0.22x + 5 at 22x",
             Bal_5x = "Balanced, ~5x", Bal_0.5x = "Balanced, ~0.5x")
het <- bind_rows(
  rd("SFS_summary.csv") %>% filter(metric == "TVD_to_ref") %>% mutate(m = "SFS distance to reference (TVD)", v = median, lo = lo95, hi = hi95),
  rd("Theta_summary.csv") %>% filter(metric == "TajimaD") %>% mutate(m = "Shift in Tajima's D", v = median - ref_value, lo = lo95 - ref_value, hi = hi95 - ref_value),
  rd("PCA_summary.csv") %>% filter(metric == "procrustes_r_to_ref", set == "pca_self") %>% mutate(m = "PCA agreement (Procrustes r)", v = median, lo = lo95, hi = hi95)
) %>% filter(exp_id %in% names(EXP_LAB)) %>%
  mutate(exp = factor(EXP_LAB[exp_id], levels = rev(EXP_LAB)),
         kind = ifelse(grepl("^Int_", exp_id), "uniform", "mixed or balanced"),
         m = factor(m, levels = c("SFS distance to reference (TVD)", "Shift in Tajima's D", "PCA agreement (Procrustes r)")))
p6 <- ggplot(het, aes(v, exp, colour = kind)) +
  geom_vline(data = data.frame(m = factor(levels(het$m)[2], levels = levels(het$m)), x = 0), aes(xintercept = x), linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0) + geom_point(size = 2.2) +
  facet_wrap(~m, scales = "free_x", nrow = 1) +
  scale_colour_manual(values = c(uniform = "grey45", `mixed or balanced` = OKABE[2]), name = NULL) +
  labs(x = NULL, y = NULL, caption = "Median of 100 replicates with 2.5-97.5% interval; grey: intermedius alone at the same coverage, for comparison") +
  theme_paper
save_fig(p6, "fig6_heterogeneous", 12, 4.8)
cat("all figures in", OUT, "\n")
