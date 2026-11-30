#!/usr/bin/env Rscript
# 07_plot_same_pipeline.R [TABLE_DIR] [DESIGN] [K_SD]
#   K_SD: SFS error bars = mean ± K_SD × SD of the replicates (default 3; 2 ≈ 95%, 3 ≈ 99.7% of replicates)
#   tableS_sfs_sd.csv: mean, SD and K_SD × SD as % of the mean, per experiment and allele class
# Only the results whose ANGSD commands are identical to Adina's (no open question for Toni):
#   SFS (realSFS -fold 1) and global F_ST (2D-SFS over chr1, realSFS fst index/stats).
#   figS_sfs_{counts,proportion}_<panel>  folded SFS per group, full coverage first and darkest
#        panels: EurHigh, EurLow, Intermedius (Fig. 3), Combined, Balanced, WithinMix (R2 Q1b)
#   figS_sfs_combined_vs_alone            intermedius alone vs combined with Europe high (R1, line 207)
#   tableS_sfs_singletons.csv             singletons and doubletons, mean of replicates, % vs reference
#   figS_fst_global                       global weighted F_ST, 100 replicates vs full coverage
# SFS input: run/summary/sfs_replicates.csv (written by 03_summarise.R; has count and prop)
# Output: TABLE_DIR/../paper_figs_same_pipeline/
suppressMessages({ library(ggplot2); library(dplyr); library(tidyr) })
args <- commandArgs(trailingOnly = TRUE)
TAB    <- if (length(args) >= 1) args[1] else "run/summary/tables"
DESIGN <- if (length(args) >= 2) args[2] else "pipeline/design.tsv"
K_SD   <- if (length(args) >= 3) as.numeric(args[3]) else 3
OUT <- file.path(dirname(TAB), "paper_figs_same_pipeline"); dir.create(OUT, showWarnings = FALSE)
design <- read.delim(DESIGN, stringsAsFactors = FALSE)
design$is_ref <- design$ref_exp == "-"
th <- theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11), strip.background = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0),
        legend.position = "right", panel.grid.major.y = element_line(colour = "grey92"))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("wrote", file.path(OUT, name), "(.pdf, .png)\n")
}

# ---- SFS ---------------------------------------------------------------------------------
PANELS <- c(EurHigh = "Europe, high coverage (10 birds)", EurLow = "Europe, low coverage (10 birds)",
            Intermedius = "P. m. intermedius (10 birds)",
            Combined = "Combined: intermedius + Europe high (20 birds)",
            Balanced = "Balanced: Europe high + intermedius (20 birds)",
            WithinMix = "Within population: intermedius, 5 birds at 22x + 5 downsampled")
# legend label of each experiment; references marked "(full)"
LAB <- c(EurHigh_ref = "55x (full)", EurLow_ref = "7x (full)", Int_ref = "22x (full)",
         Comb_ref = "Int 22x + Eur 55x (full)", Comb_11x = "Int 11x + Eur 55x", Comb_2.2x = "Int 2.2x + Eur 55x", Comb_0.22x = "Int 0.22x + Eur 55x",
         BalRef = "Eur 55x + Int 22x (full)", Bal_5x = "Eur 5.5x + Int 4.4x", Bal_0.5x = "Eur 0.55x + Int 0.44x",
         Mix_2.2x = "5 at 22x + 5 at 2.2x", Mix_0.22x = "5 at 22x + 5 at 0.22x")
lab_of <- function(e) ifelse(e %in% names(LAB), LAB[e], design$cov_label[match(e, design$exp_id)])
# experiments shown per panel: its own + their references (WithinMix gets Int_ref), references first
panel_exps <- function(pn) {
  own <- design$exp_id[design$panel == pn]
  refs <- setdiff(unique(design$ref_exp[design$panel == pn]), "-")
  ex <- unique(c(own, refs))
  ex[order(!ex %in% design$exp_id[design$is_ref], match(ex, design$exp_id))]
}
sfs <- read.csv(file.path(dirname(TAB), "sfs_replicates.csv"), stringsAsFactors = FALSE)
sfs_mean <- sfs %>% group_by(exp_id, bin) %>%
  summarise(sd_count = sd(count), sd_prop = sd(prop), count = mean(count), prop = mean(prop),
            n_rep = n(), .groups = "drop") %>%
  mutate(lo_count = pmax(count - K_SD * sd_count, 0), hi_count = count + K_SD * sd_count,
         lo_prop = pmax(prop - K_SD * sd_prop, 0), hi_prop = prop + K_SD * sd_prop)
EB_CAP <- paste0("Bars: mean of 100 replicates; error bars: mean ± ", K_SD, " SD of the replicates; full coverage: one run")
# how large are the error bars? K_SD x SD as % of the mean, per experiment and class
sd_tab <- sfs_mean %>% filter(n_rep > 1) %>%
  transmute(exp_id, bin, n_rep, mean_count = round(count, 1), sd_count = round(sd_count, 1),
            mean_prop = signif(prop, 5), sd_prop = signif(sd_prop, 3),
            k_sd = K_SD, k_sd_pct_of_mean = round(100 * K_SD * sd_count / count, 3))
write.csv(sd_tab, file.path(OUT, "tableS_sfs_sd.csv"), row.names = FALSE)
big <- sd_tab %>% filter(bin <= 2) %>% arrange(desc(k_sd_pct_of_mean))
cat(sprintf("SFS error bars: mean ± %g SD. Singletons/doubletons: %g × SD is at most %.2f%% of the mean (%s, class %d); median %.2f%%\n",
            K_SD, K_SD, big$k_sd_pct_of_mean[1], big$exp_id[1], big$bin[1], median(big$k_sd_pct_of_mean)))
sfs_plot <- function(ex, var, ylab, title) {
  s <- sfs_mean %>% filter(exp_id %in% ex) %>%
    mutate(y = .data[[var]], lo = .data[[paste0("lo_", var)]], hi = .data[[paste0("hi_", var)]],
           lo = ifelse(n_rep > 1, lo, NA), hi = ifelse(n_rep > 1, hi, NA),
           lab = factor(lab_of(exp_id), levels = lab_of(ex)))
  ggplot(s, aes(factor(bin), y, fill = lab)) +
    geom_col(position = position_dodge(0.85), width = 0.8) +
    geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.85), width = 0.3, linewidth = 0.4,
                  colour = "grey20", na.rm = TRUE) +
    scale_fill_viridis_d(option = "D", direction = 1, end = 0.92, name = "Coverage") +   # full coverage darkest
    scale_y_continuous(labels = if (var == "count") scales::comma else waiver(), expand = expansion(mult = c(0, 0.05))) +
    labs(title = title, x = "Minor allele count (folded SFS, chr1)", y = ylab,
         caption = EB_CAP) + th
}
for (pn in names(PANELS)) {
  ex <- panel_exps(pn); w <- if (max(sfs_mean$bin[sfs_mean$exp_id %in% ex]) > 10) 11 else 8.5
  save_fig(sfs_plot(ex, "count", "Expected number of sites", PANELS[[pn]]), paste0("figS_sfs_counts_", pn), w, 4.2)
  save_fig(sfs_plot(ex, "prop", "Proportion of SNPs", PANELS[[pn]]), paste0("figS_sfs_proportion_", pn), w, 4.2)
}

# R1, line 207: intermedius alone vs combined with Europe high, same intermedius coverage, as counts
cmp <- bind_rows(
  sfs_mean %>% filter(exp_id %in% c("Int_ref", "Int_2.2x", "Int_0.22x")) %>% mutate(set = "P. m. intermedius alone (10 individuals)"),
  sfs_mean %>% filter(exp_id %in% c("Comb_ref", "Comb_2.2x", "Comb_0.22x")) %>% mutate(set = "P. m. intermedius + European high coverage at 55x, combined (20 individuals)")) %>%
  mutate(int_cov = factor(sub("^.*_", "", sub("_ref$", "_22x", exp_id)), levels = c("22x", "2.2x", "0.22x")),
         int_cov = factor(paste0("", int_cov), levels = paste0("", c("22x", "2.2x", "0.22x"))),
         set = factor(set, levels = c("P. m. intermedius alone (10 individuals)", "P. m. intermedius + European high coverage at 55x, combined (20 individuals)")),
         lo_count = ifelse(n_rep > 1, lo_count, NA), hi_count = ifelse(n_rep > 1, hi_count, NA))
pc <- ggplot(cmp, aes(factor(bin), count, fill = int_cov)) +
  geom_col(position = position_dodge(0.85), width = 0.8) +
  geom_errorbar(aes(ymin = lo_count, ymax = hi_count), position = position_dodge(0.85), width = 0.3, linewidth = 0.4,
                colour = "grey20", na.rm = TRUE) +
  facet_wrap(~set, ncol = 1, scales = "free") +
  scale_fill_manual(values = c("#00441B", "#41AB5D", "#C7E9C0"), name = "Coverage of P. m. intermedius:") +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Minor allele count (folded SFS, chr1)", y = "Expected number of sites",
       caption = NULL) +
  th + theme(legend.position = "top")
save_fig(pc, "figS_sfs_combined_vs_alone", 11, 7)

# singletons and doubletons vs the reference (for the text and the response letter)
ref_of <- function(e) ifelse(design$is_ref[match(e, design$exp_id)], e, design$ref_exp[match(e, design$exp_id)])
sing <- sfs_mean %>% filter(bin %in% 1:2) %>% select(exp_id, bin, count) %>%
  pivot_wider(names_from = bin, values_from = count, names_prefix = "bin") %>%
  rename(singletons = bin1, doubletons = bin2) %>% mutate(ref = ref_of(exp_id))
sing <- sing %>% left_join(sing %>% select(ref = exp_id, ref_singletons = singletons, ref_doubletons = doubletons), by = "ref") %>%
  mutate(pct_singletons = round(100 * (singletons - ref_singletons) / ref_singletons, 1),
         pct_doubletons = round(100 * (doubletons - ref_doubletons) / ref_doubletons, 1),
         panel = design$panel[match(exp_id, design$exp_id)], label = lab_of(exp_id),
         order = match(exp_id, design$exp_id), first = exp_id != ref) %>%
  arrange(match(panel, unique(design$panel)), first, order) %>% select(panel, exp_id, label, ref, singletons, pct_singletons, doubletons, pct_doubletons) %>%
  mutate(across(c(singletons, doubletons), round))
write.csv(sing, file.path(OUT, "tableS_sfs_singletons.csv"), row.names = FALSE)
cat("wrote", file.path(OUT, "tableS_sfs_singletons.csv"), "\n")

# ---- global F_ST -----------------------------------------------------------------------
fst <- read.csv(file.path(TAB, "FST_summary.csv"), stringsAsFactors = FALSE) %>%
  filter(metric == "global_weighted") %>%
  mutate(contrast = case_when(set == "fst_vs_EurHigh_ref" ~ "Intermedius vs Europe high",
                              set == "fst_vs_EurLow_ref" & panel == "Intermedius" ~ "Intermedius vs Europe low",
                              set == "fst_vs_EurLow_ref" & panel == "EurHigh" ~ "Europe high vs Europe low",
                              set == "fst_split_dargaz_ortokand" ~ "Dargaz vs Ortokand (within Iran)",
                              TRUE ~ set),
         cov = as.numeric(sub("x.*$", "", cov_label)))
ref <- fst %>% distinct(contrast, panel, ref_value) %>%
  left_join(design %>% filter(is_ref, panel %in% c("EurHigh", "EurLow", "Intermedius")) %>% transmute(panel, cov = as.numeric(sub("x.*$", "", cov_label))), by = "panel")
pf <- ggplot(fst, aes(cov, median)) +
  geom_hline(data = ref, aes(yintercept = ref_value), linetype = "dashed", colour = "grey50") +
  geom_line(colour = "#0072B2") +
  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0, colour = "#0072B2", linewidth = 0.6) +
  geom_point(colour = "#0072B2", size = 2) +
  geom_point(data = ref, aes(cov, ref_value), shape = 18, size = 3.5) +
  facet_wrap(~contrast, scales = "free_y", ncol = 2) +
  scale_x_continuous(trans = c("log10", "reverse"), breaks = c(55, 22, 11, 7, 4.4, 2.2, 1.1, 0.55, 0.22),
                     labels = function(b) paste0(b, "x")) +
  labs(x = "Mean coverage of the downsampled group", y = expression("Global weighted " * F[ST] * " (chr1)"),
       caption = "Blue: median of 100 replicates with 2.5-97.5% interval; diamond and dashed line: full coverage") +
  th + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(pf, "figS_fst_global", 9, 6)

# table for the text
write.csv(fst %>% arrange(contrast, desc(cov)) %>%
            select(contrast, cov_label, any_of(c("n_rep")), median, lo95, hi95, ref_value, any_of(c("pct_change", "p_vs_ref_BH"))),
          file.path(OUT, "tableS_fst_global.csv"), row.names = FALSE)
cat("all in", OUT, "\n")
