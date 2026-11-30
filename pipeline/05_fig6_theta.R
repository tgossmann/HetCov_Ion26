#!/usr/bin/env Rscript
# 05_fig6_theta.R [TABLE_DIR]
# Fig. 6 of the manuscript, redrawn with the 100 replicates (Reviewer 1; Reviewer 2 Q3).
# Same layout and colours as the submitted figure; each point = median of 100 replicates
# (one chromosome-wide per-site value each, with 95% interval) instead of 50-kb windows of one run.
#   fig6a_theta_europe   thetaPi and thetaW per site, Europe high and low
#   fig6b_theta_intermedius   thetaPi and thetaW per site, P. m. intermedius
#   fig6c_tajima_intermedius  Tajima's D, P. m. intermedius
#   tableS_theta_tests.csv    median, 95% interval, % change, adjusted p-values
suppressMessages({ library(ggplot2); library(dplyr); library(tidyr) })
args <- commandArgs(trailingOnly = TRUE)
TAB <- if (length(args) >= 1) args[1] else "run/summary/tables"
OUT <- file.path(dirname(TAB), "paper_figs"); dir.create(OUT, showWarnings = FALSE)
rep_t <- read.csv(file.path(TAB, "Theta_replicates.csv"), stringsAsFactors = FALSE)
sum_t <- read.csv(file.path(TAB, "Theta_summary.csv"), stringsAsFactors = FALSE)

cov_num <- function(x) as.numeric(sub("^([0-9.]+)x.*$", "\\1", x))
lev <- function(x) paste0(x, "x")
# Adina's colours: Europe high light/dark green, Europe low light/dark yellow, intermedius as Europe high
COL <- c("Europe high: theta_pi" = "#C2EB66", "Europe high: theta_W" = "#5F7D2C",
         "Europe low: theta_pi" = "#F3DE8A", "Europe low: theta_W" = "#D69E1E",
         "Intermedius: theta_pi" = "#C2EB66", "Intermedius: theta_W" = "#5F7D2C")
LAB <- list("Europe high: theta_pi" = expression("Europe high coverage (" * theta[pi] * ")"),
            "Europe high: theta_W"  = expression("Europe high coverage (" * theta[W] * ")"),
            "Europe low: theta_pi"  = expression("Europe low coverage (" * theta[pi] * ")"),
            "Europe low: theta_W"   = expression("Europe low coverage (" * theta[W] * ")"),
            "Intermedius: theta_pi" = expression(theta[pi]), "Intermedius: theta_W" = expression(theta[W]))
theme_fig <- theme_classic(base_size = 12) + theme(legend.position = "right", legend.title = element_blank())

long <- rep_t %>% filter(panel %in% c("EurHigh", "EurLow", "Intermedius")) %>%
  transmute(panel, exp_id, cov = cov_num(cov_label), rep,
            theta_pi = 1000 * thetaPi_per_site, theta_W = 1000 * thetaW_per_site, TajimaD) %>%
  mutate(group = c(EurHigh = "Europe high", EurLow = "Europe low", Intermedius = "Intermedius")[panel])

# Each level: median of the 100 replicates with its 2.5-97.5% interval (often smaller than the symbol);
# full-coverage reference as a diamond. Boxes would collapse to lines because replicates vary so little.
summ <- function(d, vars) d %>% filter(rep > 0) %>% group_by(across(all_of(vars))) %>%
  summarise(med = median(value), lo = quantile(value, 0.025), hi = quantile(value, 0.975), .groups = "drop")
theta_plot <- function(d, levels_order, xlab) {
  d <- d %>% pivot_longer(c(theta_pi, theta_W), names_to = "stat", values_to = "value") %>%
    mutate(key = paste0(group, ": ", stat), cov_f = factor(lev(cov), levels = lev(levels_order)))
  s <- summ(d, c("key", "group", "cov_f"))
  r <- d %>% filter(rep == 0)
  pd <- position_dodge(0.5)
  ggplot(s, aes(cov_f, med, fill = key, group = key)) +
    geom_line(data = bind_rows(s, r %>% transmute(key, group, cov_f, med = value)),
              aes(colour = key), position = pd, linewidth = 0.5, show.legend = FALSE) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, position = pd) +
    geom_point(shape = 21, size = 3.2, position = pd) +
    geom_point(data = r, aes(cov_f, value, fill = key, group = key), shape = 23, size = 3.8, position = pd) +
    scale_fill_manual(values = COL, labels = LAB) + scale_colour_manual(values = COL) +
    scale_x_discrete(limits = lev(levels_order)) +
    labs(x = xlab, y = expression(theta ~ "per site" ~ (x10^{-3})),
         caption = "Circles: median of 100 replicates with 2.5-97.5% interval; diamonds: full coverage") + theme_fig
}

# (a) Europe: high then low, each from full coverage downwards
eh <- sort(unique(long$cov[long$group == "Europe high"]), decreasing = TRUE)
el <- sort(unique(long$cov[long$group == "Europe low"]), decreasing = TRUE)
pa <- theta_plot(long %>% filter(group %in% c("Europe high", "Europe low")), c(eh, el), "Coverage")
ggsave(file.path(OUT, "fig6a_theta_europe.pdf"), pa, width = 9, height = 4.5)
ggsave(file.path(OUT, "fig6a_theta_europe.png"), pa, width = 9, height = 4.5, dpi = 300)

# (b) intermedius
ii <- sort(unique(long$cov[long$group == "Intermedius"]), decreasing = TRUE)
pb <- theta_plot(long %>% filter(group == "Intermedius"), ii, "Coverage")
ggsave(file.path(OUT, "fig6b_theta_intermedius.pdf"), pb, width = 7.5, height = 4.5)
ggsave(file.path(OUT, "fig6b_theta_intermedius.png"), pb, width = 7.5, height = 4.5, dpi = 300)

# (c) Tajima's D, intermedius
dc <- long %>% filter(group == "Intermedius") %>% mutate(cov_f = factor(lev(cov), levels = lev(ii)))
refD <- dc$TajimaD[dc$rep == 0]
sc <- dc %>% filter(rep > 0) %>% group_by(cov_f) %>%
  summarise(med = median(TajimaD), lo = quantile(TajimaD, 0.025), hi = quantile(TajimaD, 0.975), .groups = "drop")
pc <- ggplot(sc, aes(cov_f, med)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "red") +
  geom_hline(yintercept = refD, linetype = "dotted", colour = "grey30") +
  geom_line(data = bind_rows(sc, dc %>% filter(rep == 0) %>% transmute(cov_f, med = TajimaD)),
            aes(group = 1), colour = "#5F7D2C") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2) +
  geom_point(shape = 21, size = 3.4, fill = "#C2EB66") +
  geom_point(data = dc %>% filter(rep == 0), aes(cov_f, TajimaD), shape = 23, size = 4, fill = "#5F7D2C") +
  scale_x_discrete(limits = lev(ii)) +
  labs(x = "Coverage", y = "Tajima's D",
       caption = "Circles: median of 100 replicates with 2.5-97.5% interval\nDiamond and dotted line: full coverage (22x); red: D = 0") + theme_fig
ggsave(file.path(OUT, "fig6c_tajima_intermedius.pdf"), pc, width = 6.5, height = 4.5)
ggsave(file.path(OUT, "fig6c_tajima_intermedius.png"), pc, width = 6.5, height = 4.5, dpi = 300)

# statistics table for the text / supplement (Reviewer 1: tests between categories)
tab <- sum_t %>% filter(panel %in% c("EurHigh", "EurLow", "Intermedius"),
                        metric %in% c("thetaPi_per_site", "thetaW_per_site", "TajimaD")) %>%
  mutate(cov = cov_num(cov_label)) %>% arrange(panel, metric, desc(cov)) %>%
  select(panel, metric, cov_label, n_rep, median, lo95, hi95, ref_value, pct_change, p_vs_ref_BH, p_vs_previous_level_BH)
write.csv(tab, file.path(OUT, "tableS_theta_tests.csv"), row.names = FALSE)
cat("wrote fig6a/b/c (.pdf, .png) and tableS_theta_tests.csv in", OUT, "\n")
