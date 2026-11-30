#!/usr/bin/env Rscript
# 08_fig_heterogeneous.R [TABLE_DIR]
# Easier-to-read version of fig6_heterogeneous (Reviewer 2 Q1b):
#   rows grouped by intermedius coverage (2.2x, 0.22x, balanced) with a label per group,
#   each panel says which direction is better and shows the "perfect" value as a dashed line.
# Output: TABLE_DIR/../paper_figs/fig6_heterogeneous_v2.pdf/.png
suppressMessages({ library(ggplot2); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
TAB <- if (length(args) >= 1) args[1] else "run/summary/tables"
OUT <- file.path(dirname(TAB), "paper_figs"); dir.create(OUT, showWarnings = FALSE)
rd <- function(f) read.csv(file.path(TAB, f), stringsAsFactors = FALSE)

ROWS <- data.frame(
  exp_id = c("Int_2.2x", "Comb_2.2x", "Mix_2.2x", "Int_0.22x", "Comb_0.22x", "Mix_0.22x", "Bal_5x", "Bal_0.5x"),
  row    = c("intermedius alone (all 10 birds)", "Combined: + 10 Europe birds at 55x", "Within: 5 at 22x + 5 downsampled",
             "intermedius alone (all 10 birds)", "Combined: + 10 Europe birds at 55x", "Within: 5 at 22x + 5 downsampled",
             "Europe 5.5x + intermedius 4.4x", "Europe 0.55x + intermedius 0.44x"),
  group  = c(rep("intermedius at 2.2x", 3), rep("intermedius at 0.22x", 3), rep("Balanced", 2)),
  kind   = c("intermedius alone (comparison)", "mixed", "mixed", "intermedius alone (comparison)", "mixed", "mixed", "mixed", "mixed"),
  stringsAsFactors = FALSE)
PANELS <- c("SFS distance to full coverage\n(0 = identical; smaller is better)",
            "Shift in Tajima's D\n(0 = no bias; closer to 0 is better)",
            "PCA agreement with full coverage\n(1 = identical; larger is better)")

d <- bind_rows(
  rd("SFS_summary.csv") %>% filter(metric == "TVD_to_ref") %>%
    transmute(exp_id, m = PANELS[1], v = median, lo = lo95, hi = hi95),
  rd("Theta_summary.csv") %>% filter(metric == "TajimaD") %>%
    transmute(exp_id, m = PANELS[2], v = median - ref_value, lo = lo95 - ref_value, hi = hi95 - ref_value),
  rd("PCA_summary.csv") %>% filter(metric == "procrustes_r_to_ref", set == "pca_self") %>%
    transmute(exp_id, m = PANELS[3], v = median, lo = lo95, hi = hi95)) %>%
  inner_join(ROWS, by = "exp_id") %>%
  mutate(m = factor(m, levels = PANELS),
         group = factor(group, levels = c("intermedius at 2.2x", "intermedius at 0.22x", "Balanced")),
         row_id = factor(paste(group, row), levels = rev(paste(ROWS$group, ROWS$row))))
# Combined has no PCA: mark it so the empty cell is explained
na_pca <- ROWS %>% filter(grepl("^Comb", exp_id)) %>%
  mutate(m = factor(PANELS[3], levels = PANELS), group = factor(group, levels = levels(d$group)),
         row_id = factor(paste(group, row), levels = levels(d$row_id)))
perfect <- data.frame(m = factor(PANELS, levels = PANELS), x = c(0, 0, 1))
lab_of <- setNames(ROWS$row, paste(ROWS$group, ROWS$row))

p <- ggplot(d, aes(v, row_id, colour = kind)) +
  geom_vline(data = perfect, aes(xintercept = x), linetype = "dashed", colour = "grey55") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.6) +
  geom_point(size = 3) +
  geom_text(data = na_pca, aes(x = 0.7, y = row_id, label = "no PCA (SFS-only design)"),
            inherit.aes = FALSE, size = 3, colour = "grey45", fontface = "italic") +
  facet_grid(group ~ m, scales = "free", space = "free_y", switch = "y") +
  scale_y_discrete(labels = lab_of) +
  scale_colour_manual(values = c("intermedius alone (comparison)" = "grey45", mixed = "#E69F00"), name = NULL,
                      labels = c("intermedius alone (comparison)" = "intermedius alone, same coverage (comparison)",
                                 mixed = "mixed or balanced design")) +
  labs(x = NULL, y = NULL,
       caption = "Median of 100 replicates with 2.5-97.5% interval; dashed line = perfect agreement with full coverage") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey93", colour = NA),
        strip.text.x = element_text(face = "bold", size = 10), strip.text.y.left = element_text(face = "bold", angle = 0, hjust = 1),
        strip.placement = "outside", panel.spacing.y = unit(0.6, "lines"), legend.position = "bottom",
        panel.grid.major.y = element_line(colour = "grey94"))
for (ext in c("pdf", "png")) ggsave(file.path(OUT, paste0("fig6_heterogeneous_v2.", ext)), p, width = 13, height = 5.6, dpi = 300)
cat("wrote", file.path(OUT, "fig6_heterogeneous_v2"), "(.pdf, .png)\n")
