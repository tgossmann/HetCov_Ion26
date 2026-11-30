#!/usr/bin/env Rscript
# 09_fig_admixture.R [TABLE_DIR]
# Admixture figure (NGSadmix K = 2, Europe-Iran split) with full coverage on the left
# and the share of replicates that still separate Europe and Iran printed above each level.
# Output: TABLE_DIR/../paper_figs/fig5_admixture_v2.pdf/.png
suppressMessages({ library(ggplot2); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
TAB <- if (length(args) >= 1) args[1] else "run/summary/tables"
OUT <- file.path(dirname(TAB), "paper_figs"); dir.create(OUT, showWarnings = FALSE)
adm <- read.csv(file.path(TAB, "Admixture_replicates.csv"), stringsAsFactors = FALSE) %>%
  filter(panel == "Intermedius", spec == "pca_eurhigh_eurlow") %>%
  mutate(cov = as.numeric(sub("^([0-9.]+)x.*$", "\\1", cov_label)))
lv <- paste0(sort(unique(adm$cov), decreasing = TRUE), "x")              # 22x (full) first
adm$cov_f <- factor(paste0(adm$cov, "x"), levels = lv)
share <- adm %>% filter(rep > 0) %>% group_by(cov_f) %>%
  summarise(ok = mean(admix_split_index > 0.5), .groups = "drop")
p <- ggplot(adm %>% filter(rep > 0), aes(cov_f, admix_split_index)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey50") +
  geom_jitter(width = 0.25, height = 0, size = 1.3, alpha = 0.6, colour = "#0072B2") +
  geom_point(data = adm %>% filter(rep == 0), shape = 18, size = 4.5, colour = "black") +
  geom_text(data = adm %>% filter(rep == 0), aes(cov_f, admix_split_index, label = "full coverage"),
            vjust = 2, size = 3.3) +
  geom_text(data = share, aes(cov_f, 1.08, label = paste0(round(100 * ok), "%")), size = 3.6, fontface = "bold") +
  annotate("text", x = 0.5, y = 0.53, label = "0.5", hjust = 0, size = 3, colour = "grey45") +
  scale_x_discrete(limits = lv) + scale_y_continuous(limits = c(0, 1.12), breaks = seq(0, 1, 0.25)) +
  labs(x = "Mean coverage of P. m. intermedius", y = "Europe-Iran split in NGSadmix K = 2\n(1 = complete separation, 0 = none)",
       caption = "Dots: each of 100 replicates; diamond: full coverage; % on top: replicates still separating Europe and Iran (split > 0.5)") +
  theme_classic(base_size = 12) + theme(panel.grid.major.y = element_line(colour = "grey92"))
for (ext in c("pdf", "png")) ggsave(file.path(OUT, paste0("fig5_admixture_v2.", ext)), p, width = 8, height = 4.8, dpi = 300)
print(as.data.frame(share))
cat("wrote", file.path(OUT, "fig5_admixture_v2"), "(.pdf, .png)\n")
