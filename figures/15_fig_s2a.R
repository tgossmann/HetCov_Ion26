#!/usr/bin/env Rscript
# 15_fig_s2a.R — Fig. S2a in the Fig. 3 style: folded SFS of the two European populations at full coverage
#   Europe high (EurHigh_ref, 55x) vs Europe low (EurLow_ref, 7x); one run each (rep0), no error bars
# Input : run/summary/sfs_replicates.csv   (03_summarise.R)
# Output: run/summary/paper_figs_same_pipeline/FigS2a_SFS_Europe_55x_vs_7x.{png,pdf}
suppressMessages({ library(ggplot2); library(dplyr) })
IN  <- "run/summary/sfs_replicates.csv"
OUT <- "run/summary/paper_figs_same_pipeline"
dir.create(OUT, showWarnings = FALSE)
th <- theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11), legend.position = "right",
        panel.grid.major.y = element_line(colour = "grey92"))
s <- read.csv(IN, stringsAsFactors = FALSE) %>%
  filter(exp_id %in% c("EurHigh_ref", "EurLow_ref")) %>%
  group_by(exp_id, bin) %>% summarise(prop = mean(prop), count = mean(count), n = n(), .groups = "drop") %>%
  mutate(lab = factor(ifelse(exp_id == "EurHigh_ref", "Europe high, 55x", "Europe low, 7x"),
                      levels = c("Europe high, 55x", "Europe low, 7x")))
stopifnot(all(s$n == 1), nrow(s) == 20)
p <- ggplot(s, aes(factor(bin), prop, fill = lab)) +
  geom_col(position = position_dodge(0.85), width = 0.8) +
  scale_fill_viridis_d(option = "D", begin = 0, end = 0.55, name = "Population") +
  scale_y_continuous(breaks = seq(0, 0.35, 0.05), expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Europe, high vs low coverage at original coverage (10 birds each)",
       x = "Minor allele count (folded SFS, chr1)", y = "Proportion of SNPs",
       caption = "Full coverage: one run per population") + th
for (ext in c("pdf", "png"))
  ggsave(file.path(OUT, paste0("FigS2a_SFS_Europe_55x_vs_7x.", ext)), p, width = 8.5, height = 4.2, dpi = 300)
cat("wrote", file.path(OUT, "FigS2a_SFS_Europe_55x_vs_7x"), "(.pdf, .png)\n\n")
print(as.data.frame(s %>% transmute(population = lab, class = bin, proportion = round(prop, 5), sites = round(count))), row.names = FALSE)
