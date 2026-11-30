# 23_fig4d_similarity.R - Fig. 4d: agreement of each replicate PCA (all
# 30 individuals) with the full-coverage PCA (Procrustes correlation)
# against coverage of P. m. intermedius. Line = median of 100 replicates,
# bars = 95% range, labels = median. Full coverage (22x) = 1 by
# definition. Reads the table written by 20_fig_pca_similarity.R.
suppressMessages({ library(ggplot2); library(dplyr) })
OUT <- "run/summary/paper_figs_same_pipeline"
d <- read.csv(file.path(OUT, "PCA_procrustes_replicates.csv"))
d <- filter(d, set == "All 30 individuals")
lv <- c("22", "11", "7", "5.5", "4.4", "3.3", "2.2", "1.1", "0.22")
s <- d %>% group_by(level = as.character(level)) %>%
  summarise(med = median(t), lo = quantile(t, 0.025),
            hi = quantile(t, 0.975), .groups = "drop")
s <- bind_rows(data.frame(level = "22", med = 1, lo = 1, hi = 1), s)
s$level <- factor(s$level, levels = lv, labels = paste0(lv, "x"))
s$lab <- ifelse(s$level == "22x", "1 (full)", sprintf("%.3f", s$med))
g <- ggplot(s, aes(level, med, group = 1)) +
  geom_line(colour = "#0072B2", linewidth = 0.8) +
  geom_point(colour = "#0072B2", size = 2.8) +
  geom_text(aes(label = lab), vjust = -1.1, size = 3.6) +
  scale_y_continuous(limits = c(0, 1.08), breaks = seq(0, 1, 0.25)) +
  labs(x = "Coverage of P. m. intermedius",
       y = "Procrustes correlation with full coverage") +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey90"),
        panel.border = element_rect(fill = NA, colour = "grey75"))
f <- file.path(OUT, "FigS_PCA_similarity")
ggsave(paste0(f, ".pdf"), g, width = 6.5, height = 4.2)
ggsave(paste0(f, ".png"), g, width = 6.5, height = 4.2, dpi = 300)
cat("wrote", f, "\n"); print(as.data.frame(s[, 1:4]), row.names = FALSE)
