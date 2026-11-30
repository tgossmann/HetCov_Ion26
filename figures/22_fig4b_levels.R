# 22_fig4b_levels.R - Fig. 4b: PCA of all 30 individuals with
# P. m. intermedius downsampled to 2.2x, 1.1x and 0.22x (100 replicates
# each), Europeans at full coverage. Each level is its own PCA (no
# rotation, only signs matched). Panel title (red) = intermedius
# coverage; % variance (median, 95% range) written inside each panel.
# Run from hetcov_revision.
suppressMessages({ library(ggplot2); library(dplyr) })
RES <- "run/results"
OUT <- "run/summary/paper_figs_same_pipeline"
SET <- "pca_eurhigh_eurlow"
LEV <- c(Int_2.2x = "Intermedius 2.2x", Int_1.1x = "Intermedius 1.1x",
         Int_0.22x = "Intermedius 0.22x")
cols <- c("Europe high" = "#0072B2", "Europe low" = "#E69F00",
          "P. m. intermedius" = "#009E73")
LAB <- c("Europe 55x", "Europe 7x", "Intermedius (see panel title)")
ids_of <- function(bl) {
  sub("_.*$", "", sub("\\.bam$", "", basename(readLines(bl))))
}
grp <- function(id) {
  ifelse(grepl("^Z", id), "P. m. intermedius",
         ifelse(grepl("^SRR29", id), "Europe low", "Europe high"))
}
read_pc <- function(dir) {
  cf <- file.path(dir, paste0(SET, ".cov"))
  bl <- file.path(dir, paste0(SET, ".bamlist"))
  if (!file.exists(cf) || !file.exists(bl)) return(NULL)
  e <- eigen(as.matrix(read.table(cf)), symmetric = TRUE)
  id <- ids_of(bl); o <- order(id)
  list(id = id[o], pc = e$vectors[o, 1:2, drop = FALSE],
       var = 100 * e$values[1:2] / sum(e$values))
}
pts <- list(); vv <- list()
for (ex in names(LEV)) {
  tmpl <- NULL
  for (r in 1:100) {
    p <- read_pc(file.path(RES, ex, paste0("rep", r)))
    if (is.null(p)) next
    Y <- p$pc
    if (is.null(tmpl)) {
      z <- grepl("^Z", p$id)
      if (mean(Y[z, 1]) > 0) Y[, 1] <- -Y[, 1]
      if (Y[which.max(abs(Y[, 2])), 2] < 0) Y[, 2] <- -Y[, 2]
      tmpl <- Y; tid <- p$id
    } else {
      if (!identical(p$id, tid)) next
      for (j in 1:2) if (sum(Y[, j] * tmpl[, j]) < 0) Y[, j] <- -Y[, j]
    }
    pts[[length(pts) + 1]] <- data.frame(level = LEV[[ex]], rep = r,
      id = p$id, PC1 = Y[, 1], PC2 = Y[, 2])
    vv[[length(vv) + 1]] <- data.frame(level = LEV[[ex]],
      v1 = p$var[1], v2 = p$var[2])
  }
}
pts <- bind_rows(pts); vv <- bind_rows(vv)
lab <- vv %>% group_by(level) %>%
  summarise(n = n(), t = sprintf(
    "PC1 %.1f%% (%.1f-%.1f)\nPC2 %.1f%% (%.1f-%.1f)",
    median(v1), quantile(v1, 0.025), quantile(v1, 0.975),
    median(v2), quantile(v2, 0.025), quantile(v2, 0.975)),
    .groups = "drop")
lab$level <- factor(lab$level, levels = unname(LEV))
pts$group <- grp(pts$id)
pts$level <- factor(pts$level, levels = unname(LEV))
med <- pts %>% group_by(level, id, group) %>%
  summarise(PC1 = median(PC1), PC2 = median(PC2), .groups = "drop")
g <- ggplot(pts, aes(PC1, PC2, colour = group)) +
  geom_point(shape = 16, size = 0.9, alpha = 0.25) +
  geom_point(data = med, aes(fill = group), shape = 21, size = 2.6,
             alpha = 0.85, colour = "black", stroke = 0.5) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = t),
            inherit.aes = FALSE, hjust = -0.05, vjust = 1.2, size = 3.3,
            lineheight = 0.95) +
  facet_wrap(~level, nrow = 1, scales = "free") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_fill_manual(values = cols, breaks = names(cols), labels = LAB,
    name = NULL,
    guide = guide_legend(override.aes = list(alpha = 1, size = 3))) +
  labs(x = "PC1", y = "PC2") +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 12,
                                  colour = "#C0392B"),
        legend.position = "bottom",
        panel.border = element_rect(fill = NA, colour = "grey75"))
f <- file.path(OUT, "Fig4b_PCA_levels_replicates")
ggsave(paste0(f, ".pdf"), g, width = 11, height = 4.6)
ggsave(paste0(f, ".png"), g, width = 11, height = 4.6, dpi = 300)
cat("wrote", f, "\n"); print(as.data.frame(lab[, 1:2]), row.names = FALSE)
