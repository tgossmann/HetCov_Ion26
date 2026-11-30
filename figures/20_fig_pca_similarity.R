# 20_fig_pca_similarity.R - Procrustes similarity of each replicate
# PCA (PC1-PC2) to the full-coverage PCA, for every intermedius level.
# t = 1: same configuration; lower = more different. Run from
# hetcov_revision.
suppressMessages({ library(ggplot2); library(dplyr) })
RES <- "run/results"
OUT <- "run/summary/paper_figs_same_pipeline"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LEV <- c(Int_11x = "11", Int_7x = "7", Int_5.5x = "5.5",
         Int_4.4x = "4.4", Int_3.3x = "3.3", Int_2.2x = "2.2",
         Int_1.1x = "1.1", Int_0.22x = "0.22")
SETS <- c(pca_eurhigh_eurlow = "All 30 individuals",
          pca_self = "P. m. intermedius alone")
ids_of <- function(bl) {
  sub("_.*$", "", sub("\\.bam$", "", basename(readLines(bl))))
}
read_pc <- function(dir, set) {
  cf <- file.path(dir, paste0(set, ".cov"))
  bl <- file.path(dir, paste0(set, ".bamlist"))
  if (!file.exists(cf) || !file.exists(bl)) return(NULL)
  e <- eigen(as.matrix(read.table(cf)), symmetric = TRUE)
  list(id = ids_of(bl), pc = e$vectors[, 1:2])
}
simil <- function(X, Y) {
  Xc <- scale(X, scale = FALSE); Yc <- scale(Y, scale = FALSE)
  d <- svd(t(Yc) %*% Xc)$d
  sum(d) / sqrt(sum(Xc^2) * sum(Yc^2))
}
res <- list()
for (set in names(SETS)) {
  ref <- read_pc(file.path(RES, "Int_ref", "rep0"), set)
  if (is.null(ref)) { cat("skip", set, "\n"); next }
  for (ex in names(LEV)) {
    for (r in 1:100) {
      p <- read_pc(file.path(RES, ex, paste0("rep", r)), set)
      if (is.null(p)) next
      m <- match(ref$id, p$id)
      if (anyNA(m)) next
      res[[length(res) + 1]] <- data.frame(set = SETS[[set]],
        level = LEV[[ex]], rep = r, t = simil(ref$pc, p$pc[m, ]))
    }
  }
}
res <- bind_rows(res)
write.csv(res, file.path(OUT, "PCA_procrustes_replicates.csv"), row.names = FALSE)
res$level <- factor(res$level, levels = unname(LEV))
res$set <- factor(res$set, levels = unname(SETS))
tab <- res %>% group_by(set, level) %>%
  summarise(n = n(), median = round(median(t), 3),
            lo95 = round(quantile(t, 0.025), 3),
            hi95 = round(quantile(t, 0.975), 3), .groups = "drop")
f <- file.path(OUT, "Fig4_PCA_procrustes_similarity")
write.csv(tab, paste0(f, ".csv"), row.names = FALSE)
g <- ggplot(res, aes(level, t)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_jitter(width = 0.15, height = 0, size = 0.7, alpha = 0.35,
              colour = "#009E73") +
  geom_boxplot(outlier.shape = NA, fill = NA, width = 0.5) +
  facet_wrap(~set, nrow = 1) +
  scale_y_continuous(limits = c(0, 1.02)) +
  labs(x = "Coverage of P. m. intermedius (x)",
       y = "Procrustes similarity to full coverage") +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 11),
        panel.border = element_rect(fill = NA, colour = "grey75"))
ggsave(paste0(f, ".pdf"), g, width = 9, height = 3.8)
ggsave(paste0(f, ".png"), g, width = 9, height = 3.8, dpi = 300)
cat("wrote", f, "\n"); print(as.data.frame(tab), row.names = FALSE)
