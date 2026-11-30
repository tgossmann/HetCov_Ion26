suppressMessages({ library(ggplot2); library(dplyr) })
RES <- "run/results"
OUT <- "run/summary/paper_figs_same_pipeline"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
PAN <- list(
  a = list(ex = "Int_ref", set = "pca_eurhigh_eurlow", reps = 0,
           t = "Original coverage"),
  b = list(ex = "Int_0.22x", set = "pca_eurhigh_eurlow", reps = 1:100,
           t = "P. m. intermedius downsampled to 0.22x"),
  c = list(ex = "Bal30_5x", set = "pca_self", reps = 1:100,
           t = "All populations balanced at about 5x"))
cols <- c("Europe high (55x)" = "#0072B2", "Europe low (7x)" = "#E69F00",
          "P. m. intermedius" = "#009E73")
ids_of <- function(bl) {
  sub("_.*$", "", sub("\\.bam$", "", basename(readLines(bl))))
}
grp <- function(id) {
  ifelse(grepl("^Z", id), "P. m. intermedius",
         ifelse(grepl("^SRR29", id), "Europe low (7x)", "Europe high (55x)"))
}
read_pc <- function(dir, set) {
  cf <- file.path(dir, paste0(set, ".cov"))
  bl <- file.path(dir, paste0(set, ".bamlist"))
  if (!file.exists(cf) || !file.exists(bl)) return(NULL)
  e <- eigen(as.matrix(read.table(cf)), symmetric = TRUE)
  id <- ids_of(bl); o <- order(id)
  list(id = id[o], pc = e$vectors[o, 1:2, drop = FALSE],
       var = 100 * e$values[1:2] / sum(e$values))
}
for (k in names(PAN)) {
  P <- PAN[[k]]; pts <- list(); vv <- list(); tmpl <- NULL
  for (r in P$reps) {
    p <- read_pc(file.path(RES, P$ex, paste0("rep", r)), P$set)
    if (is.null(p)) next
    Y <- p$pc
    if (is.null(tmpl)) {
      z <- grepl("^Z", p$id)
      if (mean(Y[z, 1]) > 0) Y[, 1] <- -Y[, 1]
      if (mean(Y[!z, 2]) < mean(Y[z, 2])) Y[, 2] <- -Y[, 2]
      tmpl <- Y; tid <- p$id
    } else {
      if (!identical(p$id, tid)) next
      for (j in 1:2) if (sum(Y[, j] * tmpl[, j]) < 0) Y[, j] <- -Y[, j]
    }
    pts[[length(pts) + 1]] <- data.frame(rep = r, id = p$id,
                                         PC1 = Y[, 1], PC2 = Y[, 2])
    vv[[length(vv) + 1]] <- data.frame(v1 = p$var[1], v2 = p$var[2])
  }
  if (length(pts) == 0) { cat("panel", k, ": no data yet\n"); next }
  pts <- bind_rows(pts); vv <- bind_rows(vv); n <- nrow(vv)
  pts$group <- grp(pts$id)
  med <- pts %>% group_by(id, group) %>%
    summarise(PC1 = median(PC1), PC2 = median(PC2), .groups = "drop")
  lab <- function(v, i) {
    if (n == 1) return(sprintf("PC%d (%.1f%%)", i, v))
    sprintf("PC%d (%.1f%%; %.1f-%.1f%%)", i, median(v),
            quantile(v, 0.025), quantile(v, 0.975))
  }
  g <- ggplot(pts, aes(PC1, PC2, colour = group)) +
    (if (n > 1) geom_point(shape = 16, size = 0.9, alpha = 0.25)) +
    geom_point(data = med, aes(fill = group), shape = 21, size = 2.8,
               alpha = if (n > 1) 0.85 else 0.9,
               colour = "black", stroke = 0.5)
  g <- g +
    scale_colour_manual(values = cols, guide = "none") +
    scale_fill_manual(values = cols, name = NULL) +
    guides(fill = guide_legend(override.aes = list(alpha = 1, size = 3))) +
    labs(title = P$t, x = lab(vv$v1, 1), y = lab(vv$v2, 2)) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 11),
          legend.position = "bottom",
          panel.border = element_rect(fill = NA, colour = "grey75"))
  f <- file.path(OUT, paste0("Fig4", k, "_PCA_replicates"))
  ggsave(paste0(f, ".pdf"), g, width = 5.5, height = 5)
  ggsave(paste0(f, ".png"), g, width = 5.5, height = 5, dpi = 300)
  cat(sprintf("panel %s: %s, %d run(s), PC1 %.1f%%, PC2 %.1f%%\n", k,
              P$ex, n, median(vv$v1), median(vv$v2)))
}
