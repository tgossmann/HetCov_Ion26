# 25_fig4_assemble.R - puts the three Fig. 4 panels into one figure:
# (a) full coverage, (b) intermedius at 2.2x, 1.1x, 0.22x,
# (c) balanced ~5x. Run from hetcov_revision after 21 and 22.
suppressMessages({ library(png); library(grid) })
D <- "run/summary/paper_figs_same_pipeline"
rd <- function(f) readPNG(file.path(D, f))
P <- list(a = rd("Fig4a_PCA_replicates.png"),
          b = rd("Fig4b_PCA_levels_replicates.png"),
          c = rd("Fig4c_PCA_replicates.png"))
asp <- sapply(P, function(m) nrow(m) / ncol(m))
W <- 12; gap <- 0.25; ws <- 0.48 * W
h <- c(ws * asp["a"], W * asp["b"], ws * asp["c"])
H <- sum(h) + 2 * gap
put <- function(img, x, y, w, lab) {
  hh <- w * nrow(img) / ncol(img)
  grid.raster(img, x = unit(x, "in"), y = unit(H - y, "in"),
              width = unit(w, "in"), height = unit(hh, "in"),
              just = c("left", "top"))
  grid.text(lab, x = unit(x + 0.05, "in"), y = unit(H - y - 0.02, "in"),
            just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 20))
}
draw <- function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))
  put(P$a, (W - ws) / 2, 0, ws, "a")
  put(P$b, 0, h[1] + gap, W, "b")
  put(P$c, (W - ws) / 2, h[1] + h[2] + 2 * gap, ws, "c")
}
f <- file.path(D, "Fig4_PCA_combined")
png(paste0(f, ".png"), width = W, height = H, units = "in", res = 300)
draw(); invisible(dev.off())
pdf(paste0(f, ".pdf"), width = W, height = H)
draw(); invisible(dev.off())
cat(sprintf("wrote %s (%.1f x %.1f in)\n", f, W, H))
