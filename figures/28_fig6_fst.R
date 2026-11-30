suppressMessages({ library(ggplot2); library(dplyr) })
RES <- "run/results"
OUT <- "run/summary/paper_figs_same_pipeline"
FILE <- "fst_vs_EurHigh_ref.sliding.txt"
ALL <- c(Int_11x = "11x", Int_7x = "7x", Int_5.5x = "5.5x",
  Int_4.4x = "4.4x", Int_3.3x = "3.3x", Int_2.2x = "2.2x",
  Int_1.1x = "1.1x", Int_0.22x = "0.22x")
PROF <- c("2.2x", "1.1x", "0.22x")
read_sl <- function(f) {
  if (!file.exists(f)) return(NULL)
  sk <- as.integer(grepl("region|chr", readLines(f, n = 1)))
  x <- read.table(f, skip = sk, header = FALSE)
  data.frame(pos = as.numeric(x[[3]]), fst = as.numeric(x[[ncol(x)]]))
}
ref <- read_sl(file.path(RES, "Int_ref", "rep0", FILE))
ref <- ref[is.finite(ref$fst), ]
top_ref <- ref$pos[ref$fst >= quantile(ref$fst, 0.99)]
M <- list(); met <- list()
for (ex in names(ALL)) {
  lv <- ALL[[ex]]
  m <- matrix(NA_real_, nrow(ref), 100)
  for (r in 1:100) {
    s <- read_sl(file.path(RES, ex, paste0("rep", r), FILE))
    if (is.null(s)) next
    v <- s$fst[match(ref$pos, s$pos)]
    m[, r] <- v
    ok <- is.finite(v)
    top_r <- ref$pos[ok][v[ok] >= quantile(v[ok], 0.99)]
    met[[length(met) + 1]] <- data.frame(level = lv, rep = r,
      peak = 100 * max(v[ok]) / max(ref$fst),
      recov = 100 * mean(top_ref %in% top_r),
      rho = cor(v[ok], ref$fst[ok], method = "spearman"))
  }
  M[[lv]] <- m
  cat(lv, "done\n")
}
met <- bind_rows(met)
q <- function(x, p) unname(quantile(x, p))
smet <- met %>% group_by(level) %>% summarise(n = n(),
  peak_med = median(peak), peak_lo = q(peak, .025), peak_hi = q(peak, .975),
  recov_med = median(recov), recov_lo = q(recov, .025),
  recov_hi = q(recov, .975), rho_med = median(rho),
  rho_lo = q(rho, .025), rho_hi = q(rho, .975), .groups = "drop")
smet <- smet[match(unname(ALL), smet$level), ]
write.csv(smet, file.path(OUT, "FST_window_metrics_by_level.csv"),
  row.names = FALSE)
print(as.data.frame(smet), row.names = FALSE, digits = 3)
pr <- function(lv) {
  m <- M[[lv]]
  data.frame(level = paste("Intermedius", lv), Mb = ref$pos / 1e6,
    full = ref$fst, med = apply(m, 1, median, na.rm = TRUE),
    lo = apply(m, 1, quantile, 0.025, na.rm = TRUE),
    hi = apply(m, 1, quantile, 0.975, na.rm = TRUE))
}
prof <- bind_rows(lapply(PROF, pr))
prof$level <- factor(prof$level, levels = paste("Intermedius", PROF))
CL <- c("Full coverage (22x)" = "grey55",
  "Downsampled (median of 100)" = "#C0392B")
ga <- ggplot(prof, aes(Mb)) +
  geom_line(aes(y = full, colour = names(CL)[1]), linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#C0392B", alpha = 0.3) +
  geom_line(aes(y = med, colour = names(CL)[2]), linewidth = 0.3) +
  facet_wrap(~level, ncol = 1) +
  scale_colour_manual(values = CL, name = NULL) +
  labs(x = "Position on chromosome 1 (Mb)", y = expression(italic(F)[ST]), title = "a") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(),
    strip.text = element_text(face = "bold", colour = "#C0392B", hjust = 0),
    legend.position = "bottom", plot.title = element_text(face = "bold"))
md <- function(lv) apply(M[[lv]], 1, median, na.rm = TRUE)
box <- data.frame(level = "22x (full)", fst = ref$fst)
for (lv in PROF) box <- rbind(box, data.frame(level = lv, fst = md(lv)))
box$level <- factor(box$level, levels = c("22x (full)", PROF))
gb <- ggplot(box, aes(level, fst)) +
  geom_boxplot(fill = "#B2DF8A", outlier.size = 0.4, outlier.alpha = 0.3) +
  labs(x = "Coverage of P. m. intermedius", y = expression(italic(F)[ST]), title = "b") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))
f <- file.path(OUT, "Fig6_FST_replicates")
draw <- function() {
  grid::grid.newpage()
  lay <- grid::grid.layout(2, 1, heights = c(0.64, 0.36))
  grid::pushViewport(grid::viewport(layout = lay))
  print(ga, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(gb, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
}
png(paste0(f, ".png"), width = 8, height = 9, units = "in", res = 300)
draw()
dev.off()
sl <- rbind(
  data.frame(m = "Highest window (% of full)", level = smet$level,
    y = smet$peak_med, lo = smet$peak_lo, hi = smet$peak_hi),
  data.frame(m = "Top-1% windows recovered (%)", level = smet$level,
    y = smet$recov_med, lo = smet$recov_lo, hi = smet$recov_hi),
  data.frame(m = "Spearman correlation with full", level = smet$level,
    y = smet$rho_med, lo = smet$rho_lo, hi = smet$rho_hi))
sl$level <- factor(sl$level, levels = unname(ALL))
sl$m <- factor(sl$m, levels = unique(sl$m))
sl$lab <- ifelse(sl$y <= 1, sprintf("%.2f", sl$y), sprintf("%.0f", sl$y))
gs <- ggplot(sl, aes(level, y, group = 1)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, colour = "#0072B2") +
  geom_line(colour = "#0072B2") + geom_point(colour = "#0072B2", size = 2.4) +
  geom_text(aes(label = lab), hjust = -0.4, size = 3.1) +
  facet_wrap(~m, ncol = 1, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.25))) +
  labs(x = "Coverage of P. m. intermedius", y = NULL) +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(),
    strip.text = element_text(face = "bold", hjust = 0))
ggsave(file.path(OUT, "FigS_FST_window_metrics.png"), gs,
  width = 6.5, height = 8, dpi = 300)
cat("wrote figures\n")
