suppressMessages({ library(ggplot2); library(dplyr) })
RES <- "run/results"
OUT <- "run/summary/paper_figs_same_pipeline"
LV <- list(
  EurHigh = c(EurHigh_ref = "55x", EurHigh_27x = "27x", EurHigh_11x = "11x",
    EurHigh_5.5x = "5.5x", EurHigh_0.55x = "0.55x"),
  EurLow = c(EurLow_ref = "7x", EurLow_3.5x = "3.5x", EurLow_0.7x = "0.7x",
    EurLow_0.07x = "0.07x"),
  Intermedius = c(Int_ref = "22x", Int_11x = "11x", Int_7x = "7x",
    Int_5.5x = "5.5x", Int_4.4x = "4.4x", Int_3.3x = "3.3x",
    Int_2.2x = "2.2x", Int_1.1x = "1.1x", Int_0.22x = "0.22x"))
CC <- c("NULL", "NULL", "numeric", "numeric", "numeric", rep("NULL", 3),
  "numeric", rep("NULL", 4), "numeric")
read_pg <- function(f) {
  if (!file.exists(f)) return(NULL)
  x <- read.table(f, skip = 1, colClasses = CC)
  names(x) <- c("pos", "tW", "tP", "D", "n")
  data.frame(pos = x$pos, tW = x$tW / x$n, tP = x$tP / x$n, D = x$D)
}
win_med <- function(ex) {
  if (grepl("_ref$", ex))
    return(read_pg(file.path(RES, ex, "rep0", "theta_sliding.pestPG")))
  L <- lapply(1:100, function(r)
    read_pg(file.path(RES, ex, paste0("rep", r), "theta_sliding.pestPG")))
  L <- L[!sapply(L, is.null)]
  pos <- L[[1]]$pos
  med <- function(v) apply(sapply(L, function(p) p[[v]][match(pos, p$pos)]),
    1, median, na.rm = TRUE)
  cat(ex, ":", length(L), "replicates\n")
  data.frame(pos = pos, tW = med("tW"), tP = med("tP"), D = med("D"))
}
all <- list()
for (pp in names(LV)) for (ex in names(LV[[pp]])) {
  w <- win_med(ex)
  if (is.null(w)) { cat("missing", ex, "\n"); next }
  lab <- LV[[pp]][[ex]]
  if (grepl("_ref$", ex)) lab <- paste0(lab, "\n(full)")
  all[[length(all) + 1]] <- data.frame(pop = pp, level = paste(pp, lab), w)
}
all <- bind_rows(all)
all$level <- factor(all$level, levels = unique(all$level))
PN <- c(EurHigh = "Europe~high", EurLow = "Europe~low",
  Intermedius = "italic(P.~m.~intermedius)")
TH <- "theta[pi]~and~theta[W]~per~site"
TD <- "Tajima*\"'s\"~italic(D)"
mk <- function(p, r) paste0(PN[p], "*\":\"~", r)
long <- bind_rows(
  data.frame(all[, c("pop", "level")], row = TH, stat = "tP", v = all$tP),
  data.frame(all[, c("pop", "level")], row = TH, stat = "tW", v = all$tW),
  data.frame(all[, c("pop", "level")], row = TD, stat = "D", v = all$D))
long <- long[is.finite(long$v), ]
long$panel <- factor(mk(long$pop, long$row),
  levels = c(mk(names(PN), TH), mk(names(PN), TD)))
long$stat <- factor(long$stat, levels = c("tP", "tW", "D"))
z <- data.frame(panel = factor(mk(names(PN), TD), levels(long$panel)),
  y = 0)
g <- ggplot(long, aes(level, v, fill = stat)) +
  geom_hline(data = z, aes(yintercept = y), linetype = "dashed",
    colour = "grey50") +
  geom_boxplot(outlier.size = 0.2, outlier.alpha = 0.15, linewidth = 0.3,
    position = position_dodge2(preserve = "single")) +
  facet_wrap(~panel, ncol = 3, scales = "free", labeller = label_parsed) +
  scale_x_discrete(labels = function(z) sub("^\\S+ ", "", z)) +
  scale_fill_manual(values = c(tP = "#A6CEE3", tW = "#FDBF6F",
    D = "#B2DF8A"), labels = c(tP = expression(theta[pi]),
    tW = expression(theta[W]), D = expression(Tajima*"'s"~italic(D))),
    name = NULL) +
  labs(x = "Coverage", y = NULL) +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    panel.border = element_rect(fill = NA, colour = "grey75"),
    axis.text.x = element_text(size = 8), legend.position = "bottom")
ggsave(file.path(OUT, "Fig7_theta_boxplots.png"), g,
  width = 12, height = 7.5, dpi = 300)
s <- long %>% group_by(level, stat) %>%
  summarise(median = median(v), q25 = quantile(v, .25),
    q75 = quantile(v, .75), .groups = "drop")
write.csv(s, file.path(OUT, "Fig7_theta_boxplot_values.csv"),
  row.names = FALSE)
cat("wrote Fig7_theta_boxplots.png\n")
