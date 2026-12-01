# 33_supp_chr1_plots.R - chromosome 1 versions of the supplementary single-run
# figures (originally genome-wide): S4 (PC3-PC6), S5/S6 (PCmaps), S7 (pairwise
# PCA), S8 (asymmetric downsampling), S11/S12 (Evanno).
# Inputs: run/results/Int_ref/rep0 (existing) and run/supp_chr1 (32_supp_chr1.sh).
# Run from /work/msahjava/hetcov_revision.
suppressMessages({ library(ggplot2); library(dplyr) })
R0  <- "run/results/Int_ref/rep0"
S   <- "run/supp_chr1"
OUT <- "run/summary/paper_figs_same_pipeline"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
cols <- c("Europe high (55x)" = "#0072B2", "Europe low (7x)" = "#E69F00",
          "P. m. intermedius" = "#009E73")
itlab <- function(b) as.expression(lapply(b, function(s) if (s == "P. m. intermedius") quote(italic("P. m. intermedius")) else s))

ids_of <- function(bl) sub("_.*$", "", sub("\\.bam$", "", basename(readLines(bl))))
grp <- function(id) ifelse(grepl("^Z", id), "P. m. intermedius",
                    ifelse(grepl("^SRR29", id), "Europe low (7x)", "Europe high (55x)"))

# PCA scores from a PCAngsd covariance matrix
pcs <- function(cov, bl, k = 6) {
  e <- eigen(as.matrix(read.table(cov)), symmetric = TRUE)
  id <- ids_of(bl)
  d <- data.frame(id = id, group = grp(id), e$vectors[, 1:k])
  names(d)[3:(k + 2)] <- paste0("PC", 1:k)
  list(d = d, var = 100 * e$values[1:k] / sum(e$values))
}
pplot <- function(p, a, b, title, lim = names(cols)) {
  ggplot(p$d, aes(.data[[paste0("PC", a)]], .data[[paste0("PC", b)]], fill = group)) +
    geom_point(shape = 21, size = 2.8, colour = "black", stroke = 0.4, alpha = 0.85, show.legend = TRUE) +
    scale_fill_manual(values = cols, name = NULL, drop = TRUE, labels = itlab, limits = lim) +
    labs(title = title,
         x = sprintf("PC%d (%.1f%%)", a, p$var[a]),
         y = sprintf("PC%d (%.1f%%)", b, p$var[b])) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 10),
          legend.position = "bottom",
          panel.border = element_rect(fill = NA, colour = "grey75"))
}
save2 <- function(g, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), g, width = w, height = h)
  ggsave(file.path(OUT, paste0(name, ".png")), g, width = w, height = h, dpi = 300)
  cat("wrote", name, "\n")
}
two <- function(g1, g2) {
  if (requireNamespace("patchwork", quietly = TRUE)) {
    patchwork::wrap_plots(g1, g2, ncol = 2, guides = "collect") +
      patchwork::plot_annotation(tag_levels = "a") & ggplot2::theme(legend.position = "bottom")
  } else gridExtra::arrangeGrob(g1, g2, ncol = 2)
}

# --- S4: PC3-PC4 and PC5-PC6, all 30 birds, full coverage ------------------
full <- pcs(file.path(R0, "pca_eurhigh_eurlow.cov"), file.path(R0, "pca_eurhigh_eurlow.bamlist"))
save2(two(pplot(full, 3, 4, "PC3 vs PC4"), pplot(full, 5, 6, "PC5 vs PC6")),
      "FigS_chr1_PCA_higher_PCs", 10, 4.8)

# --- S7: pairwise PCA, full coverage --------------------------------------
pe <- pcs(file.path(S, "pair_EurHigh.cov"), file.path(S, "pair_EurHigh.bamlist"), 2)
pl <- pcs(file.path(S, "pair_EurLow.cov"),  file.path(S, "pair_EurLow.bamlist"), 2)
save2(two(pplot(pe, 1, 2, quote(italic("P. m. intermedius")~"and Europe high")),
          pplot(pl, 1, 2, quote(italic("P. m. intermedius")~"and Europe low"))),
      "FigS_chr1_PCA_pairwise", 10, 4.8)

# --- S8: asymmetric downsampling ------------------------------------------
a1 <- pcs(file.path(S, "asym_EurHigh0.55x.cov"), file.path(S, "asym_EurHigh0.55x.bamlist"), 2)
a2 <- pcs(file.path(S, "asym_Int0.22x.cov"),     file.path(S, "asym_Int0.22x.bamlist"), 2)
save2(two(pplot(a1, 1, 2, quote("Europe high at 0.55x,"~italic("P. m. intermedius")~"full"), lim = names(cols)[c(1, 3)]),
          pplot(a2, 1, 2, quote(italic("P. m. intermedius")~"at 0.22x, Europe high full"), lim = names(cols)[c(1, 3)])),
      "FigS_chr1_PCA_asymmetric", 10, 4.8)

# --- S5/S6: PCmaps (PC score per individual) ------------------------------
ord <- c("Europe high (55x)", "Europe low (7x)", "P. m. intermedius")
pcmap <- function(p, k, title = NULL) {
  d <- p$d[order(match(p$d$group, ord), p$d$id), ]
  d$ind <- seq_len(nrow(d))
  L <- bind_rows(lapply(k, function(i) data.frame(ind = d$ind, group = d$group,
           v = d[[paste0("PC", i)]], pc = sprintf("PC%d (%.1f%%)", i, p$var[i]))))
  L$pc <- factor(L$pc, levels = unique(L$pc))
  g <- ggplot(L, aes(ind, v)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    geom_line(colour = "grey80", linewidth = 0.3) +
    geom_point(aes(colour = group), size = 1.6) +
    facet_wrap(~pc, nrow = 1, scales = "free_y") +
    scale_colour_manual(values = cols, name = NULL, labels = itlab) +
    labs(x = "Individual", y = "PC score", title = title) +
    theme_classic(base_size = 10) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold", size = 10),
          legend.position = "bottom",
          panel.border = element_rect(fill = NA, colour = "grey75"))
  g
}
# S6: PC1-PC6, all 30 birds, full coverage
save2(pcmap(full, 1:6), "FigS_chr1_PCmaps_full", 13, 3.6)
# S5: PC1-PC2, intermedius downsampled (replicate 1), Europeans full
lv <- c("Int_11x" = "11x (50% of reads)", "Int_2.2x" = "2.2x (10%)",
        "Int_1.1x" = "1.1x (5%)", "Int_0.22x" = "0.22x (1%)")
gl <- lapply(names(lv), function(x) {
  d <- file.path("run/results", x, "rep1")
  pcmap(pcs(file.path(d, "pca_eurhigh_eurlow.cov"), file.path(d, "pca_eurhigh_eurlow.bamlist"), 2),
        1:2, lv[[x]])
})
if (requireNamespace("patchwork", quietly = TRUE)) {
  g5 <- patchwork::wrap_plots(gl, ncol = 2, guides = "collect") +
    patchwork::plot_annotation(tag_levels = "a") & theme(legend.position = "bottom")
} else g5 <- gridExtra::arrangeGrob(grobs = gl, ncol = 2)
save2(g5, "FigS_chr1_PCmaps_downsampled", 9, 7)

# --- S11/S12: Evanno from NGSadmix logs (runs paired by seed) --------------
like <- function(set) {
  f <- list.files(file.path(S, "admix"), pattern = paste0("^", set, "_K[0-9]+_s[0-9]+\\.log$"),
                  full.names = TRUE)
  bind_rows(lapply(f, function(x) {
    l <- grep("best like=", readLines(x), value = TRUE)
    if (!length(l)) return(NULL)
    data.frame(K = as.integer(sub(".*_K([0-9]+)_s.*", "\\1", x)),
               seed = as.integer(sub(".*_s([0-9]+)\\.log$", "\\1", x)),
               L = as.numeric(sub(".*best like=([-0-9.eE+]+).*", "\\1", l[1])))
  }))
}
evanno <- function(set) {
  d <- like(set) %>% arrange(seed, K) %>% group_by(seed) %>%
    mutate(Lp = L - lag(L), Lpp = abs(lead(Lp) - Lp)) %>% ungroup()
  d %>% group_by(K) %>%
    summarise(mL = mean(L), sdL = sd(L), mLp = mean(Lp), sdLp = sd(Lp),
              mLpp = mean(Lpp), sdLpp = sd(Lpp), .groups = "drop") %>%
    mutate(dK = mLpp / sdL, set = set)
}
sets <- c(full30 = "Full coverage", Int_2.2x_30 = "2.2x (10% of reads)",
          Int_1.1x_30 = "1.1x (5%)", Int_0.22x_30 = "0.22x (1%)")
ev <- bind_rows(lapply(names(sets), function(s) tryCatch(evanno(s), error = function(e) NULL)))
write.csv(ev, file.path(OUT, "FigS_chr1_evanno_values.csv"), row.names = FALSE)
th <- theme_classic(base_size = 10) +
  theme(panel.border = element_rect(fill = NA, colour = "grey75"))
pt <- function(d, m, s, ylab) {
  g <- ggplot(d[is.finite(d[[m]]), ], aes(K, .data[[m]])) + geom_point(size = 2)
  if (!is.null(s)) g <- g + geom_errorbar(aes(ymin = .data[[m]] - .data[[s]],
                                              ymax = .data[[m]] + .data[[s]]), width = 0.15)
  g + scale_x_continuous(breaks = 1:6) + labs(x = "K", y = ylab) + th
}
# S11: full coverage, four statistics
e0 <- ev[ev$set == "full30", ]
s11 <- list(pt(e0, "dK", NULL, expression(Delta * K)) + geom_line(data = e0[is.finite(e0$dK), ]) + scale_y_log10(breaks = c(2, 5, 10^(2:9)), labels = function(x) parse(text = ifelse(x < 100, x, paste0("10^", log10(x))))),
            pt(e0, "mL", "sdL", "Mean L(K) \u00b1 SD"),
            pt(e0, "mLp", "sdLp", "L'(K) \u00b1 SD"),
            pt(e0, "mLpp", "sdLpp", "|L''(K)| \u00b1 SD"))
if (requireNamespace("patchwork", quietly = TRUE)) {
  g11 <- patchwork::wrap_plots(s11, ncol = 2) + patchwork::plot_annotation(tag_levels = "a") & ggplot2::theme(legend.position = "bottom")
} else g11 <- gridExtra::arrangeGrob(grobs = s11, ncol = 2)
save2(g11, "FigS_chr1_evanno_full", 8, 6.5)
# S12: Delta K for the three downsampled levels
e1 <- ev[ev$set != "full30" & is.finite(ev$dK), ]
lab12 <- setNames(paste0("(", letters[1:3], ") ", sets[-1]), sets[-1]); e1$set <- factor(lab12[sets[e1$set]], levels = lab12)
g12 <- ggplot(e1, aes(K, dK)) + geom_line() + geom_point(size = 2) + scale_y_log10(breaks = c(2, 5, 10^(2:9)), labels = function(x) parse(text = ifelse(x < 100, x, paste0("10^", log10(x))))) +
  facet_wrap(~set, nrow = 1, scales = "free_y") + scale_x_continuous(breaks = 2:5) +
  labs(x = "K", y = expression(Delta * K)) + th +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
save2(g12, "FigS_chr1_evanno_downsampled", 11, 3.4)
cat("Evanno values:", file.path(OUT, "FigS_chr1_evanno_values.csv"), "\n")
