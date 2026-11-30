d <- read.csv("run/summary/theta_tests.csv")
d <- d[d$panel %in% c("EurHigh", "EurLow", "Intermedius"), ]
OUT <- "run/summary/paper_figs_same_pipeline/tableS_theta_tests.tex"
PN <- c(EurHigh = "European high", EurLow = "European low",
  Intermedius = "\\textit{P. m. intermedius}")
FULL <- c(EurHigh = "55x", EurLow = "7x", Intermedius = "22x")
ST <- c(thetaPi_per_site = "$\\hat{\\theta}_{\\pi}$ per site",
  thetaW_per_site = "$\\hat{\\theta}_{W}$ per site",
  TajimaD = "Tajima's $D$")
fp <- function(p) {
  if (is.na(p)) return("--")
  if (p < 1e-16) return("$<10^{-16}$")
  if (p < 0.001) {
    e <- floor(log10(p))
    return(sprintf("$%.1f\\times10^{%d}$", p / 10^e, e))
  }
  sprintf("%.3f", p)
}
fv <- function(x, st) sprintf(if (st == "TajimaD") "$%.3f$" else "$%.5f$", x)
cov <- function(x) as.numeric(sub("x", "", x))
PS <- c(EurHigh = "European high", EurLow = "European low",
  Intermedius = "\\textit{P. m. intermedius}")
exc <- function(q, col) {
  k <- which(!is.na(q[[col]]) & q[[col]] >= 1e-16)
  if (!length(k)) return("")
  paste0(" except ", paste(sprintf("%s %s ($P$ = %s)",
    PS[q$panel[k]], q$cov_label[k], sapply(q[[col]][k], fp)),
    collapse = "; "))
}
L <- c()
for (st in names(ST)) {
  s <- d[d$metric == st, ]
  isD <- st == "TajimaD"
  L <- c(L, "\\begin{table}[H]", "\t\\centering",
    sprintf(paste0("\t\\caption{%s on chromosome~1 at full coverage and ",
      "after downsampling (100 replicates per level): median and 95\\%% ",
      "range of the replicates, and %s relative to full coverage. ",
      "All downsampled levels differed from the full-coverage value ",
      "(one-sample Wilcoxon signed-rank test, Benjamini--Hochberg-adjusted ",
      "$P < 10^{-16}$)%s, and from the next higher level (paired Wilcoxon ",
      "signed-rank test, $P < 10^{-16}$)%s. Kruskal--Wallis tests across ",
      "levels: $P < 10^{-16}$ in all populations.}"),
      ST[[st]], if (isD) "the difference" else "the change",
      exc(s, "p_vs_ref_BH"), exc(s, "p_vs_previous_level_BH")),
    sprintf("\t\\label{tab:supp_theta_%s}", st),
    "\t\\small",
    "\t\\begin{tabular}{llcc}",
    "\t\t\\hline",
    paste0("\t\tPopulation & Level & Median (95\\% range) & ",
      if (isD) "Difference" else "Change (\\%)", " \\\\"),
    "\t\t\\hline")
  for (p in names(PN)) {
    q <- s[s$panel == p, ]
    q <- q[order(-cov(q$cov_label)), ]
    L <- c(L, sprintf("\t\t%s & %s (full) & %s & \\\\", PN[[p]],
      FULL[[p]], fv(q$ref_value[1], st)))
    for (i in seq_len(nrow(q))) L <- c(L, sprintf(
      "\t\t & %s & %s (%s, %s) & %s \\\\", q$cov_label[i],
      fv(q$median[i], st), fv(q$lo95[i], st), fv(q$hi95[i], st),
      if (isD) sprintf("$%+.3f$", q$median[i] - q$ref_value[i]) else
        sprintf("$%+.1f$", q$pct_change[i])))
    L <- c(L, "\t\t\\hline")
  }
  L <- c(L, "\t\\end{tabular}", "\\end{table}", "")
}
writeLines(L, OUT)
cat("wrote", OUT, "\n")
