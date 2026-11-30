#!/usr/bin/env Rscript
# =====================================================================
# 03_summarise.R  —  Rscript 03_summarise.R path/to/config.sh
#
# Reads every finished job under $WORKDIR/results and writes to
# $WORKDIR/summary/:
#   depth_summary.csv          realised mean depth per row (use these as labels)
#   sfs_replicates.csv / sfs_summary.csv / sfs_tests.csv
#   theta_chr_replicates.csv / theta_tests.csv / theta_window_summary.csv
#   fst_replicates.csv / fst_tests.csv
#   pca_replicates.csv / pca_tests.csv
#   fig_*.pdf
#
# Statistics (R1, R2 Q3):
#   * replicate spread = 2.5-97.5% quantiles across downsampling replicates
#   * vs_ref : one-sample Wilcoxon of replicate values against the
#              full-coverage value (does downsampling shift the estimate?)
#   * KW     : Kruskal-Wallis across downsampling levels within a panel
#   * adjacent: paired Wilcoxon between consecutive levels (replicate r of
#              each level shares its seed, so levels are paired by r)
#   p-values are BH-adjusted within each table. With many replicates even
#   tiny shifts become "significant": report the effect (pct_change) and
#   the replicate interval alongside p.
# =====================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })

args <- commandArgs(trailingOnly = TRUE)
cfg  <- if (length(args)) args[1] else "config.sh"
getcfg <- function(v) system(sprintf("bash -c 'source \"%s\" >/dev/null 2>&1; echo \"$%s\"'", cfg, v), intern = TRUE)
WORKDIR <- getcfg("WORKDIR"); DESIGN <- getcfg("DESIGN"); THETA_WIN <- as.numeric(getcfg("THETA_WIN"))

# ---- user settings ----------------------------------------------------
PEAK          <- c(50e6, 80e6)   # FST peak region on chr1 (paper: ~50-80 Mb)
TOP_FRAC      <- 0.01            # outlier windows = top 1 %
MIN_SITE_FRAC <- 0.2             # drop windows with < 20 % of sites covered in the reference
GROUP_LISTS   <- c("eurhigh", "eurlow", "dargaz", "ortokand")   # population labels for PCA
# -----------------------------------------------------------------------

RES <- file.path(WORKDIR, "results"); OUT <- file.path(WORKDIR, "summary")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
design <- read.delim(DESIGN, stringsAsFactors = FALSE, check.names = FALSE)
design$order <- seq_len(nrow(design))
lvl <- function(d) d$cov_label[order(d$order)]

done_jobs <- function(exp) {
  d <- file.path(RES, exp); if (!dir.exists(d)) return(integer(0))
  reps <- list.dirs(d, recursive = FALSE, full.names = FALSE)
  reps <- reps[file.exists(file.path(d, reps, "DONE"))]
  sort(as.integer(sub("^rep", "", reps)))
}
jobs <- do.call(rbind, lapply(design$exp_id, function(e) {
  r <- done_jobs(e); if (!length(r)) return(NULL)
  data.frame(exp_id = e, rep = r, dir = file.path(RES, e, paste0("rep", r)), stringsAsFactors = FALSE)
}))
if (is.null(jobs)) stop("no finished jobs under ", RES)
jobs <- merge(jobs, design, by = "exp_id")
cat(sprintf("finished jobs: %d (rows: %d)\n", nrow(jobs), length(unique(jobs$exp_id))))

qlo <- function(x) unname(quantile(x, 0.025, na.rm = TRUE))
qhi <- function(x) unname(quantile(x, 0.975, na.rm = TRUE))
safe_p <- function(expr) tryCatch(suppressWarnings(expr$p.value), error = function(e) NA_real_)

# generic comparison: values per (key, exp, rep) vs the reference row
# d needs: key columns, exp_id, rep, value ; ref values come from ref_exp rep 0
compare_levels <- function(d, keys) {
  d <- merge(d, design[, c("exp_id", "panel", "cov_label", "ref_exp", "order")], by = "exp_id")
  refv <- d %>% filter(rep == 0) %>% select(all_of(keys), ref_exp = exp_id, ref_value = value)
  reps <- d %>% filter(rep > 0, ref_exp != "-")
  if (!nrow(reps)) return(NULL)
  reps <- left_join(reps, refv, by = c(keys, "ref_exp"))
  out <- reps %>% group_by(across(all_of(c(keys, "panel", "exp_id", "cov_label", "order")))) %>%
    summarise(n_rep = n(), median = median(value, na.rm = TRUE), lo95 = qlo(value), hi95 = qhi(value),
              ref_value = first(ref_value),
              pct_change = 100 * (median - ref_value) / abs(ref_value),
              ref_outside_interval = ref_value < lo95 | ref_value > hi95,
              p_vs_ref = if (n() > 2 && !is.na(first(ref_value)))
                safe_p(wilcox.test(value, mu = first(ref_value), exact = FALSE)) else NA_real_,
              .groups = "drop") %>% arrange(across(all_of(keys)), order)
  # Kruskal-Wallis across levels and paired tests between adjacent levels
  grp <- unique(out[, c(keys, "panel")])
  out$p_KW_panel <- NA_real_; out$p_vs_previous_level <- NA_real_
  for (i in seq_len(nrow(grp))) {
    sel <- Reduce(`&`, lapply(c(keys, "panel"), function(k) out[[k]] == grp[[k]][i]))
    sub <- reps[Reduce(`&`, lapply(c(keys, "panel"), function(k) reps[[k]] == grp[[k]][i])), ]
    if (length(unique(sub$exp_id)) > 1)
      out$p_KW_panel[sel] <- safe_p(kruskal.test(value ~ factor(exp_id), data = sub))
    exps <- out$exp_id[sel]; idx <- which(sel)
    if (length(exps) > 1) for (j in 2:length(exps)) {
      a <- sub %>% filter(exp_id == exps[j - 1]) %>% select(rep, a = value)
      b <- sub %>% filter(exp_id == exps[j]) %>% select(rep, b = value)
      ab <- inner_join(a, b, by = "rep")
      if (nrow(ab) > 2) out$p_vs_previous_level[idx[j]] <- safe_p(wilcox.test(ab$a, ab$b, paired = TRUE, exact = FALSE))
    }
  }
  for (p in c("p_vs_ref", "p_KW_panel", "p_vs_previous_level"))
    out[[paste0(p, "_BH")]] <- p.adjust(out[[p]], "BH")
  out %>% select(-order)
}
save_csv <- function(x, f) if (!is.null(x) && nrow(x)) write.csv(x, file.path(OUT, f), row.names = FALSE)
pdf_or_skip <- function(p, f, w = 10, h = 7) if (!is.null(p)) ggsave(file.path(OUT, f), p, width = w, height = h)
fac_cov <- function(d) { d$cov_label <- factor(d$cov_label, levels = unique(lvl(design))); d }

# ---- 1. realised depth -------------------------------------------------
samples <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
  f <- file.path(jobs$dir[i], "samples.tsv"); if (!file.exists(f)) return(NULL)
  s <- read.delim(f, stringsAsFactors = FALSE); s$exp_id <- jobs$exp_id[i]; s$rep <- jobs$rep[i]; s
}))
depth_summary <- samples %>% group_by(exp_id, list, role, fraction) %>%
  summarise(n_ind = n_distinct(sample), n_rep = n_distinct(rep),
            mean_depth = mean(meandepth), min_ind = min(meandepth), max_ind = max(meandepth), .groups = "drop") %>%
  left_join(design[, c("exp_id", "panel", "cov_label", "order")], by = "exp_id") %>% arrange(order) %>% select(-order)
save_csv(depth_summary, "depth_summary.csv")

# ---- 2. SFS -------------------------------------------------------------
sfs <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
  f <- file.path(jobs$dir[i], "sfs_folded.sfs"); if (!file.exists(f)) return(NULL)
  v <- scan(f, quiet = TRUE)
  nind <- sum(samples$exp_id == jobs$exp_id[i] & samples$rep == jobs$rep[i])
  v <- v[2:(nind + 1)]                       # folded classes 1..nind (drop monomorphic)
  data.frame(exp_id = jobs$exp_id[i], rep = jobs$rep[i], bin = seq_along(v), count = v, prop = v / sum(v))
}))
if (!is.null(sfs)) {
  save_csv(sfs, "sfs_replicates.csv")
  sfs_sum <- sfs %>% group_by(exp_id, bin) %>%
    summarise(n_rep = n(), prop_mean = mean(prop), prop_lo95 = qlo(prop), prop_hi95 = qhi(prop),
              count_mean = mean(count), count_lo95 = qlo(count), count_hi95 = qhi(count), .groups = "drop") %>%
    left_join(design[, c("exp_id", "panel", "cov_label", "ref_exp")], by = "exp_id")
  refp <- sfs %>% filter(rep == 0) %>% select(ref_exp = exp_id, bin, ref_prop = prop)
  sfs_sum <- left_join(sfs_sum, refp, by = c("ref_exp", "bin")) %>%
    mutate(ref_outside_interval = ref_exp != "-" & (ref_prop < prop_lo95 | ref_prop > prop_hi95))
  save_csv(sfs_sum, "sfs_summary.csv")
  # replicate-level summaries of SFS shape: singleton share and distance to the reference SFS
  tvd <- sfs %>% left_join(design[, c("exp_id", "ref_exp")], by = "exp_id") %>%
    left_join(refp, by = c("ref_exp", "bin")) %>% group_by(exp_id, rep) %>%
    summarise(singleton_prop = prop[bin == 1],
              doubleton_prop = if (any(bin == 2)) prop[bin == 2] else NA_real_,
              TVD_to_ref = if (all(is.na(ref_prop))) 0 else 0.5 * sum(abs(prop - ref_prop)), .groups = "drop")
  sfs_tests <- tvd %>% pivot_longer(c(singleton_prop, doubleton_prop, TVD_to_ref), names_to = "metric", values_to = "value") %>%
    compare_levels("metric")
  save_csv(sfs_tests, "sfs_tests.csv")
  # one page per panel (Fig. 3 replacement); counts version answers R1's line-207 comment
  for (what in c("prop", "count")) {
    pdf(file.path(OUT, sprintf("fig_sfs_%s.pdf", what)), width = 11, height = 6)
    for (pn in unique(design$panel)) {
      dd <- sfs_sum %>% filter(panel == pn); if (!nrow(dd)) next
      dd$cov_label <- factor(dd$cov_label, levels = lvl(design[design$panel == pn, ]))
      p <- ggplot(dd, aes(factor(bin), .data[[paste0(what, "_mean")]], fill = cov_label)) +
        geom_col(position = position_dodge(0.85), width = 0.8) +
        geom_errorbar(aes(ymin = .data[[paste0(what, "_lo95")]], ymax = .data[[paste0(what, "_hi95")]]),
                      position = position_dodge(0.85), width = 0.3, linewidth = 0.3) +
        scale_fill_viridis_d(end = 0.9, direction = -1) + theme_classic(base_size = 13) +
        labs(title = pn, x = "Minor allele count (folded)", fill = "Coverage",
             y = if (what == "prop") "Proportion of SNPs" else "Expected number of sites",
             caption = "Bars: mean of replicates; error bars: 2.5-97.5% across replicates; first level = full data (single run)")
      print(p)
    }
    dev.off()
  }
}

# ---- 3. thetas -------------------------------------------------------------
read_pestPG <- function(f) {
  h <- strsplit(readLines(f, n = 1), "\t")[[1]]
  d <- read.delim(f, header = FALSE, skip = 1, stringsAsFactors = FALSE)
  names(d) <- c("info", h[-1])[seq_len(ncol(d))]; d
}
th_chr <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
  f <- file.path(jobs$dir[i], "theta_chr.pestPG"); if (!file.exists(f)) return(NULL)
  d <- read_pestPG(f)
  data.frame(exp_id = jobs$exp_id[i], rep = jobs$rep[i], nSites = sum(d$nSites),
             thetaW_per_site = sum(d$tW) / sum(d$nSites), thetaPi_per_site = sum(d$tP) / sum(d$nSites),
             TajimaD = if (nrow(d) == 1) d$Tajima else NA_real_)
}))
if (!is.null(th_chr)) {
  save_csv(th_chr, "theta_chr_replicates.csv")
  th_long <- th_chr %>% pivot_longer(c(nSites, thetaW_per_site, thetaPi_per_site, TajimaD), names_to = "metric", values_to = "value")
  theta_tests <- compare_levels(th_long, "metric"); save_csv(theta_tests, "theta_tests.csv")
  dd <- fac_cov(merge(th_long, design[, c("exp_id", "panel", "cov_label")], by = "exp_id"))
  p <- ggplot(dd %>% filter(rep > 0), aes(cov_label, value)) +
    geom_boxplot(outlier.shape = NA, fill = "grey90") + geom_jitter(width = 0.15, size = 0.8, alpha = 0.6) +
    geom_point(data = dd %>% filter(rep == 0), colour = "red", size = 2.5, shape = 18) +
    facet_grid(metric ~ panel, scales = "free") + theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Coverage", y = NULL, caption = "Points: one value per downsampling replicate (chromosome-wide, per site); red diamond: full-coverage reference")
  pdf_or_skip(p, "fig_theta_replicates.pdf", 14, 10)

  # window-level agreement with the reference (non-overlapping windows)
  win <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
    f <- file.path(jobs$dir[i], "theta_nonoverlap.pestPG"); if (!file.exists(f)) return(NULL)
    d <- read_pestPG(f)
    data.frame(exp_id = jobs$exp_id[i], rep = jobs$rep[i], Chr = d$Chr, WinCenter = d$WinCenter, nSites = d$nSites,
               thetaW = d$tW / pmax(d$nSites, 1), thetaPi = d$tP / pmax(d$nSites, 1), TajimaD = d$Tajima)
  }))
  if (!is.null(win)) {
    win <- left_join(win, design[, c("exp_id", "ref_exp")], by = "exp_id")
    refw <- win %>% filter(rep == 0, nSites >= MIN_SITE_FRAC * THETA_WIN) %>%
      select(ref_exp = exp_id, Chr, WinCenter, r_thetaW = thetaW, r_thetaPi = thetaPi, r_TajimaD = TajimaD)
    wj <- inner_join(win %>% filter(rep > 0), refw, by = c("ref_exp", "Chr", "WinCenter"))
    wsum <- wj %>% group_by(exp_id, rep) %>% summarise(
      n_windows = n(),
      rho_thetaW = suppressWarnings(cor(thetaW, r_thetaW, method = "spearman", use = "complete.obs")),
      rho_thetaPi = suppressWarnings(cor(thetaPi, r_thetaPi, method = "spearman", use = "complete.obs")),
      rho_TajimaD = suppressWarnings(cor(TajimaD, r_TajimaD, method = "spearman", use = "complete.obs")),
      median_diff_thetaW = median(thetaW - r_thetaW, na.rm = TRUE),
      median_diff_thetaPi = median(thetaPi - r_thetaPi, na.rm = TRUE),
      median_diff_TajimaD = median(TajimaD - r_TajimaD, na.rm = TRUE), .groups = "drop")
    wtab <- wsum %>% pivot_longer(-c(exp_id, rep), names_to = "metric", values_to = "value") %>%
      left_join(design[, c("exp_id", "panel", "cov_label", "order")], by = "exp_id") %>%
      group_by(metric, panel, exp_id, cov_label, order) %>%
      summarise(n_rep = n(), median = median(value, na.rm = TRUE), lo95 = qlo(value), hi95 = qhi(value), .groups = "drop") %>%
      arrange(metric, order) %>% select(-order)
    save_csv(wtab, "theta_window_summary.csv")
  }
  # Tajima's D profile: reference vs replicate band (sliding windows)
  sl <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
    f <- file.path(jobs$dir[i], "theta_sliding.pestPG"); if (!file.exists(f)) return(NULL)
    d <- read_pestPG(f); data.frame(exp_id = jobs$exp_id[i], rep = jobs$rep[i], WinCenter = d$WinCenter, TajimaD = d$Tajima)
  }))
  if (!is.null(sl)) {
    band <- sl %>% filter(rep > 0) %>% group_by(exp_id, WinCenter) %>%
      summarise(med = median(TajimaD, na.rm = TRUE), lo = qlo(TajimaD), hi = qhi(TajimaD), .groups = "drop") %>%
      left_join(design[, c("exp_id", "panel", "cov_label", "ref_exp")], by = "exp_id")
    refl <- sl %>% filter(rep == 0) %>% select(ref_exp = exp_id, WinCenter, ref = TajimaD)
    band <- fac_cov(left_join(band, refl, by = c("ref_exp", "WinCenter")))
    p <- ggplot(band, aes(WinCenter / 1e6)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "steelblue", alpha = 0.3) +
      geom_line(aes(y = med), colour = "steelblue", linewidth = 0.3) +
      geom_line(aes(y = ref), colour = "black", linewidth = 0.2, alpha = 0.7) +
      facet_wrap(~ panel + cov_label, ncol = 2) + theme_bw(base_size = 10) +
      labs(x = "Position (Mb)", y = "Tajima's D", caption = "Black: full-coverage reference; blue: replicate median and 95% band")
    pdf_or_skip(p, "fig_tajima_profile.pdf", 12, 2 + 1.6 * ceiling(length(unique(band$exp_id)) / 2))
  }
}

# ---- 4. FST ---------------------------------------------------------------
read_fst_win <- function(f) {
  d <- read.table(f, header = FALSE, skip = 1, stringsAsFactors = FALSE)
  names(d)[1:5] <- c("region", "chr", "midPos", "Nsites", "Fst"); d
}
fst_files <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
  g <- list.files(jobs$dir[i], pattern = "\\.global\\.txt$")
  if (!length(g)) return(NULL)
  data.frame(exp_id = jobs$exp_id[i], rep = jobs$rep[i], dir = jobs$dir[i], comparison = sub("\\.global\\.txt$", "", g))
}))
if (!is.null(fst_files)) {
  fst_rows <- lapply(seq_len(nrow(fst_files)), function(i) {
    x <- fst_files[i, ]; pre <- file.path(x$dir, x$comparison)
    gl <- readLines(paste0(pre, ".global.txt")); gl <- gl[nzchar(trimws(gl))]
    # 'realSFS fst stats' prints "<unweighted> <weighted>" (older versions: "FST.Unweight[nObs:N]:x Fst.Weight:y")
    nums <- as.numeric(regmatches(gl[length(gl)], gregexpr("-?[0-9]*\\.?[0-9]+(e-?[0-9]+)?", gl[length(gl)]))[[1]])
    w <- read_fst_win(paste0(pre, ".nonoverlap.txt"))
    list(meta = x, global_unweighted = nums[length(nums) - 1], global_weighted = nums[length(nums)], win = w)
  })
  ref_of <- setNames(design$ref_exp, design$exp_id)
  key <- function(e, r, c) paste(e, r, c)
  idx <- setNames(seq_along(fst_rows), sapply(fst_rows, function(z) key(z$meta$exp_id, z$meta$rep, z$meta$comparison)))
  fst_rep <- do.call(rbind, lapply(fst_rows, function(z) {
    w <- z$win; e <- z$meta$exp_id; r <- z$meta$rep; cmp <- z$meta$comparison
    out <- data.frame(exp_id = e, rep = r, comparison = cmp,
                      global_weighted = z$global_weighted, global_unweighted = z$global_unweighted,
                      mean_window = mean(w$Fst, na.rm = TRUE),
                      peak_max = suppressWarnings(max(w$Fst[w$midPos >= PEAK[1] & w$midPos <= PEAK[2]], na.rm = TRUE)),
                      max_window_in_peak = { m <- w$midPos[which.max(w$Fst)]; m >= PEAK[1] & m <= PEAK[2] },
                      rho_to_ref = NA_real_, top_recall = NA_real_)
    re <- if (r == 0) e else ref_of[[e]]
    j <- idx[key(re, 0, cmp)]
    if (r > 0 && !is.na(j)) {
      rw <- fst_rows[[j]]$win; rw <- rw[rw$Nsites >= MIN_SITE_FRAC * max(rw$Nsites), ]
      m <- inner_join(rw[, c("chr", "midPos", "Fst")], w[, c("chr", "midPos", "Fst")], by = c("chr", "midPos"), suffix = c(".ref", ".rep"))
      k <- max(1, round(TOP_FRAC * nrow(m)))
      out$rho_to_ref <- suppressWarnings(cor(m$Fst.ref, m$Fst.rep, method = "spearman", use = "complete.obs"))
      out$top_recall <- length(intersect(order(-m$Fst.ref)[1:k], order(-m$Fst.rep)[1:k])) / k
    }
    out
  }))
  save_csv(fst_rep, "fst_replicates.csv")
  fl <- fst_rep %>% mutate(max_window_in_peak = as.numeric(max_window_in_peak)) %>%
    pivot_longer(c(global_weighted, mean_window, peak_max, max_window_in_peak, rho_to_ref, top_recall),
                 names_to = "metric", values_to = "value")
  fst_tests <- compare_levels(fl, c("comparison", "metric")); save_csv(fst_tests, "fst_tests.csv")
  dd <- fac_cov(merge(fl, design[, c("exp_id", "panel", "cov_label")], by = "exp_id")) %>%
    filter(metric %in% c("global_weighted", "peak_max", "rho_to_ref", "top_recall"))
  p <- ggplot(dd %>% filter(rep > 0), aes(cov_label, value)) + geom_boxplot(outlier.shape = NA, fill = "grey90") +
    geom_jitter(width = 0.15, size = 0.7, alpha = 0.6) +
    geom_point(data = dd %>% filter(rep == 0), colour = "red", shape = 18, size = 2.5) +
    facet_grid(metric ~ comparison, scales = "free_y") + theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Coverage", y = NULL, caption = sprintf("top_recall: share of the reference top %g%% windows also in the replicate's top %g%%; rho_to_ref: Spearman correlation of window FST with the reference", 100 * TOP_FRAC, 100 * TOP_FRAC))
  pdf_or_skip(p, "fig_fst_metrics.pdf", 13, 10)
  # sliding-window profile with replicate band
  prof <- do.call(rbind, lapply(seq_len(nrow(fst_files)), function(i) {
    x <- fst_files[i, ]; w <- read_fst_win(file.path(x$dir, paste0(x$comparison, ".sliding.txt")))
    data.frame(exp_id = x$exp_id, rep = x$rep, comparison = x$comparison, midPos = w$midPos, Fst = w$Fst)
  }))
  band <- prof %>% filter(rep > 0) %>% group_by(exp_id, comparison, midPos) %>%
    summarise(med = median(Fst, na.rm = TRUE), lo = qlo(Fst), hi = qhi(Fst), .groups = "drop") %>%
    left_join(design[, c("exp_id", "cov_label", "ref_exp")], by = "exp_id")
  refl <- prof %>% filter(rep == 0) %>% select(ref_exp = exp_id, comparison, midPos, ref = Fst)
  band <- fac_cov(left_join(band, refl, by = c("ref_exp", "comparison", "midPos")))
  for (cmp in unique(band$comparison)) {
    b <- band %>% filter(comparison == cmp)
    p <- ggplot(b, aes(midPos / 1e6)) + annotate("rect", xmin = PEAK[1] / 1e6, xmax = PEAK[2] / 1e6, ymin = -Inf, ymax = Inf, alpha = 0.08) +
      geom_line(aes(y = ref), colour = "black", linewidth = 0.25) +
      geom_ribbon(aes(ymin = lo, ymax = hi), fill = "darkorange", alpha = 0.35) +
      geom_line(aes(y = med), colour = "darkorange3", linewidth = 0.3) +
      facet_wrap(~cov_label, ncol = 1) + theme_bw(base_size = 10) +
      labs(x = "Position (Mb)", y = expression(F[ST]), title = cmp,
           caption = "Black: full-coverage reference; orange: replicate median and 95% band; shaded: peak region")
    pdf_or_skip(p, sprintf("fig_fst_profile_%s.pdf", cmp), 10, 1.5 + 1.8 * length(unique(b$cov_label)))
  }
}

# ---- 5. PCA ------------------------------------------------------------------
lists_dir <- file.path(WORKDIR, "lists")
pop_of <- setNames(rep(NA_character_, 0), character(0))
for (g in GROUP_LISTS) {
  f <- file.path(lists_dir, paste0(g, ".list")); if (!file.exists(f)) next
  s <- sub("\\.bam$", "", basename(readLines(f))); s <- s[!s %in% names(pop_of)]
  pop_of <- c(pop_of, setNames(rep(g, length(s)), s))
}
procrustes <- function(X, Y) {   # rotate/scale Y onto X; returns r and aligned Y
  Xc <- scale(X, scale = FALSE); Yc <- scale(Y, scale = FALSE)
  nx <- sqrt(sum(Xc^2)); ny <- sqrt(sum(Yc^2))
  s <- svd(t(Xc / nx) %*% (Yc / ny)); R <- s$v %*% t(s$u)
  list(r = sum(s$d), Y = (Yc / ny) %*% R * nx + matrix(colMeans(X), nrow(Y), 2, byrow = TRUE))
}
disp <- function(P) mean(sqrt(rowSums(sweep(P, 2, colMeans(P))^2)))
pca_files <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
  g <- list.files(jobs$dir[i], pattern = "^pca_.*\\.cov$"); if (!length(g)) return(NULL)
  data.frame(exp_id = jobs$exp_id[i], rep = jobs$rep[i], dir = jobs$dir[i], spec = sub("\\.cov$", "", g))
}))
if (!is.null(pca_files)) {
  pcs <- lapply(seq_len(nrow(pca_files)), function(i) {
    x <- pca_files[i, ]
    C <- as.matrix(read.table(file.path(x$dir, paste0(x$spec, ".cov"))))
    s <- read.delim(file.path(x$dir, paste0(x$spec, ".samples.tsv")), stringsAsFactors = FALSE)
    e <- eigen(C, symmetric = TRUE)
    s$PC1 <- e$vectors[, 1]; s$PC2 <- e$vectors[, 2]
    s$pop <- ifelse(s$sample %in% names(pop_of), pop_of[s$sample], s$list)
    list(meta = x, s = s, ve = e$values[1:2] / sum(e$values))
  })
  names(pcs) <- sapply(pcs, function(z) paste(z$meta$exp_id, z$meta$rep, z$meta$spec))
  ref_of <- setNames(design$ref_exp, design$exp_id)
  overlay <- list()
  pca_rep <- do.call(rbind, lapply(pcs, function(z) {
    s <- z$s; e <- z$meta$exp_id; r <- z$meta$rep; sp <- z$meta$spec
    P <- as.matrix(s[, c("PC1", "PC2")])
    cent <- sapply(split(seq_len(nrow(s)), s$pop), function(ix) colMeans(P[ix, , drop = FALSE]))
    sep <- if (ncol(cent) > 1) mean(dist(t(cent))) else NA_real_
    ds <- s$role == "downsampled"
    # dispersion of the downsampled individuals, relative to between-population separation (scale-free)
    rel_disp <- if (sum(ds) > 1) mean(sapply(split(which(ds), s$pop[ds]), function(ix) if (length(ix) > 1) disp(P[ix, , drop = FALSE]) else NA), na.rm = TRUE) / sep else NA_real_
    # distance of each downsampled individual to the overall centre vs its depth (shrinkage toward the mean)
    rho_depth_centre <- if (sum(ds) > 3) suppressWarnings(cor(s$meandepth[ds], sqrt(rowSums(sweep(P[ds, , drop = FALSE], 2, colMeans(P))^2)), method = "spearman")) else NA_real_
    # clustering by depth: |correlation of depth with PC1 / PC2| across ALL individuals
    rho_depth_PC1 <- suppressWarnings(abs(cor(s$meandepth, P[, 1], method = "spearman")))
    rho_depth_PC2 <- suppressWarnings(abs(cor(s$meandepth, P[, 2], method = "spearman")))
    # within-population depth split (WithinMix rows): separation of downsampled vs fixed individuals
    role_sep <- if (sum(ds) > 1 && sum(s$role == "fixed") > 1) {
      cr <- rbind(colMeans(P[ds, , drop = FALSE]), colMeans(P[s$role == "fixed", , drop = FALSE]))
      sqrt(sum((cr[1, ] - cr[2, ])^2)) / mean(c(disp(P[ds, , drop = FALSE]), disp(P[s$role == "fixed", , drop = FALSE])))
    } else NA_real_
    procr_r <- NA_real_
    re <- if (r == 0) e else ref_of[[e]]
    rz <- pcs[[paste(re, 0, sp)]]
    if (!is.null(rz)) {
      m <- match(s$sample, rz$s$sample)
      if (all(!is.na(m))) {
        X <- as.matrix(rz$s[m, c("PC1", "PC2")]); pr <- procrustes(X, P); procr_r <- pr$r
        overlay[[length(overlay) + 1]] <<- data.frame(exp_id = e, rep = r, spec = sp, sample = s$sample, pop = s$pop,
                                                      role = s$role, A1 = pr$Y[, 1], A2 = pr$Y[, 2])
        # role separation in the reference for the same individuals (baseline for WithinMix)
        if (!is.na(role_sep) && r > 0) {
          rd <- s$role == "downsampled"; rf <- s$role == "fixed"
          cr <- rbind(colMeans(X[rd, , drop = FALSE]), colMeans(X[rf, , drop = FALSE]))
          attr(role_sep, "ref") <- sqrt(sum((cr[1, ] - cr[2, ])^2)) / mean(c(disp(X[rd, , drop = FALSE]), disp(X[rf, , drop = FALSE])))
        }
      }
    }
    data.frame(exp_id = e, rep = r, spec = sp, varexp_PC1 = z$ve[1], varexp_PC2 = z$ve[2],
               procrustes_r_to_ref = procr_r, rel_dispersion_downsampled = rel_disp,
               rho_depth_vs_dist_to_centre = rho_depth_centre, abs_rho_depth_PC1 = rho_depth_PC1,
               abs_rho_depth_PC2 = rho_depth_PC2, depth_split_index = role_sep,
               depth_split_index_ref = if (is.null(attr(role_sep, "ref"))) NA_real_ else attr(role_sep, "ref"))
  }))
  save_csv(pca_rep, "pca_replicates.csv")
  pl <- pca_rep %>% pivot_longer(-c(exp_id, rep, spec), names_to = "metric", values_to = "value")
  pca_tests <- compare_levels(pl, c("spec", "metric")); save_csv(pca_tests, "pca_tests.csv")
  dd <- fac_cov(merge(pl, design[, c("exp_id", "panel", "cov_label")], by = "exp_id")) %>%
    filter(metric %in% c("procrustes_r_to_ref", "rel_dispersion_downsampled", "abs_rho_depth_PC1", "depth_split_index"))
  p <- ggplot(dd %>% filter(rep > 0), aes(cov_label, value)) + geom_boxplot(outlier.shape = NA, fill = "grey90") +
    geom_jitter(width = 0.15, size = 0.7, alpha = 0.6) +
    geom_point(data = dd %>% filter(rep == 0), colour = "red", shape = 18, size = 2.5) +
    facet_grid(metric ~ panel + spec, scales = "free") + theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(x = "Coverage", y = NULL)
  pdf_or_skip(p, "fig_pca_metrics.pdf", 15, 10)
  if (length(overlay)) {
    ov <- fac_cov(merge(do.call(rbind, overlay), design[, c("exp_id", "panel", "cov_label")], by = "exp_id"))
    for (pn in unique(ov$panel)) for (sp in unique(ov$spec[ov$panel == pn])) {
      o <- ov %>% filter(panel == pn, spec == sp); if (!any(o$rep > 0)) next
      p <- ggplot(o %>% filter(rep > 0), aes(A1, A2, colour = pop)) + geom_point(size = 0.6, alpha = 0.35) +
        geom_point(data = ov %>% filter(rep == 0, spec == sp, exp_id %in% design$ref_exp[design$exp_id %in% o$exp_id]) %>%
                     select(-cov_label), shape = 21, size = 2.5, colour = "black", aes(fill = pop)) +
        facet_wrap(~cov_label) + theme_bw(base_size = 10) +
        labs(x = "PC1 (aligned to reference)", y = "PC2 (aligned to reference)", colour = "Population", fill = "Population",
             title = paste(pn, sp), caption = "Large outlined points: full-coverage reference; small points: all replicates after Procrustes alignment")
      pdf_or_skip(p, sprintf("fig_pca_overlay_%s_%s.pdf", pn, sp), 11, 8)
    }
  }
}

# ---- 6. Admixture (NGSadmix, K = 2, on the PCA beagle files) -------------------
adm_files <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
  g <- list.files(jobs$dir[i], pattern = "^pca_.*\\.admix\\.qopt$"); if (!length(g)) return(NULL)
  data.frame(exp_id = jobs$exp_id[i], rep = jobs$rep[i], dir = jobs$dir[i], spec = sub("\\.admix\\.qopt$", "", g))
}))
if (!is.null(adm_files)) {
  split_index <- function(q, g) {   # |difference in mean ancestry between two groups|: 0 = no split, 1 = perfect split
    u <- unique(g); if (length(u) != 2) return(NA_real_)
    abs(mean(q[g == u[1]]) - mean(q[g == u[2]]))
  }
  misassigned <- function(q, g) {   # share of individuals not in their group's majority cluster
    u <- unique(g); if (length(u) != 2) return(NA_real_)
    major <- q > 0.5; maj_g <- tapply(major, g, function(x) mean(x) > 0.5)
    if (maj_g[[u[1]]] == maj_g[[u[2]]]) return(1)   # both groups in the same cluster: split lost
    mean(major != maj_g[g])
  }
  adm_rep <- do.call(rbind, lapply(seq_len(nrow(adm_files)), function(i) {
    x <- adm_files[i, ]
    Q <- as.matrix(read.table(file.path(x$dir, paste0(x$spec, ".admix.qopt"))))
    s <- read.delim(file.path(x$dir, paste0(x$spec, ".samples.tsv")), stringsAsFactors = FALSE)
    s$pop <- ifelse(s$sample %in% names(pop_of), pop_of[s$sample], s$list)
    region <- ifelse(s$pop %in% c("eurhigh", "eurlow"), "Europe", "Iran")
    grp <- if (length(unique(region)) == 2) region else s$pop   # Europe vs Iran, else Dargaz vs Ortokand
    q <- Q[, 1]
    data.frame(exp_id = x$exp_id, rep = x$rep, spec = x$spec,
               admix_split_index = split_index(q, grp),
               admix_misassigned = misassigned(q, grp),
               admix_depth_split = if (any(s$role == "fixed") && any(s$role == "downsampled")) split_index(q, s$role) else NA_real_)
  }))
  save_csv(adm_rep, "admix_replicates.csv")
  al <- adm_rep %>% pivot_longer(-c(exp_id, rep, spec), names_to = "metric", values_to = "value")
  admix_tests <- compare_levels(al, c("spec", "metric")); save_csv(admix_tests, "admix_tests.csv")
  dd <- fac_cov(merge(al, design[, c("exp_id", "panel", "cov_label")], by = "exp_id"))
  p <- ggplot(dd %>% filter(rep > 0), aes(cov_label, value)) + geom_boxplot(outlier.shape = NA, fill = "grey90") +
    geom_jitter(width = 0.15, height = 0, size = 0.7, alpha = 0.6) +
    geom_point(data = dd %>% filter(rep == 0), colour = "red", shape = 18, size = 2.5) +
    facet_grid(metric ~ panel + spec, scales = "free") + theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Coverage", y = NULL, caption = "admix_split_index: |difference in mean K=2 ancestry between the two groups| (1 = perfect split); red diamond: full-coverage reference")
  pdf_or_skip(p, "fig_admix_metrics.pdf", 15, 8)
}
cat("summary written to", OUT, "\n")
