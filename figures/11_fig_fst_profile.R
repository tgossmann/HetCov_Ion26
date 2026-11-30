#!/usr/bin/env Rscript
# 11_fig_fst_profile.R [RESULTS_DIR] [DESIGN] [COMPARISON] [LEVELS]
# Fig. 5a (Reviewer 1, lines 275 and 286): sliding-window F_ST along chr1 after downsampling,
# full-coverage reference vs the median and 95% band of 100 replicates, one panel per level.
#   RESULTS_DIR  default run/results
#   DESIGN       default pipeline/design.tsv
#   COMPARISON   default fst_vs_EurHigh_ref   (intermedius vs Europe high; files <comparison>.sliding.txt)
#   LEVELS       default Int_4.4x,Int_2.2x,Int_1.1x,Int_0.22x
# Output: RESULTS_DIR/../summary/paper_figs/fig5a_fst_profile.pdf/.png and fig5a_fst_profile_band.csv
suppressMessages({ library(ggplot2); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
RES    <- if (length(args) >= 1) args[1] else "run/results"
DESIGN <- if (length(args) >= 2) args[2] else "pipeline/design.tsv"
CMP    <- if (length(args) >= 3) args[3] else "fst_vs_EurHigh_ref"
LEVELS <- if (length(args) >= 4) strsplit(args[4], ",")[[1]] else c("Int_4.4x", "Int_2.2x", "Int_1.1x", "Int_0.22x")
OUT <- file.path(dirname(RES), "summary", "paper_figs"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
PEAK <- c(50e6, 80e6)

design <- read.delim(DESIGN, stringsAsFactors = FALSE, check.names = FALSE)
read_win <- function(f) {
  d <- read.table(f, header = FALSE, skip = 1, stringsAsFactors = FALSE)
  names(d)[1:5] <- c("region", "chr", "midPos", "Nsites", "Fst"); d[, c("midPos", "Fst")]
}
ref_exp <- unique(design$ref_exp[design$exp_id %in% LEVELS]); stopifnot(length(ref_exp) == 1)
ref <- read_win(file.path(RES, ref_exp, "rep0", paste0(CMP, ".sliding.txt"))) %>% rename(ref = Fst)

band <- bind_rows(lapply(LEVELS, function(e) {
  reps <- list.files(file.path(RES, e), pattern = "^rep[0-9]+$")
  reps <- reps[reps != "rep0"]
  fs <- file.path(RES, e, reps, paste0(CMP, ".sliding.txt")); fs <- fs[file.exists(fs)]
  if (!length(fs)) { message("no files for ", e); return(NULL) }
  x <- bind_rows(lapply(fs, read_win))
  cat(sprintf("%s: %d replicates\n", e, length(fs)))
  x %>% group_by(midPos) %>%
    summarise(med = median(Fst, na.rm = TRUE), lo = quantile(Fst, 0.025, na.rm = TRUE),
              hi = quantile(Fst, 0.975, na.rm = TRUE), n = n(), .groups = "drop") %>%
    mutate(exp_id = e)
})) %>% left_join(ref, by = "midPos") %>% left_join(design[, c("exp_id", "cov_label")], by = "exp_id")

full_lab <- design$cov_label[design$exp_id == ref_exp]
band$lab <- factor(paste0(band$cov_label, " (", 100 * as.numeric(sub(".*:", "", design$downsample[match(band$exp_id, design$exp_id)])), "% of reads)"),
                   levels = unique(paste0(design$cov_label[match(LEVELS, design$exp_id)], " (",
                                          100 * as.numeric(sub(".*:", "", design$downsample[match(LEVELS, design$exp_id)])), "% of reads)")))
write.csv(band, file.path(OUT, "fig5a_fst_profile_band.csv"), row.names = FALSE)

p <- ggplot(band, aes(midPos / 1e6)) +
  annotate("rect", xmin = PEAK[1] / 1e6, xmax = PEAK[2] / 1e6, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#E69F00", alpha = 0.45) +
  geom_line(aes(y = ref), colour = "black", linewidth = 0.25) +
  geom_line(aes(y = med), colour = "#B35900", linewidth = 0.3) +
  facet_wrap(~lab, ncol = 1, strip.position = "top") +
  labs(x = "Position on chromosome 1 (Mb)", y = expression(F[ST] ~ "(50-kb windows, 10-kb steps)"),
       caption = paste0("Black: full coverage (", full_lab, "); orange: median and 95% band of the replicates; grey: peak region 50-80 Mb")) +
  theme_classic(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey93", colour = NA), strip.text = element_text(face = "bold", hjust = 0))
for (ext in c("pdf", "png")) ggsave(file.path(OUT, paste0("fig5a_fst_profile.", ext)), p, width = 10, height = 1.2 + 1.9 * length(LEVELS), dpi = 300)
cat("wrote", file.path(OUT, "fig5a_fst_profile"), "(.pdf, .png, _band.csv)\n")
