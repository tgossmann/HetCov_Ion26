#!/usr/bin/env Rscript
# 10_fig_theta.R [TABLE_DIR] [DESIGN]
# Clearer version of fig2_theta_tajima: each population column shows only its own coverage levels
# (discrete axis per panel, full coverage first), rows = thetaW, thetaPi, Tajima's D.
# Output: TABLE_DIR/../paper_figs/fig2_theta_tajima_v2.pdf/.png
suppressMessages({ library(ggplot2); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
TAB    <- if (length(args) >= 1) args[1] else "run/summary/tables"
DESIGN <- if (length(args) >= 2) args[2] else "design.tsv"
OUT <- file.path(dirname(TAB), "paper_figs"); dir.create(OUT, showWarnings = FALSE)
cov_num <- function(x) as.numeric(sub("^([0-9.]+)x.*$", "\\1", x))
PANEL_LAB <- c(EurHigh = "Europe high (full 55x)", EurLow = "Europe low (full 7x)", Intermedius = "P. m. intermedius (full 22x)")
MET <- c(thetaW_per_site = "theta[W]~per~site", thetaPi_per_site = "theta[pi]~per~site", TajimaD = "Tajima*\"'s D\"")

design <- read.delim(DESIGN, stringsAsFactors = FALSE)
refs <- design %>% filter(ref_exp == "-", panel %in% names(PANEL_LAB)) %>% transmute(panel, ref_cov = cov_num(cov_label))
th <- read.csv(file.path(TAB, "Theta_summary.csv"), stringsAsFactors = FALSE) %>%
  filter(panel %in% names(PANEL_LAB), metric %in% names(MET)) %>%
  mutate(cov = cov_num(cov_label), full = FALSE)
ref <- th %>% distinct(panel, metric, ref_value) %>% left_join(refs, by = "panel") %>%
  transmute(panel, metric, cov = ref_cov, median = ref_value, lo95 = NA, hi95 = NA, full = TRUE)
d <- bind_rows(th %>% select(panel, metric, cov, median, lo95, hi95, full), ref) %>%
  mutate(xlab = ifelse(full, paste0(cov, "x\nfull"), paste0(cov, "x")))
# global level order: high to low coverage, "full" before a same-valued downsampled level
lv <- d %>% distinct(xlab, cov, full) %>% arrange(desc(cov), desc(full)) %>% pull(xlab)
d$xf <- factor(d$xlab, levels = lv)
d$lab <- factor(paste0("'", PANEL_LAB[d$panel], "'~':'~", MET[d$metric]),
                levels = as.vector(t(outer(MET, paste0("'", PANEL_LAB, "'~':'~"), function(m, p) paste0(p, m)))))
hl <- d %>% filter(full)

p <- ggplot(d, aes(xf, median, group = 1)) +
  geom_hline(data = hl, aes(yintercept = median), linetype = "dashed", colour = "grey55") +
  geom_line(colour = "#0072B2") +
  geom_errorbar(data = d %>% filter(!full), aes(ymin = lo95, ymax = hi95), width = 0, colour = "#0072B2", linewidth = 0.6) +
  geom_point(data = d %>% filter(!full), colour = "#0072B2", size = 2.2) +
  geom_point(data = hl, shape = 18, size = 4, colour = "black") +
  facet_wrap(~lab, ncol = 3, scales = "free", labeller = label_parsed) +
  labs(x = "Mean coverage per individual (only this population downsampled)", y = NULL,
       caption = "Blue: median of 100 replicates with 2.5-97.5% interval; black diamond and dashed line: full coverage") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
        panel.grid.major.y = element_line(colour = "grey92"), panel.spacing.x = unit(1.2, "lines"))
for (ext in c("pdf", "png")) ggsave(file.path(OUT, paste0("fig2_theta_tajima_v2.", ext)), p, width = 11, height = 8.5, dpi = 300)
cat("wrote", file.path(OUT, "fig2_theta_tajima_v2"), "(.pdf, .png)\n")
