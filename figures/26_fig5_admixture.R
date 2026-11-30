# 26_fig5_admixture.R - NGSadmix K = 2 across 100 downsampling replicates
# (all 30 individuals; intermedius downsampled, Europeans at full).
# 1) Fig5a_admixture_replicates: bars = median ancestry per individual
#    over 100 replicates (full coverage = single run), lines = 95% range.
#    Cluster labels of each replicate are matched to the full-coverage run.
# 2) FigS_admixture_separation + csv: share of replicates in which K = 2
#    separates Europe from intermedius (difference in mean ancestry
#    between the two groups > 0.5; independent of cluster labels).
# Run from hetcov_revision.
suppressMessages({ library(ggplot2); library(dplyr) })
RES <- "run/results"
OUT <- "run/summary/paper_figs_same_pipeline"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
SET <- "pca_eurhigh_eurlow"
ALL <- c(Int_11x = "11x", Int_7x = "7x", Int_5.5x = "5.5x",
         Int_4.4x = "4.4x", Int_3.3x = "3.3x", Int_2.2x = "2.2x",
         Int_1.1x = "1.1x", Int_0.22x = "0.22x")
BARS <- c("22x (full)", "2.2x", "1.1x", "0.22x")
ids_of <- function(bl) {
  sub("_.*$", "", sub("\\.bam$", "", basename(readLines(bl))))
}
grp <- function(id) {
  ifelse(grepl("^Z", id), "Intermedius",
         ifelse(grepl("^SRR29", id), "Europe low", "Europe high"))
}
read_q <- function(dir) {
  qf <- file.path(dir, paste0(SET, ".admix.qopt"))
  bl <- file.path(dir, paste0(SET, ".bamlist"))
  if (!file.exists(qf) || !file.exists(bl)) return(NULL)
  q <- as.matrix(read.table(qf))
  list(id = ids_of(bl), q = q[, 1:2])
}
ref <- read_q(file.path(RES, "Int_ref", "rep0"))
if (is.null(ref)) stop("no Int_ref/rep0 admix.qopt")
eur <- !grepl("^Z", ref$id)
if (mean(ref$q[eur, 1]) < mean(ref$q[eur, 2])) ref$q <- ref$q[, 2:1]
sep_of <- function(q) abs(mean(q[eur, 1]) - mean(q[!eur, 1]))
rows <- list(); sepl <- list()
add <- function(lev, r, q) {
  rows[[length(rows) + 1]] <<- data.frame(level = lev, rep = r,
    id = ref$id, qE = q[, 1])
  sepl[[length(sepl) + 1]] <<- data.frame(level = lev, rep = r,
    sep = sep_of(q), asfull = all(abs(q[, 1] - ref$q[, 1]) < 0.5))
}
add("22x (full)", 0, ref$q)
for (ex in names(ALL)) {
  for (r in 1:100) {
    p <- read_q(file.path(RES, ex, paste0("rep", r)))
    if (is.null(p)) next
    m <- match(ref$id, p$id)
    if (anyNA(m)) next
    q <- p$q[m, , drop = FALSE]
    if (sum((q[, 2:1] - ref$q)^2) < sum((q - ref$q)^2)) q <- q[, 2:1]
    add(ALL[[ex]], r, q)
  }
}
rows <- bind_rows(rows); sepl <- bind_rows(sepl)
lvall <- c("22x (full)", unname(ALL))
tab <- sepl %>% group_by(level) %>%
  summarise(n = n(), n_separated = sum(sep > 0.5),
            pct_separated = round(100 * mean(sep > 0.5)),
            n_as_full = sum(sep > 0.5 & asfull),
            median_diff = round(median(sep), 3), .groups = "drop")
tab <- tab[match(lvall, tab$level), ]
write.csv(tab, file.path(OUT, "admixture_separation_by_level.csv"),
          row.names = FALSE)
# --- 1) bar plots: replicates grouped into modes (as in CLUMPAK) ---
rows <- left_join(rows, sepl, by = c("level", "rep"))
rows$mode <- ifelse(rows$sep > 0.5, ifelse(rows$asfull, "A", "B"), "C")
rows$mode[rows$level == "22x (full)"] <- "R"
b <- rows %>% filter(level %in% BARS) %>% group_by(level) %>%
  mutate(ntot = n_distinct(rep)) %>% group_by(level, mode) %>%
  mutate(nrep = n_distinct(rep)) %>%
  group_by(level, mode, nrep, ntot, id) %>%
  summarise(med = median(qE), .groups = "drop") %>%
  filter(mode != "B")
b$key <- paste(b$level, b$mode)
OUTC <- c(A = "as full coverage", B = "other assignment",
          C = "not separated")
OUTC <- c(A = "as full coverage", B = "",
          C = "collapsed:\n2 European outliers\n| all others")
b$lab <- ifelse(b$mode == "R", "Full coverage\n(22x)",
                sprintf("%s\n%d%% of replicates\n%s", b$level,
                        round(100 * b$nrep / b$ntot),
                        OUTC[b$mode]))
ord <- b %>% distinct(level, mode, key, lab) %>%
  arrange(match(level, BARS), mode)
b$key <- factor(b$key, levels = ord$key)
POP <- c("Europe high" = "Europe 55x coverage",
         "Europe low" = "Europe 7x coverage", "Intermedius" = "Intermedius")
idord <- c(ref$id[grepl("^SRR54", ref$id)], ref$id[grepl("^SRR29", ref$id)],
           ref$id[grepl("^Z", ref$id)])
b$id <- factor(b$id, levels = idord)
b$pop <- factor(POP[grp(as.character(b$id))], levels = POP)
long <- bind_rows(
  data.frame(b[, c("key", "id", "pop")], cl = "European cluster", v = b$med),
  data.frame(b[, c("key", "id", "pop")], cl = "Intermedius cluster",
             v = 1 - b$med))
g1 <- ggplot(long, aes(id, v)) +
  geom_col(aes(fill = cl), width = 1, colour = "grey35", linewidth = 0.15,
           position = position_stack(reverse = TRUE)) +
  facet_grid(key ~ pop, scales = "free_x", space = "free_x",
             labeller = labeller(key = setNames(ord$lab, ord$key))) +
  scale_fill_manual(values = c("European cluster" = "#A6CEE3",
                               "Intermedius cluster" = "#B2DF8A"),
                    name = NULL) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Admixture proportions (K = 2)") +
  theme_classic(base_size = 10, base_family = "serif") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                   size = 6.5, colour = "black"),
        axis.text.y = element_text(size = 7, colour = "black"),
        panel.border = element_rect(fill = NA, colour = "black",
                                    linewidth = 0.4),
        strip.background = element_rect(fill = "grey80", colour = "black",
                                         linewidth = 0.4),
        strip.text.x = element_text(face = "bold", size = 10),
        strip.text.y = element_text(angle = 0, size = 8, face = "bold"),
        panel.spacing.x = unit(0, "pt"), panel.spacing.y = unit(6, "pt"),
        legend.position = "bottom")
f1 <- file.path(OUT, "Fig5a_admixture_replicates")
ggsave(paste0(f1, ".pdf"), g1, width = 8, height = 9)
ggsave(paste0(f1, ".png"), g1, width = 8, height = 9, dpi = 300)
# --- 2) share of replicates separating the groups / matching full ---
S1 <- "Europe and intermedius separated"
S2 <- "Same assignment as full coverage"
t2 <- bind_rows(
  data.frame(level = tab$level, what = S1, pct = tab$pct_separated),
  data.frame(level = tab$level, what = S2,
             pct = round(100 * tab$n_as_full / tab$n)))
t2$level <- factor(t2$level, levels = lvall)
g2 <- ggplot(t2, aes(level, pct, colour = what, group = what)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.6) +
  geom_text(data = t2[t2$what == S1, ], aes(label = pct), vjust = -1.1,
            size = 3.2, show.legend = FALSE) +
  geom_text(data = t2[t2$what == S2 & t2$pct != rep(t2$pct[t2$what == S1],
            1), ], aes(label = pct), vjust = 2.1, size = 3.2,
            show.legend = FALSE) +
  scale_colour_manual(values = c("#4A4A4A", "#E6862E"), name = NULL) +
  scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, 25)) +
  labs(x = "Coverage of P. m. intermedius",
       y = "Replicates at K = 2 (%)") +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey90"),
        panel.border = element_rect(fill = NA, colour = "grey75"),
        legend.position = "bottom", legend.direction = "vertical")
f2 <- file.path(OUT, "FigS_admixture_separation")
ggsave(paste0(f2, ".pdf"), g2, width = 6.5, height = 4.8)
ggsave(paste0(f2, ".png"), g2, width = 6.5, height = 4.8, dpi = 300)
cat("wrote", f1, "and", f2, "\n")
print(as.data.frame(tab), row.names = FALSE)
