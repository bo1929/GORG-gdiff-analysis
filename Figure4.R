library(vroom)
library(dplyr)
library(ggplot2)
library(patchwork)
library(cowplot)
library(scales)
library(ggtext)
library(latex2exp)

## ---- a: gene-level distances ----------------------------------------------
genes <- vroom("simulations/gene-level/results-wfmash-comparison/genes-joined-all.tsv.gz", show_col_types = FALSE)

thw <- 0.5
inter <- genes %>%
  filter(included == 1, wf_cov >= thw, is.finite(wf_rate), is.finite(d_gd))
eligible <- genes %>%
  filter(!reason %in% c("shorter_than_window", "no_window_inside"))

cov_wf <- mean(eligible$wf_cov >= thw & is.finite(eligible$wf_rate))
cov_gd <- mean(is.finite(eligible$d_gd))
r_wf <- cor(inter$truth, inter$wf_rate)
r_gd <- cor(inter$truth, inter$d_gd)
lim <- 1.05 * max(c(inter$truth, inter$wf_rate, inter$d_gd), na.rm = TRUE)

p3 <- ggplot() +
  geom_abline() +
  stat_summary_bin(data = inter, aes(x = truth, y = wf_rate, colour = "wfmash"),
                   alpha = 0.85) +
  stat_summary_bin(data = inter, aes(x = truth, y = d_gd, colour = "gdiff"),
                   alpha = 0.85, shape = 17) +
  annotate("text", x = 0.02 * lim, y = 0.90 * lim, hjust = 0,
           colour = "#595622", size = 3.1,
           label = sprintf("wfmash  R = %.4f\ncoverage = %.1f%%", r_wf, 100 * cov_wf)) +
  annotate("text", x = 0.02 * lim, y = 0.7 * lim, hjust = 0,
           colour = "#9D4030", size = 3.1,
           label = sprintf("gdiff   R = %.4f\ncoverage = %.1f%%", r_gd, 100 * cov_gd)) +
  scale_colour_manual(values = c(wfmash = "#595622", gdiff = "#9D4030"), name = NULL) +
  theme_bw() +
  coord_cartesian(xlim = c(0, 0.41), ylim = c(0, 0.41)) +
  labs(x = TeX(r'(Gene $D$)'), y = TeX(r'(Gene $\hat{D}$)'))
p3

## ---- b: running time and peak memory --------------------------------------
res <- vroom("simulations/gene-level/resource-scaling-nt8-10x100.tsv",
             show_col_types = FALSE) %>%
  filter(case %in% c("NxQ", "index_N"), threads == 8) %>%
  mutate(case = recode(case, NxQ = "Query\n10x100", index_N = "Index\n100"),
         peak_gb = peak_rss_mb / 1000)

resource_bars <- function(value, digits, xlab, xlim) {
  ggplot(res, aes(y = case, x = .data[[value]],
                  fill = reorder(tool, -wall_s), group = reorder(tool, -wall_s))) +
    geom_col(width = 0.5, position = position_dodge(width = 0.66),
             aes(colour = reorder(tool, -wall_s))) +
    geom_text(aes(label = round(.data[[value]], digits),
                  colour = reorder(tool, -wall_s)),
              position = position_dodge(width = 0.66), hjust = -0.15,
              size = 3, fontface = "bold", show.legend = FALSE) +
    scale_fill_manual(values = c("#595622", "#9D4030")) +
    scale_colour_manual(values = c("#595622", "#9D4030")) +
    theme_classic() +
    theme(panel.grid.major.x = element_line(colour = "lightgray")) +
    scale_x_continuous(n.breaks = 6) +
    labs(y = "Stage", x = xlab, fill = "Method", colour = "Method") +
    coord_cartesian(xlim = xlim)
}

p1 <- resource_bars("wall_s", 0, "Running time (sec)", c(0, 1800))
p2 <- resource_bars("peak_gb", 3, "Peak memory (GB)", c(0, 5.5))
p1
p2

tm <- plot_grid(
  p1 + theme(legend.position = "none", axis.title.y = element_blank()),
  p2 + theme(legend.position = "none", axis.title.y = element_blank()),
  ncol = 2
)
tm
## ---- c: AG-899-N21 rolling-window distances -------------------------------
query     <- "AG-899-N21"
ref_same  <- "AG-894-M23"
ref_donor <- "AG-893-E15"
contig    <- "AG-899-N21_NODE_6"
p_cap     <- 3        # -log10(p) colour scale cap
floor_d   <- 1e-5     # gdiff estimator floor
hgt       <- c(49276, 52521)  # phnCDEubiE: ubiE_3 start to phnD_2 end

roll <- vroom(
  "results/gdiff-roll/AG-899-N21.tsv.gz",
  delim = "\t", comment = "#", show_col_types = FALSE,
  col_types = vroom::cols(seq = "c", start = "d", end = "d",
                          strand = "c", reference = "c", d = "d")
) %>%
  mutate(
    reference = sub("_contigs\\.fasta$", "", reference),
    d = if_else(is.nan(d), NA_real_, d)
  ) %>%
  filter(reference %in% c(ref_same, ref_donor)) %>%
  mutate(ref = factor(reference, levels = c(ref_same, ref_donor)))

# Null per reference: point mass pi at the estimator floor, gamma above it,
# fitted to every window of the recipient genome for that reference.
fit_hurdle_gamma <- function(d, floor_d) {
  d <- d[is.finite(d)]
  fit <- suppressWarnings(MASS::fitdistr(d[d > floor_d], "gamma"))
  data.frame(pi = mean(d <= floor_d),
             shape = fit$estimate[["shape"]],
             rate  = fit$estimate[["rate"]])
}

null_fit <- roll %>%
  group_by(ref) %>%
  group_modify(~ fit_hurdle_gamma(.x$d, floor_d)) %>%
  ungroup()

roll <- roll %>%
  left_join(null_fit, by = "ref") %>%
  mutate(
    g_floor = pgamma(floor_d, shape = shape, rate = rate),
    g_raw   = pgamma(d, shape = shape, rate = rate),
    g_pos   = pmin(pmax((g_raw - g_floor) / (1 - g_floor), 0), 1),
    lower   = if_else(d <= floor_d, pi, pi + (1 - pi) * g_pos),
    upper   = if_else(d <= floor_d, 1, (1 - pi) * (1 - g_pos)),
    p_two   = pmin(2 * pmin(lower, upper), 1),
    neglogp = pmin(-log10(p_two), p_cap)
  )

d6 <- roll %>%
  filter(seq == contig) %>%
  mutate(
    y = if_else(ref == ref_same, 2, 1),
    mid = (start + end) / 2
  )
contig_len <- max(d6$end)

## ---- c: shared look --------------------------------------------------------
strip_h <- 0.62
y_lim   <- c(0.5, 2.64)
ref_col <- setNames(c("#1B9E77", "#D95F02"), c(ref_same, ref_donor))

# Coloured two-line axis labels replace the point legend.
ref_label <- function(role, ref) {
  col <- ref_col[[ref]]
  sprintf("<span style='color:%s;font-weight:bold'>%s</span><br><span style='color:%s;font-weight:bold'>%s</span>",
          col, role, col, ref)
}
lab_same  <- ref_label("same species", ref_same)
lab_donor <- ref_label("donor", ref_donor)

# gdiff-detect regions (boxes drawn below the distance points).
map_regions <- read.delim("results/gdiff-detect-phnCDEubiE.tsv", sep = "\t") %>%
  mutate(ref = factor(reference, levels = c(ref_same, ref_donor)),
         y = if_else(reference == ref_same, 0.392, 0.373),
         h = 0.013)

x_breaks <- seq(0, floor(contig_len / 10000) * 10000, by = 20000)
x_scale <- scale_x_continuous(
  breaks = x_breaks, labels = x_breaks / 1000,
  limits = c(0, contig_len), expand = expansion(mult = c(0.005, 0.005))
)

theme_roll <- theme_classic(base_size = 8.5) +
  theme(
    axis.text         = element_text(size = 10.2, colour = "grey15"),
    axis.title        = element_text(size = 11, colour = "grey10"),
    axis.line         = element_line(linewidth = 0.45, colour = "grey20"),
    axis.ticks        = element_line(linewidth = 0.4, colour = "grey20"),
    axis.ticks.length = unit(2.0, "pt"),
    panel.grid        = element_blank(),
    plot.margin       = margin(2, 2, 0, 2),
    plot.background   = element_rect(fill = "white", colour = NA)
  )

## ---- c: top strip, -log10(p) ----------------------------------------------
p_heat <- ggplot(d6) +
  annotate("rect", xmin = hgt[1], xmax = hgt[2], ymin = y_lim[1], ymax = 2.32,
           fill = "grey20", alpha = 0.055) +
  geom_rect(
    aes(xmin = start, xmax = end, ymin = y - strip_h / 2, ymax = y + strip_h / 2,
        fill = neglogp),
    colour = NA, linewidth = 0
  ) +
  annotate("segment", x = hgt[1], xend = hgt[1], y = y_lim[1], yend = 2.34,
           linetype = "22", linewidth = 0.28, colour = "grey25") +
  annotate("segment", x = hgt[2], xend = hgt[2], y = y_lim[1], yend = 2.34,
           linetype = "22", linewidth = 0.28, colour = "grey25") +
  annotate("text", x = mean(hgt), y = 2.39, label = "phnCDEubiE",
           size = 2.8, colour = "grey15", vjust = 0, fontface = "italic") +
  scale_fill_viridis_c(
    expression(-log[10](italic(p))),
    option = "viridis", direction = -1,
    limits = c(0, p_cap), oob = squish, na.value = "white",
    breaks = c(1, 2, 3),
    guide = guide_colorbar(
      title.position = "top", title.hjust = 0,
      barwidth = unit(0.10, "in"), barheight = unit(0.62, "in"),
      ticks.colour = "grey20", ticks.linewidth = 0.3,
      frame.colour = NA
    )
  ) +
  scale_y_continuous(
    breaks = c(1, 2),
    labels = c(lab_donor, lab_same),
    limits = y_lim, expand = c(0, 0)
  ) +
  x_scale +
  labs(x = NULL, y = NULL) +
  theme_roll +
  theme(
    axis.line.x      = element_blank(),
    axis.ticks.x     = element_blank(),
    axis.text.x      = element_blank(),
    axis.text.y      = ggtext::element_markdown(size = 10.2, lineheight = 0.9, hjust = 1),
    axis.ticks.y     = element_blank(),
    axis.title.y     = element_blank(),
    legend.position  = "right",
    legend.title     = element_text(size = 10, margin = margin(b = 7)),
    legend.text      = element_text(size = 9.5),
    legend.margin    = margin(0, 0, 0, 2),
    plot.margin      = margin(5, 2, 0, 2)
  )

## ---- c: roll distances, one point per 500-bp window -----------------------
p_dist <- ggplot(filter(d6, is.finite(d))) +
  annotate("rect", xmin = hgt[1], xmax = hgt[2], ymin = -Inf, ymax = Inf,
           fill = "grey20", alpha = 0.055) +
  geom_point(
    aes(x = mid, y = d, colour = ref),
    size = 1.15, alpha = 0.75, shape = 16, stroke = 0
  ) +
  geom_vline(xintercept = hgt, linetype = "22", linewidth = 0.28, colour = "grey25") +
  geom_rect(
    data = map_regions,
    aes(xmin = start, xmax = end, ymin = y - h / 2, ymax = y + h / 2, fill = ref),
    inherit.aes = FALSE, colour = NA, alpha = 0.9
  ) +
  scale_colour_manual(values = ref_col, name = NULL, guide = "none") +
  scale_fill_manual(values = ref_col, guide = "none") +
  scale_y_continuous(
    limits = c(0, 0.40), breaks = c(0, 0.1, 0.2, 0.3),
    expand = expansion(mult = c(0.015, 0.02))
  ) +
  x_scale +
  # y-axis title drawn next to this panel, clear of the top strip's labels
  annotate(
    "text", x = 0, y = 0.20,
    label = expression(hat(D)), angle = 90,
    size = 3.6, colour = "grey10", vjust = -2.3, hjust = 0.5
  ) +
  coord_cartesian(clip = "off") +
  labs(x = paste0("Position on ", query, " (kb)"), y = NULL) +
  theme_roll +
  theme(
    legend.position = "none",
    axis.title.y    = element_blank(),
    plot.margin     = margin(2, 2, 0, 2)
  )

roll_fig <- p_heat / p_dist +
  plot_layout(heights = c(1, 1.15), guides = "collect") &
  theme(legend.position = "right")

## ---- assemble -------------------------------------------------------------
fig3 <- plot_grid(
  p3 + theme(legend.position = "bottom", plot.margin = margin(2, 2, 2, 2)),
  plot_grid(
    tm + theme(plot.margin = margin(2, 2, 2, 2)),
    patchwork::patchworkGrob(roll_fig),
    nrow = 2, rel_heights = c(0.7, 1)
  ),
  nrow = 1, rel_widths = c(0.5, 1)
)

ggsave(
  "results/figures/Figure4-top.pdf", fig3,
  width = 9, height = 3.2, units = "in", device = cairo_pdf, bg = "white"
)
