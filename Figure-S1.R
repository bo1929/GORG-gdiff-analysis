library(vroom)
library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(ggplot2)
library(patchwork)
library(scales)

summarise_configs <- function(dat) {
  dat %>% group_by(method, configuration, D_bin) %>%
    summarise(error = mean(error), se = sd(error) / sqrt(n()), .groups = "drop")
}

plot_method <- function(dat, method_label, cols) {
  ggplot(dat, aes(D_bin, error, colour = configuration, group = configuration)) +
    geom_errorbar(aes(ymin = error - 1.96 * se, ymax = error + 1.96 * se),
                  width = 0.14, linewidth = 0.28) +
    geom_line(linewidth = 0.55) +
    geom_point(size = 1.15) +
    scale_colour_manual(values = cols) +
    scale_y_log10(breaks = c(0.01, 0.05, 0.1, 0.2, 0.5, 1, 2), labels = percent) +
    labs(x = expression("True distance " * italic(D)), y = "Absolute percentage error",
         colour = NULL, title = method_label) +
    theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(linewidth = 0.25, colour = "grey88"),
          plot.title = element_text(face = "bold", size = 9, hjust = 0),
          axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, size = 6.2),
          legend.position = "bottom",
          legend.text = element_text(family = "mono", size = 7.4),
          legend.key.size = unit(0.32, "cm"),
          legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(3, 4, 2, 2)) +
    guides(colour = guide_legend(ncol = 1))
}

sim_meta <- vroom("simulations/metadata.tsv", show_col_types = FALSE)
sim_pairs <- vroom("simulations/results/distances/mash-k19-s10000.tsv",
                   show_col_types = FALSE) %>%
  filter(grepl("gnd", genome_a)) %>% distinct(genome_a, genome_b)
sim_meta <- sim_meta %>%
  transmute(genome_a = key, genome_b = seed, true_ani,
            missing_percent = coalesce(missing_percent, 0),
            ratevar = if_else(grepl("a22", level), "low", "high")) %>%
  inner_join(sim_pairs, by = c("genome_a", "genome_b")) %>%
  filter(ratevar == "high", true_ani != 100, missing_percent == 0) %>%
  mutate(D = 1 - true_ani / 100,
         D_bin = cut(D, c(0, 0.01, 0.1, 0.2),
                     labels = c("0–0.01", "0.01–0.1", "0.1–0.2")))
sim_configs <- tribble(
  ~method, ~configuration, ~file,
  "FastANI", "--fragLen 1000 --minFraction 0.1*", "fastani-frag1000.tsv",
  "FastANI", "--fragLen 3000 --minFraction 0.2", "fastani-frag3000.tsv",
  "Mash", "-k 19 -s 10000*", "mash-k19-s10000.tsv",
  "Mash", "-k 21 -s 1000", "mash-k21-s1000.tsv",
  "Mash", "-k 21 -s 10000", "mash-k21-s10000.tsv",
  "Mash", "-k 23 -s 10000", "mash-k23-s10000.tsv",
  "Dashing2", "--symmetric-containment -k 23 -S 2048*", "dashing2-v4.tsv",
  "Dashing2", "--mash-distance -k 31 -S 1024", "dashing2-default.tsv",
  "Dashing2", "--containment", "dashing2-containment.tsv",
  "skani", "--slow --min-af 0*", "skani-slow-min-af0.tsv",
  "skani", "-c 125 --min-af 0", "skani-c125-min-af0.tsv",
  "skani", "--robust --min-af 0 -c 70", "skani-robust-min-af0-c70.tsv"
)
sim_dat <- sim_configs %>%
  mutate(data = map(file, ~ vroom(file.path("simulations/results/distances", .x),
                                  show_col_types = FALSE) %>%
                                  select(genome_a, genome_b, ani_pct))) %>%
  unnest(data) %>% inner_join(sim_meta, by = c("genome_a", "genome_b")) %>%
  mutate(error = abs(D - (1 - ani_pct / 100)) / D,
         configuration = factor(configuration, levels = unique(sim_configs$configuration))) %>%
  summarise_configs()
method_cols <- list(
  FastANI = c("#1B9E77", "#D95F02"),
  Mash = c("#1B9E77", "#D95F02", "#7570B3", "#E7298A"),
  Dashing2 = c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E"),
  skani = c("#1B9E77", "#D95F02", "#7570B3", "#E7298A")
)

sim_plots <- lapply(c("FastANI", "Mash", "Dashing2", "skani"), function(m) {
  d <- filter(sim_dat, method == m) %>% mutate(configuration = droplevels(configuration))
  cols <- method_cols[[m]][seq_along(levels(d$configuration))]
  plot_method(d, paste0(c("i. ", "ii. ", "iii. ", "iv. ")[match(m, c("FastANI", "Mash", "Dashing2", "skani"))], m),
              setNames(cols, levels(d$configuration)))
})
p_s1a <- wrap_plots(sim_plots, ncol = 2, guides = "keep")

gorg_meta <- read.delim("all_pairs.tsv", comment.char = "#", header = FALSE,
                        col.names = c("genome_a", "genome_b", "ani_true"),
                        colClasses = c("character", "character", "numeric")) %>%
  mutate(genome_x = pmin(genome_a, genome_b), genome_y = pmax(genome_a, genome_b)) %>%
  select(!c(genome_a, genome_b)) %>% rename(genome_a = genome_x, genome_b = genome_y)
gorg_configs <- tribble(
  ~method, ~configuration, ~file,
  "FastANI", "--fragLen 1000 --minFraction 0.1*", "fastani-estimates-all/distances/fastani-frag1000.tsv.gz",
  "FastANI", "--fragLen 3000 --minFraction 0.1", "fastani-estimates-all/distances/fastani-frag3000.tsv.gz",
  "Mash", "-k 19 -s 10000*", "mash-estimates-all/distances/mash-sensitive.tsv.gz",
  "Mash", "-k 21 -s 1000", "mash-estimates-all/distances/mash-default.tsv.gz",
  "Mash", "-k 21 -s 10000", "mash-estimates-all/distances/mash-large-sketch.tsv.gz",
  "Mash", "-k 31 -s 10000", "mash-estimates-all/distances/mash-long-k.tsv.gz",
  "Dashing2", "--symmetric-containment -k 23 -S 2048*", "dashing2-estimates-all/distances/dashing2-v4.tsv.gz",
  "Dashing2", "--mash-distance -k 31 -S 1024", "dashing2-estimates-all/distances/dashing2-v1.tsv.gz",
  "Dashing2", "--containment", "dashing2-estimates-all/distances/dashing2-v2.tsv.gz",
  "Dashing2", "--symmetric-containment -k 31 -S 1024", "dashing2-estimates-all/distances/dashing2-v3.tsv.gz",
  "Dashing2", "-k 21 -S 5000 --mash-distance", "dashing2-estimates-all/distances/dashing2-v5.tsv.gz",
  "skani", "--slow*", "skani-estimates-all/distances/skani-slow.tsv.gz",
  "skani", "-c 125 -m 1000", "skani-estimates-all/distances/skani-default.tsv.gz",
  "skani", "-c 70 --robust --min-af 0", "skani-estimates-all/distances/skani-sensitive.tsv.gz",
  "skani", "--fast", "skani-estimates-all/distances/skani-fast.tsv.gz"
)
gorg_dat <- gorg_configs %>%
  mutate(data = map(file, ~ vroom(file.path("results/ani-comparison", .x),
                                  show_col_types = FALSE) %>%
                                  select(genome_a, genome_b, ani_pct) %>%
                                  mutate(genome_x = pmin(genome_a, genome_b),
                                         genome_y = pmax(genome_a, genome_b)) %>%
                                  select(!c(genome_a, genome_b)) %>%
                                  rename(genome_a = genome_x, genome_b = genome_y))) %>%
  unnest(data) %>% inner_join(gorg_meta, by = c("genome_a", "genome_b")) %>%
  filter(ani_true <= 99) %>%
  mutate(D = 1 - ani_true / 100,
         D_bin = cut(D, c(0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4),
                     labels = c("0.01–0.05", "0.05–0.1", "0.1–0.15", "0.15–0.2", "0.2–0.25", "0.25–0.3", "0.3–0.35", "0.35–0.4"),
                     include.lowest = TRUE),
         error = abs(D - (1 - ani_pct / 100)) / D,
         configuration = factor(configuration, levels = unique(gorg_configs$configuration))) %>%
  filter(!is.na(D_bin)) %>%
  mutate(D_bin = droplevels(D_bin)) %>%
  summarise_configs()
gorg_plots <- lapply(c("FastANI", "Mash", "Dashing2", "skani"), function(m) {
  d <- filter(gorg_dat, method == m) %>% mutate(configuration = droplevels(configuration))
  cols <- method_cols[[m]][seq_along(levels(d$configuration))]
  plot_method(d, paste0(c("i. ", "ii. ", "iii. ", "iv. ")[match(m, c("FastANI", "Mash", "Dashing2", "skani"))], m),
              setNames(cols, levels(d$configuration)))
})
p_s1b <- wrap_plots(gorg_plots, ncol = 2, guides = "keep")

ggsave("results/figures/Figure-S1a.pdf", p_s1a,
       width = 7.2, height = 5.6, units = "in", device = cairo_pdf, bg = "white")
ggsave("results/figures/Figure-S1b.pdf", p_s1b,
       width = 7.2, height = 6.1, units = "in", device = cairo_pdf, bg = "white")