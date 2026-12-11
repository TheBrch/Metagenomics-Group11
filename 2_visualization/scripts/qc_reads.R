#!/usr/bin/env Rscript
# Sequencing depth and read length per sample, after fastplong filtering

# Loading packages
suppressPackageStartupMessages({
  library("tidyverse")
  library("jsonlite")
  library("patchwork")
  library("here")
})
source(here("2_visualization", "scripts", "colors.R"))


# Loading data
samples <- here("2_visualization", "tables", "sample_summary.csv") |>
  read.csv() |>
  mutate(label = paste0(oxygen, " O₂ (", substring(sample, 9, 11), ")"))
sample_palette <- setNames(SHADES, samples$label)

reports <- samples$sample |>
  set_names() |>
  map(function(s) {
    here("1_pipeline", "results", "fastplong", paste0(s, ".json")) |>
      read_json(simplifyVector = TRUE)
  })


## Depth and read length
depth <- samples |>
  mutate(
    gbp = map_dbl(reports, function(r) r$summary$after_filtering$total_bases),
    gbp = gbp / 1e9,
    label = factor(label, levels = label)
  )

read_lengths <- reports |>
  imap(function(r, s) {
    r$read_after_filtering$long_read_qc$read_length_distribution |>
      as_tibble() |>
      mutate(sample = s, percent = 100 * base_count / sum(base_count))
  }) |>
  list_rbind() |>
  left_join(select(depth, sample, label), by = "sample")


## Plots
p_depth <- ggplot(depth, aes(x = label, y = gbp, fill = label)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f", gbp)), vjust = -0.4, size = 3.5) +
  scale_fill_manual(values = sample_palette, guide = "none") +
  scale_x_discrete(labels = function(x) sub(" (", "\n(", x, fixed = TRUE)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "Gbp after QC") +
  theme_classic(base_size = 13)

p_length <- ggplot(
  read_lengths,
  aes(x = center / 1000, y = percent, color = label)
) +
  geom_line(linewidth = 0.8) +
  scale_x_log10() +
  scale_color_manual(values = sample_palette, name = NULL) +
  labs(x = "Read length (kb, log scale)", y = "% of bases") +
  theme_classic(base_size = 13)

p <- p_depth +
  p_length +
  plot_annotation(tag_levels = "A")

ggsave(
  here("2_visualization", "figures", "qc_reads.png"),
  p,
  width = 10,
  height = 4,
  dpi = 300,
  bg = "white"
)

ggsave(
  here("2_visualization", "figures", "qc_reads.pdf"),
  p,
  width = 10,
  height = 4,
  device = cairo_pdf
)
