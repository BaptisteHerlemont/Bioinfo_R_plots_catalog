# Temporal and positional plots (ggplot2 + MetBrewer)
# Run from repo root:
#   Rscript temporal-positional-plots.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(MetBrewer)
  library(ggrepel)
})

set.seed(404)

pal <- MetBrewer::met.brewer("Hiroshige", 8, type = "discrete")

base_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "grey30"),
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )

# -------------------------------------------------------------------
# Time-series data: gene expression over time
# -------------------------------------------------------------------
time_df <- tibble(
  time = rep(seq(0, 24, by = 4), 3),
  condition = rep(c("Control", "Treatment_A", "Treatment_B"), each = 7)
) %>%
  mutate(expr = case_when(
    condition == "Control" ~ 5 + sin(time / 6) + rnorm(n(), 0, 0.2),
    condition == "Treatment_A" ~ 5.5 + sin(time / 6) + 0.3 + rnorm(n(), 0, 0.2),
    TRUE ~ 5.2 + sin(time / 6) - 0.2 + rnorm(n(), 0, 0.2)
  ))

# 1) Line plot with points
p_line <- ggplot(time_df, aes(x = time, y = expr, color = condition)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_color_manual(values = pal[1:3]) +
  labs(
    title = "Temporal expression",
    subtitle = "Line plot with points",
    x = "Time (hours)",
    y = "log2(Expression + 1)",
    color = "Condition"
  ) +
  base_theme

print(p_line)

# 2) Area plot (stacked)
area_df <- time_df %>%
  mutate(expr = pmax(expr, 0))

p_area <- ggplot(area_df, aes(x = time, y = expr, fill = condition)) +
  geom_area(alpha = 0.7) +
  scale_fill_manual(values = pal[1:3]) +
  labs(
    title = "Stacked area plot",
    subtitle = "Aggregate dynamics over time",
    x = "Time (hours)",
    y = "Expression",
    fill = "Condition"
  ) +
  base_theme

print(p_area)

# 3) Step plot
p_step <- ggplot(time_df, aes(x = time, y = expr, color = condition)) +
  geom_step(linewidth = 0.9) +
  geom_point(size = 2, alpha = 0.7) +
  scale_color_manual(values = pal[1:3]) +
  labs(
    title = "Step plot",
    subtitle = "Discrete sampling along time",
    x = "Time (hours)",
    y = "log2(Expression + 1)",
    color = "Condition"
  ) +
  base_theme

print(p_step)

# -------------------------------------------------------------------
# Positional data: coverage across a genomic region
# -------------------------------------------------------------------
pos_df <- tibble(
  position = seq(1, 200000, by = 1000)
) %>%
  mutate(
    coverage = 40 + 10 * sin(position / 20000) + rnorm(n(), 0, 3),
    gc = 0.4 + 0.1 * sin(position / 25000) + rnorm(n(), 0, 0.02)
  )

# 4) Coverage plot
p_cov <- ggplot(pos_df, aes(x = position, y = coverage)) +
  geom_line(color = pal[4], linewidth = 0.9) +
  geom_hline(yintercept = mean(pos_df$coverage), linetype = "dashed", color = pal[6]) +
  annotate("label",
           x = max(pos_df$position) * 0.85, y = mean(pos_df$coverage),
           label = "Mean coverage", vjust = -0.6,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  labs(
    title = "Coverage plot",
    subtitle = "Coverage across genomic position",
    x = "Position (bp)",
    y = "Coverage"
  ) +
  base_theme

print(p_cov)

# 5) Sliding window plot (smoothed, optional with zoo)
p_window <- NULL
if (requireNamespace("zoo", quietly = TRUE)) {
  pos_df <- pos_df %>%
    mutate(window = zoo::rollmean(coverage, k = 7, fill = NA, align = "center"))

  p_window <- ggplot(pos_df, aes(x = position, y = coverage)) +
    geom_line(color = alpha(pal[4], 0.4), linewidth = 0.7) +
    geom_line(aes(y = window), color = pal[7], linewidth = 1) +
    labs(
      title = "Sliding window plot",
      subtitle = "Raw coverage + smoothed window",
      x = "Position (bp)",
      y = "Coverage"
    ) +
    base_theme

  print(p_window)
} else {
  message("Install zoo for sliding window plot: install.packages('zoo')")
}

# 6) Track-like plot (two aligned tracks)
track_df <- pos_df %>%
  select(position, coverage, gc) %>%
  pivot_longer(cols = c(coverage, gc), names_to = "track", values_to = "value")

p_track <- ggplot(track_df, aes(x = position, y = value, color = track)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ track, ncol = 1, scales = "free_y") +
  scale_color_manual(values = c("coverage" = pal[4], "gc" = pal[2])) +
  labs(
    title = "Track-like plot",
    subtitle = "Multiple signals along genomic coordinates",
    x = "Position (bp)",
    y = NULL,
    color = "Track"
  ) +
  base_theme +
  theme(legend.position = "none")

print(p_track)

message("Done. Plots printed to the active graphics device.")
