# Group comparison plots (ggplot2 + MetBrewer)
# Run from repo root:
#   Rscript comparisons-between-groups.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(MetBrewer)
  library(ggrepel)
})

set.seed(123)

# Palette
pal <- MetBrewer::met.brewer("Hiroshige", 8, type = "discrete")

# Base theme
base_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "grey30"),
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )

# -------------------------------------------------------------------
# Synthetic data: gene expression across groups
# -------------------------------------------------------------------
expr_df <- tibble(
  sample_id = paste0("S", seq_len(180)),
  group = factor(rep(c("Control", "Treatment_A", "Treatment_B"), each = 60),
                 levels = c("Control", "Treatment_A", "Treatment_B")),
  log2_expr = c(
    rnorm(60, mean = 5.2, sd = 0.6),
    rnorm(60, mean = 6.1, sd = 0.7),
    rnorm(60, mean = 5.6, sd = 0.5)
  ),
  batch = rep(rep(c("Batch_1", "Batch_2"), each = 30), 3)
)

expr_stats <- expr_df %>%
  group_by(group) %>%
  summarise(
    n = n(),
    mean = mean(log2_expr),
    median = median(log2_expr),
    sd = sd(log2_expr),
    se = sd / sqrt(n),
    .groups = "drop"
  )

overall_mean <- mean(expr_df$log2_expr)

# 1) Boxplot + jitter + mean points + overall mean line
p_box <- ggplot(expr_df, aes(x = group, y = log2_expr, color = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.4) +
  geom_jitter(width = 0.18, alpha = 0.5, size = 1.6) +
  stat_summary(fun = mean, geom = "point", size = 3, color = "black", shape = 21, fill = "white") +
  geom_hline(yintercept = overall_mean, linetype = "dashed", color = pal[6]) +
  annotate("label",
           x = 3.2, y = overall_mean,
           label = "Overall mean",
           vjust = -0.5, hjust = 1,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  scale_color_manual(values = pal[1:3]) +
  labs(
    title = "Group comparison of log2 expression",
    subtitle = "Boxplot + jitter + mean points",
    x = NULL,
    y = "log2(Expression + 1)"
  ) +
  base_theme

print(p_box)

# 2) Violin plot + box overlay + group sizes
p_violin <- ggplot(expr_df, aes(x = group, y = log2_expr, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.7, color = "grey40") +
  geom_boxplot(width = 0.18, outlier.shape = NA, color = "grey20", fill = "white") +
  geom_text(
    data = expr_stats,
    aes(label = paste0("n=", n)),
    y = min(expr_df$log2_expr) - 0.3,
    size = 3.2,
    color = "grey20"
  ) +
  scale_fill_manual(values = pal[1:3]) +
  labs(
    title = "Violin plot with sample sizes",
    subtitle = "Distribution shape + compact summary",
    x = NULL,
    y = "log2(Expression + 1)"
  ) +
  base_theme +
  theme(legend.position = "none")

print(p_violin)

# 3) Beeswarm/strip style using jittered points + batch annotation
p_strip <- ggplot(expr_df, aes(x = group, y = log2_expr, color = batch)) +
  geom_jitter(width = 0.18, size = 2, alpha = 0.6) +
  geom_hline(yintercept = expr_stats$median[1], color = "grey60", linetype = "dotted") +
  annotate("label",
           x = 1, y = expr_stats$median[1],
           label = "Median (Control)",
           hjust = -0.05, vjust = -0.6,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  scale_color_manual(values = pal[4:5]) +
  labs(
    title = "Strip / jitter plot",
    subtitle = "Points by batch with a reference median line",
    x = NULL,
    y = "log2(Expression + 1)",
    color = "Batch"
  ) +
  base_theme

print(p_strip)

# 4) Barplot with mean +/- SE and labels
p_bar <- ggplot(expr_stats, aes(x = group, y = mean, fill = group)) +
  geom_col(width = 0.65, color = "white") +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.15, color = "grey20") +
  geom_text(aes(label = round(mean, 2)), vjust = -0.6, size = 3.2, color = "grey20") +
  scale_fill_manual(values = pal[1:3]) +
  labs(
    title = "Group means with standard error",
    subtitle = "Barplot + error bars",
    x = NULL,
    y = "Mean log2(Expression + 1)"
  ) +
  base_theme +
  theme(legend.position = "none")

print(p_bar)

# 5) Paired comparison example (before/after)
paired_df <- tibble(
  sample_id = paste0("P", seq_len(35)),
  group = sample(c("Responder", "Non_responder"), 35, replace = TRUE),
  pre = rnorm(35, mean = 4.8, sd = 0.5)
) %>%
  mutate(post = pre + ifelse(group == "Responder", rnorm(35, 0.8, 0.4), rnorm(35, 0.1, 0.3))) %>%
  pivot_longer(cols = c(pre, post), names_to = "time", values_to = "score") %>%
  mutate(time = factor(time, levels = c("pre", "post")))

p_paired <- ggplot(paired_df, aes(x = time, y = score, group = sample_id, color = group)) +
  geom_line(alpha = 0.5) +
  geom_point(size = 2) +
  stat_summary(aes(group = time), fun = mean, geom = "point", size = 3.5, color = "black", shape = 21, fill = "white") +
  scale_color_manual(values = pal[6:7]) +
  labs(
    title = "Paired comparison (pre vs post)",
    subtitle = "Each line = one sample",
    x = NULL,
    y = "Score",
    color = "Group"
  ) +
  base_theme

print(p_paired)

# 6) Ridgeline (optional) using ggridges
p_ridge <- NULL
if (requireNamespace("ggridges", quietly = TRUE)) {
  library(ggridges)
  p_ridge <- ggplot(expr_df, aes(x = log2_expr, y = group, fill = group)) +
    ggridges::geom_density_ridges(scale = 1.2, alpha = 0.7, color = "white") +
    scale_fill_manual(values = pal[1:3]) +
    labs(
      title = "Ridgeline plot of distributions",
      subtitle = "Optional: requires ggridges",
      x = "log2(Expression + 1)",
      y = NULL
    ) +
    base_theme +
    theme(legend.position = "none")

  print(p_ridge)
} else {
  message("Install ggridges to enable ridgeline plot: install.packages('ggridges')")
}

message("Done. Plots printed to the active graphics device.")
