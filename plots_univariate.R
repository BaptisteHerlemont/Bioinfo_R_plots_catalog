# Univariate distribution plots (ggplot2 + MetBrewer)
# Run from repo root:
#   Rscript plots_univariate.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(MetBrewer)
  library(ggrepel)
})

set.seed(42)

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
# Synthetic data: gene expression (log2 counts)
# -------------------------------------------------------------------
expr <- c(rlnorm(600, meanlog = 1.4, sdlog = 0.6),
          rlnorm(400, meanlog = 0.6, sdlog = 0.5))
expr <- log2(expr + 1)

expr_df <- tibble(
  gene_id = paste0("Gene", seq_along(expr)),
  log2_expr = expr
)

expr_stats <- expr_df %>%
  summarise(
    mean = mean(log2_expr),
    median = median(log2_expr),
    q10 = quantile(log2_expr, 0.10),
    q90 = quantile(log2_expr, 0.90)
  )

# 1) Histogram + vertical lines + annotation
p_hist <- ggplot(expr_df, aes(x = log2_expr)) +
  geom_histogram(binwidth = 0.25, color = "white", fill = pal[3]) +
  geom_vline(aes(xintercept = mean), data = expr_stats, color = pal[6], linewidth = 0.8) +
  geom_vline(aes(xintercept = median), data = expr_stats, color = pal[7], linewidth = 0.8, linetype = "dashed") +
  annotate("label",
           x = expr_stats$mean, y = 140,
           label = "Mean", hjust = -0.1, vjust = 0.5,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  annotate("label",
           x = expr_stats$median, y = 120,
           label = "Median", hjust = -0.1, vjust = 0.5,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  labs(
    title = "Distribution of log2 expression",
    subtitle = "Histogram with mean/median reference lines",
    x = "log2(Expression + 1)",
    y = "Gene count"
  ) +
  base_theme

print(p_hist)

# 2) Density plot + rug + annotated quantiles
p_density <- ggplot(expr_df, aes(x = log2_expr)) +
  geom_density(fill = pal[2], color = pal[4], alpha = 0.6, linewidth = 0.8) +
  geom_rug(color = alpha("grey30", 0.35)) +
  geom_vline(aes(xintercept = q10), data = expr_stats, color = pal[6], linetype = "dotted") +
  geom_vline(aes(xintercept = q90), data = expr_stats, color = pal[6], linetype = "dotted") +
  annotate("label",
           x = expr_stats$q10, y = 0.23,
           label = "10th percentile", hjust = 1.1,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  annotate("label",
           x = expr_stats$q90, y = 0.23,
           label = "90th percentile", hjust = -0.1,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  labs(
    title = "Density of log2 expression",
    subtitle = "Rug plot and percentile markers",
    x = "log2(Expression + 1)",
    y = "Density"
  ) +
  base_theme

print(p_density)

# 3) ECDF + horizontal/vertical reference lines + text annotation
p_ecdf <- ggplot(expr_df, aes(x = log2_expr)) +
  stat_ecdf(color = pal[5], linewidth = 0.9) +
  geom_hline(yintercept = 0.9, color = "grey50", linetype = "dashed") +
  geom_vline(aes(xintercept = q90), data = expr_stats, color = pal[6], linetype = "dashed") +
  annotate("label",
           x = expr_stats$q90, y = 0.9,
           label = "90% of genes below this",
           vjust = -0.8, hjust = -0.1,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  labs(
    title = "ECDF of log2 expression",
    subtitle = "Cumulative distribution with 90th percentile",
    x = "log2(Expression + 1)",
    y = "ECDF"
  ) +
  base_theme

print(p_ecdf)

# -------------------------------------------------------------------
# Synthetic data: read quality scores (single variable, discrete)
# -------------------------------------------------------------------
qual_df <- tibble(
  read_id = seq_len(250),
  q_score = pmin(40, pmax(5, round(rnorm(250, mean = 32, sd = 4))))
)

# 4) Dot plot (1D) with vertical line and annotation
p_dot <- ggplot(qual_df, aes(x = q_score)) +
  geom_dotplot(binwidth = 1, dotsize = 0.5, fill = pal[1], color = "white") +
  geom_vline(xintercept = 30, color = pal[7], linewidth = 0.9) +
  annotate("label",
           x = 30, y = 14,
           label = "Q30 threshold",
           hjust = -0.1,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  labs(
    title = "Read quality distribution",
    subtitle = "Dot plot with Q30 threshold",
    x = "Q score",
    y = "Count (stacked)"
  ) +
  base_theme

print(p_dot)

# -------------------------------------------------------------------
# Synthetic data: mutation types (categorical distribution)
# -------------------------------------------------------------------
mut_df <- tibble(
  mut_type = c("SNP", "INS", "DEL", "MNV", "SV"),
  count = c(420, 70, 95, 28, 16)
) %>%
  mutate(mut_type = factor(mut_type, levels = mut_type))

# 5) Barplot with counts + labels + horizontal reference
p_bar <- ggplot(mut_df, aes(x = mut_type, y = count)) +
  geom_col(fill = pal[4], color = "white", width = 0.7) +
  geom_text(aes(label = count), vjust = -0.4, size = 3.2, color = "grey20") +
  geom_hline(yintercept = mean(mut_df$count), linetype = "dashed", color = pal[6]) +
  annotate("label",
           x = 3.2, y = mean(mut_df$count),
           label = "Mean count",
           vjust = -0.5,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  labs(
    title = "Mutation type counts",
    subtitle = "Barplot with labels and mean reference",
    x = "Mutation type",
    y = "Count"
  ) +
  base_theme

print(p_bar)

# -------------------------------------------------------------------
# Additional: Rug-only view of a distribution
# -------------------------------------------------------------------
subset_df <- expr_df %>% sample_n(200)

p_rug <- ggplot(subset_df, aes(x = log2_expr)) +
  geom_rug(color = pal[8], linewidth = 0.6) +
  annotate("label",
           x = min(subset_df$log2_expr) + 0.5, y = 0,
           label = "Each tick = one gene",
           hjust = 0,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  labs(
    title = "Rug plot of expression values",
    subtitle = "Minimal univariate view",
    x = "log2(Expression + 1)",
    y = NULL
  ) +
  base_theme +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

print(p_rug)

message("Done. Plots printed to the active graphics device.")
