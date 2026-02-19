# Relations between variables (ggplot2 + MetBrewer)
# Run from repo root:
#   Rscript relations-between-variables.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(MetBrewer)
  library(ggrepel)
})

set.seed(101)

pal <- MetBrewer::met.brewer("Hiroshige", 8, type = "discrete")

base_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "grey30"),
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )

# -------------------------------------------------------------------
# Synthetic data: gene-gene correlation across samples
# -------------------------------------------------------------------
expr_df <- tibble(
  sample_id = paste0("S", seq_len(120)),
  gene_A = rnorm(120, mean = 6.0, sd = 0.7),
  gene_B = 0.75 * gene_A + rnorm(120, mean = 0.0, sd = 0.6),
  condition = factor(sample(c("Control", "Treatment"), 120, replace = TRUE))
)

# 1) Scatter plot + regression line + annotations
lm_fit <- lm(gene_B ~ gene_A, data = expr_df)
cor_val <- cor(expr_df$gene_A, expr_df$gene_B)

p_scatter <- ggplot(expr_df, aes(x = gene_A, y = gene_B, color = condition)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.7) +
  annotate("label", x = min(expr_df$gene_A) + 0.2, y = max(expr_df$gene_B) - 0.2,
           label = paste0("r = ", round(cor_val, 2)),
           hjust = 0, vjust = 1,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  scale_color_manual(values = pal[1:2]) +
  labs(
    title = "Gene-gene relationship",
    subtitle = "Scatter plot with linear fit",
    x = "Gene A (log2 expr)",
    y = "Gene B (log2 expr)",
    color = "Condition"
  ) +
  base_theme

print(p_scatter)

# 2) Hexbin plot for dense scatter
p_hex <- ggplot(expr_df, aes(x = gene_A, y = gene_B)) +
  stat_binhex(bins = 18) +
  scale_fill_gradient(low = pal[2], high = pal[6]) +
  labs(
    title = "Hexbin density",
    subtitle = "Binned scatter to handle overplotting",
    x = "Gene A (log2 expr)",
    y = "Gene B (log2 expr)",
    fill = "Count"
  ) +
  base_theme

print(p_hex)

# 3) Bubble plot: effect size vs significance
bubble_df <- tibble(
  gene = paste0("G", seq_len(50)),
  log2FC = rnorm(50, mean = 0, sd = 1.1),
  neglog10p = rexp(50, rate = 0.7),
  mean_expr = runif(50, 2, 8)
)

p_bubble <- ggplot(bubble_df, aes(x = log2FC, y = neglog10p, size = mean_expr)) +
  geom_point(alpha = 0.7, color = pal[4]) +
  geom_hline(yintercept = 1.3, linetype = "dashed", color = "grey50") +
  annotate("label", x = -2.8, y = 1.3, label = "p=0.05", hjust = 0,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  scale_size_continuous(range = c(2, 7)) +
  labs(
    title = "Bubble plot",
    subtitle = "Effect size vs significance (size = mean expression)",
    x = "log2 Fold Change",
    y = "-log10(p)",
    size = "Mean expr"
  ) +
  base_theme

print(p_bubble)

# 4) Pair plot (using GGally if available)
if (requireNamespace("GGally", quietly = TRUE)) {
  library(GGally)
  pair_df <- expr_df %>%
    select(gene_A, gene_B) %>%
    mutate(gene_C = 0.4 * gene_A + rnorm(120, 0, 0.8))

  p_pairs <- GGally::ggpairs(pair_df,
    title = "Pair plot of three genes",
    upper = list(continuous = wrap("cor", size = 3))
  )
  print(p_pairs)
} else {
  message("Install GGally to enable pair plot: install.packages('GGally')")
}

# 5) Correlation heatmap using ggplot2 tile
cor_mat <- cor(expr_df %>% select(gene_A, gene_B))
cor_df <- as.data.frame(as.table(cor_mat))
colnames(cor_df) <- c("Var1", "Var2", "Correlation")

p_cor <- ggplot(cor_df, aes(x = Var1, y = Var2, fill = Correlation)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(Correlation, 2)), color = "grey20") +
  scale_fill_gradient2(low = pal[6], mid = "white", high = pal[2], midpoint = 0) +
  labs(
    title = "Correlation heatmap",
    subtitle = "Simple 2x2 example",
    x = NULL,
    y = NULL,
    fill = "r"
  ) +
  base_theme +
  theme(legend.position = "right")

print(p_cor)

# 6) Regression plot with confidence interval and annotated slope
p_reg <- ggplot(expr_df, aes(x = gene_A, y = gene_B)) +
  geom_point(alpha = 0.6, color = pal[3]) +
  geom_smooth(method = "lm", se = TRUE, color = pal[7]) +
  annotate("label",
           x = min(expr_df$gene_A) + 0.1,
           y = max(expr_df$gene_B) - 0.4,
           label = paste0("Slope = ", round(coef(lm_fit)[2], 2)),
           hjust = 0,
           fill = "white", alpha = 0.8, label.size = 0.2) +
  labs(
    title = "Regression plot",
    subtitle = "Fit with confidence interval",
    x = "Gene A (log2 expr)",
    y = "Gene B (log2 expr)"
  ) +
  base_theme

print(p_reg)

message("Done. Plots printed to the active graphics device.")
