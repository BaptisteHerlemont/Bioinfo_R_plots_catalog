# Matrices and high-dimensional data (ggplot2 + MetBrewer)
# Run from repo root:
#   Rscript matrices-high-dimensional.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(MetBrewer)
})

set.seed(202)

pal <- MetBrewer::met.brewer("Hiroshige", 8, type = "discrete")

base_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "grey30"),
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )

# -------------------------------------------------------------------
# Synthetic matrix: gene expression (genes x samples)
# -------------------------------------------------------------------
n_genes <- 40
n_samples <- 12
expr_mat <- matrix(rnorm(n_genes * n_samples, mean = 0, sd = 1), nrow = n_genes)
rownames(expr_mat) <- paste0("G", seq_len(n_genes))
colnames(expr_mat) <- paste0("S", seq_len(n_samples))

expr_df <- as.data.frame(expr_mat) %>%
  mutate(gene = rownames(expr_mat)) %>%
  pivot_longer(-gene, names_to = "sample", values_to = "z")

# 1) Heatmap
p_heat <- ggplot(expr_df, aes(x = sample, y = gene, fill = z)) +
  geom_tile(color = "white", linewidth = 0.1) +
  scale_fill_gradient2(low = pal[6], mid = "white", high = pal[2], midpoint = 0) +
  labs(
    title = "Heatmap",
    subtitle = "Z-scored expression (genes x samples)",
    x = NULL,
    y = NULL,
    fill = "Z"
  ) +
  base_theme

print(p_heat)

# 2) Clustered heatmap (manual ordering)
row_order <- hclust(dist(expr_mat))$order
col_order <- hclust(dist(t(expr_mat)))$order
expr_df_clust <- expr_df %>%
  mutate(
    gene = factor(gene, levels = rownames(expr_mat)[row_order]),
    sample = factor(sample, levels = colnames(expr_mat)[col_order])
  )

p_clust <- ggplot(expr_df_clust, aes(x = sample, y = gene, fill = z)) +
  geom_tile(color = "white", linewidth = 0.1) +
  scale_fill_gradient2(low = pal[6], mid = "white", high = pal[2], midpoint = 0) +
  labs(
    title = "Clustered heatmap",
    subtitle = "Rows/columns ordered by hierarchical clustering",
    x = NULL,
    y = NULL,
    fill = "Z"
  ) +
  base_theme

print(p_clust)

# 3) Distance matrix
sample_dist <- as.matrix(dist(t(expr_mat)))

sample_dist_df <- as.data.frame(as.table(sample_dist))
colnames(sample_dist_df) <- c("Sample1", "Sample2", "Distance")

p_dist <- ggplot(sample_dist_df, aes(x = Sample1, y = Sample2, fill = Distance)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = pal[2], high = pal[6]) +
  labs(
    title = "Distance matrix",
    subtitle = "Euclidean distance between samples",
    x = NULL,
    y = NULL,
    fill = "Dist"
  ) +
  base_theme

print(p_dist)

# 4) Oncoprint-like tile plot
oncoprint_df <- expand.grid(
  gene = paste0("G", 1:12),
  sample = paste0("S", 1:10)
) %>%
  mutate(
    alteration = sample(c("SNV", "CNV", "SV", "None"), n(), replace = TRUE,
                        prob = c(0.25, 0.15, 0.1, 0.5))
  )

p_onco <- ggplot(oncoprint_df, aes(x = sample, y = gene, fill = alteration)) +
  geom_tile(color = "white") +
  scale_fill_manual(values = c("SNV" = pal[2], "CNV" = pal[4], "SV" = pal[6], "None" = "grey90")) +
  labs(
    title = "Oncoprint-like tile plot",
    subtitle = "Alterations by gene and sample",
    x = NULL,
    y = NULL,
    fill = "Alteration"
  ) +
  base_theme

print(p_onco)

# 5) Tile plot (generic categorical matrix)
cat_df <- expand.grid(
  feature = paste0("Feature", 1:8),
  sample = paste0("S", 1:10)
) %>%
  mutate(value = sample(c("Low", "Medium", "High"), n(), replace = TRUE))

p_tile <- ggplot(cat_df, aes(x = sample, y = feature, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_manual(values = c("Low" = pal[1], "Medium" = pal[3], "High" = pal[5])) +
  labs(
    title = "Tile plot",
    subtitle = "Categorical matrix",
    x = NULL,
    y = NULL,
    fill = "Value"
  ) +
  base_theme

print(p_tile)

# 6) Expression map (average expression per gene)
expr_avg <- expr_df %>%
  group_by(gene) %>%
  summarise(mean_z = mean(z), .groups = "drop") %>%
  mutate(gene = factor(gene, levels = gene[order(mean_z)]))

p_expr_map <- ggplot(expr_avg, aes(x = mean_z, y = gene)) +
  geom_point(color = pal[7], size = 2.5) +
  geom_segment(aes(x = 0, xend = mean_z, y = gene, yend = gene), color = pal[7]) +
  labs(
    title = "Expression map",
    subtitle = "Average z-score per gene",
    x = "Mean Z",
    y = NULL
  ) +
  base_theme

print(p_expr_map)

message("Done. Plots printed to the active graphics device.")
