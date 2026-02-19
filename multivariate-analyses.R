# Multivariate analyses (ggplot2 + MetBrewer)
# Run from repo root:
#   Rscript multivariate-analyses.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(MetBrewer)
  library(ggrepel)
})

set.seed(303)

pal <- MetBrewer::met.brewer("Hiroshige", 8, type = "discrete")

base_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "grey30"),
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )

# -------------------------------------------------------------------
# Synthetic multivariate data
# -------------------------------------------------------------------
meta_df <- tibble(
  sample_id = paste0("S", seq_len(90)),
  group = factor(rep(c("Control", "Treatment_A", "Treatment_B"), each = 30)),
  batch = factor(rep(c("Batch_1", "Batch_2", "Batch_3"), length.out = 90))
)

X <- matrix(rnorm(90 * 8), ncol = 8)
X[meta_df$group == "Treatment_A", 1] <- X[meta_df$group == "Treatment_A", 1] + 1.2
X[meta_df$group == "Treatment_B", 2] <- X[meta_df$group == "Treatment_B", 2] + 0.9

# PCA
pca <- prcomp(X, scale. = TRUE)
pca_df <- as.data.frame(pca$x[, 1:3]) %>%
  mutate(sample_id = meta_df$sample_id, group = meta_df$group)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = group)) +
  geom_point(size = 2.4, alpha = 0.8) +
  stat_ellipse(level = 0.8, linewidth = 0.6) +
  scale_color_manual(values = pal[1:3]) +
  labs(
    title = "PCA",
    subtitle = "PC1 vs PC2 with group ellipses",
    x = paste0("PC1 (", percent(pca$sdev[1]^2 / sum(pca$sdev^2), 0.1), ")"),
    y = paste0("PC2 (", percent(pca$sdev[2]^2 / sum(pca$sdev^2), 0.1), ")"),
    color = "Group"
  ) +
  base_theme

print(p_pca)

# PCoA (on distance matrix)
dmat <- dist(X)
cmd <- cmdscale(dmat, k = 2)
pcoa_df <- as.data.frame(cmd) %>%
  setNames(c("Axis1", "Axis2")) %>%
  mutate(group = meta_df$group)

p_pcoa <- ggplot(pcoa_df, aes(x = Axis1, y = Axis2, color = group)) +
  geom_point(size = 2.4, alpha = 0.8) +
  scale_color_manual(values = pal[1:3]) +
  labs(
    title = "PCoA",
    subtitle = "Classical MDS on sample distances",
    x = "Axis 1",
    y = "Axis 2",
    color = "Group"
  ) +
  base_theme

print(p_pcoa)

# t-SNE (optional via Rtsne)
p_tsne <- NULL
if (requireNamespace("Rtsne", quietly = TRUE)) {
  tsne <- Rtsne::Rtsne(X, perplexity = 15, verbose = FALSE)
  tsne_df <- as.data.frame(tsne$Y) %>%
    setNames(c("Dim1", "Dim2")) %>%
    mutate(group = meta_df$group)

  p_tsne <- ggplot(tsne_df, aes(x = Dim1, y = Dim2, color = group)) +
    geom_point(size = 2.4, alpha = 0.8) +
    scale_color_manual(values = pal[1:3]) +
    labs(
      title = "t-SNE",
      subtitle = "Optional: requires Rtsne",
      x = "Dim 1",
      y = "Dim 2",
      color = "Group"
    ) +
    base_theme

  print(p_tsne)
} else {
  message("Install Rtsne to enable t-SNE: install.packages('Rtsne')")
}

# UMAP (optional via uwot)
p_umap <- NULL
if (requireNamespace("uwot", quietly = TRUE)) {
  umap <- uwot::umap(X)
  umap_df <- as.data.frame(umap) %>%
    setNames(c("UMAP1", "UMAP2")) %>%
    mutate(group = meta_df$group)

  p_umap <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = group)) +
    geom_point(size = 2.4, alpha = 0.8) +
    scale_color_manual(values = pal[1:3]) +
    labs(
      title = "UMAP",
      subtitle = "Optional: requires uwot",
      x = "UMAP1",
      y = "UMAP2",
      color = "Group"
    ) +
    base_theme

  print(p_umap)
} else {
  message("Install uwot to enable UMAP: install.packages('uwot')")
}

# Biplot (loadings + scores)
loadings <- as.data.frame(pca$rotation[, 1:2]) %>%
  mutate(feature = paste0("F", seq_len(nrow(.))))

p_biplot <- ggplot() +
  geom_point(data = pca_df, aes(x = PC1, y = PC2, color = group), alpha = 0.7) +
  geom_segment(data = loadings,
               aes(x = 0, y = 0, xend = PC1 * 3, yend = PC2 * 3),
               arrow = arrow(length = unit(0.12, "inches")), color = "grey30") +
  ggrepel::geom_text_repel(data = loadings,
                           aes(x = PC1 * 3, y = PC2 * 3, label = feature),
                           size = 3) +
  scale_color_manual(values = pal[1:3]) +
  labs(
    title = "Biplot",
    subtitle = "Scores + feature loadings",
    x = paste0("PC1 (", percent(pca$sdev[1]^2 / sum(pca$sdev^2), 0.1), ")"),
    y = paste0("PC2 (", percent(pca$sdev[2]^2 / sum(pca$sdev^2), 0.1), ")"),
    color = "Group"
  ) +
  base_theme

print(p_biplot)

message("Done. Plots printed to the active graphics device.")
