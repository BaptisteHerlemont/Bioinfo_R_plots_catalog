# Specialized bioinformatics plots (ggplot2 + MetBrewer)
# Run from repo root:
#   Rscript specialized-bioinfo-plots.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(MetBrewer)
  library(ggrepel)
})

set.seed(606)

pal <- MetBrewer::met.brewer("Hiroshige", 8, type = "discrete")

base_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "grey30"),
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )

# -------------------------------------------------------------------
# 1) Manhattan plot
# -------------------------------------------------------------------
man_df <- tibble(
  chr = rep(1:6, each = 150),
  pos = rep(seq(1, 5e6, length.out = 150), 6),
  p = runif(900, min = 1e-6, max = 1)
) %>%
  mutate(neglog10p = -log10(p),
         chr = factor(chr))

p_manhattan <- ggplot(man_df, aes(x = pos, y = neglog10p, color = chr)) +
  geom_point(size = 1.4, alpha = 0.8) +
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "grey50") +
  scale_color_manual(values = rep(c(pal[1], pal[4]), 3)) +
  labs(
    title = "Manhattan plot",
    subtitle = "Genome-wide association signals",
    x = "Position",
    y = "-log10(p)",
    color = "Chr"
  ) +
  base_theme

print(p_manhattan)

# -------------------------------------------------------------------
# 2) Volcano plot
# -------------------------------------------------------------------
vol_df <- tibble(
  gene = paste0("G", seq_len(200)),
  log2FC = rnorm(200, 0, 1.2),
  p = runif(200, 1e-5, 1)
) %>%
  mutate(neglog10p = -log10(p),
         sig = p < 0.05 & abs(log2FC) > 1)

p_volcano <- ggplot(vol_df, aes(x = log2FC, y = neglog10p, color = sig)) +
  geom_point(alpha = 0.7, size = 1.8) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey60") +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = pal[6])) +
  labs(
    title = "Volcano plot",
    subtitle = "Differential expression results",
    x = "log2 Fold Change",
    y = "-log10(p)",
    color = "Significant"
  ) +
  base_theme

print(p_volcano)

# -------------------------------------------------------------------
# 3) MA plot
# -------------------------------------------------------------------
ma_df <- tibble(
  A = runif(400, 2, 10),
  M = rnorm(400, 0, 1)
)

p_ma <- ggplot(ma_df, aes(x = A, y = M)) +
  geom_point(alpha = 0.6, color = pal[3]) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  labs(
    title = "MA plot",
    subtitle = "log2 fold-change vs mean expression",
    x = "A = mean expression",
    y = "M = log2 fold-change"
  ) +
  base_theme

print(p_ma)

# -------------------------------------------------------------------
# 4) Dot heatmap (Seurat-like)
# -------------------------------------------------------------------
features <- paste0("G", 1:12)
clusters <- paste0("C", 1:6)

Dot_df <- expand.grid(feature = features, cluster = clusters) %>%
  mutate(
    avg_expr = runif(n(), 0, 2.5),
    pct_expr = runif(n(), 0, 1)
  )

p_dotheat <- ggplot(Dot_df, aes(x = cluster, y = feature)) +
  geom_point(aes(size = pct_expr, color = avg_expr)) +
  scale_color_gradient(low = pal[1], high = pal[6]) +
  scale_size(range = c(1, 6)) +
  labs(
    title = "Dot heatmap (Seurat-like)",
    subtitle = "Color = average expression, size = % cells",
    x = "Cluster",
    y = "Feature",
    color = "Avg expr",
    size = "% expr"
  ) +
  base_theme

print(p_dotheat)

# -------------------------------------------------------------------
# 5) UpSet plot (optional with UpSetR)
# -------------------------------------------------------------------
if (requireNamespace("UpSetR", quietly = TRUE)) {
  library(UpSetR)
  upset_df <- data.frame(
    SetA = sample(c(0, 1), 120, replace = TRUE, prob = c(0.6, 0.4)),
    SetB = sample(c(0, 1), 120, replace = TRUE, prob = c(0.7, 0.3)),
    SetC = sample(c(0, 1), 120, replace = TRUE, prob = c(0.8, 0.2)),
    SetD = sample(c(0, 1), 120, replace = TRUE, prob = c(0.5, 0.5))
  )
  upset(upset_df, sets = c("SetA", "SetB", "SetC", "SetD"))
} else {
  message("Install UpSetR for UpSet plots: install.packages('UpSetR')")
}

# -------------------------------------------------------------------
# 6) Circos plot (optional with circlize)
# -------------------------------------------------------------------
if (requireNamespace("circlize", quietly = TRUE)) {
  library(circlize)
  circos.clear()
  sectors <- data.frame(
    chr = paste0("chr", 1:5),
    start = 0,
    end = 100
  )
  circos.initialize(factors = sectors$chr, xlim = sectors[, c("start", "end")])
  circos.trackPlotRegion(ylim = c(0, 1), panel.fun = function(x, y) {
    circos.axis(labels.cex = 0.5)
  })
  for (i in 1:5) {
    circos.points(runif(30, 0, 100), runif(30, 0, 1), sector.index = paste0("chr", i),
                  pch = 16, cex = 0.4, col = pal[(i %% 6) + 1])
  }
  title("Circos plot (circlize)")
  circos.clear()
} else {
  message("Install circlize for circos plots: install.packages('circlize')")
}

# -------------------------------------------------------------------
# 7) Genome ideogram (optional with Gviz)
# -------------------------------------------------------------------
if (requireNamespace("Gviz", quietly = TRUE)) {
  library(Gviz)
  genome <- "hg19"
  chr <- "chr7"
  itrack <- IdeogramTrack(genome = genome, chromosome = chr)
  gtrack <- GenomeAxisTrack()
  plotTracks(list(itrack, gtrack), main = "Genome ideogram (Gviz)")
} else {
  message("Install Gviz for genome ideogram: BiocManager::install('Gviz')")
}

# -------------------------------------------------------------------
# 8) Track-based plot (optional with Gviz)
# -------------------------------------------------------------------
if (requireNamespace("Gviz", quietly = TRUE)) {
  library(Gviz)
  set.seed(1)
  genome <- "hg19"
  chr <- "chr7"
  from <- 55000000
  to <- 55200000
  dat <- data.frame(
    start = seq(from, to, length.out = 100),
    end = seq(from, to, length.out = 100) + 5000,
    score = abs(rnorm(100, 10, 3))
  )
  dtrack <- DataTrack(range = dat, genome = genome, chromosome = chr, type = "histogram")
  plotTracks(list(dtrack), from = from, to = to, main = "Track-based plot (Gviz)")
}

message("Done. Plots printed to the active graphics device.")
