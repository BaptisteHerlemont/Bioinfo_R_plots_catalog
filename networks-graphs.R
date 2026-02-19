# Networks and graphs (ggplot2 + MetBrewer)
# Run from repo root:
#   Rscript networks-graphs.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(MetBrewer)
})

set.seed(505)

pal <- MetBrewer::met.brewer("Hiroshige", 8, type = "discrete")

base_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "grey30"),
    panel.grid = element_blank(),
    legend.position = "top"
  )

# -------------------------------------------------------------------
# Network graph (optional with igraph + ggraph)
# -------------------------------------------------------------------
p_net <- NULL
if (requireNamespace("igraph", quietly = TRUE) && requireNamespace("ggraph", quietly = TRUE)) {
  library(igraph)
  library(ggraph)

  edges <- tibble(
    from = sample(LETTERS[1:12], 20, replace = TRUE),
    to = sample(LETTERS[1:12], 20, replace = TRUE)
  ) %>%
    filter(from != to)

  g <- graph_from_data_frame(edges, directed = FALSE)
  V(g)$degree <- degree(g)
  V(g)$type <- sample(c("TF", "Gene"), vcount(g), replace = TRUE)

  p_net <- ggraph(g, layout = "fr") +
    geom_edge_link(alpha = 0.5, color = "grey70") +
    geom_node_point(aes(size = degree, color = type), alpha = 0.9) +
    geom_node_text(aes(label = name), repel = TRUE, size = 3) +
    scale_color_manual(values = c("TF" = pal[2], "Gene" = pal[6])) +
    labs(
      title = "Network graph",
      subtitle = "Force-directed layout",
      size = "Degree",
      color = "Node type"
    ) +
    base_theme

  print(p_net)
} else {
  message("Install igraph + ggraph for network plots: install.packages(c('igraph','ggraph'))")
}

# -------------------------------------------------------------------
# DAG-like plot (simple hierarchy with ggplot2)
# -------------------------------------------------------------------
dag_df <- tibble(
  node = c("Root", "A", "B", "C", "D", "E"),
  x = c(2, 1, 3, 0.5, 1.5, 3),
  y = c(3, 2, 2, 1, 1, 1)
)

edges_df <- tibble(
  from = c("Root", "Root", "A", "A", "B"),
  to = c("A", "B", "C", "D", "E")
) %>%
  left_join(dag_df, by = c("from" = "node")) %>%
  rename(x = x, y = y) %>%
  left_join(dag_df, by = c("to" = "node"), suffix = c("_from", "_to"))

p_dag <- ggplot() +
  geom_segment(data = edges_df, aes(x = x_from, y = y_from, xend = x_to, yend = y_to),
               color = "grey60", linewidth = 0.8, arrow = arrow(length = unit(0.12, "inches"))) +
  geom_point(data = dag_df, aes(x = x, y = y), size = 4, color = pal[3]) +
  geom_text(data = dag_df, aes(x = x, y = y, label = node), vjust = -1) +
  labs(
    title = "DAG-like plot",
    subtitle = "Simple directed acyclic graph",
    x = NULL,
    y = NULL
  ) +
  base_theme

print(p_dag)

# -------------------------------------------------------------------
# Tree / phylogeny (optional with ape)
# -------------------------------------------------------------------
if (requireNamespace("ape", quietly = TRUE)) {
  library(ape)
  tree <- rtree(10)
  plot(tree, main = "Phylogenetic tree (ape)")
} else {
  message("Install ape for phylogenetic tree: install.packages('ape')")
}

# -------------------------------------------------------------------
# Sankey / alluvial (optional with ggalluvial)
# -------------------------------------------------------------------
p_alluv <- NULL
if (requireNamespace("ggalluvial", quietly = TRUE)) {
  library(ggalluvial)
  alluv_df <- tibble(
    stage1 = sample(c("A", "B", "C"), 120, replace = TRUE),
    stage2 = sample(c("X", "Y"), 120, replace = TRUE),
    stage3 = sample(c("M", "N", "O"), 120, replace = TRUE)
  ) %>%
    count(stage1, stage2, stage3)

  p_alluv <- ggplot(alluv_df,
                    aes(axis1 = stage1, axis2 = stage2, axis3 = stage3, y = n)) +
    geom_alluvium(aes(fill = stage1), alpha = 0.7) +
    geom_stratum(width = 0.2, fill = "grey90", color = "grey50") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum))) +
    scale_fill_manual(values = pal[1:3]) +
    scale_x_discrete(limits = c("Stage 1", "Stage 2", "Stage 3")) +
    labs(
      title = "Sankey / alluvial plot",
      subtitle = "Flow between categorical stages",
      y = "Count",
      fill = "Stage 1"
    ) +
    base_theme

  print(p_alluv)
} else {
  message("Install ggalluvial for alluvial plots: install.packages('ggalluvial')")
}

message("Done. Plots printed to the active graphics device.")
