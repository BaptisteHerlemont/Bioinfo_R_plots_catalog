# Bioinformatics Plot Catalog (ggplot2)

This repository is a curated collection of **commonly used bioinformatics plots** implemented in **R with ggplot2**. Each R script corresponds to a category and contains multiple plots for that theme.

## How to run
- Display plots: `Rscript <script>.R`

## Categories

### Univariate distributions
Script: `plots_univariate.R`
Focus: single-variable distributions for QC and expression summaries.

![Univariate distributions](section-univariate-distributions.png)

### Comparisons between groups
Script: `comparisons-between-groups.R`
Focus: group-wise comparisons (box/violin/paired/bar + errors).

![Comparisons between groups](section-comparisons-between-groups.png)

### Relations between variables
Script: `relations-between-variables.R`
Focus: correlations, regressions, and density-aware scatters.

![Relations between variables](section-relations-between-variables.png)

### Matrices and high-dimensional data
Script: `matrices-high-dimensional.R`
Focus: heatmaps, distance matrices, oncoprints, and tiled matrices.

![Matrices and high-dimensional data](section-matrices-high-dimensional.png)

### Multivariate analyses
Script: `multivariate-analyses.R`
Focus: PCA, PCoA, UMAP, t-SNE, and biplots.

![Multivariate analyses](section-multivariate-analyses.png)

### Temporal and positional plots
Script: `temporal-positional-plots.R`
Focus: time-series and genome-position tracks.

![Temporal and positional plots](section-temporal-positional.png)

### Networks and graphs
Script: `networks-graphs.R`
Focus: network graphs, DAGs, Sankey/alluvial flows, phylogeny.

![Networks and graphs](section-networks-graphs.png)

### Specialized bioinformatics plots
Script: `specialized-bioinfo-plots.R`
Focus: Manhattan, volcano, MA, dot heatmaps, UpSet, circos, ideograms.

![Specialized bioinformatics plots](section-specialized-bioinfo.png)

## Notes
Some plots are optional and require extra packages (the scripts will print a message if a package is missing).
