# DiversityMetrics
The repository contains R scripts for microbial community diversity analysis. 

**Main Application:**
- `app.R` - A Shiny web application that provides an interactive interface for the entire analysis pipeline

**Core Scripts:**
- `read_data.R` - Functions to load abundance tables, metadata, taxonomy tables, and phylogenetic trees from CSV/TSV files
- `filtering.R` - `filter_features_by_low_reads()` function that removes features with low read counts across samples
- `create_phyloseq.R` - `create_phyloseq_object()` function that constructs a phyloseq object combining abundance, metadata, taxonomy, and tree data
- `alpha_diversity.R` - Functions to calculate alpha diversity metrics:
  - `calculate_alpha()` - computes Richness, Observed, Shannon, and Simpson diversity indices
  - `calculate_faith_pd()` - computes Faith's Phylogenetic Diversity (requires a phylogenetic tree)
- `beta_diversity.R` - Functions to calculate beta diversity distance matrices:
  - `calculate_bray()` - Bray-Curtis dissimilarity
  - `calculate_unifrac()` - Weighted or unweighted UniFrac distances (requires a phylogenetic tree)
- `plotting.R` - Visualization functions:
  - `plot_pcoa()` - Principal Coordinates Analysis ordination plots
  - `plot_alpha()` - Alpha diversity boxplots with jitter points
  - `plot_distance_heatmap()` - Heatmap visualization of distance matrices
  - `plot_vertical_dissimilarity()` - Scatter plot showing dissimilarity vs vertical separation
- `permanova.R` - `run_location_permanova()` function that performs PERMANOVA analysis to test for significant differences in microbial communities between locations/sites
