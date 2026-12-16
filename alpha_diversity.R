# This is a helper script for Alpha_Beta_Diversity.Rproj

# ---------------- 1. Richness, Shannon and Simpson ----------------- #

calculate_alpha <- function(ps) {
  
  otu <- as(phyloseq::otu_table(ps), "matrix")
  
  if (phyloseq::taxa_are_rows(ps)) {
    otu <- t(otu)
  }
  
  observed_richness <- vegan::specnumber(otu)
  
  alpha <- data.frame(
    SampleID = rownames(otu),
    Richness = observed_richness,
    Observed = observed_richness,
    Shannon = vegan::diversity(otu, index = "shannon"),
    Simpson = vegan::diversity(otu, index = "simpson")
  )
  
  metadata <- as.data.frame(phyloseq::sample_data(ps))
  metadata$SampleID <- rownames(metadata)
  
  dplyr::left_join(alpha, metadata, by = "SampleID")
}

# ---------------- 2. Faith's PD ----------------- #

calculate_faith_pd <- function(ps) {
  if (is.null(phyloseq::phy_tree(ps, errorIfNULL = FALSE))) {
    stop("Faith's PD requires a phylogenetic tree.")
  }
  
  otu <- as(phyloseq::otu_table(ps), "matrix")
  
  if (taxa_are_rows(ps)) {
    otu <- t(otu)
  }
  
  tree <- phyloseq::phy_tree(ps)
  
  # Ensure taxa match tree tips
  shared_taxa <- intersect(colnames(otu), tree$tip.label)
  otu <- otu[, shared_taxa, drop = FALSE]
  tree <- ape::keep.tip(tree, shared_taxa)
  
  pd_result <- picante::pd(otu, tree, include.root = FALSE)
  
  out <- data.frame(
    SampleID = rownames(pd_result),
    FaithPD = pd_result$PD
  )
  
  metadata <- as.data.frame(phyloseq::sample_data(ps))
  metadata$SampleID <- rownames(metadata)
  
  dplyr::left_join(out, metadata, by = "SampleID")
}