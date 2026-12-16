# This is a helper script for Alpha_Beta_Diversity.Rproj

# ---------------- 1. Create phyloseq object ----------------- #

create_phyloseq_object <- function(otu_mat, metadata, taxonomy = NULL, tree = NULL) {
  
  # Make sure abundance columns match metadata rows
  shared_samples <- intersect(colnames(otu_mat), rownames(metadata))
  otu_mat <- otu_mat[, shared_samples, drop = FALSE]
  metadata <- metadata[shared_samples, , drop = FALSE]
  
  otu <- phyloseq::otu_table(otu_mat, taxa_are_rows = TRUE)
  samp <- phyloseq::sample_data(metadata)
  
  ps <- phyloseq::phyloseq(otu, samp)
  
  # Optional taxonomy
  if (!is.null(taxonomy)) {
    
    taxonomy <- as.matrix(taxonomy)
    taxonomy[] <- as.character(taxonomy)
    
    rownames(taxonomy) <- trimws(rownames(taxonomy))
    
    shared_taxa <- intersect(phyloseq::taxa_names(ps), rownames(taxonomy))
    
    if (length(shared_taxa) == 0) {
      warning("No matching feature IDs were found between the abundance table and taxonomy table. Taxonomy table was ignored.")
    } else {
      
      ps <- phyloseq::prune_taxa(shared_taxa, ps)
      taxonomy <- taxonomy[shared_taxa, , drop = FALSE]
      
      tax <- phyloseq::tax_table(taxonomy)
      ps <- phyloseq::merge_phyloseq(ps, tax)
    }
  }
  
  if (!is.null(tree)) {
    shared_taxa <- intersect(phyloseq::taxa_names(ps), tree$tip.label)
    ps <- phyloseq::prune_taxa(shared_taxa, ps)
    tree <- ape::keep.tip(tree, shared_taxa)
    ps <- phyloseq::merge_phyloseq(ps, phy_tree(tree))
  }
  
  ps
}