# This is a helper script for Alpha_Beta_Diversity.Rproj

# ---------------- 1. Bray-Curtis ----------------- #
calculate_bray <- function(ps) {
  phyloseq::distance(ps, method = "bray")
}

# ---------------- 2. Unifraq ----------------- #
calculate_unifrac <- function(ps, weighted = TRUE) {
  if (is.null(phy_tree(ps, errorIfNULL = FALSE))) {
    stop("UniFrac requires a phylogenetic tree.")
  }
  
  phyloseq::UniFrac(
    ps,
    weighted = weighted,
    normalized = TRUE,
    parallel = FALSE,
    fast = TRUE
  )
}