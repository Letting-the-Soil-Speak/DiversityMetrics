run_location_permanova <- function(
    ps, sample_ids, analysis, profile_id = NULL, permutations = 999
) {
  md <- methods::as(phyloseq::sample_data(ps), "data.frame")
  
  required <- c("site", "location_id")
  if (identical(analysis, "depth")) {
    required <- c(required, "profile_id", "depth_cm")
  }
  missing <- setdiff(required, names(md))
  if (length(missing)) {
    stop("Missing metadata columns: ", paste(missing, collapse = ", "))
  }
  
  ids <- intersect(phyloseq::sample_names(ps), sample_ids)
  if (!length(ids)) stop("Select at least one soil collection.")
  
  md <- md[ids, , drop = FALSE]
  site <- trimws(as.character(md[["site"]]))
  location <- trimws(as.character(md[["location_id"]]))
  
  if (identical(analysis, "depth")) {
    if (length(profile_id) != 1L || is.na(profile_id) || !nzchar(profile_id)) {
      stop("Choose the SFM profile to analyze.")
    }
    profile <- trimws(as.character(md[["profile_id"]]))
    keep <- !is.na(site) & site == "SFM" &
      !is.na(profile) & profile == profile_id
  } else {
    keep <- site %in% c("SFM", "FB")
  }
  
  ids <- ids[keep]
  site <- site[keep]
  location <- location[keep]
  if (!length(ids)) stop("No selected soil collections match this analysis.")
  if (anyNA(location) || any(!nzchar(location))) {
    stop("Every included collection needs a location_id.")
  }
  
  # Combine collections only if they share both site and location.
  location_key <- paste(site, location, sep = " / ")
  first <- !duplicated(location_key)
  location_md <- data.frame(
    site = factor(site[first]),
    location_id = location[first],
    row.names = location_key[first]
  )
  collections <- table(location_key)
  location_md$n_collections <- as.integer(collections[rownames(location_md)])
  
  if (identical(analysis, "depth")) {
    depth <- suppressWarnings(as.numeric(as.character(md[["depth_cm"]][keep])))
    if (any(!is.finite(depth))) {
      stop("Every included collection in this profile needs a numeric depth_cm.")
    }
    if (any(vapply(split(depth, location_key),
                   function(x) length(unique(x)) != 1L, logical(1)))) {
      stop("Collections from the same location must have the same depth_cm.")
    }
    location_md$depth_cm <- depth[first]
    
    if (nrow(location_md) < 3L || length(unique(location_md$depth_cm)) < 2L) {
      stop("Select at least three locations spanning at least two depths.")
    }
  } else {
    n_by_site <- table(factor(location_md$site, levels = c("SFM", "FB")))
    if (any(n_by_site < 2L)) {
      stop("Select at least two locations in each site.")
    }
  }
  
  counts <- methods::as(phyloseq::otu_table(ps), "matrix")
  if (phyloseq::taxa_are_rows(ps)) counts <- t(counts)
  counts <- counts[ids, , drop = FALSE]
  
  if (any(!is.finite(counts)) || any(counts < 0)) {
    stop("Bray–Curtis requires finite, nonnegative abundances.")
  }
  totals <- rowSums(counts)
  if (any(totals == 0)) {
    stop(
      "These collections have zero reads after filtering: ",
      paste(ids[totals == 0], collapse = ", "),
      ". Adjust the filter or deselect them."
    )
  }
  
  relative <- sweep(counts, 1, totals, "/")
  location_sums <- rowsum(relative, location_key, reorder = FALSE)
  location_sums <- location_sums[rownames(location_md), , drop = FALSE]
  location_abund <- sweep(location_sums, 1, location_md$n_collections, "/")
  
  d <- vegan::vegdist(location_abund, method = "bray")
  if (!any(as.numeric(d) > 0)) {
    stop("All location profiles are identical; there is no variation to test.")
  }
  
  model <- if (identical(analysis, "depth")) {
    model <- d ~ depth_cm
  } else {
    model <- d ~ site
  }
  fit <- vegan::adonis2(
    model, data = location_md, permutations = permutations, by = "terms"
  )
  
  list(
    fit = fit,
    locations = location_md,
    n_collections = length(ids),
    distances = d
  )
}