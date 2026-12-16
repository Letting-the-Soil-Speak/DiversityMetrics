# This is a helper script for Alpha_Beta_Diversity.Rproj

okabe_ito_palette <- function(n) {
  
  base_palette <- c(
    "#E69F00", # orange
    "#56B4E9", # sky blue
    "#009E73", # bluish green
    "#F0E442", # yellow
    "#0072B2", # blue
    "#D55E00", # vermillion
    "#CC79A7", # reddish purple
    "#000000"  # black
  )
  
  if (n <= length(base_palette)) {
    return(base_palette[seq_len(n)])
  } else {
    warning(
      paste0(
        "More than ", length(base_palette),
        " groups detected. Extending the Okabe-Ito palette by interpolation."
      )
    )
    return(grDevices::colorRampPalette(base_palette)(n))
  }
}

# ---------------- 1. PCoA Plot ----------------- #

plot_pcoa <- function(ps, dist_obj, color_var = NULL, shape_var = NULL,
                      title = "PCoA plot") {
  
  ord <- phyloseq::ordinate(ps, method = "PCoA", distance = dist_obj)
  ord_df <- phyloseq::plot_ordination(ps, ord, type = "samples", justDF = TRUE)
  
  p <- ggplot2::ggplot(
    ord_df,
    ggplot2::aes(x = Axis.1, y = Axis.2)
  )
  
  if (!is.null(color_var) && color_var %in% colnames(ord_df)) {
    
    # Force color variable to be categorical for Okabe-Ito palette
    ord_df[[color_var]] <- as.factor(ord_df[[color_var]])
    
    p <- ggplot2::ggplot(
      ord_df,
      ggplot2::aes(
        x = Axis.1,
        y = Axis.2,
        color = .data[[color_var]]
      )
    )
    
    color_levels <- levels(droplevels(ord_df[[color_var]]))
    
    color_values <- stats::setNames(
      okabe_ito_palette(length(color_levels)),
      color_levels
    )
    
    p <- p + ggplot2::scale_color_manual(values = color_values, drop = FALSE)
  }
  
  if (!is.null(shape_var) && shape_var %in% colnames(ord_df)) {
    p <- p + ggplot2::aes(shape = .data[[shape_var]])
  }
  
  p +
    ggplot2::geom_point(size = 4, alpha = 0.85) +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::labs(
      title = title,
      x = "PCoA axis 1",
      y = "PCoA axis 2",
      color = color_var
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      panel.grid = ggplot2::element_blank()
    )
}

# ---------------- 2. Alpha-diversity plot ----------------- #

alpha_metric_label <- function(metric) {
  
  labels <- c(
    "Richness" = "Observed richness",
    "Observed" = "Observed richness",
    "Shannon" = "Shannon diversity",
    "Simpson" = "Simpson diversity",
    "FaithPD" = "Faith's phylogenetic diversity"
  )
  
  if (metric %in% names(labels)) {
    labels[[metric]]
  } else {
    metric
  }
}

plot_alpha <- function(alpha_df, metric = "Shannon", group_var = NULL,
                       color_var = NULL, title = "Alpha diversity") {
  
  if (is.null(group_var)) {
    group_var <- "SampleID"
  }
  
  p <- ggplot2::ggplot(
    alpha_df,
    ggplot2::aes(
      x = .data[[group_var]],
      y = .data[[metric]]
    )
  )
  
  if (!is.null(color_var) && color_var %in% colnames(alpha_df)) {
    
    # Force color variable to be categorical for Okabe-Ito palette
    alpha_df[[color_var]] <- as.factor(alpha_df[[color_var]])
    
    p <- ggplot2::ggplot(
      alpha_df,
      ggplot2::aes(
        x = .data[[group_var]],
        y = .data[[metric]],
        color = .data[[color_var]]
      )
    )
    
    color_levels <- levels(droplevels(alpha_df[[color_var]]))
    
    color_values <- stats::setNames(
      okabe_ito_palette(length(color_levels)),
      color_levels
    )
    
    p <- p + ggplot2::scale_color_manual(values = color_values, drop = FALSE)
  }
  
  p +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.4) +
    ggplot2::geom_jitter(width = 0.15, size = 3, alpha = 0.85) +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::labs(
      title = title,
      x = group_var,
      y = alpha_metric_label(metric),
      color = color_var
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid = ggplot2::element_blank()
    )
}

# ---------------- 3. Beta-diversity Heatmap ----------------- #

plot_distance_heatmap <- function(dist_obj, title = "Beta-diversity distance heatmap") {
  
  dist_mat <- as.matrix(dist_obj)
  
  heat_df <- as.data.frame(dist_mat) %>%
    tibble::rownames_to_column("Sample1") %>%
    pivot_longer(
      cols = -Sample1,
      names_to = "Sample2",
      values_to = "Distance"
    )
  
  ggplot(heat_df, aes(x = Sample1, y = Sample2, fill = Distance)) +
    geom_tile(color = "white") +
    scale_fill_viridis_c() +
    coord_fixed() +
    theme_bw(base_size = 12) +
    labs(
      title = title,
      x = NULL,
      y = NULL,
      fill = "Distance"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid = element_blank()
    )
}

# ---------------- 4. PERMANOVA plot ----------------- #

plot_vertical_dissimilarity <- function(result) {
  locations <- result$locations
  ids <- rownames(locations)
  
  d <- as.matrix(result$distances)[ids, ids, drop = FALSE]
  pairs <- utils::combn(seq_along(ids), 2)
  i <- pairs[1, ]
  j <- pairs[2, ]
  
  points <- data.frame(
    separation_cm = abs(locations$depth_cm[i] - locations$depth_cm[j]),
    bray_curtis = d[cbind(i, j)],
    comparison = ifelse(
      locations$location_id[i] == "SFM01" |
        locations$location_id[j] == "SFM01",
      "Includes SFM01",
      "Other pairs"
    )
  )
  
  ggplot2::ggplot(
    points,
    ggplot2::aes(x = separation_cm, y = bray_curtis, color = comparison)
  ) +
    ggplot2::geom_point(size = 3, alpha = 0.9) +
    ggplot2::scale_color_manual(
      values = c("Includes SFM01" = "#D55E00", "Other pairs" = "#0072B2")
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(
      title = "Bray–Curtis dissimilarity vs. vertical separation",
      x = "Vertical separation (cm)",
      y = "Bray–Curtis dissimilarity",
      color = NULL,
      caption = "Each point is a pair of locations. Pairs share locations and are not independent."
    ) +
    ggplot2::theme_bw(base_size = 13)
}