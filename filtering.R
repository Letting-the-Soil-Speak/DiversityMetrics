filter_features_by_low_reads <- function(otu_mat, read_cutoff = 10, low_sample_cutoff = 1) {
  
  if (is.null(otu_mat) || length(dim(otu_mat)) != 2) {
    stop("The abundance table must be a two-dimensional matrix or data frame.")
  }
  
  if (nrow(otu_mat) == 0 || ncol(otu_mat) == 0) {
    stop("The abundance table has zero rows or columns before filtering.")
  }
  
  if (is.null(rownames(otu_mat))) {
    stop("The abundance table must have FeatureIDs as row names.")
  }
  
  if (is.null(colnames(otu_mat))) {
    stop("The abundance table must have sample names as column names.")
  }
  
  if (is.na(read_cutoff) || read_cutoff < 0) {
    stop("The read cutoff must be a number greater than or equal to 0.")
  }
  
  if (is.na(low_sample_cutoff) || low_sample_cutoff < 1) {
    stop("The sample cutoff must be at least 1.")
  }
  
  if (low_sample_cutoff > ncol(otu_mat)) {
    stop(
      paste0(
        "The sample cutoff is larger than the number of samples. ",
        "You entered ", low_sample_cutoff, 
        ", but the abundance table has only ", ncol(otu_mat), " samples."
      )
    )
  }
  
  # Preserve row and column names
  feature_ids <- rownames(otu_mat)
  sample_ids <- colnames(otu_mat)
  
  # Convert to numeric matrix safely
  otu_df <- as.data.frame(otu_mat, check.names = FALSE)
  otu_df[] <- lapply(otu_df, function(x) suppressWarnings(as.numeric(x)))
  otu_num <- as.matrix(otu_df)
  
  rownames(otu_num) <- feature_ids
  colnames(otu_num) <- sample_ids
  
  if (any(is.na(otu_num))) {
    stop(
      paste0(
        "NAs were introduced while converting the abundance table to numeric values. ",
        "Check for non-numeric values in your abundance table."
      )
    )
  }
  
  # Count, for each feature, how many samples have read_cutoff or fewer reads
  low_read_sample_counts <- rowSums(otu_num <= read_cutoff)
  
  # Remove feature if at least low_sample_cutoff samples are low-read
  features_to_remove <- low_read_sample_counts >= low_sample_cutoff
  
  filtered_otu <- otu_num[!features_to_remove, , drop = FALSE]
  
  if (nrow(filtered_otu) == 0) {
    stop(
      paste0(
        "The low-read filter removed all features. ",
        "Try lowering the read cutoff or increasing the number of samples required for removal."
      )
    )
  }
  
  summary <- data.frame(
    read_cutoff = read_cutoff,
    low_sample_cutoff = low_sample_cutoff,
    original_features = nrow(otu_num),
    removed_features = sum(features_to_remove),
    remaining_features = nrow(filtered_otu),
    original_samples = ncol(otu_num)
  )
  
  feature_report <- data.frame(
    FeatureID = rownames(otu_num),
    low_read_sample_count = low_read_sample_counts,
    removed = features_to_remove
  )
  
  list(
    otu_mat = filtered_otu,
    summary = summary,
    feature_report = feature_report
  )
}