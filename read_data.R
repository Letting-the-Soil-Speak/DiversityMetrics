# This is a helper script for Alpha_Beta_Diversity.Rproj

# ---------------- 1. Load abundance table ----------------- #

read_abundance_table <- function(path, delim = ",") {
  if (delim == ",") {
    dat <- readr::read_csv(path, show_col_types = FALSE)
  } else if (delim == "\t") {
    dat <- readr::read_tsv(path, show_col_types = FALSE)
  } else {
    dat <- readr::read_delim(path, delim = delim, show_col_types = FALSE)
  }
  
  dat <- as.data.frame(dat)
  
  feature_ids <- dat[[1]]
  dat <- dat[, -1, drop = FALSE]
  rownames(dat) <- feature_ids
  
  as.matrix(dat)
}

# ---------------- 2. Load metadata ----------------- #

read_metadata <- function(path, delim = ",") {
  if (delim == ",") {
    dat <- readr::read_csv(path, show_col_types = FALSE)
  } else if (delim == "\t") {
    dat <- readr::read_tsv(path, show_col_types = FALSE)
  } else {
    dat <- readr::read_delim(path, delim = delim, show_col_types = FALSE)
  }
  
  dat <- as.data.frame(dat)
  rownames(dat) <- dat[[1]]
  dat
}

# ---------------- 3. Load taxonomy table ----------------- #

read_taxonomy <- function(path, delim = ",") {
  
  if (delim == ",") {
    dat <- readr::read_csv(path, show_col_types = FALSE)
  } else if (delim == "\t") {
    dat <- readr::read_tsv(path, show_col_types = FALSE)
  } else {
    dat <- readr::read_delim(path, delim = delim, show_col_types = FALSE)
  }
  
  dat <- as.data.frame(dat)
  
  if (ncol(dat) < 2) {
    stop("The taxonomy table must have at least two columns: FeatureID plus at least one taxonomy column.")
  }
  
  feature_ids <- dat[[1]]
  dat <- dat[, -1, drop = FALSE]
  
  rownames(dat) <- trimws(as.character(feature_ids))
  colnames(dat) <- trimws(colnames(dat))
  
  # Convert all taxonomy values to character
  dat[] <- lapply(dat, as.character)
  
  tax_mat <- as.matrix(dat)
  tax_mat[] <- as.character(tax_mat)
  
  return(tax_mat)
}

# ---------------- 4. Load phylogenetic tree ----------------- #

## NOT SUPPORTED YET
