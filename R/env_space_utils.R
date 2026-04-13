#' Create environmental space grid
#'
#' @param pca_raster SpatRaster with PCA scores (at least 2 layers)
#' @param resolution Numeric. Resolution for binning
#' @return SpatRaster of environmental space
#' @keywords internal
#' @noRd
create_env_space <- function(pca_raster, resolution) {

  pca_values <- terra::values(pca_raster)

  xmin <- min(pca_values[, 1], na.rm = TRUE)
  xmax <- max(pca_values[, 1], na.rm = TRUE)
  ymin <- min(pca_values[, 2], na.rm = TRUE)
  ymax <- max(pca_values[, 2], na.rm = TRUE)

  env_space <- terra::rast(xmin = xmin, xmax = xmax,
                           ymin = ymin, ymax = ymax,
                           res = resolution)
  terra::values(env_space) <- 0

  return(env_space)
}

#' Calculate frequency of points in environmental space
#'
#' @param env_space SpatRaster of environmental space
#' @param pca_values Matrix of PCA scores
#' @return SpatRaster with frequency counts
#' @keywords internal
#' @noRd
calculate_env_space_frequency <- function(env_space, pca_values) {

  if (is.null(pca_values) || nrow(pca_values) == 0) {
    return(env_space)
  }

  # Extract cell numbers for each point
  cells <- terra::extract(env_space, pca_values, cells = TRUE)[, "cell"]
  cells <- cells[!is.na(cells)]

  # Count frequencies
  freq_table <- table(cells)

  # Create frequency raster
  env_freq <- env_space
  terra::values(env_freq)[as.numeric(names(freq_table))] <- as.numeric(freq_table)
  env_freq[env_freq == 0] <- NA

  return(env_freq)
}

#' Calculate Schoener's D overlap statistic
#'
#' @param x Probability distribution of area
#' @param y Probability distribution of samples
#' @return Schoener's D value (0-1)
#' @keywords internal
#' @noRd
calculate_schoeners_d <- function(x, y) {

  # Handle NA values
  x[is.na(x)] <- 0
  y[is.na(y)] <- 0

  # Normalize
  x <- x / sum(x, na.rm = TRUE)
  y <- y / sum(y, na.rm = TRUE)

  # Calculate D
  D <- 1 - (sum(abs(x - y), na.rm = TRUE) / 2)

  return(D)
}

#' Run null model for Schoener's D
#'
#' @param env_space SpatRaster of environmental space
#' @param area_freq Frequency raster of study area
#' @param n_samples Number of samples to draw
#' @param replications Number of null replicates
#' @return Vector of null D values
#' @keywords internal
#' @noRd
run_null_model <- function(env_space, area_freq, n_samples, replications) {

  # Get available cells
  available_cells <- which(!is.na(terra::values(area_freq)))
  n_cells <- length(available_cells)

  if (n_cells == 0) {
    return(rep(NA, replications))
  }

  area_probs <- terra::values(area_freq)[available_cells]
  area_probs <- area_probs / sum(area_probs, na.rm = TRUE)

  null_d_values <- numeric(replications)

  set.seed(42)
  for (i in seq_len(replications)) {
    # Sample cells with probability proportional to area frequency
    sampled_cells <- sample(available_cells, n_samples,
                            replace = TRUE, prob = area_probs)

    # Create null frequency raster
    null_freq <- env_space
    freq_table <- table(sampled_cells)
    terra::values(null_freq)[as.numeric(names(freq_table))] <- as.numeric(freq_table)
    null_freq[is.na(null_freq)] <- 0

    # Normalize and calculate D
    null_probs <- terra::values(null_freq)
    null_probs <- null_probs / sum(null_probs, na.rm = TRUE)

    null_d_values[i] <- calculate_schoeners_d(area_probs, null_probs[available_cells])
  }

  return(null_d_values)
}

#' Run statistical tests (Kruskal-Wallis and KS)
#'
#' @param area_pca PCA values for study area
#' @param ws_pca PCA values for well-surveyed cells
#' @param n_axes Number of PCA axes
#' @return List of test results
#' @keywords internal
#' @noRd
run_statistical_tests <- function(area_pca, ws_pca, n_axes) {

  results <- list()

  if (is.null(ws_pca) || nrow(ws_pca) == 0) {
    return(list(error = "No well-surveyed cells available"))
  }

  for (axis in seq_len(n_axes)) {
    # Prepare data
    area_values <- area_pca[, axis]
    ws_values <- ws_pca[, axis]

    # Remove NAs
    area_values <- area_values[!is.na(area_values)]
    ws_values <- ws_values[!is.na(ws_values)]

    if (length(ws_values) == 0) next

    # Kruskal-Wallis test
    combined <- c(area_values, ws_values)
    group <- factor(c(rep("area", length(area_values)),
                      rep("ws", length(ws_values))))

    kw_test <- stats::kruskal.test(combined ~ group)

    # Kolmogorov-Smirnov test
    ks_test <- stats::ks.test(area_values, ws_values)

    results[[paste0("Axis_", axis)]] <- list(
      kruskal_wallis = list(
        chi_squared = kw_test$statistic,
        df = kw_test$parameter,
        p_value = kw_test$p.value
      ),
      kolmogorov_smirnov = list(
        statistic = ks_test$statistic,
        p_value = ks_test$p.value
      )
    )
  }

  return(results)
}

#' Standardize function for PCA
#'
#' @param x Numeric vector
#' @return Standardized vector
#' @keywords internal
#' @noRd
std <- function(x) {
  (x - mean(x, na.rm = TRUE)) / stats::sd(x, na.rm = TRUE)
}
