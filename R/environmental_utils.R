#' Calculate PCA from raster layers
#'
#' @param climwd Path to climate raster directory
#' @param study_area sf polygon of study area
#' @param aggr_factor Aggregation factor
#' @param noaxis Number of PCA axes to retain
#' @return List with PCA results
#' @keywords internal
#' @noRd
calculate_pca_from_rasters <- function(climwd, study_area, aggr_factor, noaxis) {

  # Load rasters
  rlist <- list.files(climwd, pattern = "\\.tif$", full.names = TRUE)

  if (length(rlist) == 0) {
    stop("No .tif files found in ", climwd)
  }

  clim_raster <- terra::rast(rlist)

  # Mask and crop
  clim_raster <- terra::mask(clim_raster, study_area)
  clim_raster <- terra::crop(clim_raster, study_area)

  # Aggregate if needed
  if (aggr_factor > 1) {
    clim_raster <- terra::aggregate(clim_raster, fact = aggr_factor, fun = "mean")
  }

  # Prepare data for PCA
  env_values <- as.data.frame(terra::values(clim_raster))
  complete_cases <- stats::complete.cases(env_values)
  env_values_clean <- env_values[complete_cases, ]

  # Standardize
  env_values_std <- apply(env_values_clean, 2, function(x) {
    (x - mean(x, na.rm = TRUE)) / stats::sd(x, na.rm = TRUE)
  })

  # Add small noise to avoid singularity
  set.seed(123)
  noise <- matrix(stats::runif(nrow(env_values_std) * ncol(env_values_std),
                               1e-5, 1e-4),
                  ncol = ncol(env_values_std))
  env_values_std <- env_values_std + noise

  # Run PCA
  pca_result <- psych::principal(env_values_std,
                                 nfactors = noaxis,
                                 rotate = "varimax",
                                 scores = TRUE)

  # Create PCA raster
  pca_raster <- clim_raster[[1:noaxis]]
  pca_scores_matrix <- matrix(NA, nrow = nrow(env_values), ncol = noaxis)
  pca_scores_matrix[complete_cases, ] <- pca_result$scores[, 1:noaxis]
  terra::values(pca_raster) <- pca_scores_matrix
  names(pca_raster) <- paste0("PC", 1:noaxis)

  # Extract PCA scores as data frame with coordinates
  pca_scores <- na.omit(terra::values(pca_raster[[1:2]]))

  # Convert to data frame with proper column names
  if (is.matrix(pca_scores)) {
    pca_scores <- as.data.frame(pca_scores)
  }
  names(pca_scores)[1:2] <- c("PC1", "PC2")

  # Add cell coordinates
  valid_cells <- which(complete_cases)
  xy <- terra::xyFromCell(pca_raster, valid_cells[1:nrow(pca_scores)])
  pca_scores$x <- xy[, 1]
  pca_scores$y <- xy[, 2]


  # Variance explained
  var_explained <- pca_result$Vaccounted["Proportion Var", 1:noaxis]

  # Save PCA results
  saveRDS(pca_result, "pca_calculation_results.rds")
  terra::writeRaster(pca_raster, "pca_rasters.tif", overwrite = TRUE)


  return(list(
    pca_raster = pca_raster,
    pca_scores = na.omit(terra::values(pca_raster[[1:2]])),
    pca_result = pca_result,
    variance_explained = var_explained
  ))
}

#' Create environmental space grid
#'
#' @param pca_raster SpatRaster with PCA scores
#' @param resolution Resolution for binning
#' @return SpatRaster of environmental space
#' @keywords internal
#' @noRd
create_env_space_grid <- function(pca_raster, resolution) {

  pca_values <- terra::values(pca_raster)

  xmin <- min(pca_values[, 1], na.rm = TRUE)
  xmax <- max(pca_values[, 1], na.rm = TRUE)
  ymin <- min(pca_values[, 2], na.rm = TRUE)
  ymax <- max(pca_values[, 2], na.rm = TRUE)

  env_space <- terra::rast(xmin = xmin, xmax = xmax,
                           ymin = ymin, ymax = ymax,
                           res = resolution)
  terra::values(env_space) <- 0
  names(env_space) <- "env_space"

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

  # Convertir a matriz si es data frame
  if (is.data.frame(pca_values)) {
    pca_values <- as.matrix(pca_values)
  }

  # Asegurar que tenemos al menos 2 columnas
  if (ncol(pca_values) < 2) {
    stop("pca_values must have at least 2 columns")
  }

  # Tomar las primeras 2 columnas como coordenadas
  coords <- pca_values[, 1:2]

  # Usar cellFromXY directamente
  cells <- terra::cellFromXY(env_space, coords)
  cells <- cells[!is.na(cells)]

  if (length(cells) == 0) {
    warning("No cells found for PCA values")
    return(env_space)
  }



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

  if (is.null(x) || is.null(y)) {
    warning("Cannot calculate Schoener's D: x or y is NULL")
    return(NA)
  }

  if (!is.numeric(x)) x <- as.numeric(x)
  if (!is.numeric(y)) y <- as.numeric(y)

  # Handle NA values
  x[is.na(x)] <- 0
  y[is.na(y)] <- 0

  # Normalize
  x_sum <- sum(x, na.rm = TRUE)
  y_sum <- sum(y, na.rm = TRUE)

  # Normalizar
  if (x_sum > 0 && !is.na(x_sum) && !is.infinite(x_sum)) {
    x <- x / x_sum
  } else {
    warning("Sum of x is zero or invalid")
    x <- rep(0, length(x))
  }

  if (y_sum > 0 && !is.na(y_sum) && !is.infinite(y_sum)) {
    y <- y / y_sum
  } else {
    warning("Sum of y is zero or invalid")
    y <- rep(0, length(y))
  }
  # Calculate D
  D <- 1 - (sum(abs(x - y), na.rm = TRUE) / 2)
  D <- max(0, min(1, D))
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
    null_vals <- terra::values(null_freq)
    null_vals[is.na(null_vals)] <- 0

    # Normalize and calculate D
    null_probs <- null_vals / sum(null_vals, na.rm = TRUE)

    null_d_values[i] <- calculate_schoeners_d(area_probs, null_probs[available_cells])
  }

  return(null_d_values)
}

#' Run statistical tests for environmental space
#'
#' @param area_pca PCA values for study area
#' @param ws_pca PCA values for well-surveyed cells
#' @return List of test results
#' @keywords internal
#' @noRd
run_statistical_tests_env <- function(area_pca, ws_pca) {

  results <- list()

  if (is.null(ws_pca) || nrow(ws_pca) == 0) {
    return(list(error = "No well-surveyed cells available"))
  }
  if (is.data.frame(area_pca)) area_pca <- as.matrix(area_pca[, c("PC1", "PC2")])
  if (is.data.frame(ws_pca)) ws_pca <- as.matrix(ws_pca[, c("PC1", "PC2")])

  for (axis in seq_len(ncol(area_pca))) {
    # Prepare data
    area_values <- area_pca[, axis]
    ws_values <- ws_pca[, axis]

    # Remove NAs
    area_values <- area_values[!is.na(area_values)]
    ws_values <- ws_values[!is.na(ws_values)]

    if (length(ws_values) == 0 || length(area_values) == 0) next

    # Kolmogorov-Smirnov test
    ks_test <- stats::ks.test(area_values, ws_values)

    results[[paste0("Axis_", axis)]] <- list(
        kolmogorov_smirnov = list(
        statistic = ks_test$statistic,
        p_value = ks_test$p.value
      )
    )

  }

  return(results)
}

