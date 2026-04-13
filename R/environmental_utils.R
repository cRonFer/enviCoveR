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
  pca_scores <- matrix(NA, nrow = nrow(env_values), ncol = noaxis)
  pca_scores[complete_cases, ] <- pca_result$scores[, 1:noaxis]
  terra::values(pca_raster) <- pca_scores
  names(pca_raster) <- paste0("PC", 1:noaxis)

  # Variance explained
  var_explained <- pca_result$Vaccounted["Proportion Var", 1:noaxis]

  # Save PCA results
  saveRDS(pca_result, "pca_calculation_results.rds")
  terra::writeRaster(pca_raster, "pca_rasters.tif", overwrite = TRUE)

  # Plot variance explained
  plot_variance_explained_climatic(var_explained)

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

  if (length(cells) == 0) {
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

  # Handle NA values
  x[is.na(x)] <- 0
  y[is.na(y)] <- 0

  # Normalize
  x_sum <- sum(x, na.rm = TRUE)
  y_sum <- sum(y, na.rm = TRUE)

  if (x_sum > 0) x <- x / x_sum
  if (y_sum > 0) y <- y / y_sum

  # Calculate D
  D <- 1 - (sum(abs(x - y), na.rm = TRUE) / 2)

  return(D)
}

#' Run null model for Schoener's D (climatic version)
#'
#' @param env_space SpatRaster of environmental space
#' @param area_freq Frequency raster of study area
#' @param n_samples Number of samples to draw
#' @param replications Number of null replicates
#' @return Vector of null D values
#' @keywords internal
#' @noRd
run_null_model_climatic <- function(env_space, area_freq, n_samples, replications) {

  # Get available cells
  area_vals <- terra::values(area_freq)
  available_cells <- which(!is.na(area_vals))
  n_cells <- length(available_cells)

  if (n_cells == 0) {
    return(rep(NA, replications))
  }

  area_probs <- area_vals[available_cells]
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

  for (axis in seq_len(ncol(area_pca))) {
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
        chi_squared = as.numeric(kw_test$statistic),
        df = as.numeric(kw_test$parameter),
        p_value = kw_test$p.value
      ),
      kolmogorov_smirnov = list(
        statistic = ks_test$statistic,
        p_value = ks_test$p.value
      )
    )

    # Save to CSV
    save_kruskal_results(kw_test, paste0("Axis_", axis, "_kruskal_wallis.csv"))
  }

  return(results)
}

#' Save Kruskal-Wallis results to CSV
#'
#' @param test_result Kruskal-Wallis test result
#' @param filename Output filename
#' @keywords internal
#' @noRd
save_kruskal_results <- function(test_result, filename) {

  results_df <- data.frame(
    Chi_squared = as.numeric(test_result$statistic),
    DF = as.numeric(test_result$parameter),
    P_value = test_result$p.value,
    Method = test_result$method
  )

  write.csv(results_df, filename, row.names = FALSE)
  message(paste("Results saved to:", filename))
}

#' Plot variance explained by PCA
#'
#' @param var_explained Vector of variance explained
#' @keywords internal
#' @noRd
plot_variance_explained_climatic <- function(var_explained) {

  df <- data.frame(
    Component = paste0("PC", seq_along(var_explained)),
    Variance = var_explained * 100
  )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = Component, y = Variance)) +
    ggplot2::geom_bar(stat = "identity", fill = "steelblue") +
    ggplot2::geom_text(ggplot2::aes(label = paste0(round(Variance, 1), "%")),
                       vjust = -0.5, size = 4) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = "Variance Explained by PCA Components",
                  y = "Variance (%)", x = "Principal Component") +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))

  ggplot2::ggsave("variance_explained.png", p, width = 6, height = 5, dpi = 300)
}
