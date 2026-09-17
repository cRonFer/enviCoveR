#' Calculate multi-axis PCA for environmental space analysis
#'
#' Performs PCA on environmental raster layers to reduce dimensionality and
#' create an environmental space for biodiversity analyses.
#'
#' @param env_wd Character. Path to directory containing climate raster files (.tif)
#' @param study_area_pol sf polygon defining the study area boundary
#' @param dir_e Character. Name of the output directory for this analysis
#' @param root_wd Character. Root working directory path (default: "~")
#' @param aggr_factor Numeric. Aggregation factor for raster resampling (default: 1)
#' @param noaxis Integer. Number of PCA axes to retain (default: 4)
#' @param env_space_res Numeric. Resolution for environmental space binning (default: 0.2)
#' @param crs Numeric. Coordinate reference system (default: 4326)
#'
#' @return A list containing:
#'   \item{pca_results}{PCA object from psych::principal}
#'   \item{pca_raster}{SpatRaster with PCA scores}
#'   \item{env_space}{SpatRaster of environmental space}
#'   \item{variance_explained}{Vector of variance explained by each axis}
#'
#' @export
#'
#' @examples
#' \dontrun{
#' pca_result <- calculate_multaxis_pca(
#'   env_wd = "path/to/climate/rasters",
#'   study_area_pol = study_area_pol,
#'   dir_e = "pca_analysis",
#'   noaxis = 4,
#'   env_space_res = 0.2
#' )
#' }
#'
#' @importFrom terra rast mask crop aggregate values
#' @importFrom psych principal
#' @importFrom sf st_bbox
#' @importFrom stats na.omit runif sd
#' @importFrom ggplot2 labs theme element_rect element_text coord_sf ggsave
calculate_multaxis_pca <- function(env_wd,
                                   study_area_pol,
                                   dir_e,
                                   root_wd = "~",
                                   aggr_factor = 1,
                                   noaxis = 2,
                                   env_space_res = 0.2,
                                   crs = 4326) {


  # Validate inputs
  if (!dir.exists(env_wd)) {
    stop("Climate directory does not exist: ", env_wd)
  }

  if (!inherits(study_area_pol, "sf")) {
    stop("study_area must be an sf object")
  }

  # Create output directory
  output_dir <- create_and_set_directory(dir_e = paste0("outputs/multAxisPCA_",
                                                        dir_e),
                                         root_wd = root_wd)
  on.exit(setwd(root_wd))

  # Load climate rasters
  message("Loading climate rasters...")
  rlist <- list.files(env_wd, pattern = "\\.tif$", full.names = TRUE)

  if (length(rlist) == 0) {
    stop("No .tif files found in ", env_wd)
  }

  env_raster <- terra::rast(rlist)

  # Mask and crop to study area
  message("Masking and cropping to study area...")
  env_raster <- terra::mask(env_raster, study_area_pol)
  env_raster <- terra::crop(env_raster, study_area_pol)

  # Aggregate if needed
  if (aggr_factor > 1) {
    message(paste("Aggregating rasters with factor", aggr_factor))
    env_raster <- terra::aggregate(env_raster, fact = aggr_factor, fun = "mean")
  }

  # Standardize and prepare for PCA
  message("Standardizing environmental variables...")
  env_values <- as.data.frame(terra::values(env_raster))
  complete_cases <- stats::complete.cases(env_values)
  # Standardize
  env_values_clean <- env_values[complete_cases, ]

  env_values_std <- apply(env_values_clean, 2, function(x) {
    (x - mean(x, na.rm = TRUE)) / stats::sd(x, na.rm = TRUE)
  })

  # Add small random noise to avoid singularity
  set.seed(123)
  noise <- matrix(stats::runif(nrow(env_values_std) * ncol(env_values_std),
                               1e-5, 1e-4),
                  ncol = ncol(env_values_std))
  env_values_std <- env_values_std + noise

  # Run PCA
  message(paste("Running PCA with", noaxis, "components..."))
  pca_result <- psych::principal(env_values_std,
                                 nfactors = noaxis,
                                 rotate = "varimax",
                                 scores = TRUE)
  # Perform broken-stick analysis
  eigenvalues <- pca_result$values
  var_explained <- eigenvalues[1:noaxis] / sum(eigenvalues)
  names(var_explained) <- paste0("PC", 1:noaxis)
  var_explained_rotated <- pca_result$Vaccounted["Proportion Var", 1:noaxis]

  bs_results <- broken_stick_analysis(eigenvalues)
  # Print broken-stick results
  message("\n========== BROKEN-STICK ANALYSIS ==========")
  message("Observed vs Expected Variance (%):")
  for (i in 1:length(eigenvalues)) {
    status <- if (bs_results$significant[i]) "SIGNIFICANT" else "non-significant"
    message(sprintf("  PC%d: observed = %.2f%%, expected = %.2f%% -> %s",
                    i,
                    bs_results$observed_prop[i],
                    bs_results$expected_prop[i],
                    status))
  }
  message(sprintf("\nNumber of significant axes: %d", bs_results$n_significant))
  if (bs_results$n_significant >= 2) {
    message("PC1 and PC2 are both significant (recommended for environmental space)")
  } else if (bs_results$pc1_significant && !bs_results$pc2_significant) {
    message("Only PC1 is significant. Consider using PC1 for environmental space")
  } else {
    message("No axes are significant. Consider reviewing the data or variables")
  }
  message("============================================\n")

  # Create PCA raster
  message("Creating PCA raster layers...")
  pca_raster <- env_raster[[1:noaxis]]
  pca_scores <- matrix(NA, nrow = nrow(env_values), ncol = noaxis)
  pca_scores[complete_cases, ] <- pca_result$scores[, 1:noaxis]
  terra::values(pca_raster) <- pca_scores

  # Name the layers
  names(pca_raster) <- paste0("PC", 1:noaxis)

  # Calculate variance explained
  var_explained <- pca_result$Vaccounted["Proportion Var", 1:noaxis]
  cum_var_explained <- cumsum(var_explained)

  # Print variance explained messages
  message("\n========== PCA VARIANCE EXPLANATION ==========")
  for (i in seq_along(var_explained)) {
    message(sprintf("PC%d: %.2f%% of variance (cumulative: %.2f%%)",
                    i, var_explained[i] * 100, cum_var_explained[i] * 100))
  }
  message("===============================================\n")

  # Selection of axis
  if (noaxis > 2) {
    message("\n========== AXIS SELECTION RECOMMENDATION ==========")
    message("Based on explained variance:")
    for (i in 1:noaxis) {
      message(sprintf("  PC%d: %.2f%%", i, var_explained[i] * 100))
    }
    message("\nRecommendation: Select axes that cumulatively explain >70-80% of variance")
    message("For environmental coverage analysis, PC1 and PC2 will be used.")
    message("====================================================\n")
  } else {
    message("\n========== AXIS SELECTION ==========")
    message("Using PC1 and PC2 for environmental space analysis")
    message("====================================\n")
  }

  # Create clean variable names for biplot (reproducible: var1, var2, var3, ...)
  loadings_df <- as.data.frame(pca_result$loadings[, 1:2])
  n_vars <- nrow(loadings_df)
  loadings_df$var <- paste0("var", 1:n_vars)
  colnames(loadings_df)[1:2] <- c("PC1", "PC2")

  scores_df <- as.data.frame(pca_result$scores[, 1:2])
  colnames(scores_df)[1:2] <- c("PC1", "PC2")

  # expanded limits
  max_abs <- max(abs(scores_df$PC1), abs(scores_df$PC2),
                 abs(loadings_df$PC1) * 3, abs(loadings_df$PC2) * 3,
                 na.rm = TRUE)

  expansion <- 0.75
  limit <- max_abs * expansion

  # Creat biplot
  biplot_ggplot <- ggplot2::ggplot() +

    ggplot2::geom_point(data = scores_df,
                        ggplot2::aes(x = PC1, y = PC2),
                        alpha = 0.3, size = 0.8, color = "black") +

    ggplot2::geom_segment(data = loadings_df,
                          ggplot2::aes(x = 0, y = 0, xend = PC1 * 3, yend = PC2 * 3),
                          arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm")),
                          color = "gray40", linewidth = 0.8) +

    ggplot2::geom_text(data = loadings_df,
                       ggplot2::aes(x = PC1 * 3.2, y = PC2 * 3.2, label = var),
                       color = "darkblue", size = 4, fontface = "bold") +

    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        color = "gray50", linewidth = 0.5) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        color = "gray50", linewidth = 0.5) +

    ggplot2::coord_cartesian(xlim = c(-limit, limit), ylim = c(-limit, limit)) +

    ggplot2::labs(title = "PCA Biplot",
                  x = "PC1",
                  y = "PC2") +
    ggplot2::theme_minimal() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5,
                                                      face = "bold", size = 14),
                   axis.title = ggplot2::element_text(face = "bold"),
                   axis.text = ggplot2::element_text(color = "black"),
                   panel.grid.minor = ggplot2::element_blank())


  ggplot2::ggsave("PCA_Biplot.png", biplot_ggplot,
                  width = 8, height = 8, dpi = 600)
  message("Biplot saved to: PCA_Biplot.png")

  # Create and save PCA maps for each axis
  message("Creating PCA maps...")

  for (i in 1:noaxis) {
    # Convert PCA raster layer to data frame for plotting
    pca_layer <- pca_raster[[i]]
    pca_df <- as.data.frame(pca_layer, xy = TRUE)
    names(pca_df)[3] <- "value"
    pca_df <- pca_df[!is.na(pca_df$value), ]

    # Create map
    pca_map <- ggplot2::ggplot() +
      ggplot2::geom_sf(data = study_area_pol, fill = "lightgrey",
                       color = "darkgrey", linewidth = 0.3) +
      ggplot2::geom_raster(data = pca_df, ggplot2::aes(x = x, y = y,
                                                       fill = value)) +
      ggplot2::scale_fill_viridis_c(option = "plasma",
                                    name = paste0("PC", i, " score"),
                                    direction = -1,
                                    alpha = 0.8) +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = paste0("Principal Component ", i,
                                   " (", round(var_explained[i] * 100, 1),
                                   "% of variance)")) +
      ggplot2::theme(
        plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
        plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5),
        legend.position = "right"
      ) +
      ggplot2::coord_sf(xlim = sf::st_bbox(study_area_pol)[c("xmin", "xmax")],
                        ylim = sf::st_bbox(study_area_pol)[c("ymin", "ymax")])

    # Save map
    ggplot2::ggsave(paste0("PCA_Axis_", i, "_Map.png"), pca_map,
                    dpi = 600, width = 8, height = 8)
    message(paste("Saved PCA Axis", i, "map"))
  }

  # Create environmental space (2D for PC1 and PC2)
  message("Creating 2D environmental space...")
  env_space <- create_env_space_grid(pca_raster[[1:2]], env_space_res)

  # Save results
  saveRDS(pca_result, "pca_results.rds")
  terra::writeRaster(pca_raster, "pca_rasters.tif", overwrite = TRUE)


  message(paste("PCA analysis complete! Results saved to:", output_dir))
  message(paste("Total variance explained by", noaxis, "components:",
                round(sum(var_explained) * 100, 1), "%"))

  # Return results
  results <- list(
    pca_results = pca_result,
    pca_raster = pca_raster,
    env_space = env_space,
    variance_explained = var_explained,
    broken_stick = bs_results,
    output_dir = output_dir
  )

  return(invisible(results))
}

#' Broken-stick model for PCA axis selection
#'
#' Internal function to calculate broken-stick expected variances
#' and determine significant PCA axes.
#'
#' @param eigenvalues Numeric vector of eigenvalues from PCA
#' @return List with expected broken-stick values and number of significant axes
#' @keywords internal
#' @noRd
broken_stick_analysis <- function(eigenvalues) {
  n <- length(eigenvalues)
  total_var <- sum(eigenvalues)
  observed_prop <- eigenvalues / total_var * 100

  # Calculate broken-stick expected proportions
  # Formula: expected_k = (1/n) * sum_{i=k}^{n} (1/i)
  expected <- numeric(n)
  for (k in 1:n) {
    expected[k] <- (1 / n) * sum(1 / (k:n))
  }
  expected_prop <- expected * 100

  # Determine significant axes (where observed > expected)
  significant <- observed_prop > expected_prop
  n_significant <- sum(significant)

  # Also identify if PC1 and PC2 are significant
  pc1_significant <- significant[1]
  pc2_significant <- if (n >= 2) significant[2] else FALSE

  return(list(
    expected_prop = expected_prop,
    observed_prop = observed_prop,
    n_significant = n_significant,
    significant = significant,
    pc1_significant = pc1_significant,
    pc2_significant = pc2_significant
  ))
}
