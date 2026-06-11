#' Calculate multi-axis PCA for environmental space analysis
#'
#' Performs PCA on environmental raster layers to reduce dimensionality and
#' create an environmental space for biodiversity analyses.
#'
#' @param climwd Character. Path to directory containing climate raster files (.tif)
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
#'   climwd = "path/to/climate/rasters",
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
calculate_multaxis_pca <- function(climwd,
                                   study_area_pol,
                                   dir_e,
                                   root_wd = "~",
                                   aggr_factor = 1,
                                   noaxis = 2,
                                   env_space_res = 0.2,
                                   crs = 4326) {


  # Validate inputs
  if (!dir.exists(climwd)) {
    stop("Climate directory does not exist: ", climwd)
  }

  if (!inherits(study_area_pol, "sf")) {
    stop("study_area must be an sf object")
  }

  # Create output directory
  output_dir <- create_and_set_directory(dir_e = dir_e,
                                         root_wd = root_wd)
  on.exit(setwd(root_wd))

  # Load climate rasters
  message("Loading climate rasters...")
  rlist <- list.files(climwd, pattern = "\\.tif$", full.names = TRUE)

  if (length(rlist) == 0) {
    stop("No .tif files found in ", climwd)
  }

  clim_raster <- terra::rast(rlist)

  # Mask and crop to study area
  message("Masking and cropping to study area...")
  clim_raster <- terra::mask(clim_raster, study_area_pol)
  clim_raster <- terra::crop(clim_raster, study_area_pol)

  # Aggregate if needed
  if (aggr_factor > 1) {
    message(paste("Aggregating rasters with factor", aggr_factor))
    clim_raster <- terra::aggregate(clim_raster, fact = aggr_factor, fun = "mean")
  }

  # Standardize and prepare for PCA
  message("Standardizing environmental variables...")
  env_values <- as.data.frame(terra::values(clim_raster))

  # Remove rows with NAs
  complete_cases <- stats::complete.cases(env_values)
  env_values_clean <- env_values[complete_cases, ]

  # Standardize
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

  # Create PCA raster
  message("Creating PCA raster layers...")
  pca_raster <- clim_raster[[1:noaxis]]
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
      ggplot2::geom_sf(data = study_area_pol, fill = "lightgrey", color = "darkgrey", linewidth = 0.3) +
      ggplot2::geom_raster(data = pca_df, ggplot2::aes(x = x, y = y, fill = value)) +
      ggplot2::scale_fill_viridis_c(option = "plasma",
                                    name = paste0("PC", i, " score"),
                                    direction = -1,
                                    alpha = 0.8) +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = paste0("Principal Component ", i, " (", round(var_explained[i] * 100, 1), "% of variance)")) +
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
    output_dir = output_dir
  )

  return(invisible(results))
}
