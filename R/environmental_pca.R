#' Calculate multi-axis PCA for environmental space analysis
#'
#' Performs PCA on environmental raster layers to reduce dimensionality and
#' create an environmental space for biodiversity analyses.
#'
#' @param climwd Character. Path to directory containing climate raster files (.tif)
#' @param study_area sf polygon defining the study area boundary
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
#'   study_area = study_area_pol,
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
#'
calculate_multaxis_pca <- function(climwd,
                                   study_area,
                                   dir_e,
                                   root_wd = "~",
                                   aggr_factor = 1,
                                   noaxis = 2,
                                   env_space_res = 0.2,
                                   crs = 4326) {

  # Check required packages
  check_packages(c("terra", "psych", "sf", "dplyr"))

  # Validate inputs
  if (!dir.exists(climwd)) {
    stop("Climate directory does not exist: ", climwd)
  }

  if (!inherits(study_area, "sf")) {
    stop("study_area must be an sf object")
  }

  # Create output directory
  output_dir <- create_and_set_directory(dir_e = paste0("outputs/", dir_e),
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
  clim_raster <- terra::mask(clim_raster, study_area)
  clim_raster <- terra::crop(clim_raster, study_area)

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

  # Create environmental space (2D for PC1 and PC2)
  message("Creating 2D environmental space...")
  env_space <- create_env_space(pca_raster[[1:2]], env_space_res)

  # Save results
  saveRDS(pca_result, "pca_results.rds")
  terra::writeRaster(pca_raster, "pca_rasters.tif", overwrite = TRUE)

  # Plot variance explained
  plot_variance_explained(var_explained)

  message(paste("PCA analysis complete! Results saved to:", output_dir))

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
