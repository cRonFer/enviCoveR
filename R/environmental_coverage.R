#' Calculate environmental coverage of biodiversity records
#'
#' Assesses how well the environmental space is represented by occurrence records
#' and well-surveyed cells using PCA-derived environmental axes. Can either
#' calculate PCA from raster layers or use a user-provided PCA object.
#'
#' @param data Data.frame with occurrence records (must have coordinates)
#' @param study_area sf polygon defining the study area boundary
#' @param dir_e Character. Name of the output directory for this analysis
#' @param root_wd Character. Root working directory path (default: "~")
#' @param well_surveyed_centroids sf object with centroids of well-surveyed cells
#' @param env_space_res Numeric. Resolution for environmental space binning (default: 0.2)
#' @param rarity_analysis Logical. Whether to perform rarity analysis (default: TRUE)
#' @param replications Integer. Number of null model replications (default: 1000)
#' @param species_col Character. Name of species column (default: "Species")
#' @param lon_col Character. Name of longitude column (default: "Longitude")
#' @param lat_col Character. Name of latitude column (default: "Latitude")
#' @param pca_method Character. Either "calculate" or "user_provided" (default: "calculate")
#' @param env_wd Character. Path to env rasters (required if pca_method = "calculate")
#' @param aggr_factor Numeric. Aggregation factor for rasters (default: 1)
#' @param noaxis Integer. Number of PCA axes to calculate (default: 2)
#' @param user_pca SpatRaster. User-provided PCA raster (required if pca_method = "user_provided")
#' @param pc1_var Numeric. Variance explained by PC1 (for plotting)
#' @param pc2_var Numeric. Variance explained by PC2 (for plotting)
#'
#' @return A list containing:
#'   \item{env_space_stats}{List of environmental space statistics}
#'   \item{schoener_d}{Schoener's D overlap statistic}
#'   \item{p_value}{P-value from null model test}
#'   \item{coverage_percentage}{Percentage of environmental space covered}
#'   \item{rarity_results}{Results of rarity analysis (if requested)}
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Option 1: Calculate PCA from rasters
#' result1 <- calculate_env_coverage(
#'   data = occurrence_data,
#'   study_area = study_area_pol,
#'   dir_e = "climatic_coverage",
#'   pca_method = "calculate",
#'   env_wd = "path/to/climate/rasters",
#'   well_surveyed_centroids = ws_centroids
#' )
#'
#' # Option 2: Use user-provided PCA
#' result2 <- calculate_env_coverage(
#'   data = occurrence_data,
#'   study_area = study_area_pol,
#'   dir_e = "climatic_coverage",
#'   pca_method = "user_provided",
#'   user_pca = my_pca_raster,
#'   pc1_var = 0,
#'   pc2_var = 0,
#'   well_surveyed_centroids = ws_centroids
#' )
#' }
#'
#' @importFrom terra extract cells values rast mask crop aggregate
#' @importFrom stats ks.test kruskal.test density runif
#' @importFrom terra nlyr
calculate_env_coverage <- function(data,
                                  study_area,
                                  dir_e,
                                  root_wd = "~",
                                  well_surveyed_centroids = NULL,
                                  env_space_res = 0.2,
                                  rarity_analysis = TRUE,
                                  replications = 1000,
                                  species_col = "Species",
                                  lon_col = "Longitude",
                                  lat_col = "Latitude",
                                  pca_method = "calculate",
                                  env_wd = NULL,
                                  aggr_factor = 1,
                                  noaxis = 2,
                                  user_pca = NULL,
                                  pc1_var = NULL,
                                  pc2_var = NULL) {


  # Validate inputs
  if (!inherits(study_area, "sf")) {
    stop("study_area must be an sf object")
  }

  # Create output directory
  output_dir <- create_and_set_directory(dir_e = paste0("outputs/environm_coverage_",
                                         dir_e),
                                         root_wd = root_wd)
  on.exit(setwd(root_wd))

  # Prepare occurrence data
  data <- prepare_species_data(data = data,
                               auto_fix = TRUE,
                               species_col = species_col,
                               lon_col = lon_col,
                               lat_col = lat_col)

  # Get PCA raster and variance explained based on method
  if (pca_method == "calculate") {
    if (is.null(env_wd)) {
      stop("env_wd must be provided when pca_method = 'calculate'")
    }

    message("Calculating PCA from climate rasters...")
    pca_result <- calculate_pca_from_rasters(env_wd, study_area, aggr_factor, noaxis)
    pca_raster <- pca_result$pca_raster
    pca_scores <- pca_result$pca_scores
    var_explained <- pca_result$variance_explained
    pc1_var <- var_explained[1]
    pc2_var <- var_explained[2]
    env_raster <- pca_result$env_raster
    pca_values <- terra::values(pca_raster[[1:2]])

  } else if (pca_method == "user_provided") {
    if (is.null(user_pca)) {
      stop("user_pca must be provided when pca_method = 'user_provided'")
    }

    message("Using user-provided PCA raster...")
    pca_raster <- user_pca

    # Ensure correct naming
    if (terra::nlyr(pca_raster) >= 2) {
      names(pca_raster)[1:2] <- c("PC1", "PC2")
    }

    # Extract PCA scores
    pca_values <- terra::values(pca_raster[[1:2]])
    pca_scores <- na.omit(pca_values)

    # Use provided variance or set to NA
    if (is.null(pc1_var)) pc1_var <- NA
    if (is.null(pc2_var)) pc2_var <- NA

    var_explained <- c(pc1_var, pc2_var, rep(NA, max(0, noaxis - 2)))

  } else {
    stop("pca_method must be either 'calculate' or 'user_provided'")
  }

  # Create environmental space
  message("Creating environmental space grid...")
  env_space <- create_env_space_grid(pca_raster[[1:2]], env_space_res)

  # Calculate environmental space frequencies
  message("Calculating environmental space frequencies...")
  env_space_area <- calculate_env_space_frequency(env_space,
                                                  pca_values)
  # Extract PCA values for occurrence records
  data_coords <- as.matrix(data[, c("Longitude", "Latitude")])
  occurrence_cells <- terra::cellFromXY(pca_raster[[1]], data_coords)
  occurrence_cells <- occurrence_cells[!is.na(occurrence_cells)]

  if (length(occurrence_cells) > 0) {
    occurrence_pca <- pca_values[occurrence_cells, ]
    occurrence_pca <- na.omit(occurrence_pca)
    if (nrow(occurrence_pca) > 0) {
      env_space_occurrences <- calculate_env_space_frequency(env_space,
                                                             occurrence_pca)
    } else {
      env_space_occurrences <- env_space
    }
  } else {
    warning("No occurrence cells found within PCA raster extent")
    env_space_occurrences <- env_space
  }

  # Calculate for well-surveyed cells if provided
  env_space_ws <- NULL
  ws_pca_values <- NULL

  if (!is.null(well_surveyed_centroids) && inherits(well_surveyed_centroids, "sf")) {
    message("Processing well-surveyed cells...")
    ws_coords <- sf::st_coordinates(well_surveyed_centroids)
    ws_cells <- terra::cellFromXY(pca_raster[[1]], ws_coords)
    ws_cells <- ws_cells[!is.na(ws_cells)]

    if (length(ws_cells) > 0) {
      ws_pca_values <- pca_values[ws_cells, ]
      ws_pca_values <- na.omit(ws_pca_values)
      if (nrow(ws_pca_values) > 0) {
        env_space_ws <- calculate_env_space_frequency(env_space,
                                                      ws_pca_values)
      }
    } else {
      warning("No well-surveyed cells fall within the PCA raster extent")
    }
  }

  # Calculate Schoener's D
  message("Calculating Schoener's D overlap statistic...")
  if (is.null(env_space_area) || all(is.na(terra::values(env_space_area)))) {
    warning("env_space_area is empty or all NA. Cannot calculate Schoener's D.")
    schoener_d <- NA
  } else {
    area_vals <- terra::values(env_space_area)
    area_vals[is.na(area_vals)] <- 0
    area_probs <- area_vals / sum(area_vals, na.rm = TRUE)

    if (!is.null(env_space_ws) && !all(is.na(terra::values(env_space_ws)))) {
      ws_vals <- terra::values(env_space_ws)
      ws_vals[is.na(ws_vals)] <- 0
      ws_probs <- ws_vals / sum(ws_vals, na.rm = TRUE)
    } else {
      warning("env_space_ws is empty or all NA. Using uniform probabilities.")
      ws_probs <- rep(1/length(area_probs), length(area_probs))
    }

    schoener_d <- calculate_schoeners_d(area_probs, ws_probs)
    message(paste("Schoener's D =", round(schoener_d * 100, 2), "%"))
  }

  # Null model test
  if (!is.null(env_space_ws)) {
    message(paste("Running null model with", replications, "replications..."))
    null_d_values <- run_null_model(env_space, env_space_area,
                                             nrow(data), replications)
    p_value <- (sum(schoener_d > null_d_values, na.rm = TRUE) + 1) / (replications + 1)
    message(paste("P-value =", round(p_value, 4)))
  } else {
    null_d_values <- NULL
    p_value <- NA
  }

  # Statistical tests
  message("Running statistical tests...")
  test_results <- NULL
  if (!is.null(ws_pca_values) && nrow(ws_pca_values) > 0) {
    test_results <- run_statistical_tests_env(pca_scores, ws_pca_values)
  }
  # Save statistical test results to text file
  if (!is.null(test_results) && !identical(test_results,
                                           list(error = "No well-surveyed cells available"))) {

    sink("statistical_tests_results.txt")

    cat("========================================\n")
    cat("ENVIRONMENTAL SPACE STATISTICAL TESTS\n")
    cat("========================================\n")
    cat("========================================\n\n")

    for (axis_name in names(test_results)) {
      cat("----------------------------------------\n")
      cat(paste("TEST FOR:", axis_name, "\n"))
      cat("----------------------------------------\n")

      axis_result <- test_results[[axis_name]]

      if ("kolmogorov_smirnov" %in% names(axis_result)) {
        ks <- axis_result$kolmogorov_smirnov
        cat("\nKolmogorov-Smirnov Test:\n")
        cat(paste("  D statistic:", ks$statistic, "\n"))
        cat(paste("  P-value:", ks$p_value, "\n"))

      }

      cat("\n")
    }

    cat("========================================\n")
    cat("END OF STATISTICAL TESTS\n")
    cat("========================================\n")

    sink()

    message("Statistical test results saved to: statistical_tests_results.txt")
  } else {
    message("No statistical test results to save")
  }


  # Calculate coverage percentage!
  n_env_cells <- sum(!is.na(terra::values(env_space_area)))
  n_sampled_cells <- if (!is.null(env_space_ws)) {
    sum(!is.na(terra::values(env_space_ws)))
  } else {
    0
  }

  if (!is.numeric(n_env_cells) || is.na(n_env_cells)) {
        n_env_cells <- 0
    }
  coverage_pct <- if (n_env_cells > 0) (n_sampled_cells /
                                          n_env_cells) * 100 else 0
  message(paste("Environmental space cover by WSc (n cells):", round(coverage_pct, 2), "%"))

  # Create environmental space plots
  message("Creating plots...")
  create_env_space_plots(env_space_area, env_space_occurrences, env_space_ws,
                                 pca_scores, ws_pca_values,
                                 pc1_var, pc2_var)

  # Rarity analysis
  rarity_results <- NULL
  if (rarity_analysis && !is.null(env_space_ws) && n_sampled_cells > 0) {
    message("Performing rarity analysis...")
    rarity_results <- perform_rarity_analysis(area_freq = env_space_area,
                                              ws_freq = env_space_ws,
                                              pca_raster = pca_raster,
                                              pca_values = pca_values,
                                              ws_centroids = well_surveyed_centroids,
                                              env_raster = env_raster)
  }

  ws_df <- NULL
  if (!is.null(env_space_ws)) {
    ws_df <- as.data.frame(env_space_ws, xy = TRUE)
    names(ws_df)[3] <- "freq"
    ws_df <- ws_df[!is.na(ws_df$freq), ]
  }

  # Save results
  results_list <- list(
    env_space_stats = list(
      area = env_space_area,
      occurrences = env_space_occurrences,
      well_surveyed = env_space_ws
    ),
    schoener_d = schoener_d,
    p_value = p_value,
    null_distribution = null_d_values,
    coverage_percentage = coverage_pct,
    statistical_tests = test_results,
    rarity_results = rarity_results,
    pca_raster = pca_raster,
    variance_explained = var_explained,
    output_dir = output_dir,
    env_raster = env_raster,
    env_space_ws_df = ws_df
  )

  saveRDS(results_list, "environmental_coverage_results.rds")

  message(paste("Environmental coverage analysis complete! Results saved to:", output_dir))

  return(invisible(results_list))
}
