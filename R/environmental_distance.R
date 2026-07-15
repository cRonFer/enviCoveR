#' Calculate environmental distance to well-surveyed cells in PCA space
#'
#' This function calculates the Euclidean distance in environmental space (PCA)
#' from each grid cell to the nearest well-surveyed cell.
#'
#' @param pca_raster SpatRaster. Raster with PCA scores (at least PC1 and PC2)
#' @param ws_pca_coordinates Data frame or matrix with PCA coordinates of well-surveyed cells
#' @param well_surveyed_centroids sf object with centroids of well-surveyed cells
#' @param study_area_pol sf polygon defining the study area boundary
#' @param dir_e Character. Name of the output directory for this analysis
#' @param root_wd Character. Root working directory path (default: "~")
#' @param grid Optional sf object with pre-defined grid. If NULL, grid is created
#' @param resolution Numeric. Grid cell resolution in decimal degrees (required if grid is NULL)
#' @param cell_shape Character. Shape of grid cells: "hexagon" or "square" (default: "hexagon")
#' @param crs Numeric. Coordinate reference system (default: 4326)
#' @param aggregate_fun Character. Function to aggregate raster values to grid: "min", "mean", or "max" (default: "min")
#' @param completeness_estimators Data frame with completeness estimators. Must contain cell_id and complet_std
#'
#' @return A list containing:
#'   \item{environmental_distances}{sf object with environmental distance per grid cell}
#'
#' @export
#'
#' @importFrom dplyr mutate select bind_cols rename filter case_when
#' @importFrom exactextractr exact_extract
#' @importFrom terra rast values cellFromXY crop mask extract vect as.data.frame nlyr writeRaster
#' @importFrom ggplot2 ggplot aes geom_raster scale_fill_viridis_c coord_sf
#' @importFrom ggplot2 theme_minimal labs ggsave element_text
#'
calculate_environmental_distance <- function(pca_raster,
                                             ws_pca_coordinates,
                                             well_surveyed_centroids,
                                             completeness_estimators = NULL,
                                             study_area_pol,
                                             dir_e,
                                             root_wd = "~",
                                             grid = NULL,
                                             resolution = NULL,
                                             cell_shape = "hexagon",
                                             crs = 4326,
                                             aggregate_fun = "min") {


  # Validate inputs
  if (is.null(grid) && (is.null(resolution) || is.null(cell_shape))) {
    stop("If grid is not provided, you must specify resolution and cell_shape")
  }
  if (!inherits(study_area_pol, "sf")) {
    stop("study_area_pol must be an sf object")
  }
  if (!inherits(pca_raster, "SpatRaster")) {
    stop("pca_raster must be a SpatRaster object")
  }
  if (terra::nlyr(pca_raster) < 2) {
    stop("pca_raster must have at least 2 layers (PC1 and PC2)")
  }

  # Transform study area to target CRS
  study_area_pol_crs <- sf::st_transform(study_area_pol, crs)

  # Create output directory
  output_dir <- create_and_set_directory(dir_e = paste0("outputs/env_distance_",
                                                        dir_e),
                                         root_wd = root_wd)
  on.exit(setwd(root_wd))

  # Create or validate grid
  # Create or validate grid
  if (is.null(grid)) {
    message("Creating grid...")

    grid <- create_grid(resolution = resolution,
                        shapefile = study_area_pol_crs_grid,
                        crs = grid_crs,
                        cell_shape = cell_shape)
    grid_id_column <- "cell_id"
    grid_original <- grid
    grid <- sf::st_transform(grid, 4326)
  } else {
    # Validate provided grid
    if (!inherits(grid, "sf")) {
      stop("Grid must be an sf object")
    }
    grid_original <- grid
    if (sf::st_crs(grid) != sf::st_crs(crs)) {
      grid <- sf::st_transform(grid, crs)
    }

    # Find or create cell_id column
    if (!"cell_id" %in% names(grid)) {
      non_geom <- names(grid)[!names(grid) %in% attr(grid, "sf_column")]
      if (length(non_geom) > 0) {
        names(grid)[names(grid) == non_geom[1]] <- "cell_id"
        message(paste("Using column", non_geom[1], "as cell_id"))
      } else {
        grid$cell_id <- seq_len(nrow(grid))
        message("Created cell_id column")
      }
    }
    grid_id_column <- "cell_id"
    grid_original[[grid_id_column]] <- grid[[grid_id_column]]
  }
  # Join grid with completeness estimators to identify WS cells
  if (!is.null(completeness_estimators)) {
    if ("Area" %in% names(completeness_estimators) &&
        !"cell_id" %in% names(completeness_estimators)) {
      names(completeness_estimators)[names(completeness_estimators) == "Area"] <- "cell_id"
    }
    grid_est <- merge(grid, completeness_estimators, by = "cell_id", all.x = TRUE)
  } else {
    grid_est <- grid
    grid_est$well_surveyedC <- NA
  }
  grid_est <- sf::st_filter(grid_est, study_area_pol_crs)

  # Separate cells by well-surveyed status
  estNO_WS <- grid_est |>
    dplyr::mutate(well_surveyedC = dplyr::case_when(
      well_surveyedC == "" ~ NA_character_,
      TRUE ~ well_surveyedC
    )) |>
    dplyr::filter(is.na(well_surveyedC))

  # Replace NA completeness values with 0
  if (nrow(estNO_WS) > 0) {
    estNO_WS$Completeness[is.na(estNO_WS$Completeness)] <- 0
    estNO_WS$complet_std[is.na(estNO_WS$complet_std)] <- 0
  }
  ws_cells <- grid_est |> dplyr::filter(well_surveyedC == "WS")
  # Prepare PCA coordinates for well-surveyed cells
  message("Extracting mean PCA values for all grid cells...")

  # Extract PCA values for each grid cell (mean of raster values within cell)
  pca_vals <- exactextractr::exact_extract(pca_raster, grid_est, fun = "mean")
  pca_df <- as.data.frame(pca_vals)
  names(pca_df) <- c("PC1_mean", "PC2_mean")
  pca_df$cell_id <- grid_est$cell_id

  grid_pca <- merge(grid_est, pca_df, by = "cell_id", all.x = TRUE)

  ws_pca_values <- grid_pca |> filter(well_surveyedC == 'WS')

  if (nrow(ws_pca_values) == 0) {
    stop("No valid PCA values for WS cells")
  }
  message(paste("WS cells with PCA values:", nrow(ws_pca_values)))

  message("Calculating Euclidean distances in PCA space (WS vs non-WS cells)...")

  # Get non-WS cells with PCA values
  no_ws_pca <- grid_pca[!grid_pca$cell_id %in% ws_cells$cell_id, ]
  no_ws_pca <- na.omit(no_ws_pca[, c("cell_id", "PC1_mean", "PC2_mean")])

  if (nrow(no_ws_pca) == 0) {
    stop("No non-WS cells with PCA values")
  }
  message(paste("Non-WS cells with PCA values:", nrow(no_ws_pca)))

  # Calculate distances
  distances <- data.frame(
    cell_id = no_ws_pca$cell_id,
    distance_env = NA_real_,
    closest_ws_cell = NA_integer_
  )

  for (i in seq_len(nrow(no_ws_pca))) {
    # Euclidean distances to all WS cells
    dist_to_ws <- sqrt((no_ws_pca$PC1_mean[i] - ws_pca_values$PC1_mean)^2 +
                         (no_ws_pca$PC2_mean[i] - ws_pca_values$PC2_mean)^2)

    # Find minimum distance
    min_idx <- which.min(dist_to_ws)
    distances$distance_env[i] <- dist_to_ws[min_idx]
    distances$closest_ws_cell[i] <- ws_cells$cell_id[min_idx]
  }
  # STANDARDIZE DISTANCES (0-1)
    message("Standardizing distances...")
    min_dist <- min(distances$distance_env, na.rm = TRUE)
    max_dist <- max(distances$distance_env, na.rm = TRUE)

    if (max_dist > min_dist) {
      distances$distance_std <- (distances$distance_env - min_dist) /
                                              (max_dist - min_dist)
    } else {
      distances$distance_std <- 0
    }

    # MERGE DISTANCES BACK TO GRID

    grid_distances <- merge(estNO_WS, distances[, c("cell_id",
                                                    "distance_env",
                                                    "distance_std",
                                                    "closest_ws_cell")],
                            by = "cell_id", all.x = TRUE)


    message("Creating environmental distance map...")
    plot_std_variable(
      data = grid_distances,
      study_area = study_area_pol_crs,
      var = distance_std,
      ws_cells = ws_cells,
      title = "Standardized Environmental Distance to WS Cells",
      fill_name = "Env. Distance (std.)",
      save_path = "environmental_distance_map.png"
    )

  # Bivariate map: Ignorance vs Environmental Distance
    if (!is.null(completeness_estimators)) {
      message("Creating bivariate map: Ignorance vs Environmental Distance...")

      # Calculate complet_inv (si no existe en los datos)
      if ("complet_std" %in% names(grid_distances)) {
        grid_distances$complet_inv <- 1 - grid_distances$complet_std
      } else if ("Completeness" %in% names(grid_distances)) {
        grid_distances$complet_inv <- 1 - (grid_distances$Completeness / 100)
      } else {
        warning("No completeness information found. Skipping bivariate map.")
        complet_inv_data <- NULL
      }

      # Filtrar solo non-WS para el mapa bivariado
      biv_data <- grid_distances[!grid_distances$cell_id %in% ws_cells$cell_id, ]
      biv_data <- biv_data[!is.na(biv_data$complet_inv) & !is.na(biv_data$distance_std), ]

      if (nrow(biv_data) > 0) {
        # Create bivariate map using create_bivariate_3x3
        biv_result <- create_bivariate_3x3(
          data = biv_data,
          study_area = study_area_pol_crs,
          x_var = complet_inv,
          y_var = distance_std,
          ws_cells = ws_cells,
          title = "Bivariate Map: Ignorance vs Environmental Distance",
          xlab = "Ignorance score (1 - complet_std)",
          ylab = "Environmental Distance (std.)",
          save_prefix = "Bivariate_Ignorance_vs_EnvDistance"
        )

        message("Bivariate map saved: Bivariate_Ignorance_vs_EnvDistance_Map.png")
      } else {
        message("No overlapping data for bivariate map")
      }
    }
  # Save results
  saveRDS(grid_distances, "grid_environmental_distances.rds")
  saveRDS(distances, "environmental_distances_by_cell.rds")

  message(paste("Environmental distance analysis complete! Results saved to:",
                output_dir))

  # Return results
  results <- list(
    environmental_distances = grid_distances,
    distances_by_cell = distances
  )

  return(invisible(results))
}
