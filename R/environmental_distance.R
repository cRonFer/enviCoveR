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
#'
#' @return A list containing:
#'   \item{environmental_distances}{sf object with environmental distance per grid cell}
#'   \item{distance_raster}{SpatRaster of environmental distances}
#'   \item{standardized_raster}{SpatRaster of standardized distances (0-1)}
#'   \item{output_dir}{Path to output directory}
#'
#' @export
#'
#' @importFrom dplyr mutate select bind_cols rename
#' @importFrom tidyr unnest
#' @importFrom purrr map2
#' @importFrom sf st_as_sf st_crs st_bbox st_transform st_as_sfc st_set_crs
#' @importFrom terra rast values cellFromXY crop mask extract vect as.data.frame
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
  if (is.null(grid)) {
    message("Creating grid...")
    grid <- create_grid(resolution = resolution,
                        shapefile = study_area_pol_crs,
                        crs = crs,
                        cell_shape = cell_shape)
  } else {
    if (!inherits(grid, "sf")) {
      stop("Grid must be an sf object")
    }
    grid <- sf::st_transform(grid, crs = crs)
  }

  # Prepare PCA coordinates for well-surveyed cells
  message("Preparing well-surveyed PCA coordinates...")

  # Convert ws_pca_coordinates to data frame if needed
  if (is.matrix(ws_pca_coordinates)) {
    ws_pca_df <- as.data.frame(ws_pca_coordinates)
  } else if (is.data.frame(ws_pca_coordinates)) {
    ws_pca_df <- ws_pca_coordinates
  } else {
    stop("ws_pca_coordinates must be a matrix or data frame")
  }

  # Ensure column names
  if (ncol(ws_pca_df) >= 2) {
    names(ws_pca_df)[1:2] <- c("PC1", "PC2")
  }

  # Combine with well-surveyed centroids
  if (!is.null(well_surveyed_centroids) && inherits(well_surveyed_centroids, "sf")) {
    if (nrow(ws_pca_df) == nrow(well_surveyed_centroids)) {
      pca_ws <- well_surveyed_centroids |>
        dplyr::select(cell_id, geometry) |>
        dplyr::bind_cols(ws_pca_df |> dplyr::select(PC1, PC2))
    } else {
      warning("Number of WS centroids does not match number of PCA coordinates")
      pca_ws <- ws_pca_df
      pca_ws$cell_id <- seq_len(nrow(ws_pca_df))
    }
  } else {
    pca_ws <- ws_pca_df
    pca_ws$cell_id <- seq_len(nrow(ws_pca_df))
  }

  # Extract PCA values for all cells
  message("Extracting PCA values for all grid cells...")
  pca_full <- extract_pca_coordinates(pca_raster)

  # Calculate environmental distances
  message("Calculating Euclidean distances in PCA space...")
  distances <- calculate_pca_distances(pca_full, pca_ws)

  # Create distance raster
  message("Creating distance raster...")
  distance_raster <- create_distance_raster(pca_raster, distances)

  # Standardize distances (0-1 scale)
  message("Standardizing distances...")
  standardized_raster <- standardize_raster(distance_raster)

  # Create distance map (using geom_raster instead of geom_spatraster)
  create_environmental_distance_map(standardized_raster,
                                    ws_cells = well_surveyed_centroids,
                                    study_area_pol_crs,
                                    save_path = "environmental_distance_map.png")

  # Aggregate to grid cells
  message(paste("Aggregating distances to grid using", aggregate_fun, "..."))
  grid_distances <- aggregate_to_grid(standardized_raster, grid, aggregate_fun)

  # Create grid distance map
  ws_cells_full <- NULL
  if (!is.null(well_surveyed_centroids) && !is.null(grid)) {
    # Filtrar la grid para obtener solo las celdas que contienen centroides WS
    ws_cells_full <- grid[grid$cell_id %in% well_surveyed_centroids$cell_id, ]
    message(paste("Using", nrow(ws_cells_full), "WS cells for map overlays"))
  }

  plot_std_variable(
    data = grid_distances,
    study_area = study_area_pol_crs,
    var = env_distance,
    ws_cells = ws_cells_full,
    title = "Standardized Environmental Distance by Grid Cell",
    fill_name = "Env. Distance",
    save_path = "grid_environmental_distance_map.png"
  )

  # Bivariate map: Ignorance vs Environmental Distance
  if (!is.null(completeness_estimators)) {
    message("Creating bivariate map: Ignorance vs Environmental Distance...")

    # Ensure completeness_estimators has cell_id and complet_std
    if ("Area" %in% names(completeness_estimators) && !"cell_id" %in% names(completeness_estimators)) {
      names(completeness_estimators)[names(completeness_estimators) == "Area"] <- "cell_id"
    }

    # Calculate complet_inv
    if ("complet_std" %in% names(completeness_estimators)) {
      complet_inv_data <- completeness_estimators[, c("cell_id", "complet_std")]
      complet_inv_data$complet_inv <- 1 - complet_inv_data$complet_std

      # Extract cell_id & complet_inv
      complet_inv_data <- complet_inv_data[, c("cell_id", "complet_inv")]
    } else {
      warning("No completeness information found in estimators. Skipping bivariate map.")
      complet_inv_data <- NULL
    }

    if (!is.null(complet_inv_data)) {
      # Merge with grid_distances
      biv_data <- merge(grid_distances, complet_inv_data,
                        by = "cell_id", all.x = TRUE)
      biv_data <- biv_data[!is.na(biv_data$complet_inv) &
                             !is.na(biv_data$env_distance), ]

      if (nrow(biv_data) > 0) {
        # Create bivariate map using create_bivariate_3x3
        biv_result <- create_bivariate_3x3(
          data = biv_data,
          study_area = study_area_pol_crs,
          x_var = complet_inv,
          y_var = env_distance,
          ws_cells = ws_cells_full,
          title = "Bivariate Map: Ignorance vs Environmental Distance",
          xlab = "Ignorance score",
          ylab = "Environmental Distance (std.)",
          save_prefix = "Bivariate_Ignorance_vs_EnvDistance"
        )

        message("Bivariate map saved: Bivariate_Ignorance_vs_EnvDistance_Map.png")
      } else {
        message("No overlapping data for bivariate map")
      }
    }
  }
  # Save results
  terra::writeRaster(standardized_raster, "environmental_distance_std.tif",
                     overwrite = TRUE)
  terra::writeRaster(distance_raster, "environmental_distance_raw.tif",
                     overwrite = TRUE)
  saveRDS(grid_distances, "grid_environmental_distances.rds")

  message(paste("Environmental distance analysis complete! Results saved to:",
                output_dir))

  # Return results
  results <- list(
    environmental_distances = grid_distances,
    distance_raster = distance_raster,
    standardized_raster = standardized_raster,
    all_distances = distances
  )

  return(invisible(results))
}
