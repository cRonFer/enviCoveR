#' Extract PCA coordinates from raster
#'
#' @param pca_raster SpatRaster with PCA layers
#' @return Data frame with cell numbers and PCA coordinates
#' @keywords internal
#' @noRd
extract_pca_coordinates <- function(pca_raster) {

  # Get PCA values
  pca_values <- terra::values(pca_raster)

  # Create data frame with cell numbers and coordinates
  pca_df <- as.data.frame(pca_values)

  # Ensure proper column names
  if (ncol(pca_df) >= 2) {
    names(pca_df)[1:2] <- c("PC1", "PC2")
  }

  # Add cell numbers
  pca_df$cell <- seq_len(nrow(pca_df))

  # Remove rows with NAs
  pca_df <- pca_df[stats::complete.cases(pca_df[, c("PC1", "PC2")]), ]

  # Add coordinates
  xy <- terra::xyFromCell(pca_raster, pca_df$cell)
  pca_df$x <- xy[, 1]
  pca_df$y <- xy[, 2]

  return(pca_df)
}

#' Calculate Euclidean distances in PCA space
#'
#' @param pca_full Data frame with PCA coordinates for all cells
#' @param pca_ws Data frame with PCA coordinates for well-surveyed cells
#' @return Data frame with distances to nearest WS cell
#' @keywords internal
#' @noRd
calculate_pca_distances <- function(pca_full, pca_ws) {

  n_all <- nrow(pca_full)
  n_ws <- nrow(pca_ws)

  # Pre-allocate results
  distances <- data.frame(
    cell = pca_full$cell,
    x = pca_full$x,
    y = pca_full$y,
    PC1 = pca_full$PC1,
    PC2 = pca_full$PC2,
    distance_env = NA_real_,
    closest_ws_cell = NA_integer_,
    closest_ws_PC1 = NA_real_,
    closest_ws_PC2 = NA_real_,
    stringsAsFactors = FALSE
  )

  # Calculate distances for each cell
  for (i in seq_len(n_all)) {
    # Euclidean distances to all WS cells
    dist_to_ws <- sqrt((pca_full$PC1[i] - pca_ws$PC1)^2 +
                         (pca_full$PC2[i] - pca_ws$PC2)^2)

    # Find minimum distance
    min_idx <- which.min(dist_to_ws)

    distances$distance_env[i] <- dist_to_ws[min_idx]
    distances$closest_ws_cell[i] <- pca_ws$cell_id[min_idx]
    distances$closest_ws_PC1[i] <- pca_ws$PC1[min_idx]
    distances$closest_ws_PC2[i] <- pca_ws$PC2[min_idx]
  }

  # Standardize distances (0-1)
  min_dist <- min(distances$distance_env, na.rm = TRUE)
  max_dist <- max(distances$distance_env, na.rm = TRUE)

  if (max_dist > min_dist) {
    distances$distance_std <- (distances$distance_env - min_dist) / (max_dist - min_dist)
  } else {
    distances$distance_std <- 0
  }

  return(distances)
}

#' Create distance raster from calculated distances
#'
#' @param pca_raster SpatRaster template
#' @param distances Data frame with distances per cell
#' @return SpatRaster with distance values
#' @keywords internal
#' @noRd
create_distance_raster <- function(pca_raster, distances) {

  # Create template raster
  distance_raster <- pca_raster[[1]]
  terra::values(distance_raster) <- NA

  # Assign distance values to cells
  terra::values(distance_raster)[distances$cell] <- distances$distance_env
  names(distance_raster) <- "environmental_distance"

  return(distance_raster)
}

#' Standardize raster values to 0-1 scale
#'
#' @param raster SpatRaster to standardize
#' @return Standardized SpatRaster
#' @keywords internal
#' @noRd
standardize_raster <- function(raster) {

  vals <- terra::values(raster)
  min_val <- min(vals, na.rm = TRUE)
  max_val <- max(vals, na.rm = TRUE)

  if (max_val > min_val) {
    vals_std <- (vals - min_val) / (max_val - min_val)
  } else {
    vals_std <- rep(0.5, length(vals))
  }

  std_raster <- raster
  terra::values(std_raster) <- vals_std
  names(std_raster) <- "environmental_distance_std"

  return(std_raster)
}

#' Aggregate raster values to grid cells
#'
#' @param raster SpatRaster to aggregate
#' @param grid sf object with grid cells
#' @param fun Function to use for aggregation ("min", "mean", or "max")
#' @return sf object with aggregated values
#' @keywords internal
#' @noRd
aggregate_to_grid <- function(raster, grid, fun = "min") {

  # Convert grid to SpatVector for extraction
  grid_vect <- terra::vect(grid)

  # Extract raster values for each grid cell
  extract_fun <- match.arg(fun, c("min", "mean", "max"))

  extracted <- terra::extract(raster, grid_vect,
                              fun = extract_fun,
                              na.rm = TRUE,
                              touches = TRUE)

  # Add extracted values to grid
  grid_result <- grid
  grid_result$env_distance <- extracted[, 2]

  # Remove cells with NA
  grid_result <- grid_result[!is.na(grid_result$env_distance), ]

  return(grid_result)
}

#' Create environmental distance map
#'
#' Internal function to generate and save the environmental distance map
#' using geom_raster for efficient raster visualization.
#'
#' @param standardized_raster Standardized distance raster (SpatRaster)
#' @param ws_cells sf object with well-surveyed cells (optional)
#' @param study_area sf polygon of the study area
#' @param save_path Character. Path to save the plot (default: "environmental_distance_map.png")
#'
#' @keywords internal
#' @noRd
create_environmental_distance_map <- function(standardized_raster,
                                              ws_cells = NULL,
                                              study_area = NULL,
                                              save_path = "environmental_distance_map.png") {

  # Convert raster to data frame for ggplot
  raster_df <- as.data.frame(standardized_raster, xy = TRUE)
  names(raster_df)[3] <- "distance"
  raster_df <- raster_df[!is.na(raster_df$distance), ]

  p <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = study_area, fill = "lightgrey", color = "darkgrey") +
    ggplot2::geom_raster(data = raster_df,
                         ggplot2::aes(x = x, y = y, fill = distance)) +
    ggplot2::scale_fill_viridis_c(option = "plasma",
                                  na.value = "transparent",
                                  name = "Env. Distance",
                                  limits = c(0, 1),
                                  direction = -1,
                                  alpha = 0.6) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = "Environmental Distance to Well-Surveyed Cells") +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
      plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 14, face = "bold"),
      legend.text = ggplot2::element_text(size = 12),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 14, face = "bold")
    ) +
    ggplot2::coord_sf(xlim = sf::st_bbox(study_area)[c("xmin", "xmax")],
                      ylim = sf::st_bbox(study_area)[c("ymin", "ymax")])

  # Add WS cells outline if provided
  if (!is.null(ws_cells) && nrow(ws_cells) > 0) {
    p <- p + ggplot2::geom_sf(data = ws_cells,
                              color = "black",
                              fill = "transparent",
                              linewidth = 1)
  }

  # Save
  ggplot2::ggsave(save_path, p, dpi = 600, width = 8, height = 8)

  return(invisible(p))
}
