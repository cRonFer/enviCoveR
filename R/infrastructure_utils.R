#' Calculate minimum distances from non-intersecting to intersecting cells
#'
#' @param non_intersecting sf object with cells that don't intersect infrastructure
#' @param intersecting sf object with cells that intersect infrastructure
#' @param feature_name Character. Name of the infrastructure feature
#' @return sf object with added distance columns
#' @keywords internal
#' @noRd
#'
#' @importFrom geosphere distGeo
calculate_min_dist_to_features <- function(non_intersecting, intersecting, feature_name) {

  n_non <- nrow(non_intersecting)
  n_int <- nrow(intersecting)

  message(paste("Calculating minimum distances to", feature_name, "..."))

  # Vectorized distance calculation using matrix
  all_distances <- matrix(NA, nrow = n_non, ncol = n_int)

  for (i in seq_len(n_non)) {
    distances <- geosphere::distGeo(
      c(non_intersecting$lon[i], non_intersecting$lat[i]),
      cbind(intersecting$lon, intersecting$lat)
    )
    all_distances[i, ] <- distances / 1000  # Convert to km
  }

  # Get minimum distance for each non-intersecting cell
  non_intersecting$min_distance_km <- apply(all_distances, 1, min, na.rm = TRUE)

  return(non_intersecting)
}

#' Normalize distances to 0-1 scale
#'
#' @param data sf object with distance column
#' @param distance_col Character. Name of distance column to normalize
#' @return sf object with normalized distance column added
#' @keywords internal
#' @noRd
normalize_distances <- function(data, distance_col = "min_distance_km") {

  min_val <- min(data[[distance_col]], na.rm = TRUE)
  max_val <- max(data[[distance_col]], na.rm = TRUE)

  if (max_val == min_val || max_val == 0) {
    data$min_distance_norm <- 0
  } else {
    data$min_distance_norm <- (data[[distance_col]] - min_val) / (max_val - min_val)
  }

  return(data)
}

#' Create infrastructure distance maps
#'
#' @param all_cells sf object with all grid cells and distances
#' @param infrastructure_sf sf object with infrastructure features
#' @param study_area sf polygon of study area
#' @param layer_name Character. Name of the infrastructure layer
#' @keywords internal
#' @noRd
#'
#' @importFrom ggplot2 ggplot geom_sf aes scale_fill_viridis_c theme_minimal
#' @importFrom ggplot2 labs theme element_rect element_text coord_sf ggsave
create_infrastructure_maps <- function(all_cells, infrastructure_sf, study_area, layer_name) {

  # Map of raw distances (if available)
  if ("min_distance_km" %in% names(all_cells) && any(!is.na(all_cells$min_distance_km))) {

    # Distance map
    map_plot <- ggplot2::ggplot() +
      ggplot2::geom_sf(data = study_area, fill = "lightgrey", color = "darkgrey") +
      ggplot2::geom_sf(data = all_cells,
                       ggplot2::aes(fill = min_distance_km),
                       color = "transparent") +
      ggplot2::geom_sf(data = infrastructure_sf,
                       color = "red",
                       size = 0.5,
                       alpha = 0.7) +
      ggplot2::scale_fill_viridis_c(option = "plasma",
                                    name = "Distance (km)",
                                    direction = -1,
                                    alpha = 0.6) +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = paste("Minimum Distance to", layer_name)) +
      ggplot2::theme(
        plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
        plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5)
      ) +
      ggplot2::coord_sf(xlim = sf::st_bbox(study_area)[c("xmin", "xmax")],
                        ylim = sf::st_bbox(study_area)[c("ymin", "ymax")])

    ggplot2::ggsave(paste0("Distance_to_", layer_name, "_Map.png"),
                    map_plot, dpi = 600, width = 8, height = 6)
  }

  # Map of normalized distances (if available)
  if ("min_distance_norm" %in% names(all_cells) && any(!is.na(all_cells$min_distance_norm))) {

    norm_map <- ggplot2::ggplot() +
      ggplot2::geom_sf(data = study_area, fill = "lightgrey", color = "darkgrey") +
      ggplot2::geom_sf(data = all_cells,
                       ggplot2::aes(fill = min_distance_norm),
                       color = "transparent") +
      ggplot2::geom_sf(data = infrastructure_sf,
                       color = "red",
                       size = 0.5,
                       alpha = 0.7) +
      ggplot2::scale_fill_viridis_c(option = "plasma",
                                    name = "Std. Distance",
                                    direction = -1,
                                    alpha = 0.6,
                                    limits = c(0, 1)) +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = paste("Standardized Distance to", layer_name)) +
      ggplot2::theme(
        plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
        plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5)
      ) +
      ggplot2::coord_sf(xlim = sf::st_bbox(study_area)[c("xmin", "xmax")],
                        ylim = sf::st_bbox(study_area)[c("ymin", "ymax")])

    ggplot2::ggsave(paste0("Std_Distance_to_", layer_name, "_Map.png"),
                    norm_map, dpi = 600, width = 8, height = 6)
  }

  # Map showing intersecting vs non-intersecting cells
  if ("intersects_feature" %in% names(all_cells)) {
    all_cells$intersect_status <- factor(all_cells$intersects_feature,
                                         levels = c(0, 1),
                                         labels = c("No intersect", "Intersect"))

    status_map <- ggplot2::ggplot() +
      ggplot2::geom_sf(data = study_area, fill = "lightgrey", color = "darkgrey") +
      ggplot2::geom_sf(data = all_cells,
                       ggplot2::aes(fill = intersect_status),
                       color = "transparent",
                       alpha = 0.7) +
      ggplot2::scale_fill_manual(name = "Status",
                                 values = c("No intersect" = "steelblue",
                                            "Intersect" = "darkred")) +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = paste("Cells Intersecting with", layer_name)) +
      ggplot2::theme(
        plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
        plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5)
      ) +
      ggplot2::coord_sf(xlim = sf::st_bbox(study_area)[c("xmin", "xmax")],
                        ylim = sf::st_bbox(study_area)[c("ymin", "ymax")])

    ggplot2::ggsave(paste0("Intersection_Status_", layer_name, "_Map.png"),
                    status_map, dpi = 600, width = 8, height = 6)
  }
}
