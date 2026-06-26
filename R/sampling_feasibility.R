#' Calculate minimum distance from grid cells to infrastructure features
#'
#' This function calculates the minimum distance from each grid cell to infrastructure
#' features (roads, railways, populated places, etc.) by identifying cells that
#' intersect with the features and calculating distances to the nearest intersecting cell.
#' Also creates a map of the sum of each variable considered to visualize the more
#' accessible areas VS the cell with lower accessibility.
#' And a bivariate map that explores the comparion between the accesibility index
#' and the ignorance score.
#'
#' @param infrastructure_layers sf or SpatVector object. Infrastructure layer (points, lines, or polygons)
#' @param study_area_pol sf polygon defining the study area boundary
#' @param layer_name Character. Name of the infrastructure layer (e.g., "roads", "railways")
#' @param dir_e Character. Name of the output directory for this analysis
#' @param root_wd Character. Root working directory path (default: "~")
#' @param grid Optional sf object with pre-defined grid. If NULL, grid is created
#' @param resolution Numeric. Grid cell resolution in decimal degrees (required if grid is NULL)
#' @param cell_shape Character. Shape of grid cells: "hexagon" or "square" (default: "hexagon")
#' @param crs Numeric. Coordinate reference system (default: 4326)
#' @param normalize Logical. Whether to normalize distances to 0-1 scale (default: TRUE)
#' @param ws_centroids sf object with well-surveyed centroids (optional, for WS overlay)
#' @param completeness_estimators Data frame with completeness estimators (for bivariate map)
#'
#' @return A list containing:
#'   \item{distances}{sf object with distance metrics for each cell and layer}
#'   \item{intersecting_cells}{sf object with cells that intersect infrastructure}
#'   \item{accessibility}{sf object with combined accessibility index}
#'   \item{non_intersecting_cells}{sf object with cells that do not intersect}
#'
#' @examples
#' \dontrun{
#' # Calculate distance to roads
#' gaz <- list(roads, populated_places, urban_areas)
#' names <- c("Roads", "Populated_places", "Urban_areas")
#' result <- calc_distance_to_infrastructure(
#'   infrastructure_layers = gaz,
#'   layer_names = names,
#'   study_area_pol = study_area,
#'   dir_e = "infrastructure_analysis",
#'   resolution = 0.4,
#'   cell_shape = "hexagon",
#'   ws_centroids = ws_centroids
#' )
#' }
#'
#' @importFrom dplyr mutate filter select bind_rows
#' @importFrom sf st_transform st_centroid st_coordinates st_intersects st_as_sf st_drop_geometry
#' @importFrom geosphere distGeo
#' @importFrom ggplot2 ggsave
#'
#' @export
calc_distance_to_infrastructure <- function(infrastructure_layers,
                                            study_area_pol,
                                            layer_names,
                                            dir_e,
                                            root_wd = "~",
                                            grid = NULL,
                                            resolution = NULL,
                                            cell_shape = "hexagon",
                                            crs = 4326,
                                            normalize = TRUE,
                                            ws_centroids = NULL,
                                            completeness_estimators = NULL) {

  # Validate inputs
  if (is.null(grid) && (is.null(resolution) || is.null(cell_shape))) {
    stop("If grid is not provided, you must specify resolution and cell_shape")
  }

  if (!inherits(study_area_pol, "sf")) {
    stop("study_area_pol must be an sf object")
  }

  # Convert infrastructure layer to sf if it's SpatVector
  if (inherits(infrastructure_layers, "SpatVector")) {
    infrastructure_sf <- sf::st_as_sf(infrastructure_layers)
  } else if (inherits(infrastructure_layers, "sf")) {
    infrastructure_sf <- infrastructure_layers
  } else {
    stop("infrastructure_layers must be an sf or SpatVector object")
  }

  # Transform to target CRS
  study_area_pol_crs <- sf::st_transform(study_area_pol, crs)
  infrastructure_sf <- sf::st_transform(infrastructure_sf, crs)

  # Create output directory
  output_dir <- create_and_set_directory(dir_e = paste0("outputs/geog_distance_", dir_e),
                                         root_wd = root_wd)
  on.exit(setwd(root_wd))

  # Create or validate grid
  if (is.null(grid)) {
    message(paste("Creating grid for", layer_name, "analysis..."))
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

  grid <- sf::st_filter(grid, study_area_pol_crs)

  # Add centroids and coordinates to grid
  grid <- grid |>
    dplyr::mutate(
      centroid = sf::st_centroid(geometry),
      lon = sf::st_coordinates(centroid)[, "X"],
      lat = sf::st_coordinates(centroid)[, "Y"]
    )

  # Initialize list to store results for each layer
  individual_results <- list()
  all_distances <- NULL

  # Process each infrastructure layer
  for (i in seq_along(infrastructure_layers)) {
    layer <- infrastructure_layers[[i]]
    layer_name <- layer_names[i]

    message(paste("\nProcessing layer:", layer_name))

    # Convert infrastructure layer to sf if it's SpatVector
    if (inherits(layer, "SpatVector")) {
      infrastructure_sf <- sf::st_as_sf(layer)
    } else if (inherits(layer, "sf")) {
      infrastructure_sf <- layer
    } else {
      warning(paste("Layer", layer_name, "must be an sf or SpatVector object. Skipping."))
      next
    }

    # Transform to target CRS
    infrastructure_sf <- sf::st_transform(infrastructure_sf, crs)

  # Find cells that intersect with infrastructure layer
  message(paste("Identifying cells that intersect with", layer_name, "..."))
  intersections <- sf::st_intersects(grid, infrastructure_sf)
  grid$intersects_feature <- as.integer(lengths(intersections) > 0)

  # Separate cells by intersection status
  non_intersecting <- grid |> dplyr::filter(intersects_feature == 0)
  intersecting <- grid |> dplyr::filter(intersects_feature == 1)

  message(paste("Cells intersecting:", nrow(intersecting)))
  message(paste("Cells not intersecting:", nrow(non_intersecting)))

  # Calculate minimum distances
  if (nrow(intersecting) > 0 && nrow(non_intersecting) > 0) {

    # Calculate minimum distance for non-intersecting cells
    non_intersecting <- calculate_min_dist_to_features(
      non_intersecting, intersecting, layer_name
    )

    # Assign distance 0 to intersecting cells
    intersecting$min_distance_km <- 0
    intersecting$min_distance_norm <- 0

    # Normalize distances if requested
    if (normalize && nrow(non_intersecting) > 0) {
      non_intersecting <- normalize_distances(non_intersecting, "min_distance_km")
    }

    # Combine all cells
    all_cells <- dplyr::bind_rows(intersecting, non_intersecting)

  } else if (nrow(intersecting) == 0) {
    warning(paste("No cells intersect with", layer_name, ". All distances set to NA."))
    non_intersecting$min_distance_km <- NA
    non_intersecting$min_distance_norm <- NA
    all_cells <- non_intersecting

  } else if (nrow(non_intersecting) == 0) {
    message(paste("All cells intersect with", layer_name, ". No distances to calculate."))
    intersecting$min_distance_km <- 0
    intersecting$min_distance_norm <- 0
    all_cells <- intersecting
  }
  # Select relevant columns for output
  result_cols <- c("cell_id", "intersects_feature", "min_distance_km", "min_distance_norm", "geometry")
  available_cols <- result_cols[result_cols %in% names(all_cells)]
  final_results <- all_cells |> dplyr::select(dplyr::all_of(available_cols))

  # Store individual result
  individual_results[[layer_name]] <- list(
    distances = final_results,
    intersecting_cells = intersecting,
    non_intersecting_cells = non_intersecting
  )
  # Create maps

  create_infrastructure_maps(all_cells, infrastructure_sf,
                             study_area_pol_crs, layer_name)

  saveRDS(final_results, paste0(layer_name, "_distances.rds"))
  # Prepare for combination
  layer_dist <- final_results |>
    sf::st_drop_geometry() |>
    dplyr::select(cell_id, min_distance_norm) |>
    dplyr::rename(!!paste0(layer_name, "_dist") := min_distance_norm)

  if (is.null(all_distances)) {
    all_distances <- layer_dist
  } else {
    all_distances <- merge(all_distances, layer_dist, by = "cell_id", all = TRUE)
  }

  message(paste("Analysis complete for", layer_name, "!"))
  }

  # COMBINE ALL DISTANCE LAYERS INTO ACCESSIBILITY INDEX
  # ----------------------------------------------------------------------------

  message("\nCombining all distance layers into accessibility index...")

  # Find all distance columns
  dist_cols <- grep("_dist$", names(all_distances), value = TRUE)

  if (length(dist_cols) > 0) {
    # Calculate sum of normalized distances
    all_distances$accesibility_sum <- rowSums(all_distances[, dist_cols], na.rm = TRUE)
    all_distances$accesibility_sum[is.na(all_distances$accesibility_sum)] <- 0

    # Calculate mean accessibility
    all_distances$accesibility_mean <- rowMeans(all_distances[, dist_cols], na.rm = TRUE)
    all_distances$accesibility_mean[is.na(all_distances$accesibility_mean)] <- 0
  } else {
    stop("No valid distance layers to combine")
  }

  # Merge back with geometry
  accessibility <- merge(grid[, c("cell_id", "geometry")], all_distances, by = "cell_id", all.x = TRUE)

  # Add well-surveyed information if centroids provided
  ws_cells <- NULL
  if (!is.null(ws_centroids) && "cell_id" %in% names(ws_centroids)) {
    ws_cells <- ws_centroids |>
      sf::st_drop_geometry() |>
      dplyr::select(cell_id) |>
      dplyr::mutate(WS = "WS")

    accessibility <- merge(accessibility, ws_cells, by = "cell_id", all.x = TRUE)
  }

  # ----------------------------------------------------------------------------
  # CREATE ACCESSIBILITY MAPS


  message("\nCreating accessibility maps...")

  # Map of combined accessibility index
  map_plot <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = study_area_pol_crs, fill = "lightgrey", color = "darkgrey") +
    ggplot2::geom_sf(data = accessibility,
                     ggplot2::aes(fill = accesibility_sum),
                     color = "transparent", alpha = 0.7) +
    ggplot2::scale_fill_viridis_c(option = "plasma",
                                  name = "Accessibility\nscore",
                                  direction = -1,
                                  alpha = 0.6) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = "Accessibility to infrastructure",
                  subtitle = "Normalized sum of distances to all infrastructure layers") +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
      plot.title = ggplot2::element_text(size = 14, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 10),
      axis.title = ggplot2::element_text(size = 12, face = "bold"),
      axis.text = ggplot2::element_text(size = 10, face = "bold")
    ) +
    ggplot2::coord_sf(xlim = sf::st_bbox(study_area_pol_crs)[c("xmin", "xmax")],
                      ylim = sf::st_bbox(study_area_pol_crs)[c("ymin", "ymax")])

  # Add WS cells outline if provided
  if (!is.null(ws_cells) && nrow(ws_cells) > 0) {
    ws_sf <- merge(accessibility, ws_cells, by = "cell_id") |>
      dplyr::filter(!is.na(WS))
    if (nrow(ws_sf) > 0) {
      map_plot <- map_plot +
        ggplot2::geom_sf(data = ws_sf,
                         fill = "transparent",
                         color = "black",
                         linewidth = 1)
    }
  }

  ggplot2::ggsave("Infrastructure_Accessibility_Map.png", map_plot,
                  dpi = 600, width = 8, height = 7)

  # ----------------------------------------------------------------------------
  # CREATE BIVARIATE MAP: Ignorance (1-complet_std) vs Accessibility


  if (!is.null(completeness_estimators)) {

    message("Creating bivariate map: Ignorance vs Accessibility...")

    # Ensure completeness_estimators has cell_id and complet_inv
    if ("Area" %in% names(completeness_estimators) && !"cell_id" %in% names(completeness_estimators)) {
      names(completeness_estimators)[names(completeness_estimators) == "Area"] <- "cell_id"
    }

    if ("complet_inv" %in% names(completeness_estimators)) {
      complet_inv_data <- completeness_estimators[, c("cell_id", "complet_inv")]
    } else if ("complet_std" %in% names(completeness_estimators)) {
      complet_inv_data <- completeness_estimators[, c("cell_id", "complet_std")]
      complet_inv_data$complet_inv <- 1 - complet_inv_data$complet_std
      complet_inv_data <- complet_inv_data[, c("cell_id", "complet_inv")]
      complet_inv_data$complet_inv[is.na(complet_inv_data$complet_inv)] <- 1
    } else {
      warning("No completeness information found in estimators. Skipping bivariate map.")
      complet_inv_data <- NULL
    }

    if (!is.null(complet_inv_data)) {
      # Merge with accessibility
      biv_data <- merge(accessibility, complet_inv_data, by = "cell_id", all.x = TRUE)
      biv_data <- biv_data[!is.na(biv_data$complet_inv) & !is.na(biv_data$accesibility_sum), ]

      if (nrow(biv_data) > 0) {
        # Create bivariate map using existing function
        biv_result <- map_bivariate_3x3(
          grid_var = biv_data,
          study_area = study_area_pol_crs,
          x_var = complet_inv,
          y_var = accesibility_sum,
          grid_WS = if (!is.null(ws_cells)) {
            biv_data[!is.na(biv_data$WS), ]
          } else {
            NULL
          },
          title = "Bivariate Map: Completeness Gap vs Accessibility",
          xlab = "Ignorance score",
          ylab = "Accessibility (std. distance to infrastructure)",
          palette = "DkViolet"
        )

        ggplot2::ggsave("Bivariate_Ignorance_vs_Accessibility.png",
                        biv_result$map, dpi = 600, width = 7, height = 7)

        ggplot2::ggsave("Bivariate_Legend_Accessibility.png",
                        biv_result$legend, dpi = 600, width = 4, height = 4)

        message("Bivariate map saved: Bivariate_Ignorance_vs_Accessibility.png")
      }
    }
  }

  # ----------------------------------------------------------------------------
  # SAVE RESULTS

  # Save accessibility results
  saveRDS(accessibility, "accessibility_index.rds")
  write.csv(sf::st_drop_geometry(accessibility), "accessibility_index.csv", row.names = FALSE)

  # Return results
  results <- list(
    individual_distances = individual_results,
    accessibility = accessibility,
    accessibility_summary = all_distances,
    ws_cells = ws_cells,
    output_dir = output_dir,
    parameters = list(
      resolution = resolution,
      cell_shape = cell_shape,
      layers_processed = layer_names
    )
  )

  message(paste("\nAnalysis complete! Results saved to:", output_dir))
  message(paste("Processed", length(layer_names), "infrastructure layers"))

  return(invisible(results))
}
