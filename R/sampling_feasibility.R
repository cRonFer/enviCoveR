#' Calculate minimum distance from grid cells to infrastructure features
#'
#' This function calculates the minimum distance from each grid cell to infrastructure
#' features (roads, railways, populated places, etc.) by identifying cells that
#' intersect with the features and calculating distances to the nearest intersecting cell.
#'
#' @param infrastructure_layer sf or SpatVector object. Infrastructure layer (points, lines, or polygons)
#' @param study_area_pol sf polygon defining the study area boundary
#' @param layer_name Character. Name of the infrastructure layer (e.g., "roads", "railways")
#' @param dir_e Character. Name of the output directory for this analysis
#' @param root_wd Character. Root working directory path (default: "~")
#' @param grid Optional sf object with pre-defined grid. If NULL, grid is created
#' @param resolution Numeric. Grid cell resolution in decimal degrees (required if grid is NULL)
#' @param cell_shape Character. Shape of grid cells: "hexagon" or "square" (default: "hexagon")
#' @param crs Numeric. Coordinate reference system (default: 4326)
#' @param normalize Logical. Whether to normalize distances to 0-1 scale (default: TRUE)
#'
#' @return A list containing:
#'   \item{distances}{sf object with distance metrics for each cell}
#'   \item{intersecting_cells}{sf object with cells that intersect infrastructure}
#'   \item{non_intersecting_cells}{sf object with cells that do not intersect}
#'   \item{output_dir}{Path to output directory}
#'
#' @examples
#' \dontrun{
#' # Calculate distance to roads
#' roads <- sf::st_read("path/to/roads.gpkg")
#' result <- calc_distance_to_infrastructure(
#'   infrastructure_layer = roads,
#'   study_area_pol = study_area,
#'   layer_name = "roads",
#'   dir_e = "distroads",
#'   resolution = 0.4,
#'   cell_shape = "hexagon"
#' )
#' }
#'
#' @importFrom dplyr mutate filter select bind_rows
#' @importFrom sf st_transform st_centroid st_coordinates st_intersects st_as_sf
#' @importFrom geosphere distGeo
#' @importFrom ggplot2 ggsave
#'
#' @export
calc_distance_to_infrastructure <- function(infrastructure_layer,
                                            study_area_pol,
                                            layer_name,
                                            dir_e,
                                            root_wd = "~",
                                            grid = NULL,
                                            resolution = NULL,
                                            cell_shape = "hexagon",
                                            crs = 4326,
                                            normalize = TRUE) {

  # Check required packages
  check_packages(c("sf", "dplyr", "geosphere", "ggplot2"))

  # Validate inputs
  if (is.null(grid) && (is.null(resolution) || is.null(cell_shape))) {
    stop("If grid is not provided, you must specify resolution and cell_shape")
  }

  if (!inherits(study_area_pol, "sf")) {
    stop("study_area_pol must be an sf object")
  }

  # Convert infrastructure layer to sf if it's SpatVector
  if (inherits(infrastructure_layer, "SpatVector")) {
    infrastructure_sf <- sf::st_as_sf(infrastructure_layer)
  } else if (inherits(infrastructure_layer, "sf")) {
    infrastructure_sf <- infrastructure_layer
  } else {
    stop("infrastructure_layer must be an sf or SpatVector object")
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

  # Add centroids and coordinates to grid
  grid <- grid %>%
    dplyr::mutate(
      centroid = sf::st_centroid(geometry),
      lon = sf::st_coordinates(centroid)[, "X"],
      lat = sf::st_coordinates(centroid)[, "Y"]
    )

  # Find cells that intersect with infrastructure layer
  message(paste("Identifying cells that intersect with", layer_name, "..."))
  intersections <- sf::st_intersects(grid, infrastructure_sf)
  grid$intersects_feature <- as.integer(lengths(intersections) > 0)

  # Separate cells by intersection status
  non_intersecting <- grid %>% dplyr::filter(intersects_feature == 0)
  intersecting <- grid %>% dplyr::filter(intersects_feature == 1)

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

  # Create maps
  create_infrastructure_maps(all_cells, infrastructure_sf, study_area_pol_crs, layer_name)

  # Select relevant columns for output
  result_cols <- c("cell_id", "intersects_feature", "min_distance_km", "min_distance_norm", "geometry")
  available_cols <- result_cols[result_cols %in% names(all_cells)]
  final_results <- all_cells %>% dplyr::select(dplyr::all_of(available_cols))

  # Save results
  saveRDS(final_results, paste0(layer_name, "_distances.rds"))

  message(paste("Analysis complete for", layer_name, "!"))
  message(paste("Results saved to:", output_dir))

  # Return results
  results <- list(
    distances = final_results,
    intersecting_cells = intersecting,
    non_intersecting_cells = non_intersecting,
    output_dir = output_dir,
    layer_name = layer_name
  )

  assign("est_Dist", final_results, envir = .GlobalEnv)

  return(invisible(results))
}
