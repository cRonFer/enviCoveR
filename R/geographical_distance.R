#' Calculate geographical distance to well-surveyed cells
#'
#' This function calculates the minimum distance from each non-well-surveyed cell
#' to the nearest well-surveyed cell, and creates priority weights combining
#' distance and inventory completeness (inverse completeness).
#'
#' @param estimators Data frame with completeness estimators from inventory_completeness()
#'   Must contain columns: cell_id, complet_std, well_surveyedC
#' @param study_area_pol sf polygon defining the study area boundary
#' @param dir_e Character. Name of the output directory for this analysis
#' @param root_wd Character. Root working directory path (default: "~")
#' @param grid Optional sf object with pre-defined grid. If NULL, grid is created
#' @param resolution Numeric. Grid cell resolution in decimal degrees (required if grid is NULL)
#' @param cell_shape Character. Shape of grid cells: "hexagon" or "square" (default: "hexagon")
#' @param crs Numeric. Coordinate reference system (default: 4326)
#'
#' @return A list containing:
#'   \item{distances}{sf object with distance and weight metrics for non-WS cells}
#'   \item{well_surveyed_cells}{sf object with WS cells}
#'   \item{all_cells}{Combined sf object with all cells}
#'   \item{output_dir}{Path to output directory}
#'
#' @examples
#' \dontrun{
#' # Calculate geographical distances
#' result <- calc_geographical_distance(
#'   estimators = completeness_results$estimators,
#'   study_area_pol = study_area,
#'   dir_e = "geogDistAnalysis",
#'   resolution = 0.4,
#'   cell_shape = "hexagon"
#' )
#' }
#'
#' @importFrom dplyr filter mutate case_when select bind_rows
#' @importFrom magrittr %>%
#' @importFrom sf st_transform st_centroid st_coordinates st_drop_geometry
#' @importFrom ggplot2 ggsave
#'
#' @export
calc_geographical_distance <- function(estimators,
                                       study_area_pol,
                                       dir_e,
                                       root_wd = "~",
                                       grid = NULL,
                                       resolution = NULL,
                                       cell_shape = "hexagon",
                                       crs = 4326) {

  # Check required packages
  check_packages(c("sf", "dplyr", "geosphere", "ggplot2"))

  # Validate inputs
  if (is.null(grid) && (is.null(resolution) || is.null(cell_shape))) {
    stop("If grid is not provided, you must specify resolution and cell_shape")
  }

  if (!inherits(study_area_pol, "sf")) {
    stop("study_area_pol must be an sf object")
  }

  if (!"well_surveyedC" %in% names(estimators)) {
    stop("Estimators must contain 'well_surveyedC' column. Run inventory_completeness() first.")
  }

  # Transform study area to target CRS
  study_area_pol_crs <- sf::st_transform(study_area_pol, crs)

  # Create output directory
  output_dir <- create_and_set_directory(dir_e = paste0("outputs/geog_distance_", dir_e),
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

  # Join grid with estimators
  grid_est <- merge(grid, estimators, by.x = "cell_id", by.y = "Area", all.x = TRUE)

  # Calculate centroids and coordinates for all cells
  grid_est <- grid_est %>%
    dplyr::mutate(
      centroid = sf::st_centroid(geometry),
      lon = sf::st_coordinates(centroid)[, "X"],
      lat = sf::st_coordinates(centroid)[, "Y"]
    )

  # Separate cells by well-surveyed status
  # Clean up well_surveyedC column
  estNO_WS <- grid_est %>%
    dplyr::mutate(well_surveyedC = dplyr::case_when(
      well_surveyedC == "" ~ NA_character_,
      TRUE ~ well_surveyedC
    )) %>%
    dplyr::filter(is.na(well_surveyedC))

  # Replace NA completeness values with 0
  if (nrow(estNO_WS) > 0) {
    estNO_WS$Completeness[is.na(estNO_WS$Completeness)] <- 0
    estNO_WS$complet_std[is.na(estNO_WS$complet_std)] <- 0
  }

  # Get well-surveyed cells
  est_WS <- grid_est %>% dplyr::filter(well_surveyedC == "WS")

  # Calculate distances if both sets have cells
  if (nrow(est_WS) > 0 && nrow(estNO_WS) > 0) {

    message(paste("Calculating distances from", nrow(estNO_WS),
                  "non-WS cells to", nrow(est_WS), "WS cells..."))

    # Calculate minimum distances using helper function
    dist_results <- calculate_min_distances(estNO_WS, est_WS)

    # Add distance columns to non-WS cells
    estNO_WS$min_distance_km <- dist_results$raw
    estNO_WS$min_distance_norm <- dist_results$normalized

    # Calculate completeness inverse (1 - complet_std)
    # Lower completeness = higher priority
    estNO_WS$complet_inv <- 1 - estNO_WS$complet_std

    # Calculate priority weight: distance_norm × completeness_inverse
    # - High distance (~1) + Low completeness (~1) = weight ~1 (high priority)
    # - Low distance (~0) + High completeness (~0) = weight ~0 (low priority)
    estNO_WS$weight_compl <- estNO_WS$min_distance_norm * estNO_WS$complet_inv

    # Assign values to WS cells (distance = 0, weight = 0)
    est_WS$min_distance_km <- 0
    est_WS$min_distance_norm <- 0
    est_WS$complet_inv <- 1 - est_WS$complet_std
    est_WS$weight_compl <- 0

    # Combine all cells for visualization
    est_all <- dplyr::bind_rows(
      est_WS %>% dplyr::mutate(tipo = "WS"),
      estNO_WS %>% dplyr::mutate(tipo = "NO_WS")
    )

    # Select relevant columns for output
    estNO_WS_selected <- estNO_WS %>%
      dplyr::select(dplyr::all_of(c("cell_id", "complet_std", "complet_inv",
                                    "min_distance_km", "min_distance_norm",
                                    "weight_compl", "geometry")))

    # Create and save maps
    create_distance_maps(estNO_WS, est_WS, study_area_pol_crs)

    message(paste("Analysis complete. Processed", nrow(estNO_WS), "non-WS cells"))

  } else if (nrow(est_WS) == 0) {
    stop("No well-surveyed cells found in the study area. Adjust thresholds in inventory_completeness().")

  } else if (nrow(estNO_WS) == 0) {
    message("All cells are well-surveyed. No distance analysis needed.")
    estNO_WS_selected <- NULL
    est_all <- est_WS %>% dplyr::mutate(tipo = "WS")
  }

  # Return results
  results_list <- list(
    distances = estNO_WS_selected,
    well_surveyed_cells = est_WS,
    all_cells = est_all,
    output_dir = output_dir,
    parameters = list(
      resolution = resolution,
      cell_shape = cell_shape
    )
  )

  # Save results
  saveRDS(results_list, "geographical_distance_results.rds")

  return(invisible(results_list))
}


#' Create distance-related maps
#'
#' Internal function to generate and save multiple maps for distance analysis.
#'
#' @param estNO_WS sf object with non-well-surveyed cells
#' @param est_WS sf object with well-surveyed cells
#' @param study_area_pol sf polygon of study area
#' @keywords internal
#' @noRd
#'
#' @importFrom ggplot2 ggsave
create_distance_maps <- function(estNO_WS, est_WS, study_area_pol) {

  # Map 1: Priority weight (distance × inverse completeness)
  if ("weight_compl" %in% names(estNO_WS)) {
    map_plot <- map_std_variable(
      study_area = study_area_pol,
      grid_var = estNO_WS,
      var = weight_compl,
      grid_WS = est_WS,
      title = "Priority Weight: Distance × (1 - Completeness)"
    )
    ggplot2::ggsave("PriorityWeight_Map.png", map_plot, dpi = 500,
                    width = 6, height = 8)
  }

  # # Map 2: Geographic distance (km)
  # if ("min_distance_km" %in% names(estNO_WS)) {
  #   map_plot <- map_std_variable(
  #     study_area = study_area_pol,
  #     grid_var = estNO_WS,
  #     var = min_distance_km,
  #     grid_WS = est_WS,
  #     title = "Geographic Distance to WS cells (km)"
  #   )
  #   ggplot2::ggsave("GeographicalDistance_Map.png", map_plot, dpi = 500,
  #                   width = 6, height = 8)
  # }

  # Map 3: Normalized distance (0-1)
  if ("min_distance_norm" %in% names(estNO_WS)) {
    map_plot <- map_std_variable(
      study_area = study_area_pol,
      grid_var = estNO_WS,
      var = min_distance_norm,
      grid_WS = est_WS,
      title = "Standardized Geographic Distance (0-1)"
    )
    ggplot2::ggsave("MinGeogDistanceStd_Map.png", map_plot, dpi = 500,
                    width = 6, height = 8)
  }

  # # Map 4: Inverse completeness (priority by completeness alone)
  # if ("complet_inv" %in% names(estNO_WS)) {
  #   map_plot <- map_std_variable(
  #     study_area = study_area_pol,
  #     grid_var = estNO_WS,
  #     var = complet_inv,
  #     grid_WS = est_WS,
  #     title = "Priority by Completeness (1 - Std)"
  #   )
  #   ggplot2::ggsave("CompletenessInverse_Map.png", map_plot, dpi = 500,
  #                   width = 6, height = 8)
  # }

  message("All maps saved successfully")
}
