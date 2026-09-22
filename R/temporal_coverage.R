#' Calculate temporal coverage of biodiversity records
#'
#' This function assesses the temporal coverage of occurrence records by calculating
#' median, and IQR of collection years per grid cell, and standardizes
#' the temporal dimension for priority analyses.
#'
#' @param data Data.frame with occurrence records. Must contain columns for
#'   species, longitude, latitude, and year of collection.
#' @param study_area_pol sf polygon defining the study area boundary
#' @param dir_e Character. Name of the output directory for this analysis
#' @param root_wd Character. Root working directory path (default: "~")
#' @param grid Optional sf object with pre-defined grid. If NULL, grid is created
#' @param resolution Numeric. Grid cell resolution in decimal degrees (required if grid is NULL)
#' @param cell_shape Character. Shape of grid cells: "hexagon" or "square" (default: "hexagon")
#' @param completeness_estimators Optional data frame with completeness estimators to create bivariate maps with ignorance score
#' @param yearMin Numeric. Minimum reference year for standardization (default: 1900)
#' @param yearMax Numeric. Maximum reference year for standardization (default: 2030)
#' @param crs Numeric. Coordinate reference system (default: 4326)
#' @param species_col Character. Name of species column (default: "Species")
#' @param lon_col Character. Name of longitude column (default: "Longitude")
#' @param lat_col Character. Name of latitude column (default: "Latitude")
#' @param year_col Character. Name of year column (default: "year")
#'
#' @return A list containing:
#'   \item{temporal_estimators}{sf object with temporal statistics per cell}
#'   \item{well_surveyed_cells}{sf object with WS cells}
#'   \item{standardized_coverage}{sf object with standardized temporal coverage}
#'
#' @examples
#' \dontrun{
#' # Calculate temporal coverage
#' result <- temporal_coverage(
#'   data = occurrence_data,
#'   study_area_pol = study_area,
#'   dir_e = "temp_analysis",
#'   resolution = 0.4,
#'   cell_shape = "hexagon",
#'   yearMin = 1880
#' )
#' }
#'
#' @importFrom dplyr full_join mutate case_when
#' @importFrom data.table as.data.table
#' @importFrom sf st_as_sf st_join st_transform st_drop_geometry
#' @importFrom ggplot2 ggsave
#' @importFrom stats median quantile IQR
#' @importFrom dplyr full_join mutate case_when select
#' @importFrom stats median quantile IQR na.omit
#'
#' @export
temporal_coverage <- function(data,
                              study_area_pol,
                              dir_e,
                              root_wd = "~",
                              grid = NULL,
                              resolution = NULL,
                              cell_shape = "hexagon",
                              completeness_estimators = NULL,
                              yearMin = 1900,
                              yearMax = 2030,
                              crs = 4326,
                              species_col = "Species",
                              lon_col = "Longitude",
                              lat_col = "Latitude",
                              year_col = "year") {


  # Validate inputs
  if (is.null(grid) && (is.null(resolution) || is.null(cell_shape))) {
    stop("If grid is not provided, you must specify resolution and cell_shape")
  }

  if (!inherits(study_area_pol, "sf")) {
    stop("study_area_pol must be an sf object")
  }

  # Prepare data with proper column names
  data <- prepare_temporal_data(data, species_col, lon_col, lat_col, year_col)

  # Check if year column exists and has valid data
  if (is.null(data$year) || all(is.na(data$year))) {
    stop("Year column is missing or contains only NA values")
  }

  # Transform study area to target CRS
  study_area_pol_crs <- sf::st_transform(study_area_pol, crs)

  # Create output directory
  output_dir <- create_and_set_directory(dir_e = paste0("outputs/", dir_e),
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
  grid_est <- merge(grid, completeness_estimators, by.x = "cell_id", by.y = "Area", all.x = TRUE)
  # Filter records with valid species and year
  data <- data[!is.na(data$Species) & !is.na(data$year), ]

  if (nrow(data) == 0) {
    stop("No valid records with year information found")
  }

  # Convert to sf object for spatial operations
  data_sf <- sf::st_as_sf(data, coords = c("Longitude", "Latitude"), crs = crs)

  # Spatial join with grid
  intersection <- sf::st_join(data_sf, grid_est)

  # Convert to data.table for efficient aggregation
  intersection_dt <- data.table::as.data.table(sf::st_drop_geometry(intersection))

  # Ensure cell_id is integer
  if (!is.integer(intersection_dt$cell_id)) {
    intersection_dt$cell_id <- as.integer(intersection_dt$cell_id)
  }
  # Calculate temporal statistics per cell
  result_median <- intersection_dt[, .(year_median = as.numeric(stats::median(year,
                                                                              na.rm = TRUE))),
                                   by = cell_id]

  result_iqr <- intersection_dt[, .(year_iqr = as.numeric(stats::IQR(year,
                                                                     na.rm = TRUE))),
                                by = cell_id]

  # Combine all temporal statistics
  temporal_stats <- result_median |>
                   dplyr::full_join(result_iqr, by = "cell_id")
  estimators_f <- completeness_estimators |>
                   dplyr::select(c('Area', 'well_surveyedC', 'complet_std'))
  estimators_f$complet_std[is.na(estimators_f$complet_std)] <- 0
  estimators_f$complet_inv <- 1 - estimators_f$complet_std

  temporal_stats <- merge(temporal_stats, estimators_f, by.x = "cell_id",
                          by.y = 'Area', all.x = TRUE)

  # Merge with grid
  grid_est <- grid_est[,c('cell_id')]
  grid_temp <- merge(grid_est, temporal_stats, by = "cell_id", all.y = TRUE)
  grid_temp$complet_inv[is.na(grid_temp$complet_inv)] <- 1

    # Standardize temporal coverage (0-1 scale)
  grid_temp <- grid_temp |>
    dplyr::mutate(
      score_year_norm = dplyr::case_when(
        year_median < yearMin ~ 0,
        year_median > yearMax ~ 1,
        TRUE ~ (year_median - yearMin) / (yearMax - yearMin)
      )
    )

  grid_temp$score_year_norm[is.na(grid_temp$score_year_norm)] <- 0
  grid_temp$year_inv <- 1 - grid_temp$score_year_norm
  grid_temp <- sf::st_filter(grid_temp, study_area_pol_crs)

  # Get well-surveyed cells
  est_WS <- grid_temp |> dplyr::filter(well_surveyedC == "WS")

  # Create and save temporal maps
  create_temporal_maps(grid_temp, est_WS, study_area_pol)

  message(paste("Analysis complete! Results saved to:", output_dir))
  message(paste("Cells processed:", nrow(grid_temp)))

  # Return results
  results <- list(
    # temporal_estimators = grid_temp,
    # well_surveyed_cells = est_WS,
    standardized_coverage = grid_temp[, c("cell_id",
                                          "year_median",
                                          "year_iqr",
                                          "score_year_norm")]
  )

  # Save results
  saveRDS(grid_temp[, c("cell_id",
                        "year_median",
                        "year_iqr",
                        "score_year_norm")], "temporal_results.rds")

  message(paste("Temporal coverage analysis complete! Results saved to:",
                output_dir))

  return(invisible(results))
}
