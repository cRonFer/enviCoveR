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
#' @param ws_centroids Optional sf object with well-surveyed cell centroids
#' @param resolution Numeric. Grid cell resolution in decimal degrees (required if grid is NULL)
#' @param cell_shape Character. Shape of grid cells: "hexagon" or "square" (default: "hexagon")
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
#'   \item{standardized_coverage}{sf object with standardized temporal coverage}
#'   \item{output_dir}{Path to output directory}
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
                              ws_centroids = NULL,
                              resolution = NULL,
                              cell_shape = "hexagon",
                              yearMin = 1900,
                              yearMax = 2030,
                              crs = 4326,
                              species_col = "Species",
                              lon_col = "Longitude",
                              lat_col = "Latitude",
                              year_col = "year") {

  # Check required packages
  check_packages(c("sf", "dplyr", "data.table", "ggplot2"))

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

  # Filter records with valid species and year
  data <- data[!is.na(data$Species) & !is.na(data$year), ]

  if (nrow(data) == 0) {
    stop("No valid records with year information found")
  }

  # Convert to sf object for spatial operations
  data_sf <- sf::st_as_sf(data, coords = c("Longitude", "Latitude"), crs = crs)

  # Spatial join with grid
  intersection <- sf::st_join(data_sf, grid)

  # Convert to data.table for efficient aggregation
  intersection_dt <- data.table::as.data.table(sf::st_drop_geometry(intersection))

  # Calculate temporal statistics per cell
  result_median <- intersection_dt[, .(year_median = stats::median(year, na.rm = TRUE)),
                                   by = cell_id]
  # result_q1 <- intersection_dt[, .(year_q1 = stats::quantile(year, 0.25, na.rm = TRUE)),
  #                              by = cell_id]
  # result_q3 <- intersection_dt[, .(year_q3 = stats::quantile(year, 0.75, na.rm = TRUE)),
  #                              by = cell_id]
  result_iqr <- intersection_dt[, .(year_iqr = stats::IQR(year, na.rm = TRUE)),
                                by = cell_id]

  # Combine all temporal statistics
  temporal_stats <- result_median |>
    # dplyr::full_join(result_q1, by = "cell_id") |>
    # dplyr::full_join(result_q3, by = "cell_id") |>
    dplyr::full_join(result_iqr, by = "cell_id")

  # Merge with grid
  grid_temp <- merge(grid, temporal_stats, by = "cell_id", all.x = TRUE)

  # Filter cells with data
  grid_temp <- grid_temp[!is.na(grid_temp$year_median), ]

  # Add well-surveyed information if centroids provided
  if (!is.null(ws_centroids) && "cell_id" %in% names(ws_centroids)) {
    ws_cells <- data.frame(
      cell_id = ws_centroids$cell_id,
      WS = "WS"
    )
    grid_temp <- merge(grid_temp, ws_cells, by = "cell_id", all.x = TRUE)
  } else {
    grid_temp$WS <- NA
  }

  # Create and save temporal maps
  create_temporal_maps(grid_temp, study_area_pol)

  # Standardize temporal coverage (0-1 scale)
  # Values below yearMin become 0, above yearMax become 1, linear interpolation in between
  # grid_temp <- grid_temp |>
  #   dplyr::mutate(
  #     year_standardized = dplyr::case_when(
  #       year_median < yearMin ~ 0,
  #       year_median > yearMax ~ 1,
  #       TRUE ~ (year_median - yearMin) / (yearMax - yearMin)
  #     )
  #   )

  # # Map of standardized temporal coverage
  # map_plot <- map_std_variable(grid_var = grid_temp,
  #                              var = year_standardized,
  #                              study_area = study_area_pol,
  #                              grid_WS = if (!is.null(ws_centroids)) grid_temp else NULL,
  #                              title = "Standardized Temporal Coverage (0-1)")
  #
  # ggplot2::ggsave("Temporal_Coverage_Standardized_Map.png",
  #                 map_plot, dpi = 500, width = 8, height = 8)

  # Bivariate map: Median vs IQR
  # map_biv <- map_bivariate(grid_var = grid_temp,
  #                          study_area = study_area_pol,
  #                          grid_WS = if (!is.null(ws_centroids)) grid_temp else NULL,
  #                          var1 = year_median,
  #                          var2 = year_iqr,
  #                          title = "Median vs IQR Temporal Coverage")
  #
  # ggplot2::ggsave("Median_vs_IQR_Coverage_Map.png",
  #                 map_biv, dpi = 500, width = 8, height = 8)

  message(paste("Analysis complete! Results saved to:", output_dir))
  message(paste("Cells processed:", nrow(grid_temp)))

  # Return results
  results <- list(
    temporal_estimators = grid_temp,
    standardized_coverage = grid_temp[, c("cell_id", "year_standardized", "geometry")],
    output_dir = output_dir,
    parameters = list(
      yearMin = yearMin,
      yearMax = yearMax,
      resolution = resolution,
      cell_shape = cell_shape
    )
  )

  return(invisible(results))
}
