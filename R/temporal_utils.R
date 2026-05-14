#' Prepare temporal data for analysis
#'
#' Validates and standardizes temporal occurrence dataset.
#'
#' @param data Input data.frame
#' @param species_col Name of species column
#' @param lon_col Name of longitude column
#' @param lat_col Name of latitude column
#' @param year_col Name of year column
#' @return Validated data.frame
#' @keywords internal
#' @noRd
prepare_temporal_data <- function(data, species_col, lon_col, lat_col, year_col) {

  # Check if data is a data frame
  if (!is.data.frame(data)) {
    stop("Input must be a data frame")
  }

  # Rename columns if custom names provided
  if (species_col != "Species" && species_col %in% names(data)) {
    names(data)[names(data) == species_col] <- "Species"
  }
  if (lon_col != "Longitude" && lon_col %in% names(data)) {
    names(data)[names(data) == lon_col] <- "Longitude"
  }
  if (lat_col != "Latitude" && lat_col %in% names(data)) {
    names(data)[names(data) == lat_col] <- "Latitude"
  }
  if (year_col != "year" && year_col %in% names(data)) {
    names(data)[names(data) == year_col] <- "year"
  }

  # Check required columns
  required_cols <- c("Species", "Longitude", "Latitude", "year")
  missing_cols <- required_cols[!required_cols %in% names(data)]

  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  # Validate coordinate types
  if (!is.numeric(data$Longitude)) {
    stop("Longitude must be numeric")
  }
  if (!is.numeric(data$Latitude)) {
    stop("Latitude must be numeric")
  }

  # Validate year column
  if (!is.numeric(data$year)) {
    warning("Converting year column to numeric")
    data$year <- as.numeric(data$year)
  }

  # Filter valid years (between 1500 and current year + 10)
  current_year <- as.integer(format(Sys.Date(), "%Y"))
  valid_years <- data$year >= 1500 & data$year <= (current_year + 10)
  if (sum(!valid_years, na.rm = TRUE) > 0) {
    message("Removing ", sum(!valid_years, na.rm = TRUE), " records with invalid years")
    data <- data[valid_years, ]
  }

  return(data)
}

#' Create temporal coverage maps
#'
#' Internal function to generate and save temporal coverage maps.
#'
#' @param grid_temp sf object with temporal statistics
#' @param study_area_pol sf polygon of study area
#' @keywords internal
#' @noRd
#'
#' @importFrom ggplot2 ggsave
create_temporal_maps <- function(grid_temp, study_area_pol) {

  # Map of median temporal coverage
  map_plot <- map_std_variable(grid_var = grid_temp,
                               var = year_median,
                               study_area = study_area_pol,
                               grid_WS = grid_temp,
                               title = "Median Temporal Coverage (Year)")
  ggplot2::ggsave("Median_Temporal_Coverage_Map.png",
                  map_plot, dpi = 500, width = 8, height = 8)

  # # Map of Q1 temporal coverage
  # if ("year_q1" %in% names(grid_temp)) {
  #   map_plot <- map_std_variable(grid_var = grid_temp,
  #                                var = year_q1,
  #                                study_area = study_area_pol,
  #                                grid_WS = grid_temp,
  #                                title = "First Quartile Temporal Coverage (Year)")
  #   ggplot2::ggsave("Q1_Temporal_Coverage_Map.png",
  #                   map_plot, dpi = 500, width = 8, height = 8)
  # }

  # # Map of Q3 temporal coverage
  # if ("year_q3" %in% names(grid_temp)) {
  #   map_plot <- map_std_variable(grid_var = grid_temp,
  #                                var = year_q3,
  #                                study_area = study_area_pol,
  #                                grid_WS = grid_temp,
  #                                title = "Third Quartile Temporal Coverage (Year)")
  #   ggplot2::ggsave("Q3_Temporal_Coverage_Map.png",
  #                   map_plot, dpi = 500, width = 8, height = 8)
  # }

  # Map of IQR temporal coverage
  if ("year_iqr" %in% names(grid_temp)) {
    map_plot <- map_std_variable(grid_var = grid_temp,
                                 var = year_iqr,
                                 study_area = study_area_pol,
                                 grid_WS = grid_temp,
                                 title = "Interquartile Range Temporal Coverage (Years)")
    ggplot2::ggsave("IQR_Temporal_Coverage_Map.png",
                    map_plot, dpi = 500, width = 8, height = 8)
  }
}
