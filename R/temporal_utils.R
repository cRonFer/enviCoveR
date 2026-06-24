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
#' @param est_WS sf object with well-surveyed cells (optional)
#' @keywords internal
#' @noRd
#'
#' @importFrom ggplot2 ggsave
create_temporal_maps <- function(grid_temp, est_WS, study_area_pol) {

  # Map of median temporal coverage
  plot_std_variable(
    data = grid_temp,
    study_area = study_area_pol,
    var = year_median,
    ws_cells = est_WS,
    title = "Median Temporal Coverage (Year)",
    fill_name = "Year",
    save_path = "Median_Temporal_Coverage_Map.png"
  )

  # Map of IQR temporal coverage
  if ("year_iqr" %in% names(grid_temp)) {
    plot_std_variable(
      data = grid_temp,
      study_area = study_area_pol,
      var = year_iqr,
      ws_cells = est_WS,
      title = "Interquartile Range Temporal Coverage (Years)",
      fill_name = "IQR (years)",
      save_path = "IQR_Temporal_Coverage_Map.png"
    )
  }

  # Map of standardized temporal coverage
  if ("year_standardized" %in% names(grid_temp)) {
    plot_std_variable(
      data = grid_temp,
      study_area = study_area_pol,
      var = year_standardized,
      ws_cells = est_WS,
      title = "Standardized Temporal Coverage (0-1)",
      fill_name = "Std. Coverage",
      save_path = "Temporal_Coverage_Standardized_Map.png"
    )
  }

  # Bivariate map: Ignorance vs Temporal
  if (!is.null(est_WS) && nrow(est_WS) > 0 &&
      "complet_inv" %in% names(grid_temp) &&
      "year_standardized" %in% names(grid_temp)) {

    create_bivariate_3x3(
      data = grid_temp,
      study_area = study_area_pol,
      x_var = complet_inv,
      y_var = year_standardized,
      ws_cells = est_WS,
      title = "Bivariate Map: Ignorance vs Temporal Coverage",
      xlab = "Ignorance score",
      ylab = "Temporal Coverage (standardized)",
      palette = "DkViolet",
      save_prefix = "Bivariate_Ignorance_vs_Temporal"
    )
  }
}
