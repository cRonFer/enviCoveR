#' Prepare coordinate data for environmental analysis
#'
#' @param data Data frame with coordinates
#' @param species_col Species column name
#' @param lon_col Longitude column name
#' @param lat_col Latitude column name
#' @return Data frame with standardized coordinate columns
#' @keywords internal
#' @noRd
prepare_coordinate_data <- function(data, species_col, lon_col, lat_col) {

  if (!is.data.frame(data)) {
    stop("data must be a data frame")
  }

  # Rename columns if needed
  if (species_col != "Species" && species_col %in% names(data)) {
    names(data)[names(data) == species_col] <- "Species"
  }
  if (lon_col != "Longitude" && lon_col %in% names(data)) {
    names(data)[names(data) == lon_col] <- "Longitude"
  }
  if (lat_col != "Latitude" && lat_col %in% names(data)) {
    names(data)[names(data) == lat_col] <- "Latitude"
  }

  # Check required columns
  required_cols <- c("Species", "Longitude", "Latitude")
  missing <- required_cols[!required_cols %in% names(data)]

  if (length(missing) > 0) {
    stop("Missing required columns: ", paste(missing, collapse = ", "))
  }

  # Validate coordinates
  if (!is.numeric(data$Longitude) || !is.numeric(data$Latitude)) {
    stop("Longitude and Latitude must be numeric")
  }

  # Remove records with NA coordinates
  data <- data[!is.na(data$Longitude) & !is.na(data$Latitude), ]

  return(data)
}
