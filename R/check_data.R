#' Prepare and validate species occurrence data
#'
#' Process input data ensuring required columns exist and are in correct format.
#'
#' @param data Input dataframe with occurrence records
#' @param auto_fix If TRUE, automatically reorders columns if possible
#' @param species_col Name of species column (default: "Species")
#' @param lon_col Name of longitude column (default: "Longitude")
#' @param lat_col Name of latitude column (default: "Latitude")
#'
#' @return Validated dataframe with standardized column order
#'
#' @keywords internal @noRd
#'
#' @examples
#' \dontrun{
#' # Prepare data with automatic column detection
#' prepared <- prepare_species_data(my_data, auto_fix = TRUE)
#' }
prepare_species_data <- function(data,
                                 auto_fix = FALSE,
                                 species_col = "Species",
                                 lon_col = "Longitude",
                                 lat_col = "Latitude") {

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

  required_cols <- c("Species", "Longitude", "Latitude")

  # Check if all required columns exist
  if (!all(required_cols %in% colnames(data))) {
    missing <- setdiff(required_cols, colnames(data))
    stop(sprintf(
      "Error: Missing required column(s): %s\nAvailable columns: %s",
      paste(missing, collapse = ", "),
      paste(colnames(data), collapse = ", ")
    ))
  }

  # Check if columns are in correct order
  if (!identical(colnames(data)[1:3], required_cols)) {
    if (auto_fix) {
      message("Note: Reordering columns to required order: Species, Longitude, Latitude")
      # Keep all columns but ensure first three are in correct order
      other_cols <- setdiff(colnames(data), required_cols)
      data <- data[, c(required_cols, other_cols)]
    } else {
      stop(sprintf(
        "Error: First three columns must be in order: %s.\nFound: %s\nUse auto_fix = TRUE to automatically reorder.",
        paste(required_cols, collapse = ", "),
        paste(colnames(data)[1:3], collapse = ", ")
      ))
    }
  }

  # Validate data types
  if (!is.numeric(data$Longitude)) {
    stop("Error: 'Longitude' must be numeric. Convert using as.numeric()")
  }

  if (!is.numeric(data$Latitude)) {
    stop("Error: 'Latitude' must be numeric. Convert using as.numeric()")
  }

  # Remove records with NA coordinates
  n_before <- nrow(data)
  data <- data[!is.na(data$Longitude) & !is.na(data$Latitude), ]
  n_after <- nrow(data)

  if (n_after < n_before) {
    message("Removed ", n_before - n_after, " records with missing coordinates")
  }

  # Add Counts column for KnowBR compatibility
  data$Counts <- 1

  return(data)
}
