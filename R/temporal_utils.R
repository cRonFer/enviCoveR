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
create_temporal_maps <- function(grid_temp, est_WS, study_area_pol) {

  # Map of median temporal coverage
  map_plot <- map_std_variable(
    study_area = study_area_pol,
    grid_var = grid_temp,
    var = year_median,
    grid_WS = est_WS,
    title = "Median Temporal Coverage (Year)"
  )
  ggplot2::ggsave("Median_Temporal_Coverage_Map.png",
                  map_plot, dpi = 500, width = 8, height = 8)

  # Map of IQR temporal coverage
  if ("year_iqr" %in% names(grid_temp)) {
    map_plot <- map_std_variable(
      study_area = study_area_pol,
      grid_var = grid_temp,
      var = year_iqr,
      grid_WS = est_WS,
      title = "Interquartile Range Temporal Coverage (Years)"
    )
    ggplot2::ggsave("IQR_Temporal_Coverage_Map.png",
                    map_plot, dpi = 500, width = 8, height = 8)
  }

  # Create bivariate map: Ignorance (complet_inv) vs Temporal Standardized
  if (!is.null(est_WS) && nrow(est_WS) > 0) {

    biv_result <- map_bivariate_3x3(
      grid_var = grid_temp,
      study_area = study_area_pol,
      x_var = complet_inv,
      y_var = year_standardized,
      grid_WS = est_WS,
      title = "Bivariate Map: Completeness Gap vs Temporal Coverage",
      xlab = "Ignorance score",
      ylab = "Temporal Coverage (standardized)",
      palette = "DkViolet"
    )

    ggplot2::ggsave("Bivariate_Ignorance_vs_Temporal.png",
                    biv_result$map, dpi = 500, width = 8, height = 8)

    ggplot2::ggsave("Bivariate_Legend_Temporal.png",
                    biv_result$legend, dpi = 500, width = 4, height = 4)
  }

}
#' Create bivariate map with 3x3 classes
#'
#' Generates a bivariate map combining two variables using the biscale package.
#' The map shows 3x3 classes where darker colors indicate higher values
#' for both variables.
#'
#' @param grid_var sf object with variables to plot
#' @param study_area sf polygon of the study area
#' @param x_var Variable name for x-axis (e.g., complet_inv)
#' @param y_var Variable name for y-axis (e.g., min_distance_norm)
#' @param grid_WS sf object with well-surveyed cells (optional)
#' @param title Character. Plot title
#' @param xlab Character. Label for x-axis (default: "Ignorance score")
#' @param ylab Character. Label for y-axis (default: "Stand. Geog. Distance")
#' @param palette Character. Color palette for bivariate map (default: "DkViolet")
#'
#' @return A list containing:
#'   \item{map}{ggplot object with bivariate map}
#'   \item{legend}{ggplot object with legend}
#' @keywords internal
#' @noRd
#'
#' @importFrom ggplot2 ggplot geom_sf aes theme_minimal labs theme
#' @importFrom ggplot2 element_rect element_text coord_sf
map_bivariate_3x3 <- function(grid_var,
                              study_area,
                              x_var,
                              y_var,
                              grid_WS = NULL,
                              title = NULL,
                              xlab = "Ignorance score",
                              ylab = "Stand. Geog. Distance",
                              palette = "DkViolet") {

  # Create a copy with simplified names for biscale
  plot_data <- grid_var
  plot_data$x_var <- plot_data[[deparse(substitute(x_var))]]
  plot_data$y_var <- plot_data[[deparse(substitute(y_var))]]

  # Remove NA values
  plot_data <- plot_data[!is.na(plot_data$x_var) & !is.na(plot_data$y_var), ]

  if (length(unique(plot_data$x_var)) < 10) {
    set.seed(123)
    plot_data$x_var <- plot_data$x_var + stats::runif(nrow(plot_data), 0, 1e-6)
  }
  if (length(unique(plot_data$y_var)) < 10) {
    set.seed(456)
    plot_data$y_var <- plot_data$y_var + stats::runif(nrow(plot_data), 0, 1e-6)
  }

  # Create 3x3 classes
  bi_class_data <- NULL

  # Try quantile method first
  bi_class_data <- tryCatch({
    biscale::bi_class(
      plot_data,
      x = x_var,
      y = y_var,
      style = "quantile",
      dim = 3
    )
  }, error = function(e) {
    message("Quantile method failed, using 'equal' style instead")
    biscale::bi_class(
      plot_data,
      x = x_var,
      y = y_var,
      style = "equal",
      dim = 3
    )
  })

  # Check if bi_class_data was created
  if (is.null(bi_class_data) || nrow(bi_class_data) == 0) {
    stop("Failed to create bivariate classes")
  }

  # Create bivariate map
  bivariate_map <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = study_area, fill = "lightgrey",
                     color = "darkgrey",
                     linewidth = 0.3) +
    ggplot2::geom_sf(data = bi_class_data,
                     ggplot2::aes(fill = bi_class),
                     color = NA, size = 0) +
    biscale::bi_scale_fill(pal = palette, dim = 3) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = title) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white",
                                              color = "transparent"),
      plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5),
      legend.position = "none"
    ) +
    ggplot2::coord_sf(xlim = sf::st_bbox(study_area)[c("xmin", "xmax")],
                      ylim = sf::st_bbox(study_area)[c("ymin", "ymax")])

  # Add WS cells outline if provided
  if (!is.null(grid_WS) && nrow(grid_WS) > 0) {
    bivariate_map <- bivariate_map +
      ggplot2::geom_sf(data = grid_WS,
                       color = "black",
                       fill = "transparent",
                       linewidth = 0.5)
  }

  # Create legend
  legend <- biscale::bi_legend(pal = palette,
                               dim = 3,
                               xlab = xlab,
                               ylab = ylab,
                               size = 10)

  return(list(map = bivariate_map, legend = legend))
}
