#' Create standardized variable map
#'
#' Generates a map showing a single variable across grid cells.
#'
#' @param study_area sf polygon of the study area
#' @param grid_var sf object with variable to plot
#' @param var Variable name (unquoted) to map
#' @param grid_WS sf object with well-surveyed cells (optional)
#' @param title Character. Plot title
#'
#' @return A ggplot object
#'
#' @keywords internal @noRd
#'
#' @examples
#' \dontrun{
#' map_std_variable(study_area = study_area,
#'                  grid_var = distance_data,
#'                  var = weight_compl,
#'                  grid_WS = ws_cells,
#'                  title = "Priority Weight")
#' }
#'
#' @importFrom ggplot2 ggplot geom_sf aes scale_fill_viridis_c theme_minimal
#' @importFrom ggplot2 labs theme element_rect element_text coord_sf
map_std_variable <- function(study_area,
                             grid_var,
                             var,
                             grid_WS = NULL,
                             title = NULL) {

  p <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = study_area, fill = "lightgrey", color = "darkgrey") +
    ggplot2::geom_sf(data = grid_var,
                     ggplot2::aes(fill = {{ var }}),
                     color = "transparent") +
    ggplot2::scale_fill_viridis_c(option = "plasma",
                                  name = "",
                                  direction = -1,
                                  alpha = 0.6) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = title) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
      plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 1.1)
    ) +
    ggplot2::coord_sf(xlim = sf::st_bbox(study_area)[c("xmin", "xmax")],
                      ylim = sf::st_bbox(study_area)[c("ymin", "ymax")])

  # Add WS cells outline if provided
  if (!is.null(grid_WS) && nrow(grid_WS) > 0) {
    p <- p + ggplot2::geom_sf(data = grid_WS,
                              color = "black",
                              fill = "transparent",
                              linewidth = 1)
  }

  return(p)
}

#' Create bivariate map
#'
#' Generates a bivariate map combining two variables with alpha transparency.
#'
#' @param grid_var sf object with variables to plot
#' @param study_area sf polygon of the study area
#' @param grid_WS sf object with well-surveyed cells (optional)
#' @param var1 First variable (fill color)
#' @param var2 Second variable (alpha transparency)
#' @param title Character. Plot title
#'
#' @return A ggplot object
#'
#' @keywords internal @noRd
#'
#' @importFrom ggplot2 ggplot geom_sf aes scale_fill_viridis_c scale_alpha_continuous
#' @importFrom ggplot2 theme_minimal labs theme element_rect element_text coord_sf
map_bivariate <- function(grid_var,
                          study_area,
                          grid_WS = NULL,
                          var1 = NULL,
                          var2 = NULL,
                          title = NULL) {

  p <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = study_area, fill = "lightgrey", color = "darkgrey") +
    ggplot2::geom_sf(data = grid_var,
                     ggplot2::aes(fill = {{ var1 }}, alpha = {{ var2 }}),
                     color = "transparent") +
    ggplot2::scale_fill_viridis_c(option = "plasma",
                                  name = "",
                                  direction = -1) +
    # ggplot2::scale_alpha_continuous(name = "", range = c(0.2, 0.8)) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = title) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
      plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 1.1)
    ) +
    ggplot2::coord_sf(xlim = sf::st_bbox(study_area)[c("xmin", "xmax")],
                      ylim = sf::st_bbox(study_area)[c("ymin", "ymax")])

  # Add WS cells outline if provided
  if (!is.null(grid_WS) && nrow(grid_WS) > 0) {
    p <- p + ggplot2::geom_sf(data = grid_WS,
                              color = "black",
                              fill = "transparent",
                              linewidth = 1)
  }

  return(p)
}

#' Create all distance-related maps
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
#'
#'
#' #' Create bivariate map with 3x3 classes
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
#' @param xlab Character. Label for x-axis (default: "Inverse Completeness")
#' @param ylab Character. Label for y-axis (default: "Standardized Distance")
#' @param palette Character. Color palette for bivariate map (default: "DkViolet")
#'                 Options: "DkViolet", "GrPink", "Mint", "PurpleGr", "BlueYl"
#'
#' @return A list containing:
#'   \item{map}{ggplot object with bivariate map}
#'   \item{legend}{ggplot object with legend}
#' @keywords internal
#' @noRd
#'
#' @importFrom ggplot2 ggplot geom_sf aes theme_minimal labs theme
#' @importFrom ggplot2 element_rect element_text coord_sf ggsave
#' @importFrom dplyr mutate select
#' @importFrom rlang sym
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
    plot_data$x_var <- plot_data$x_var + runif(nrow(plot_data), 0, 1e-6)
  }
  if (length(unique(plot_data$y_var)) < 10) {
    set.seed(456)
    plot_data$y_var <- plot_data$y_var + runif(nrow(plot_data), 0, 1e-6)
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


create_distance_maps <- function(estNO_WS, est_WS, study_area_pol) {

  # Map of priority weight (Distance × Inverse completeness)
  map_plot <- map_std_variable(study_area = study_area_pol,
                               grid_var = estNO_WS,
                               var = weight_compl,
                               grid_WS = est_WS,
                               title = "Priority Weight: Distance x (1-Completeness)")
  ggplot2::ggsave("PriorityWeight_Map.png", map_plot, dpi = 500,
                  width = 8, height = 8)

  # Map of geographic distance (km)
  # map_plot <- map_std_variable(study_area = study_area_pol,
  #                              grid_var = estNO_WS,
  #                              var = min_distance_km,
  #                              grid_WS = est_WS,
  #                              title = "Geographic Distance to WS cells (km)")
  # ggplot2::ggsave("GeographicalDistance_Map.png", map_plot, dpi = 500,
  #                 width = 6, height = 8)

  # Map of normalized distance
  map_plot <- map_std_variable(study_area = study_area_pol,
                               grid_var = estNO_WS,
                               var = min_distance_norm,
                               grid_WS = est_WS,
                               title = "Std. Geographic Distance")
  ggplot2::ggsave("MinGeogDistanceStd_Map.png", map_plot, dpi = 500,
                  width = 8, height = 8)

  # Map of inverse completeness
  # map_plot <- map_std_variable(study_area = study_area_pol,
  #                              grid_var = estNO_WS,
  #                              var = complet_inv,
  #                              grid_WS = est_WS,
  #                              title = "Priority by Completeness (1-Std)")
  # ggplot2::ggsave("CompletenessInverse_Map.png", map_plot, dpi = 500,
  #                 width = 6, height = 8)

  # Bivariate map (optional)
  #   if ("weight_compl" %in% names(estNO_WS) && "complet_inv" %in% names(estNO_WS)) {
  #     bivariate_map <- map_bivariate(grid_var = estNO_WS,
  #                                    study_area = study_area_pol,
  #                                    grid_WS = est_WS,
  #                                    var1 = complet_inv,
  #                                    var2 = weight_compl,
  #                                    title = "")
  #     ggplot2::ggsave("Bivariate_Map.png", bivariate_map, dpi = 500,
  #                     width = 6, height = 8)
  #   }
  # }
  if ("complet_inv" %in% names(estNO_WS) && "min_distance_norm" %in% names(estNO_WS)) {

    # Create bivariate map with 3x3 classes
    biv_result <- map_bivariate_3x3(
      grid_var = estNO_WS,
      study_area = study_area_pol,
      x_var = complet_inv,
      y_var = min_distance_norm,
      grid_WS = est_WS,
      title = "Bivariate Map: Completeness Gap vs Accessibility Gap",
      xlab = "ignorance score",
      ylab = "remoteness",
      palette = "DkViolet"
    )

    # Save bivariate map
    ggplot2::ggsave("Bivariate_Map_3x3.png", biv_result$map, dpi = 600,
                    width = 8, height = 8)

    # Save legend separately
    ggplot2::ggsave("Bivariate_Legend.png", biv_result$legend, dpi = 600,
                    width = 4, height = 4)
  }
}
#' Plot completeness thresholds
#'
#' Creates a scatter plot with threshold lines for inventory completeness analysis.
#'
#' @param est Data frame containing estimators (must have Completeness column)
#' @param var Numeric vector of values to plot on x-axis
#' @param x Numeric threshold value for x-axis (vertical line)
#' @param xtitle Character. X-axis title
#' @param y Numeric completeness threshold for y-axis (horizontal line)
#'
#' @return A ggplot object
#'
#' @keywords internal
#' @noRd
#'
#' @examples
#' \dontrun{
#' threshold_plot(est = estimators, var = estimators$Records,
#'                x = 5, xtitle = "Records", y = 70)
#' }
threshold_plot <- function(est, var, x, xtitle, y) {

  plot_data <- data.frame(
    x_var = var,
    Completeness = est$Completeness
  )

  p <- ggplot2::ggplot(plot_data) +
    ggplot2::geom_point(ggplot2::aes(x = x_var, y = Completeness),
                        pch = 19, size = 1) +
    ggplot2::geom_vline(xintercept = x, col = "red3", lwd = 1, lty = 2) +
    ggplot2::geom_hline(yintercept = y, col = "grey", lwd = 1, lty = 2) +
    ggplot2::theme_minimal() +
    ggplot2::ylab("") +
    ggplot2::xlab(xtitle) +
    ggplot2::theme(
      strip.text.y = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 10, face = "bold"),
      axis.title = ggplot2::element_text(size = 10, face = "bold")
    )

  return(p)
}

#' Create completeness map
#'
#' Generates a spatial map showing inventory completeness across grid cells.
#'
#' @param study_area_pol sf polygon of the study area
#' @param comp_shp sf object with completeness values (must have Completeness column)
#' @param estWS sf object with well-surveyed cells
#' @param title Character. Plot title
#'
#' @return A ggplot object
#'
#' @keywords internal @noRd
#'
#' @examples
#' \dontrun{
#' complt_plotMap(study_area_pol = study_area,
#'                comp_shp = completeness_data,
#'                estWS = well_surveyed,
#'                title = "Inventory Completeness")
#' }
complt_plotMap <- function(study_area_pol, comp_shp, estWS, title) {

  ggplot2::ggplot() +
    ggplot2::geom_sf(data = study_area_pol, fill = "lightgrey", color = "darkgrey") +
    ggplot2::geom_sf(data = comp_shp,
                     ggplot2::aes(fill = Completeness),
                     color = "transparent") +
    ggplot2::geom_sf(data = estWS, fill = "transparent", color = "black",
                     linewidth = 1) +
    ggplot2::scale_fill_viridis_c(limits = c(0, 100),
                                  option = "plasma",
                                  name = "",
                                  direction = -1,
                                  alpha = 0.6) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = title) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
      plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 1.1)
    ) +
    ggplot2::coord_sf(xlim = sf::st_bbox(comp_shp)[c("xmin", "xmax")],
                      ylim = sf::st_bbox(comp_shp)[c("ymin", "ymax")])
}

#' Create standardized completeness map
#'
#' Generates a spatial map showing standardized (0-1 scale) inventory completeness.
#'
#' @param study_area_pol sf polygon of the study area
#' @param compSTD_shp sf object with standardized completeness (complet_std column)
#' @param estWS sf object with well-surveyed cells
#' @param title Character. Plot title
#'
#' @return A ggplot object
#'
#' @keywords internal @noRd
#'
#' @examples
#' \dontrun{
#' complt_plotMapSTD(study_area_pol = study_area,
#'                   compSTD_shp = completeness_std_data,
#'                   estWS = well_surveyed,
#'                   title = "Standardized Completeness")
#' }
complt_plotMapSTD <- function(study_area_pol, compSTD_shp, estWS, title) {

  ggplot2::ggplot() +
    ggplot2::geom_sf(data = study_area_pol, fill = "lightgrey", color = "darkgrey") +
    ggplot2::geom_sf(data = compSTD_shp,
                     ggplot2::aes(fill = complet_std),
                     color = "transparent") +
    ggplot2::geom_sf(data = estWS, fill = "transparent", color = "black", linewidth = 1) +
    ggplot2::scale_fill_viridis_c(limits = c(0, 1),
                                  option = "plasma",
                                  name = "",
                                  direction = -1,
                                  alpha = 0.6) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = title) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
      plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 1.1)
    ) +
    ggplot2::coord_sf(xlim = sf::st_bbox(compSTD_shp)[c("xmin", "xmax")],
                      ylim = sf::st_bbox(compSTD_shp)[c("ymin", "ymax")])
}
