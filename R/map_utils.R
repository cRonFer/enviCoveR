#' Create distance-related maps
#'
#' Internal function to generate and save multiple maps for distance analysis,
#' including standardized geographic distance and bivariate maps combining
#' ignorance and remoteness.
#'
#' @param estNO_WS sf object with non-well-surveyed cells containing distance
#'   metrics (min_distance_norm, complet_inv, weight_compl)
#' @param est_WS sf object with well-surveyed cells (for outline overlay)
#' @param study_area_pol sf polygon of study area
#'
#' @return Invisibly saves PNG files to the current working directory:
#'   \itemize{
#'     \item MinGeogDistanceStd_Map.png - Standardized geographic distance
#'     \item Bivariate_Map_distance_vs_ignorance_Map.png - Bivariate map
#'     \item Bivariate_Map_distance_vs_ignorance_Legend.png - Accompanying legend
#'   }
#'
#' @keywords internal
#' @noRd
#'
#' @importFrom ggplot2 ggsave
create_distance_maps <- function(estNO_WS, est_WS, study_area_pol) {

  # # Map of priority weight (Distance × Inverse completeness)
  # map_plot <- plot_std_variable(data = estNO_WS,
  #                               study_area = study_area_pol,
  #                              var = weight_compl,
  #                              ws_cells = est_WS,
  #                              title = "Priority Weight: Distance x (1-Completeness)",
  #                               fill_name = "Priority",
  #                               save_path = "PriorityWeight_Map.png")


  # Map of normalized distance
  plot_std_variable(
    data = estNO_WS,
    study_area = study_area_pol,
    var = min_distance_norm,
    ws_cells = est_WS,
    title = "Standardized Geographic Distance",
    fill_name = "Distance",
    save_path = "MinGeogDistanceStd_Map.png"
  )


  if ("complet_inv" %in% names(estNO_WS) && "min_distance_norm" %in% names(estNO_WS)) {
    create_bivariate_3x3(
      data = estNO_WS,
      study_area = study_area_pol,
      x_var = complet_inv,
      y_var = min_distance_norm,
      ws_cells = est_WS,
      title = "Bivariate Map: Ignorance vs Distance to WSc",
      xlab = "Ignorance score",
      ylab = "Remoteness",
      palette = "Brown",
      save_prefix = "Bivariate_Map_distance_vs_ignorance"
    )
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

#' Create a standardized spatial map of a variable (universal)
#'
#' Generates a spatial map showing a variable across grid cells with viridis color scale.
#' Works for both raw (0-100) and standardized (0-1) scales, and can be used for any
#' continuous variable (completeness, distance, temporal, etc.).
#'
#' @param data sf object with variable to plot
#' @param study_area sf polygon of the study area
#' @param var Variable name (unquoted) to map
#' @param ws_cells sf object with well-surveyed cells (optional, for outline overlay)
#' @param title Character. Plot title
#' @param fill_name Character. Name for fill legend (default: "")
#' @param limits Numeric vector of length 2. Limits for fill scale (default: NULL, auto-scale)
#' @param palette Character. Viridis palette option (default: "plasma")
#' @param alpha Numeric. Transparency level (default: 0.6)
#' @param direction Integer. Direction of color scale: 1 = increasing, -1 = decreasing (default: -1)
#' @param save_path Character. Path to save plot (default: NULL, no save)
#' @param dpi Numeric. Resolution for saved plots (default: 600)
#' @param width Numeric. Width of saved plot in inches (default: 8)
#' @param height Numeric. Height of saved plot in inches (default: 8)
#' @param axis_text_size Numeric. Size of axis text (default: 14)
#' @param axis_title_size Numeric. Size of axis title (default: 16)
#' @param legend_title_size Numeric. Size of legend title (default: 14)
#' @param legend_text_size Numeric. Size of legend text (default: 12)
#' @param title_size Numeric. Size of plot title (default: 16)
#'
#' @return A ggplot object
#' @keywords internal
#' @noRd
#'
#' @importFrom ggplot2 ggplot geom_sf aes scale_fill_viridis_c theme_minimal
#' @importFrom ggplot2 labs theme element_rect element_text coord_sf
plot_variable_map <- function(data,
                              study_area,
                              var,
                              ws_cells = NULL,
                              title = NULL,
                              fill_name = "",
                              limits = NULL,
                              palette = "plasma",
                              alpha = 0.6,
                              direction = -1,
                              save_path = NULL,
                              dpi = 600,
                              width = 8,
                              height = 8,
                              axis_text_size = 14,
                              axis_title_size = 16,
                              legend_title_size = 14,
                              legend_text_size = 12,
                              title_size = 16) {

  # Build base plot
  p <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = study_area, fill = "lightgrey", color = "darkgrey") +
    ggplot2::geom_sf(data = data,
                     ggplot2::aes(fill = {{ var }}),
                     color = "transparent") +
    ggplot2::scale_fill_viridis_c(option = palette,
                                  name = fill_name,
                                  direction = direction,
                                  alpha = alpha,
                                  limits = limits,
                                  na.value = "transparent") +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = title) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
      plot.title = ggplot2::element_text(size = title_size, face = "bold", hjust = 0.5),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = legend_title_size, face = "bold"),
      legend.text = ggplot2::element_text(size = legend_text_size),
      axis.title = ggplot2::element_text(size = axis_title_size, face = "bold"),
      axis.text = ggplot2::element_text(size = axis_text_size, face = "bold")
    ) +
    ggplot2::coord_sf(xlim = sf::st_bbox(study_area)[c("xmin", "xmax")],
                      ylim = sf::st_bbox(study_area)[c("ymin", "ymax")])

  # Add WS cells outline if provided
  if (!is.null(ws_cells) && nrow(ws_cells) > 0) {
    p <- p + ggplot2::geom_sf(data = ws_cells,
                              color = "black",
                              fill = "transparent",
                              linewidth = 1)
  }

  # Save if path provided
  if (!is.null(save_path)) {
    ggplot2::ggsave(save_path, p, dpi = dpi, width = width, height = height)
  }

  return(p)
}

#' Create standardized variable map (wrapper for backward compatibility)
#'
#' @keywords internal @noRd
plot_std_variable <- function(data,
                              study_area,
                              var,
                              ws_cells = NULL,
                              title = NULL,
                              fill_name = "",
                              palette = "plasma",
                              save_path = NULL,
                              dpi = 600) {

  plot_variable_map(
    data = data,
    study_area = study_area,
    var = {{ var }},
    ws_cells = ws_cells,
    title = title,
    fill_name = fill_name,
    palette = palette,
    save_path = save_path,
    dpi = dpi
  )
}

#' Create completeness map (wrapper for backward compatibility)
#'
#' @keywords internal @noRd
complt_plot <- function(study_area_pol,
                        comp_shp,
                        var,
                        estWS = NULL,
                        title = NULL,
                        limits = c(0, 100),
                        fill_name = "Completeness") {

  plot_variable_map(
    data = comp_shp,
    study_area = study_area_pol,
    var = {{ var }},
    ws_cells = estWS,
    title = title,
    fill_name = fill_name,
    limits = limits
  )
}

#' Create bivariate map with 3x3 classes (universal)
#'
#' Creates a 3x3 bivariate map using the biscale package.
#' Can be used for any pair of variables.
#'
#' @param data sf object with variables to plot
#' @param study_area sf polygon of the study area
#' @param x_var Variable name for x-axis (unquoted)
#' @param y_var Variable name for y-axis (unquoted)
#' @param ws_cells sf object with well-surveyed cells (optional)
#' @param title Character. Plot title
#' @param xlab Character. Label for x-axis
#' @param ylab Character. Label for y-axis
#' @param palette Character. Color palette (default: "DkViolet")
#' @param save_prefix Character. Prefix for output filenames (default: NULL, no save)
#' @param dpi Numeric. Resolution for saved plots (default: 600)
#'
#' @return A list containing map and legend (ggplot objects)
#' @keywords internal
#' @noRd
#'
#' @importFrom ggplot2 ggplot geom_sf aes theme_minimal labs theme element_rect element_text coord_sf
#' @importFrom dplyr mutate select
create_bivariate_3x3 <- function(data,
                                 study_area,
                                 x_var,
                                 y_var,
                                 ws_cells = NULL,
                                 title = NULL,
                                 xlab = NULL,
                                 ylab = NULL,
                                 palette = "Brown",
                                 save_prefix = NULL,
                                 dpi = 600) {

  # Create a copy with simplified names
  plot_data <- data
  plot_data$x_var <- plot_data[[deparse(substitute(x_var))]]
  plot_data$y_var <- plot_data[[deparse(substitute(y_var))]]

  # Remove NA values
  plot_data <- plot_data[!is.na(plot_data$x_var) & !is.na(plot_data$y_var), ]

  # Add small noise if too few unique values
  if (length(unique(plot_data$x_var)) < 10) {
    set.seed(123)
    plot_data$x_var <- plot_data$x_var + stats::runif(nrow(plot_data), 0, 1e-6)
  }
  if (length(unique(plot_data$y_var)) < 10) {
    set.seed(456)
    plot_data$y_var <- plot_data$y_var + stats::runif(nrow(plot_data), 0, 1e-6)
  }

  # Create 3x3 classes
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

  if (is.null(bi_class_data) || nrow(bi_class_data) == 0) {
    stop("Failed to create bivariate classes")
  }

  # Set default labels if not provided
  if (is.null(xlab)) xlab <- deparse(substitute(x_var))
  if (is.null(ylab)) ylab <- deparse(substitute(y_var))

  # Create map
  bivariate_map <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = study_area, fill = "grey96",
                     color = "darkgrey", linewidth = 0.3) +
    ggplot2::geom_sf(data = bi_class_data,
                     ggplot2::aes(fill = bi_class),
                     color = NA, size = 0) +
    biscale::bi_scale_fill(pal = palette, dim = 3) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = title) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
      plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5),
      legend.title = ggplot2::element_text(size = 14, face = "bold"),
      legend.text = ggplot2::element_text(size = 12),
      axis.title = ggplot2::element_text(size = 16, face = "bold"),
      axis.text = ggplot2::element_text(size = 14, face = "bold"),
      legend.position = "none"
    ) +
    ggplot2::coord_sf(xlim = sf::st_bbox(study_area)[c("xmin", "xmax")],
                      ylim = sf::st_bbox(study_area)[c("ymin", "ymax")])

  # Add WS cells outline if provided
  if (!is.null(ws_cells) && nrow(ws_cells) > 0) {
    bivariate_map <- bivariate_map +
      ggplot2::geom_sf(data = ws_cells,
                       color = "black",
                       fill = "grey30")
  }

  # Create legend
  legend <- biscale::bi_legend(pal = palette,
                               dim = 3,
                               xlab = xlab,
                               ylab = ylab,
                               size = 14)

  # Save if prefix provided
  if (!is.null(save_prefix)) {
    ggplot2::ggsave(paste0(save_prefix, "_Map.png"),
                    bivariate_map, dpi = dpi, width = 8, height = 8)
    ggplot2::ggsave(paste0(save_prefix, "_Legend.png"),
                    legend, dpi = dpi, width = 4, height = 4)
    message(paste("Bivariate map saved as:", save_prefix, "_Map.png"))
  }

  return(list(map = bivariate_map, legend = legend))
}
