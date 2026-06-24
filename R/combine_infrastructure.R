#' Combine multiple infrastructure distance layers into integrated accessibility index
#'
#' This function combines normalized distance layers from multiple infrastructure
#' features (roads, populated places, urban areas, etc.) into a single
#' accessibility index by summing the normalized distances.
#'
#' @param infrastructure_list Named list of sf objects containing distance metrics
#'   from calc_distance_to_infrastructure() function
#' @param study_area_pol sf polygon defining the study area boundary
#' @param output_dir Character. Directory to save results (default: "outputs/accessibility")
#' @param root_wd Character. Root working directory (default: "~")
#'
#' @return A list containing:
#'   \item{combined_index}{sf object with combined accessibility index}
#'   \item{individual_layers}{List of individual distance layers}
#'   \item{output_dir}{Path to output directory}
#'
#' @examples
#' \dontrun{
#' # Combine multiple infrastructure layers
#' infrastructure_layers <- list(
#'   roads = roads_result$distances,
#'   populated = populated_result$distances,
#'   urban = urban_result$distances
#' )
#'
#' accessibility <- combine_infrastructure_layers(
#'   infrastructure_list = infrastructure_layers,
#'   study_area_pol = study_area
#' )
#' }
#'
#' @importFrom dplyr full_join mutate select
#' @importFrom sf st_drop_geometry
#' @importFrom rlang sym
#' @importFrom utils write.csv
#'
#' @export
combine_infrastructure_layers <- function(infrastructure_list,
                                          study_area_pol,
                                          output_dir = "outputs/accessibility",
                                          root_wd = "~") {

  # Validate input
  if (!is.list(infrastructure_list) || length(infrastructure_list) < 1) {
    stop("infrastructure_list must be a non-empty list of sf objects")
  }

  # Create output directory
  output_path <- create_and_set_directory(dir_e = output_dir, root_wd = root_wd)
  on.exit(setwd(root_wd))

  # Extract normalized distance columns from each layer
  combined_data <- NULL

  for (layer_name in names(infrastructure_list)) {
    layer <- infrastructure_list[[layer_name]]

    if (!inherits(layer, "sf")) {
      warning(paste("Layer", layer_name, "is not an sf object. Skipping."))
      next
    }

    # Check for normalized distance column
    norm_col <- NULL
    if ("min_distance_norm" %in% names(layer)) {
      norm_col <- "min_distance_norm"
    } else if (grepl("norm", names(layer)[grep("norm", names(layer))])) {
      norm_col <- names(layer)[grep("norm", names(layer))][1]
    }

    if (is.null(norm_col)) {
      warning(paste("No normalized distance column found in layer", layer_name))
      next
    }

    # Prepare data for merging
    layer_subset <- layer |>
      dplyr::select(cell_id, !!sym(norm_col)) |>
      sf::st_drop_geometry()

    names(layer_subset)[2] <- paste0(layer_name, "_dist_norm")

    if (is.null(combined_data)) {
      combined_data <- layer_subset
    } else {
      combined_data <- dplyr::full_join(combined_data, layer_subset, by = "cell_id")
    }
  }

  if (is.null(combined_data)) {
    stop("No valid infrastructure layers found to combine")
  }

  # Calculate sum of normalized distances
  distance_cols <- grep("_dist_norm$", names(combined_data), value = TRUE)
  combined_data$accessibility_sum <- rowSums(combined_data[, distance_cols], na.rm = TRUE)

  # Calculate mean accessibility index
  combined_data$accessibility_mean <- rowMeans(combined_data[, distance_cols], na.rm = TRUE)

  # Replace NA with 0 (cells with no data)
  combined_data$accessibility_sum[is.na(combined_data$accessibility_sum)] <- 0
  combined_data$accessibility_mean[is.na(combined_data$accessibility_mean)] <- 0

  # Merge back with geometry from first layer
  first_layer <- infrastructure_list[[1]]
  final_results <- merge(first_layer[, c("cell_id", "geometry")],
                         combined_data,
                         by = "cell_id",
                         all.x = TRUE)

  # Create accessibility map
  create_accessibility_map(final_results, study_area_pol, output_path)

  # Save results
  saveRDS(final_results, "accessibility_index.rds")
  write.csv(sf::st_drop_geometry(final_results), "accessibility_index.csv", row.names = FALSE)

  message(paste("Accessibility index created from", length(distance_cols), "infrastructure layers"))
  message(paste("Results saved to:", output_path))

  # Return results
  results <- list(
    combined_index = final_results,
    individual_layers = infrastructure_list,
    accessibility_summary = combined_data[, c("cell_id", "accessibility_sum", "accessibility_mean")],
    output_dir = output_path
  )

  return(invisible(results))
}

#' Create accessibility map
#'
#' @param accessibility_data sf object with accessibility index
#' @param study_area_pol sf polygon of study area
#' @param output_path Character. Path to save maps
#' @keywords internal
#' @noRd
#'
#' @importFrom ggplot2 ggplot geom_sf aes scale_fill_viridis_c theme_minimal
#' @importFrom ggplot2 labs theme element_rect element_text coord_sf ggsave
create_accessibility_map <- function(accessibility_data,
                                     study_area_pol,
                                     output_dir) {

  setwd(output_dir)

  # Map of summed accessibility index
  map_plot <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = study_area_pol, fill = "lightgrey", color = "darkgrey") +
    ggplot2::geom_sf(data = accessibility_data,
                     ggplot2::aes(fill = accessibility_sum),
                     color = "transparent") +
    ggplot2::scale_fill_viridis_c(option = "plasma",
                                  name = "Accessibility\nIndex",
                                  direction = -1,
                                  alpha = 0.6) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = "Integrated Accessibility Index") +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
      plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5)
    ) +
    ggplot2::coord_sf(xlim = sf::st_bbox(study_area_pol)[c("xmin", "xmax")],
                      ylim = sf::st_bbox(study_area_pol)[c("ymin", "ymax")])

  ggplot2::ggsave("Accessibility_Index_Map.png", map_plot, dpi = 600,
                  width = 8, height = 6)

  # Map of mean accessibility index
  map_plot_mean <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = study_area_pol, fill = "lightgrey", color = "darkgrey") +
    ggplot2::geom_sf(data = accessibility_data,
                     ggplot2::aes(fill = accessibility_mean),
                     color = "transparent") +
    ggplot2::scale_fill_viridis_c(option = "plasma",
                                  name = "Mean\nAccessibility",
                                  direction = -1,
                                  alpha = 0.6,
                                  limits = c(0, 1)) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = "Mean Accessibility Index (0-1)") +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = "transparent"),
      plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5)
    ) +
    ggplot2::coord_sf(xlim = sf::st_bbox(study_area_pol)[c("xmin", "xmax")],
                      ylim = sf::st_bbox(study_area_pol)[c("ymin", "ymax")])

  ggplot2::ggsave("Accessibility_Mean_Map.png", map_plot_mean, dpi = 600,
                  width = 8, height = 6)
}
