#' Integrate survey prioritization metrics into a single spatial object
#'
#' Combines the outputs from inventory completeness, temporal coverage,
#' geographical distance, environmental distance, and infrastructure
#' accessibility analyses into a single sf object. It also computes an
#' integrated priority score as the sum of the standardized metrics.
#'
#' @param completeness_results List. Output from \code{inventory_completeness()}.
#' @param temporal_results List. Output from \code{temporal_coverage()} (optional).
#' @param geog_distance_results List. Output from \code{calc_geographical_distance()} (optional).
#' @param env_distance_results List. Output from \code{calculate_environmental_distance()} (optional).
#' @param infrastructure_results List. Output from \code{calc_distance_to_infrastructure()} (optional).
#' @param study_area_pol sf polygon defining the study area boundary
#' @param dir_e Character. Name of the output directory for this analysis
#' @param root_wd Character. Root working directory path (default: "~")
#' @param grid Optional sf object with pre-defined grid. If NULL, grid is created
#' @param resolution Numeric. Grid cell resolution (required if grid is NULL)
#' @param cell_shape Character. Shape of grid cells: "hexagon" or "square" (default: "hexagon")
#' @param crs Numeric. Coordinate reference system (default: 4326)
#' @param include Character vector. Metrics to include in the priority score.
#'   Options: "complet_inv", "min_distance_norm", "distance_std",
#'   "year_standardized", "accesibility_sum". Default: all except "accesibility_sum"
#'   (since higher accessibility means easier to survey, not higher priority).
#' @param na_replace Numeric. Value used to replace NA in integrated metrics (default: 0)
#'
#' @return A list containing:
#'   \item{priorization}{sf object with all integrated metrics and priority score}
#'   \item{output_dir}{Path to output directory}
#'
#' @export
#'
#' @importFrom dplyr rename mutate select all_of
#' @importFrom sf st_transform st_drop_geometry st_filter st_crs
#' @importFrom ggplot2 ggsave
#'
#' @examples
#' \dontrun{
#' sp <- survey_priorization(
#'   completeness_results = completeness,
#'   temporal_results = temporal,
#'   geog_distance_results = geo_distance,
#'   env_distance_results = env_distance,
#'   infrastructure_results = dist_infrast,
#'   study_area_pol = study_area,
#'   dir_e = "priorization",
#'   resolution = 0.4,
#'   cell_shape = "hexagon"
#' )
#' }
survey_priorization <- function(completeness_results,
                                temporal_results = NULL,
                                geog_distance_results = NULL,
                                env_distance_results = NULL,
                                infrastructure_results = NULL,
                                study_area_pol,
                                dir_e,
                                root_wd = "~",
                                grid = NULL,
                                resolution = NULL,
                                cell_shape = "hexagon",
                                crs = 4326,
                                include = c("accesibility_sum", "min_distance_norm",
                                            "complet_inv", "year_standardized",
                                            "distance_std"),
                                include_acces = c("accesibility_sum", "min_distance_norm"),
                                include_know = c("complet_inv", "year_standardized",
                                                 "distance_std")
                               ) {

  # ============================================================
  # 1. VALIDATE INPUTS
  # ============================================================
  if (!inherits(study_area_pol, "sf")) {
    stop("study_area_pol must be an sf object")
  }

  if (is.null(completeness_results)) {
    stop("completeness_results is required (output from inventory_completeness())")
  }

  if (is.null(grid) && is.null(resolution)) {
    stop("If grid is not provided, you must specify resolution")
  }

  # Transform study area to target CRS
  study_area_pol_crs <- sf::st_transform(study_area_pol, crs)

  # Create output directory
  output_dir <- create_and_set_directory(dir_e = paste0("outputs/priorization_", dir_e),
                                         root_wd = root_wd)
  on.exit(setwd(root_wd))

  # ============================================================
  # 2. CREATE OR VALIDATE GRID
  # ============================================================
  if (is.null(grid)) {
    message("Creating grid...")
    grid <- create_grid(resolution = resolution,
                        shapefile = study_area_pol_crs,
                        crs = crs,
                        cell_shape = cell_shape)
    grid_id_column <- "cell_id"
    grid_original <- grid
    grid <- sf::st_transform(grid, 4326)
  } else {
    if (!inherits(grid, "sf")) {
      stop("Grid must be an sf object")
    }
    grid_original <- grid
    if (sf::st_crs(grid) != sf::st_crs(crs)) {
      grid <- sf::st_transform(grid, crs)
    }

    if (!"cell_id" %in% names(grid)) {
      non_geom <- names(grid)[!names(grid) %in% attr(grid, "sf_column")]
      if (length(non_geom) > 0) {
        names(grid)[names(grid) == non_geom[1]] <- "cell_id"
        message(paste("Using column", non_geom[1], "as cell_id"))
      } else {
        grid$cell_id <- seq_len(nrow(grid))
        message("Created cell_id column")
      }
    }
    grid_id_column <- "cell_id"
    grid_original[[grid_id_column]] <- grid[[grid_id_column]]
  }

  # ============================================================
  # 3. EXTRACT METRICS FROM EACH FUNCTION'S OUTPUT
  # ============================================================
  message("Extracting metrics from previous analyses...")

  # Base: completeness (REQUIRED)
  sp <- completeness_results$estimators[, c("Area", "complet_std", "well_surveyedC")]
  sp <- dplyr::rename(sp, cell_id = Area)
  sp$complet_inv <- 1 - sp$complet_std

  # Temporal coverage (optional)
  if (!is.null(temporal_results) && !is.null(temporal_results$standardized_coverage)) {
    if ("year_standardized" %in% names(temporal_results$standardized_coverage)) {
      temporal_pr <- temporal_results$standardized_coverage[, c("cell_id", "year_standardized")]
      temporal_pr <- sf::st_drop_geometry(temporal_pr)
      sp <- merge(sp, temporal_pr, by = "cell_id", all = TRUE)
      message("  + temporal coverage added")
    }
  }

  # Geographical distance (optional)
  if (!is.null(geog_distance_results) && !is.null(geog_distance_results$all_cells)) {
    if ("min_distance_norm" %in% names(geog_distance_results$all_cells)) {
      geoDist_pr <- geog_distance_results$all_cells[, c("cell_id", "min_distance_norm")]
      geoDist_pr <- sf::st_drop_geometry(geoDist_pr)
      sp <- merge(sp, geoDist_pr, by = "cell_id", all = TRUE)
      message("  + geographical distance added")
    }
  }

  # Environmental distance (optional)
  if (!is.null(env_distance_results) && !is.null(env_distance_results$distances_by_cell)) {
    if ("distance_std" %in% names(env_distance_results$distances_by_cell)) {
      env_distance_pr <- env_distance_results$distances_by_cell[, c("cell_id", "distance_std")]
      sp <- merge(sp, env_distance_pr, by = "cell_id", all = TRUE)
      message("  + environmental distance added")
    }
  }

  # Infrastructure accessibility (optional)
  if (!is.null(infrastructure_results) && !is.null(infrastructure_results$accessibility_summary)) {
    if ("accesibility_sum" %in% names(infrastructure_results$accessibility_summary)) {
      dist_infrast_pr <- infrastructure_results$accessibility_summary[, c("cell_id", "accesibility_sum")]
      sp <- merge(sp, dist_infrast_pr, by = "cell_id", all = TRUE)
      message("  + infrastructure accessibility added")
    }
  }
  # ============================================================
  # 4. REPLACE NA VALUES
  # ============================================================
  metric_cols <- c("complet_inv", "year_standardized",
                   "min_distance_norm", "distance_std",
                   "accesibility_sum")
  existing_metrics <- metric_cols[metric_cols %in% names(sp)]

  for (col in existing_metrics) {
    n_na <- sum(is.na(sp[[col]]))
    if (n_na > 0) {
      sp[[col]][is.na(sp_sf[[col]])] <- 1
      message(paste("  Replaced", n_na, "NA values in", col, "with", 1))
    }
  }
  # sp_sf <- sp_sf |> filter(!is.na(complet_inv))

  # ============================================================
  # 4. COMPUTE INTEGRATED PRIORITY SCORE
  # ============================================================
  message("Computing integrated priority score...")

  # Check which requested metrics are available
  available_include <- include[include %in% names(sp)]
  missing_include <- include[!include %in% names(sp)]

  if (length(missing_include) > 0) {
    warning(paste("Metrics not available and excluded from priority score:",
                  paste(missing_include, collapse = ", ")))
  }

  if (length(available_include) == 0) {
    stop("No valid metrics available to compute the priority score")
  }

  # Compute the sum (all metrics are already standardized 0-1, higher = higher priority)
  sp$acces_priority_sum <- rowSums(sp[, include_acces, drop = FALSE],
                                na.rm = TRUE)

  sp$know_priority_sum <- rowSums(sp[, include_know, drop = FALSE],
                                  na.rm = TRUE)

  # ============================================================
  # 6. MERGE WITH GEOMETRY
  # ============================================================
  message("Merging metrics with grid geometry...")

  # Ensure cell_id types match
  sp$cell_id <- as.integer(sp$cell_id)
  grid$cell_id <- as.integer(grid$cell_id)

  # Merge with geometry
  sp_sf <- merge(grid, sp, by = "cell_id", all.x = TRUE)

  # Filter to study area
  sp_sf <- sf::st_filter(sp_sf, study_area_pol_crs)

  # ============================================================
  # 7. CREATE PRIORITY MAP
  # ============================================================
  message("Creating priority map...")
  ws_cells <- sp_sf[!is.na(sp_sf$well_surveyedC) & sp_sf$well_surveyedC == "WS", ]
    p <- plot_std_variable(
      data = sp_sf,
      study_area = study_area_pol_crs,
      var = acces_priority_sum,
      ws_cells = ws_cells_sf,
      title = "Survey Prioritization: Accessibility Integrated Score",
      fill_name = "Priority\nscore",
      palette = "plasma",
      save_path = NULL,
      dpi = 600
    )

    # Añadir la escala personalizada (sobrescribe la anterior)
    p <- p + scale_fill_gradientn(
      colours = c("#c8b35a", "#af8e53", "#804d36"),
      name = "Priority\nscore",
      na.value = "transparent"
    )

    ggplot2::ggsave("Feasibility_SurveyPriorization_Map.png", p,
                    dpi = 600, width = 8, height = 8)

    p <- plot_std_variable(
      data = sp_sf,
      study_area = study_area_pol_crs,
      var = acces_priority_sum,
      ws_cells = ws_cells_sf,
      title = "Survey Prioritization: Knowledge Integrated Score",
      fill_name = "Priority\nscore",
      palette = "plasma",
      save_path = NULL,
      dpi = 600
    )

    # Añadir la escala personalizada (sobrescribe la anterior)
    p <- p + scale_fill_gradientn(
      colours = c("#e8e8e8", "#cbb8d7","#9972af"),
      name = "Priority\nscore",
      na.value = "transparent"
    )
    ggplot2::ggsave("Knowledge_SurveyPriorization_Map.png", p,
                    dpi = 600, width = 8, height = 8)

  # ============================================================
  # 8. SAVE RESULTS
  # ============================================================
  # saveRDS(sp_sf, "survey_priorization.rds")
  # sf::st_write(sp_sf, "survey_priorization.gpkg", delete_dsn = TRUE, quiet = TRUE)

  message(paste("Survey prioritization analysis complete! Results saved to:",
                output_dir))
  message(paste("Columns in output:", paste(names(sp_sf), collapse = ", ")))

  # ============================================================
  # 9. RETURN RESULTS
  # # ============================================================
  # results <- list(
  #   # priorization = sp_sf,
  #   # metrics_used = available_include,
  #   # output_dir = output_dir,
  #   parameters = list(
  #     resolution = resolution,
  #     cell_shape = cell_shape,
  #     include = include,
  #     na_replace = na_replace
  #   )
  # )
  #
  # return(invisible(results))
}
