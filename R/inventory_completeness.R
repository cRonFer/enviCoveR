#' Calculate inventory completeness for biodiversity occurrence data
#'
#' This function assesses the completeness of biodiversity inventories by
#' calculating species richness estimators and identifying well-surveyed cells
#' based on multiple criteria (records, ratio, slope, completeness).
#'
#' @param data Dataframe with occurrence records. Must contain columns for
#'   species names, longitude, and latitude.
#' @param study_area_pol sf polygon defining the study area boundary
#' @param dir_e Character. Name of the output directory for this analysis
#' @param root_wd Character. Root working directory path (default: "~")
#' @param grid Optional sf object with pre-defined grid. If NULL, grid is created
#' @param resolution Numeric. Grid cell resolution in decimal degrees (required if grid is NULL)
#' @param cell_shape Character. Shape of grid cells: "hexagon" or "square" (default: "hexagon")
#' @param Records_t Numeric. Minimum number of records threshold (default: 5)
#' @param Ratio_t Numeric. Minimum species/records ratio threshold (default: 2)
#' @param Slope_t Numeric. Maximum slope threshold (default: 0.25)
#' @param Completeness_t Numeric. Minimum completeness percentage threshold (default: 70)
#' @param crs Numeric. Coordinate reference system (default: 4326)
#' @param grid_crs Numeric. Coordinate reference system for the grid
#' @param auto_fix Logical. If TRUE, automatically reorders columns if possible (default: FALSE)
#' @param species_col Character. Name of species column (default: "Species")
#' @param lon_col Character. Name of longitude column (default: "Longitude")
#' @param lat_col Character. Name of latitude column (default: "Latitude")
#'
#' @return A list containing:
#'   \item{estimators}{Dataframe with completeness estimators for each cell}
#'   \item{well_surveyed_cells}{sf object with well-surveyed cells}
#'   \item{completeness_map}{sf object with completeness values}
#'   \item{completeness_std_map}{sf object with standardized completeness}
#'   \item{well_surveyed_centroids}{sf object with centroids of well-surveyed cells}
#'
#' @examples
#' \dontrun{
#' # Basic usage
#' result <- inventory_completeness(
#'   data = occurrence_data,
#'   study_area_pol = study_area,
#'   dir_e = "my_analysis",
#'   resolution = 0.4,
#'   cell_shape = "hexagon"
#' )
#' }
#'
#' @importFrom dplyr filter mutate case_when rename all_of row_number select bind_rows
#' @importFrom data.table fwrite
#' @importFrom sf st_transform st_intersection st_centroid st_coordinates st_drop_geometry st_bbox st_as_sf
#' @importFrom ggplot2 ggsave
#' @importFrom gridExtra grid.arrange
#' @importFrom KnowBR KnowBPolygon
#' @importFrom methods as
#' @importFrom stats na.omit
#' @importFrom utils getFromNamespace read.csv
#'

#' @export
inventory_completeness <- function(data,
                                   study_area_pol,
                                   dir_e,
                                   root_wd = "~",
                                   grid = NULL,
                                   resolution = NULL,
                                   cell_shape = "hexagon",
                                   Records_t = 5,
                                   Ratio_t = 2,
                                   Slope_t = 0.25,
                                   Completeness_t = 70,
                                   crs = 4326,
                                   grid_crs = NULL,
                                   auto_fix = FALSE,
                                   species_col = "Species",
                                   lon_col = "Longitude",
                                   lat_col = "Latitude") {

  # Validate inputs
  if (is.null(grid) && (is.null(resolution))) {
    stop("If grid is not provided, you must specify resolution")
  }
  if (is.null(grid_crs)) {
    grid_crs <- crs
  }
  if (!inherits(study_area_pol, "sf")) {
    stop("study_area_pol must be an sf object")
  }

  # Prepare data
  data <- prepare_species_data(data,
                               auto_fix = auto_fix,
                               species_col = species_col,
                               lon_col = lon_col,
                               lat_col = lat_col)

  # Transform study area to target CRS
  study_area_pol_crs_grid <- sf::st_transform(study_area_pol, grid_crs)

  # Create output directory
  output_dir <- create_and_set_directory(dir_e = paste0("outputs/", dir_e),
                                         root_wd = root_wd)
  on.exit(setwd(root_wd))  # Return to original directory when function exits

  # Create or validate grid
  if (is.null(grid)) {
    message("Creating grid...")

    grid <- create_grid(resolution = resolution,
                        shapefile = study_area_pol_crs_grid,
                        crs = grid_crs,
                        cell_shape = cell_shape)
    grid_id_column <- "cell_id"
    grid_original <- grid
    grid <- sf::st_transform(grid, 4326)
  } else {
    # Validate provided grid
    if (!inherits(grid, "sf")) {
      stop("Grid must be an sf object")
    }
    grid_original <- grid
    if (sf::st_crs(grid) != sf::st_crs(crs)) {
      grid <- sf::st_transform(grid, crs)
    }

    # Find or create cell_id column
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

  # Convert to Spatial for KnowBR compatibility
  grid_spatial <- methods::as(grid, "Spatial")

  # Run KnowBR analysis
  message("Running KnowBR analysis...")
  # Intentar cargar desde el paquete KnowBR al entorno global
  if (!exists("adworld", where = .GlobalEnv)) {
    # 1: data()
    tryCatch({
      utils::data("adworld", package = "KnowBR", envir = .GlobalEnv)
      message("adworld loaded data()")
    }, error = function(e) {
      # 2: usar getFromNamespace
      tryCatch({
        assign("adworld", getFromNamespace("adworld", "KnowBR"), envir = .GlobalEnv)
        message("adworld loaded from getFromNamespace()")
      }, error = function(e2) {
        # Método 3: pedir al usuario que lo cargue
        stop("Cannot load 'adworld' from KnowBR.\n",
             "Please execute:\n",
             "  library(KnowBR)\n",
             "  data(adworld)\n",
             "Try again")
      })
    })
  }

  # Verificar que existe
  if (!exists("adworld", where = .GlobalEnv)) {
    stop("'adworld' not available. Execute: data(adworld, package = 'KnowBR')")
  }
  KnowBR::KnowBPolygon(data = data,
                       shape = grid_spatial,
                       admAreas = FALSE,
                       shapenames = grid_id_column,
                       Maps = FALSE,
                       dec = ".")

  # Read and process estimators
  if (!file.exists("Estimators.CSV")) {
    stop("KnowBR did not create Estimators.CSV file. Check your data format.")
  }

  est <- utils::read.csv("Estimators.CSV", header = TRUE, sep = ",")

  # Calculate standardized completeness (0-1 scale)
  est <- est |>
    dplyr::mutate(complet_std = tidyr::replace_na(Completeness, 0) / 100) |>
    dplyr::mutate(well_surveyedC = dplyr::case_when(
      Records >= Records_t &
        Ratio >= Ratio_t &
        Slope <= Slope_t &
        Completeness >= Completeness_t ~ "WS",
      TRUE ~ NA_character_
    ))

  # Save estimators
  data.table::fwrite(est, "Estimators.CSV", row.names = FALSE, sep = ";")

  # Create threshold plots
  message("Creating threshold plots...")
  p1 <- threshold_plot(est = est,
                       var = est$Records,
                       x = Records_t,
                       xtitle = "Records",
                       y = Completeness_t) +
    ggplot2::ylab("Completeness")

  p2 <- threshold_plot(est = est,
                       var = est$Ratio,
                       x = Ratio_t,
                       xtitle = "Ratio",
                       y = Completeness_t)

  p3 <- threshold_plot(est = est,
                       var = est$Slope,
                       x = Slope_t,
                       xtitle = "Slope",
                       y = Completeness_t)

  completn_thresholds <- gridExtra::grid.arrange(p1, p2, p3, ncol = 3)
  ggplot2::ggsave("completeness_thresholds.png",
                  plot = completn_thresholds,
                  width = 12, height = 5)

  # Merge completeness with grid
  comp_shp <- merge(grid, est, by.x = grid_id_column, by.y = "Area", all.x = TRUE)

  # Prepare standardized completeness map
  compSTD_shp <- comp_shp |>
    sf::st_transform(crs) |>
    dplyr::mutate(complet_std = ifelse(is.na(complet_std), 0, complet_std))

  compSTD_shp <- sf::st_filter(compSTD_shp, study_area_pol)

  # Filter cells with data
  comp_shp <- comp_shp |>
    dplyr::filter(!is.na(Completeness)) |>
    sf::st_transform(crs)

  # Identify well-surveyed cells
  estWS <- comp_shp |>
    dplyr::filter(Records >= Records_t) |>
    dplyr::filter(Ratio >= Ratio_t) |>
    dplyr::filter(Slope <= Slope_t) |>
    dplyr::filter(Completeness >= Completeness_t)

  message("There are ", nrow(estWS), " well surveyed cells out of ",
          nrow(est), " cells with data in the study area")

  # Create maps
  WS_map <- complt_plot(study_area_pol = study_area_pol_crs_grid,
                        comp_shp = comp_shp,
                        var = Completeness,
                        estWS = estWS,
                        title = "Inventory Completeness",
                        limits = c(0, 100),
                        fill_name = "(%)")

  ggplot2::ggsave("wellSurveyCells_Map.png", WS_map, dpi = 600, width = 8, height = 8)

  std_map <- complt_plot(study_area_pol = study_area_pol,
                         comp_shp = compSTD_shp,
                         var = complet_std,
                         estWS = estWS,
                         title =  "",
                         limits = c(0, 1),
                         fill_name = "Std.Compl.")
  ggplot2::ggsave("invComplSTD_Map.png", std_map, dpi = 600, width = 8, height = 8)

  # Extract centroids of well-surveyed cells
  if (nrow(estWS) > 0) {
    WS_cent <- sf::st_centroid(estWS)
    saveRDS(WS_cent, "WS_centroids_sf.rds")
    coords <- sf::st_coordinates(WS_cent)
    WS_cent_dt <- data.frame(
      cell_id = estWS$cell_id,
      lon = coords[, 1],
      lat = coords[, 2]
    )

    data.table::fwrite(WS_cent_dt, "WS_centroids.csv", sep = ";")
  } else {
    message("No well-surveyed cells found. Consider adjusting thresholds.")
    WS_cent <- NULL
  }

  # Return results as a list
  results <- list(
    estimators = est,
    well_surveyed_cells = estWS,
    completeness_map = comp_shp,
    completeness_std_map = compSTD_shp,
    well_surveyed_centroids = WS_cent,
    thresholds_plot = completn_thresholds,
    output_dir = output_dir,
    parameters = list(
      Records_t = Records_t,
      Ratio_t = Ratio_t,
      Slope_t = Slope_t,
      Completeness_t = Completeness_t,
      resolution = resolution,
      cell_shape = cell_shape
    )
  )

  message(paste("Analysis complete! Results saved to:", output_dir))

  return(invisible(results))
}
