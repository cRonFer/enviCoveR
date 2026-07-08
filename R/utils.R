#' #' Create a spatial grid (square or hexagonal) for biodiversity analysis
#' #'
#' #' Creates a grid of polygons over a defined extent or shapefile area.
#' #'
#' #' @param resolution Numeric. Grid cell size in map units (usually decimal degrees)
#' #' @param extent Optional numeric vector of length 4 (xmin, ymin, xmax, ymax)
#' #' @param shapefile Optional sf object or path to shapefile
#' #' @param crs Optional coordinate reference system (EPSG code or proj string)
#' #' @param cell_shape Character. Either "square" or "hexagon"/"hex"
#' #'
#' #' @return An sf object with grid cells including cell_id, cell_shape, area, and geometry
#' #'
#' #' @keywords internal @noRd
#' #'
#' #' @examples
#' #' \dontrun{
#' #' # Create grid from extent
#' #' grid <- create_grid(resolution = 0.5,
#' #'                     extent = c(-10, 35, 5, 45),
#' #'                     crs = 4326)
#' #'
#' #' # Create grid from shapefile
#' #' grid <- create_grid(resolution = 0.4,
#' #'                     shapefile = study_area,
#' #'                     cell_shape = "hexagon")
#' #' }
#' #'
#' #' @importFrom sf st_bbox st_crs st_make_grid st_sf st_area st_read
#' create_grid <- function(resolution,
#'                         extent = NULL,
#'                         shapefile = NULL,
#'                         crs = NULL,
#'                         cell_shape = "square") {
#'
#'   # Validate inputs
#'   if (is.null(extent) && is.null(shapefile)) {
#'     stop("You must provide either an extent (xmin, ymin, xmax, ymax) or a shapefile")
#'   }
#'
#'   # Validate cell shape
#'   cell_shape <- tolower(cell_shape)
#'   if (!cell_shape %in% c("square", "hexagon", "hex")) {
#'     stop("cell_shape must be either 'square' or 'hexagon'")
#'   }
#'
#'   # Handle extent parameter
#'   if (!is.null(extent)) {
#'     # Check if extent is properly formatted
#'     if (length(extent) != 4 || !is.numeric(extent)) {
#'       stop("Extent must be a numeric vector of length 4 (xmin, ymin, xmax, ymax)")
#'     }
#'
#'     # Extract extent values
#'     xmin <- extent[1]
#'     ymin <- extent[2]
#'     xmax <- extent[3]
#'     ymax <- extent[4]
#'
#'     # Validate extent values
#'     if (xmin >= xmax || ymin >= ymax) {
#'       stop("xmax must be greater than xmin and ymax must be greater than ymin")
#'     }
#'
#'     # Create bbox from extent
#'     if (!is.null(crs)) {
#'       bbox <- sf::st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax),
#'                           crs = sf::st_crs(crs))
#'     } else {
#'       bbox <- sf::st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax))
#'     }
#'
#'   } else if (!is.null(shapefile)) {
#'     # Check if shapefile is an sf object or path to file
#'     if (is.character(shapefile)) {
#'       if (!file.exists(shapefile)) {
#'         stop("The specified shapefile path does not exist")
#'       }
#'       shapefile <- sf::st_read(shapefile, quiet = TRUE)
#'     } else if (!inherits(shapefile, "sf")) {
#'       stop("shapefile must be either an sf object or a path to a shapefile")
#'     }
#'
#'     # Get extent from shapefile
#'     bbox <- sf::st_bbox(shapefile)
#'
#'     # Use shapefile's CRS if not specified
#'     if (is.null(crs)) {
#'       crs <- sf::st_crs(shapefile)$epsg
#'       message(paste("Using shapefile CRS:", crs))
#'     }
#'   }
#'
#'   # Validate resolution
#'   if (!is.numeric(resolution) || resolution <= 0) {
#'     stop("Resolution must be a positive number")
#'   }
#'
#'   # Convert hex to square for st_make_grid (hexagonal not directly supported)
#'   square_shape <- ifelse(cell_shape %in% c("hexagon", "hex"), FALSE, TRUE)
#'
#'   # Create grid
#'   grid <- sf::st_make_grid(bbox,
#'                            cellsize = resolution,
#'                            square = square_shape,
#'                            what = "polygons")
#'
#'   # Convert to sf object with cell IDs
#'   grid_sf <- sf::st_sf(
#'     cell_id = seq_along(grid),
#'     cell_shape = ifelse(cell_shape %in% c("hexagon", "hex"), "hexagon", "square"),
#'     geometry = grid
#'   )
#'
#'   # Calculate and add cell area (in CRS units)
#'   grid_sf$area <- as.numeric(sf::st_area(grid_sf))
#'
#'   # Add grid parameters as attributes
#'   attr(grid_sf, "grid_params") <- list(
#'     resolution = resolution,
#'     extent = c(bbox["xmin"], bbox["ymin"], bbox["xmax"], bbox["ymax"]),
#'     crs = crs,
#'     cell_shape = ifelse(cell_shape %in% c("hexagon", "hex"), "hexagon", "square"),
#'     creation_date = Sys.Date()
#'   )
#'
#'   message(paste("Created grid with", nrow(grid_sf), "cells"))
#'
#'   return(grid_sf)
#' }

create_grid <- function(resolution,
                        extent = NULL,
                        shapefile = NULL,
                        crs = NULL,
                        cell_shape = "square",
                        units = "auto") {

  # Validate inputs
  if (is.null(extent) && is.null(shapefile)) {
    stop("You must provide either an extent (xmin, ymin, xmax, ymax) or a shapefile")
  }

  # Validate cell shape
  cell_shape <- tolower(cell_shape)
  if (!cell_shape %in% c("square", "hexagon", "hex")) {
    stop("cell_shape must be either 'square' or 'hexagon'")
  }

  # Handle extent parameter
  if (!is.null(extent)) {
    if (length(extent) != 4 || !is.numeric(extent)) {
      stop("Extent must be a numeric vector of length 4 (xmin, ymin, xmax, ymax)")
    }

    xmin <- extent[1]
    ymin <- extent[2]
    xmax <- extent[3]
    ymax <- extent[4]

    if (xmin >= xmax || ymin >= ymax) {
      stop("xmax must be greater than xmin and ymax must be greater than ymin")
    }

    if (!is.null(crs)) {
      bbox <- sf::st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax),
                          crs = sf::st_crs(crs))
    } else {
      bbox <- sf::st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax))
    }

  } else if (!is.null(shapefile)) {
    if (is.character(shapefile)) {
      if (!file.exists(shapefile)) {
        stop("The specified shapefile path does not exist")
      }
      shapefile <- sf::st_read(shapefile, quiet = TRUE)
    } else if (!inherits(shapefile, "sf")) {
      stop("shapefile must be either an sf object or a path to a shapefile")
    }

    # Get extent from shapefile
    bbox <- sf::st_bbox(shapefile)

    if (is.null(crs)) {
      crs <- sf::st_crs(shapefile)$epsg
      message(paste("Using shapefile CRS:", crs))
    }
  }

  # Validate resolution
  if (!is.numeric(resolution) || resolution <= 0) {
    stop("Resolution must be a positive number")
  }

  # ------------------------------------------------------------
  # NUEVA LÓGICA: DETECCIÓN DE UNIDADES DEL CRS
  # ------------------------------------------------------------

  # Determinar si el CRS usa metros o grados
  crs_units <- "degrees"
  if (!is.null(crs)) {
    crs_info <- sf::st_crs(crs)
    if (!is.na(crs_info$units_gdal) && crs_info$units_gdal == "metre") {
      crs_units <- "meters"
    } else if (!is.null(crs_info$epsg)) {
      # EPSG conocido en metros
      epsg_meters <- c(25829, 25830, 25831, 32629, 32630, 32631, 3857, 3035)
      if (crs_info$epsg %in% epsg_meters) {
        crs_units <- "meters"
      }
    }
  }

  # Si el usuario especifica unidades manualmente, usarlas
  if (units == "meters") {
    crs_units <- "meters"
  } else if (units == "degrees") {
    crs_units <- "degrees"
  }

  # ------------------------------------------------------------
  # CONVERSIÓN DE RESOLUCIÓN SI ES NECESARIO
  # ------------------------------------------------------------

  # Si el CRS usa metros pero resolution está en grados, convertir
  if (crs_units == "meters") {
    # Si la resolución es demasiado pequeña (como 0.4), asumimos que está en grados
    if (resolution < 10 && units == "auto") {
      # Convertir grados a metros (aproximadamente 111 km por grado en latitud)
      lat_center <- (bbox["ymin"] + bbox["ymax"]) / 2
      meters_per_degree <- 111320 * cos(lat_center * pi / 180)
      resolution_meters <- resolution * meters_per_degree
      message(paste("Converting", resolution, "degrees to", round(resolution_meters), "meters"))
      resolution <- resolution_meters
    }
  } else {
    # Si el CRS usa grados pero resolution está en metros (ej. 50000)
    if (resolution > 100 && units == "auto") {
      # Convertir metros a grados (aproximadamente)
      lat_center <- (bbox["ymin"] + bbox["ymax"]) / 2
      meters_per_degree <- 111320 * cos(lat_center * pi / 180)
      resolution_degrees <- resolution / meters_per_degree
      message(paste("Converting", resolution, "meters to", round(resolution_degrees, 4), "degrees"))
      resolution <- resolution_degrees
    }
  }

  # Convert hex to square for st_make_grid (hexagonal not directly supported)
  square_shape <- ifelse(cell_shape %in% c("hexagon", "hex"), FALSE, TRUE)

  # Create grid
  grid <- sf::st_make_grid(bbox,
                           cellsize = resolution,
                           square = square_shape,
                           what = "polygons")

  # Convert to sf object with cell IDs
  grid_sf <- sf::st_sf(
    cell_id = seq_along(grid),
    cell_shape = ifelse(cell_shape %in% c("hexagon", "hex"), "hexagon", "square"),
    geometry = grid
  )

  # Calculate and add cell area (in CRS units)
  grid_sf$area <- as.numeric(sf::st_area(grid_sf))

  # Add grid parameters as attributes
  attr(grid_sf, "grid_params") <- list(
    resolution = resolution,
    resolution_units = crs_units,
    extent = c(bbox["xmin"], bbox["ymin"], bbox["xmax"], bbox["ymax"]),
    crs = crs,
    cell_shape = ifelse(cell_shape %in% c("hexagon", "hex"), "hexagon", "square"),
    creation_date = Sys.Date()
  )

  message(paste("Created grid with", nrow(grid_sf), "cells"))
  message(paste("Resolution:", round(resolution, 4), ifelse(crs_units == "meters", "meters", "degrees")))

  return(grid_sf)
}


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
#' @export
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

#' Create and set working directory for analysis outputs
#'
#' Creates a directory structure for saving analysis results and sets it as
#' working directory.
#'
#' @param dir_e Character. Name of the subdirectory for this analysis (optional)
#' @param root_dir Character. Root directory path (optional)
#' @param root_wd Character. Base working directory (default: "~")
#'
#' @return Invisible character path of the final working directory
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Create analysis directory
#' create_and_set_directory(dir_e = "my_analysis", root_wd = getwd())
#' }
create_and_set_directory <- function(dir_e = NULL,
                                     root_dir = NULL,
                                     root_wd = "~") {

  # Save original directory
  message(paste("Root working directory:", root_wd))

  # Set ROOT_DIR first
  if (is.null(root_dir)) {
    root_dir <- root_wd  # Use current directory as root
  } else {
    # Normalize and verify/create root_dir
    root_dir <- normalizePath(root_dir, mustWork = FALSE)

    if (!dir.exists(root_dir)) {
      success <- tryCatch({
        dir.create(root_dir, recursive = TRUE, showWarnings = FALSE)
        TRUE
      }, error = function(e) {
        stop(paste("Cannot create root directory:", root_dir, "- Error:", e$message))
      })
      if (success) message(paste("Root directory created:", root_dir))
    }
  }

  # Set root_dir as working directory
  if (getwd() != root_dir) {
    setwd(root_dir)
    message(paste("Root directory set to:", root_dir))
  }

  # SUBDIRECTORY dir_e (OPTIONAL)
  final_dir <- root_dir  # By default set in root_dir

  if (!is.null(dir_e)) {
    # Create path to subdirectory
    subdir_path <- file.path(root_dir, dir_e)
    subdir_path <- normalizePath(subdir_path, mustWork = FALSE)

    # Create subdirectory if it doesn't exist
    if (!dir.exists(subdir_path)) {
      success <- tryCatch({
        dir.create(subdir_path, recursive = TRUE, showWarnings = FALSE)
        TRUE
      }, error = function(e) {
        stop(paste("Cannot create subdirectory:", dir_e, "- Error:", e$message))
      })
      if (success) message(paste("Subdirectory created:", dir_e))
    }

    # Change to subdirectory
    if (getwd() != subdir_path) {
      setwd(subdir_path)
      message(paste("Changed to subdirectory:", dir_e))
    }

    final_dir <- subdir_path
  }

  # Final Information
  message(paste("Final working directory:", final_dir))
  message(paste("Changed from:", root_wd, "to:", final_dir))

  return(invisible(final_dir))
}
