#' Create a spatial grid (square or hexagonal) for biodiversity analysis
#'
#' Creates a grid of polygons over a defined extent or shapefile area.
#'
#' @param resolution Numeric. Grid cell size in map units (usually decimal degrees)
#' @param extent Optional numeric vector of length 4 (xmin, ymin, xmax, ymax)
#' @param shapefile Optional sf object or path to shapefile
#' @param crs Optional coordinate reference system (EPSG code or proj string)
#' @param cell_shape Character. Either "square" or "hexagon"/"hex"
#'
#' @return An sf object with grid cells including cell_id, cell_shape, area, and geometry
#'
#' @keywords internal @noRd
#'
#' @examples
#' \dontrun{
#' # Create grid from extent
#' grid <- create_grid(resolution = 0.5,
#'                     extent = c(-10, 35, 5, 45),
#'                     crs = 4326)
#'
#' # Create grid from shapefile
#' grid <- create_grid(resolution = 0.4,
#'                     shapefile = study_area,
#'                     cell_shape = "hexagon")
#' }
#'
#' @importFrom sf st_bbox st_crs st_make_grid st_sf st_area st_read
create_grid <- function(resolution,
                        extent = NULL,
                        shapefile = NULL,
                        crs = NULL,
                        cell_shape = "square") {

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
    # Check if extent is properly formatted
    if (length(extent) != 4 || !is.numeric(extent)) {
      stop("Extent must be a numeric vector of length 4 (xmin, ymin, xmax, ymax)")
    }

    # Extract extent values
    xmin <- extent[1]
    ymin <- extent[2]
    xmax <- extent[3]
    ymax <- extent[4]

    # Validate extent values
    if (xmin >= xmax || ymin >= ymax) {
      stop("xmax must be greater than xmin and ymax must be greater than ymin")
    }

    # Create bbox from extent
    if (!is.null(crs)) {
      bbox <- sf::st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax),
                          crs = sf::st_crs(crs))
    } else {
      bbox <- sf::st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax))
    }

  } else if (!is.null(shapefile)) {
    # Check if shapefile is an sf object or path to file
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

    # Use shapefile's CRS if not specified
    if (is.null(crs)) {
      crs <- sf::st_crs(shapefile)$epsg
      message(paste("Using shapefile CRS:", crs))
    }
  }

  # Validate resolution
  if (!is.numeric(resolution) || resolution <= 0) {
    stop("Resolution must be a positive number")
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
    extent = c(bbox["xmin"], bbox["ymin"], bbox["xmax"], bbox["ymax"]),
    crs = crs,
    cell_shape = ifelse(cell_shape %in% c("hexagon", "hex"), "hexagon", "square"),
    creation_date = Sys.Date()
  )

  message(paste("Created grid with", nrow(grid_sf), "cells"))

  return(grid_sf)
}
