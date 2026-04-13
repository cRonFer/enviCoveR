#' Check if required packages are installed
#'
#' @param packages Character vector of package names
#' @keywords internal
#' @noRd
check_packages <- function(packages) {
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required but not installed. ",
           "Please install it with: install.packages('", pkg, "')")
    }
  }
}

#' Convert spatial objects to sf format
#'
#' @param x Spatial object (sf, SpatialPolygonsDataFrame, or SpatialPoints)
#' @return sf object
#' @keywords internal
#' @noRd
as_sf <- function(x) {
  if (inherits(x, "sf")) {
    return(x)
  } else if (inherits(x, c("SpatialPolygonsDataFrame", "SpatialPointsDataFrame", "Spatial"))) {
    return(sf::st_as_sf(x))
  } else {
    stop("Cannot convert object of class ", class(x), " to sf")
  }
}
