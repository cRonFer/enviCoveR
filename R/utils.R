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
