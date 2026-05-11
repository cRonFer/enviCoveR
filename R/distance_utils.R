#' Calculate minimum distances from non-WS to WS cells
#'
#' Internal function to compute all pairwise distances and find minimums.
#'
#' @param estNO_WS sf object with non-well-surveyed cells
#' @param est_WS sf object with well-surveyed cells
#' @return List with raw and normalized distances
#' @keywords internal
#' @noRd
#'
#' @importFrom geosphere distGeo
calculate_min_distances <- function(estNO_WS, est_WS) {

  n_NO_WS <- nrow(estNO_WS)
  n_WS <- nrow(est_WS)

  if (n_WS == 0) {
    warning("No well-surveyed cells found")
    return(list(
      raw = rep(NA, n_NO_WS),
      normalized = rep(NA, n_NO_WS)
    ))
  }

  # Distance matrix (n_NO_WS × n_WS)
  all_distances <- matrix(NA, nrow = n_NO_WS, ncol = n_WS)

  for (i in seq_len(n_NO_WS)) {
    distance <- geosphere::distGeo(
      c(estNO_WS$lon[i], estNO_WS$lat[i]),
      cbind(est_WS$lon, est_WS$lat)
    )
    all_distances[i, ] <- distance / 1000  # Convert to km
  }

  # Minimum distance by cell NO_WS
  min_distances <- apply(all_distances, 1, min, na.rm = TRUE)

  # Normalize (0-1) where 1 = farthest, 0 = closest
  min_val <- min(min_distances, na.rm = TRUE)
  max_val <- max(min_distances, na.rm = TRUE)

  if (max_val == min_val || max_val == 0) {
    normalized <- rep(0, length(min_distances))
  } else {
    normalized <- (min_distances - min_val) / (max_val - min_val)
  }

  return(list(
    raw = min_distances,
    normalized = normalized
  ))
}

#' Normalize distance values to 0-1 scale
#'
#' @param distances Numeric vector of distances
#' @return Normalized distances
#' @keywords internal
#' @noRd
normalize_distances_vector <- function(distances) {

  distances <- distances[!is.na(distances)]

  if (length(distances) == 0) {
    return(numeric(0))
  }

  min_val <- min(distances, na.rm = TRUE)
  max_val <- max(distances, na.rm = TRUE)

  if (max_val == min_val || max_val == 0) {
    return(rep(0, length(distances)))
  }

  return((distances - min_val) / (max_val - min_val))
}
