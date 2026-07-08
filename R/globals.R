# R/globals.R
#' Global variables to avoid R CMD check NOTES
#'
#' @keywords internal
#' @noRd
utils::globalVariables(c(
  ".", "cell_id", "geometry", "PC1", "PC2",
  "Completeness", "complet_std", "complet_inv",
  "Records", "Ratio", "Slope", "year", "year_median",
  "year_iqr", "year_standardized",
  "min_distance_km", "min_distance_norm", "weight_compl",
  "x", "y", "distance", "env_distance", "scaled",
  "after_stat", "Variance", "Component", "x_var",
  "accessibility_sum", "accessibility_mean", "intersect_status",
  "intersects_feature", "centroid", "lon", "lat", "rarity",
  "well_surveyedC", "bi_class", "value",
  "create_rarity_plots_climatic","accesibility_sum",
  "distance_std",   "ws_cells",
  "env_space_area",  "env_space_ws",  "well_surveyed_centroids",
  "year_inv",  "var", "..scaled.."
))
