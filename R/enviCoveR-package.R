#' enviCoveR: Integrated Framework for Assessing Biases and Gaps in environmental
#' and inventory coverage of biodiversity data
#'
#' The \pkg{enviCoveR} package provides an integrated framework for assessing
#' biases and gaps in biodiversity data. It evaluates:
#'
#' \itemize{
#'   \item \strong{Knowledge level}: Inventory completeness
#'   \item \strong{Knowledge coverage}: Environmental and temporal coverage
#'   \item \strong{Sampling feasibility}: Accessibility and proximity to infrastructures
#' }
#'
#' The package workflow consists of several main functions:
#'
#' \itemize{
#'   \item \code{\link{inventory_completeness}} - Assess inventory completeness
#'   \item \code{\link{calc_geographical_distance}} - Distance to well-surveyed cells
#'   \item \code{\link{temporal_coverage}} - Temporal coverage analysis
#'   \item \code{\link{calculate_env_coverage}} - Environmental coverage analysis
#'   \item \code{\link{calculate_environmental_distance}} - Environmental distance
#'   \item \code{\link{calc_distance_to_infrastructure}} - Distance to infrastructure
#'   \item \code{\link{combine_infrastructure_layers}} - Combine infrastructure layers
#' }
#'
#' @references
#' Ronquillo, C. (2026). enviCoveR: Integrated Framework for Assessing Biases
#' and Gaps in environmental and inventory coverage of biodiversity Data.
#' R package version 0.1.0.
#'
#' @docType package
#' @name enviCoveR
#' @aliases enviCoveR-package
#' @keywords internal
"_PACKAGE"
