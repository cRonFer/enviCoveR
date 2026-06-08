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
#' @keywords internal @noRd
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
