
#' Perform rarity analysis on environmental space
#'
#' @param area_freq Frequency raster of study area
#' @param ws_freq Frequency raster of well-surveyed cells
#' @param pca_raster SpatRaster with PCA scores
#' @param pca_values Matrix of PCA values for study area
#' @param ws_centroids sf object with well-surveyed centroids
#' @return List of rarity analysis results
#' @keywords internal
#' @noRd
perform_rarity_analysis <- function(area_freq = env_space_area,
                                    ws_freq = env_space_ws,
                                    pca_raster = pca_raster,
                                    pca_values = pca_values,
                                    ws_centroids = well_surveyed_centroids,
                                    env_raster = NULL) {

  # Get area frequencies
  area_vals <- terra::values(area_freq)
  area_vals[is.na(area_vals)] <- 0

  # Calculate rarity index (Min-Max scaling, inverted so rare = high value)
  area_vals_pos <- area_vals[area_vals > 0]

  if (length(area_vals_pos) == 0) {
    return(list(error = "No positive area frequencies found"))
  }

  min_val <- min(area_vals_pos, na.rm = TRUE)
  max_val <- max(area_vals, na.rm = TRUE)

  if (max_val == min_val) {
    rarity_index <- rep(0, length(area_vals))
  } else {
    # Normalize: common = low value, rare = high value
    rarity_index <- 1 - ((area_vals - min_val) / (max_val - min_val))
  }

  # Set NA for cells with no data
  rarity_index[is.na(terra::values(area_freq))] <- NA

  # Create rarity raster
  rarity_raster <- area_freq
  terra::values(rarity_raster) <- rarity_index
  names(rarity_raster) <- "rarity"

  # Extract rarity values for sampled cells
  ws_vals <- terra::values(ws_freq)
  ws_cells <- which(!is.na(ws_vals))
  sampled_rarity <- rarity_index[ws_cells]
  sampled_rarity <- sampled_rarity[!is.na(sampled_rarity)]

  # Statistical tests
  area_rarity <- rarity_index[!is.na(rarity_index)]

  if (length(sampled_rarity) > 0) {

    # Kolmogorov-Smirnov test
    ks_test <- stats::ks.test(area_rarity, sampled_rarity)

    # Save KS results
    ks_lines <- utils::capture.output(print(ks_test))
    writeLines(ks_lines, "rarity_ks_test.txt")

    # Create rarity plots
    create_rarity_plots(rarity_raster = rarity_raster,
                        pca_raster = pca_raster,
                        ws_freq = ws_freq,
                        ws_centroids = ws_centroids,
                        area_rarity_f = area_rarity,
                        sampled_rarity_f = sampled_rarity,
                        env_raster = env_raster,
                        pca_values =pca_values)

    results <- list(
      rarity_raster = rarity_raster,

      kolmogorov_smirnov = list(
        statistic = ks_test$statistic,
        p_value = ks_test$p.value
      ),
      mean_rarity_area = mean(area_rarity, na.rm = TRUE),
      mean_rarity_sampled = mean(sampled_rarity, na.rm = TRUE)
    )
  } else {
    results <- list(
      rarity_raster = rarity_raster,
      error = "No well-surveyed cells with valid rarity values"
    )
  }

  return(results)
}

#' Create rarity analysis plots
#'
#' @param rarity_raster SpatRaster of rarity index
#' @param pca_raster SpatRaster of PCA scores
#' @param ws_freq Frequency raster of well-surveyed cells
#' @param ws_centroids sf object with well-surveyed centroids
#' @param area_rarity_f Vector of area rarity values
#' @param sampled_rarity Vector of sampled rarity values
#' @param env_raster SpatRaster with original environmental layers (for geographic map)
#' @param env_space SpatRaster with environmental space grid
#' @keywords internal
#' @noRd
create_rarity_plots <- function(rarity_raster,
                                pca_raster,
                                ws_freq,
                                ws_centroids,
                                area_rarity_f,
                                sampled_rarity_f,
                                pca_values =pca_values,
                                env_raster = env_raster
                                ) {

  # Rarity color palette
  rarity_colors <- grDevices::colorRampPalette(c("#8B8B7A", "#CDCDB4", "#FFFFE0",
                                                 "#FFC0CB", "#CD6889", "#8B475D"))

  # Density plot
  density_data <- stats::density(area_rarity_f, na.rm = TRUE)
  color_palette <- rarity_colors(100)

  grDevices::png("rarity_density_plot.png", width = 10, height = 5,
                 units = "in", res = 600)

  graphics::plot(density_data,
                 main = "Env. Rarity Distribution",
                 xlab = "Env. rarity index",
                 ylab = "Density",
                 font = 2, font.lab = 2,
                 cex.lab = 1.4, cex.axis = 1.2,
                 type = "n")

  # Fill gradient under curve
  x <- density_data$x
  y <- density_data$y

  for (i in seq_len(length(x) - 1)) {
    color_idx <- floor(i / length(x) * 100) + 1
    color_idx <- min(color_idx, 100)
    graphics::polygon(x = c(x[i], x[i+1], x[i+1], x[i]),
                      y = c(0, 0, y[i+1], y[i]),
                      col = color_palette[color_idx],
                      border = NA)
  }

  # Add density line for sampled cells
  if (length(sampled_rarity_f) > 1) {
    graphics::lines(stats::density(sampled_rarity_f), col = "black", lwd = 2, lty = 2)
    graphics::legend("topleft", legend = c("","WSc"),
                     lty = c(1, 2), lwd = c(NA, 2),
                     col = c("black", "black"), bty = "n", cex = 1.2)
  }

  grDevices::dev.off()

  # Rarity map in environmental space
  rarity_df <- as.data.frame(rarity_raster, xy = TRUE)
  names(rarity_df)[3] <- "rarity"
  rarity_df <- rarity_df[!is.na(rarity_df$rarity), ]


  env_space_rarity_plot <- ggplot2::ggplot() +
    ggplot2::geom_raster(data = rarity_df,
                         ggplot2::aes(x = x, y = y, fill = rarity)) +
    ggplot2::scale_fill_gradientn(colours = rarity_colors(100),
                                  na.value = "transparent",
                                  name = "Rarity") +
    ggplot2::scale_x_continuous(labels = function(x) format(round(x, 1), nsmall = 1)) +
    ggplot2::scale_y_continuous(labels = function(x) format(round(x, 1), nsmall = 1)) +
    ggplot2::xlab("PC1") +
    ggplot2::ylab("PC2") +
    ggplot2::theme_minimal()

  if (!is.null(ws_freq)) {
    ws_df <- as.data.frame(ws_freq, xy = TRUE)
    names(ws_df)[3] <- "freq"
    ws_df <- ws_df[!is.na(ws_df$freq), ]
    if (nrow(ws_df) > 0) {
      env_space_rarity_plot <- env_space_rarity_plot +
        ggplot2::geom_tile(data = ws_df,
             ggplot2::aes(x = x, y = y),
                         color='black',
                           fill = NA,
                            linewidth = 0.5)
    }
  }

  ggplot2::ggsave("environmental_space_rarity.png", env_space_rarity_plot,
                  height = 6, width = 7, dpi = 600)

  # Rarity map in geographic space
  if (!is.null(ws_centroids) && inherits(ws_centroids, "sf")) {

    # Convert to data frame for ggplot
    rarity_Percell <- terra::extract(rarity_raster, pca_values)
    rarity_map <- env_raster[[1]]

    terra::values(rarity_map) <- rarity_Percell
    rarity_map_df <- as.data.frame(rarity_map, xy = TRUE)
    names(rarity_map_df)[3] <- "rarity"

    rarity_map_df <- rarity_map_df[!is.na(rarity_map_df$rarity), ]

    rarity_map_plot <- ggplot2::ggplot() +
      ggplot2::geom_raster(data = rarity_map_df,
                           ggplot2::aes(x = x, y = y, fill = rarity)) +
      ggplot2::scale_fill_gradientn(colours = rarity_colors(100),
                                    na.value = "transparent",
                                    name = "Rarity") +
      ggplot2::geom_sf(data = ws_centroids, color = "black", size = 1.5) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 14, face = "bold"),
        legend.position = "right",
        axis.title = ggplot2::element_blank(),
        axis.text = ggplot2::element_text(size = 12, face = "bold")) +
      ggplot2::labs(title = "Rarity Index in Geographic Space")

    ggplot2::ggsave("rarity_geographic_map.png", rarity_map_plot,
                    height = 6, width = 8, dpi = 600)
  }
}
