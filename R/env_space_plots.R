#' Create environmental space plots (unified version)
#'
#' @param area_freq Frequency raster for study area
#' @param occ_freq Frequency raster for occurrences
#' @param ws_freq Frequency raster for well-surveyed cells
#' @param area_pca PCA values for study area
#' @param ws_pca PCA values for well-surveyed cells
#' @param var1_pct Variance explained by PC1
#' @param var2_pct Variance explained by PC2
#' @keywords internal
#' @noRd
create_env_space_plots_unified <- function(area_freq, occ_freq, ws_freq,
                                           area_pca, ws_pca, var1_pct, var2_pct) {

  # Convert frequency rasters to data frames for plotting
  # Study area
  area_df <- as.data.frame(area_freq, xy = TRUE)
  names(area_df)[3] <- "freq"
  area_df <- area_df[!is.na(area_df$freq), ]

  # Occurrences
  occ_df <- as.data.frame(occ_freq, xy = TRUE)
  names(occ_df)[3] <- "freq"
  occ_df <- occ_df[!is.na(occ_df$freq), ]

  # Base plot
  p <- ggplot2::ggplot() +
    ggplot2::geom_raster(data = area_df,
                         ggplot2::aes(x = x, y = y),
                         fill = "#CDC0B0", alpha = 0.5) +
    ggplot2::geom_raster(data = occ_df,
                         ggplot2::aes(x = x, y = y),
                         fill = "ivory4", alpha = 0.5)

  # Add WS cells if available
  if (!is.null(ws_freq)) {
    ws_df <- as.data.frame(ws_freq, xy = TRUE)
    names(ws_df)[3] <- "freq"
    ws_df <- ws_df[!is.na(ws_df$freq), ]
    if (nrow(ws_df) > 0) {
      p <- p + ggplot2::geom_raster(data = ws_df,
                                    ggplot2::aes(x = x, y = y),
                                    fill = "#495970")
    }
  }

  # Add marginal densities for area
  if (!is.null(area_pca) && nrow(area_pca) > 0) {
    area_df_plot <- as.data.frame(area_pca)
    names(area_df_plot) <- c("PC1", "PC2")

    p <- p +
      ggside::geom_xsidedensity(data = area_df_plot,
                                ggplot2::aes(x = PC1, y = after_stat(scaled)),
                                fill = "#CDC0B0", alpha = 0.5,
                                colour = "black", linetype = "solid") +
      ggside::geom_ysidedensity(data = area_df_plot,
                                ggplot2::aes(y = PC2, x = after_stat(scaled)),
                                fill = "#CDC0B0", alpha = 0.5,
                                colour = "black", linetype = "solid")
  }

  # Add WS densities if available
  if (!is.null(ws_pca) && nrow(ws_pca) > 0) {
    ws_df_plot <- as.data.frame(ws_pca)
    names(ws_df_plot) <- c("PC1", "PC2")

    p <- p +
      ggside::geom_xsidedensity(data = ws_df_plot,
                                ggplot2::aes(x = PC1, y = after_stat(scaled)),
                                fill = "#495970", alpha = 0.3,
                                colour = "black", linetype = "dashed") +
      ggside::geom_ysidedensity(data = ws_df_plot,
                                ggplot2::aes(y = PC2, x = after_stat(scaled)),
                                fill = "#495970", alpha = 0.3,
                                colour = "black", linetype = "dashed")
  }

  # Add reference lines
  p <- p +
    ggside::geom_xsidehline(yintercept = 0, color = "black", linewidth = 0.5) +
    ggside::geom_ysidevline(xintercept = 0, color = "black", linewidth = 0.5) +
    ggside::scale_xsidey_continuous(position = "right", n.breaks = 2,
                                    expand = c(0, 0),
                                    labels = function(x) ifelse(x == 0, "0", x)) +
    ggside::scale_ysidex_continuous(position = "top", n.breaks = 2,
                                    expand = c(0, 0),
                                    labels = function(x) ifelse(x == 0, "", x)) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      ggside.panel.scale.x = 0.2,
      ggside.panel.scale.y = 0.2,
      plot.margin = ggplot2::margin(t = 10, b = 10, r = 20, l = 10, unit = "pt"),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 10, face = "bold"),
      ggside.axis.text.y.right = ggplot2::element_text(angle = 325,
                                                       hjust = -0.15, vjust = -0.2),
      ggside.axis.text.x.top = ggplot2::element_text(angle = -90,
                                                     hjust = 0, vjust = 0),
      legend.position = "none"
    )

  # Add axis labels
  title_x <- if (!is.na(var1_pct)) {
    paste0("PC1 (", round(var1_pct * 100, 1), "%)")
  } else {
    "PC1"
  }

  title_y <- if (!is.na(var2_pct)) {
    paste0("PC2 (", round(var2_pct * 100, 1), "%)")
  } else {
    "PC2"
  }

  p_grid <- gridExtra::grid.arrange(
    ggplot2::ggplotGrob(p),
    left = grid::textGrob(title_y, rot = 90, vjust = 1, hjust = 0.5,
                          gp = grid::gpar(fontsize = 14, fontface = "bold")),
    bottom = grid::textGrob(title_x, vjust = 0, hjust = 0.7,
                            gp = grid::gpar(fontsize = 14, fontface = "bold")))

  ggplot2::ggsave("environmental_space_plot.png", p_grid,
                  width = 8, height = 8, dpi = 600)
}
