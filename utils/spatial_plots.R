# Shared helpers for spatial maps of spot- or hexbin-level values.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

# Rotate (clockwise, degrees) and optionally mirror 2D coordinates.
transform_coords <- function(x, y, rotate = 0, flip_x = FALSE, flip_y = FALSE) {
  rotate <- rotate %% 360
  if (rotate == 90) {
    xy <- cbind(y, -x)
  } else if (rotate == 180) {
    xy <- cbind(-x, -y)
  } else if (rotate == 270) {
    xy <- cbind(-y, x)
  } else {
    xy <- cbind(x, y)
  }
  if (flip_x) xy[, 1] <- -xy[, 1]
  if (flip_y) xy[, 2] <- -xy[, 2]
  data.frame(x = xy[, 1], y = xy[, 2])
}

theme_spatial <- function(base_size = 12) {
  theme_void(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = 'right'
    )
}

# Continuous spatial map; values outside `limits` are squished to the limits.
plot_spatial_continuous <- function(df, x, y, value, limits = NULL, colors = viridisLite::magma(100),
                                    point_size = 0.5, title = NULL, legend_title = NULL,
                                    order_by_value = FALSE, seed = NULL, rasterise_dpi = 300) {
  df <- as.data.frame(df)
  if (!is.null(seed)) {
    set.seed(seed)
    df <- df[sample(nrow(df)), , drop = FALSE]
  }
  if (order_by_value) df <- df[order(df[[value]]), , drop = FALSE]
  if (is.null(limits)) limits <- range(df[[value]], na.rm = TRUE)
  p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]], color = .data[[value]])) +
    geom_point(size = point_size, stroke = 0) +
    scale_color_gradientn(colors = colors, limits = limits, oob = squish, name = legend_title) +
    coord_fixed() +
    labs(title = title) +
    theme_spatial()
  if (!is.null(rasterise_dpi) && requireNamespace('ggrastr', quietly = TRUE)) {
    p <- ggrastr::rasterise(p, layers = 'Point', dpi = rasterise_dpi)
  }
  p
}

# Discrete spatial map (e.g. cluster or topic labels).
plot_spatial_discrete <- function(df, x, y, label, colors = NULL, point_size = 0.5,
                                  title = NULL, legend_title = NULL, rasterise_dpi = 300) {
  df <- as.data.frame(df)
  p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]], color = .data[[label]])) +
    geom_point(size = point_size, stroke = 0) +
    coord_fixed() +
    labs(title = title, color = legend_title) +
    guides(color = guide_legend(override.aes = list(size = 3))) +
    theme_spatial()
  if (!is.null(colors)) p <- p + scale_color_manual(values = colors)
  if (!is.null(rasterise_dpi) && requireNamespace('ggrastr', quietly = TRUE)) {
    p <- ggrastr::rasterise(p, layers = 'Point', dpi = rasterise_dpi)
  }
  p
}
