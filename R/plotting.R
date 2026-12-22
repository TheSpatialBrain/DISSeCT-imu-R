# Plotting helpers ----

#' Colors of the Plots
#'
#' \code{RGB}: colors of the x, y and z axes; \code{GREEN} and
#' \code{PURPLE}: other colors of the figures (\code{PURPLE} for the
#' gravitational acceleration). As in the Python implementation.
#'
#' @format Character vectors.
#' @examples
#' RGB
#' @name plot_colors
#' @export
RGB <- c("#D55E00", "#009E73", "#0072B2")

#' @rdname plot_colors
#' @export
GREEN <- "#74b652"

#' @rdname plot_colors
#' @export
PURPLE <- "#7b52ae"

#' Plot a Window of IMU Signals
#'
#' Plots the signals of an IMU recording over a window of samples, one panel
#' per group of columns, with base graphics, as the figures of the Python
#' notebooks: by default the gravitational acceleration, the residual
#' acceleration and the angular velocity. Change points or segment
#' boundaries can be drawn as vertical lines. For interactive plots of whole
#' recordings, see \code{imuAnalysis::plot_imu_dg()}.
#'
#' @param imu Data frame of the recording.
#' @param rows Rows to plot (1-based).
#' @param chpt Optional change points (\code{iloc_end} values) or other
#'   0-based sample positions, drawn as vertical dashed lines where they fall
#'   in the window.
#' @param sr Sampling rate, in Hz (default \code{SR}, 300).
#' @param panels List of column groups, one panel each (names are used as
#'   y labels). Default: gravitational acceleration, residual acceleration,
#'   angular velocity.
#' @param ylim List of y ranges, one per panel (default: symmetric ranges of
#'   1.1 g, 1.5 g and 1000 degrees/s for the default panels).
#' @param colors Colors of the three axes (default \code{RGB}).
#'
#' @return Invisibly \code{NULL}.
#'
#' @examples
#' \dontrun{
#' imu <- read_example_data("example_imu")
#' chpt <- read_example_data("example_chpt")$iloc_end
#' plot_imu_window(imu, 26001:27500, chpt = chpt)
#' }
#'
#' @export
plot_imu_window <- function(imu, rows, chpt = NULL, sr = SR,
                            panels = list("Gravitational acc. (g)" = COL_ACC_G,
                                          "Residual acc. (g)" = COL_ACC_R,
                                          "Angular velocity (deg/s)" = COL_GYR),
                            ylim = NULL, colors = RGB) {
  if (is.null(ylim)) {
    default <- list(c(-1.1, 1.1), c(-1.5, 1.5), c(-1000, 1000))
    ylim <- if (length(panels) == 3) default else rep(list(NULL), length(panels))
  }
  .check_columns(imu, unlist(panels))
  time <- (rows - 1) / sr
  old <- graphics::par(mfrow = c(length(panels), 1), mar = c(0.5, 4.5, 0.5, 1), oma = c(4, 0, 1, 0))
  on.exit(graphics::par(old))
  for (p in seq_along(panels)) {
    cols <- panels[[p]]
    graphics::matplot(time, as.matrix(imu[rows, cols]), type = "l", lty = 1, col = colors, xaxt = "n",
                      ylab = names(panels)[p], ylim = ylim[[p]], xaxs = "i")
    graphics::abline(h = 0, col = "grey40", lty = 2)
    if (!is.null(chpt)) {
      inside <- chpt[chpt >= rows[1] & chpt <= rows[length(rows)]]
      graphics::abline(v = inside / sr, lty = 2, col = grDevices::adjustcolor("black", 0.5))
    }
    graphics::legend("topright", cols, col = colors, lty = 1, bty = "n", horiz = TRUE, cex = 0.8)
    graphics::axis(1, labels = p == length(panels))
  }
  graphics::mtext("Time (s)", side = 1, line = 2.5, outer = TRUE, cex = 0.8)
  invisible(NULL)
}
