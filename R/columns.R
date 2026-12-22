# Column names and sampling rate ----
#
# Same as dissect/data_loading.py in the Python implementation.

#' Default Column Names and Sampling Rate
#'
#' Column names of the inertial data used by default by the functions of the
#' package, and the sampling rate of the IMU of the article (300 Hz). The
#' quaternions are stored in SciPy's order (x, y, z, w), as in the example
#' data; \pkg{imuAnalysis} uses the order (w, x, y, z).
#'
#' \describe{
#'   \item{\code{COL_ACC}}{Accelerometer: \code{ax, ay, az} (g).}
#'   \item{\code{COL_GYR}}{Gyroscope: \code{gx, gy, gz} (deg/s).}
#'   \item{\code{COL_MAG}}{Magnetometer: \code{mx, my, mz}.}
#'   \item{\code{COL_QUAT}}{Attitude quaternions: \code{qx, qy, qz, qw}.}
#'   \item{\code{COL_ACC_G}}{Gravitational acceleration: \code{ax_G, ay_G, az_G} (g).}
#'   \item{\code{COL_ACC_R}}{Non-gravitational (residual) acceleration:
#'     \code{ax_R, ay_R, az_R} (g).}
#'   \item{\code{SR}}{Sampling rate: 300 (Hz).}
#' }
#'
#' @examples
#' COL_ACC_G
#' SR
#'
#' @name dissect_columns
NULL

#' @rdname dissect_columns
#' @export
COL_ACC <- paste0("a", c("x", "y", "z"))

#' @rdname dissect_columns
#' @export
COL_GYR <- paste0("g", c("x", "y", "z"))

#' @rdname dissect_columns
#' @export
COL_MAG <- paste0("m", c("x", "y", "z"))

#' @rdname dissect_columns
#' @export
COL_QUAT <- paste0("q", c("x", "y", "z", "w"))

#' @rdname dissect_columns
#' @export
COL_ACC_G <- paste0(COL_ACC, "_G")

#' @rdname dissect_columns
#' @export
COL_ACC_R <- paste0(COL_ACC, "_R")

#' @rdname dissect_columns
#' @export
SR <- 300
