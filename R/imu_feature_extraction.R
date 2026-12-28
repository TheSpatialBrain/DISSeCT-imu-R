# Kinematic features of the segments ----
#
# Port of imu_feature_extraction.py (DISSeCT, Romain Fayat). Each function
# returns a named numeric vector, with the names and order of the Python
# dictionaries; compute_feature_all() returns one row per segment.

# A matrix with column names, from a data frame, matrix or vector
.as_feature_matrix <- function(X, columns = NULL) {
  if (is.null(dim(X))) {
    X <- matrix(as.numeric(X), ncol = 1)
  } else {
    cn <- colnames(X)
    X <- as.matrix(X)
    storage.mode(X) <- "double"
    colnames(X) <- cn
  }
  if (!is.null(columns)) {
    if (length(columns) != ncol(X)) {
      stop("`columns` must have the same length as the number of columns in `X`.", call. = FALSE)
    }
    colnames(X) <- columns
  } else if (is.null(colnames(X))) {
    colnames(X) <- as.character(seq_len(ncol(X)) - 1L)  # as in Python: "0", "1", ...
  }
  X
}

# Gradient of each column, as numpy.gradient(axis=0): central differences
# inside, one-sided differences at both ends
.gradient <- function(X) {
  n <- nrow(X)
  G <- X
  if (n < 2) stop("At least 2 samples are needed to compute a gradient.", call. = FALSE)
  G[1, ] <- X[2, ] - X[1, ]
  G[n, ] <- X[n, ] - X[n - 1, ]
  if (n > 2) G[2:(n - 1), ] <- (X[3:n, , drop = FALSE] - X[1:(n - 2), , drop = FALSE]) / 2
  G
}

# Percentiles of a sorted vector, as numpy.percentile (linear interpolation,
# R's type 7)
.percentile_sorted <- function(s, p) {
  h <- (length(s) - 1) * p
  lo <- floor(h)
  s[lo + 1] + (h - lo) * (s[pmin(lo + 2, length(s))] - s[lo + 1])
}

#' Roll and Pitch from Euclidean Coordinates
#'
#' Roll and pitch of unit vectors (e.g. the gravitational acceleration), as
#' \code{tilt_from_euclidean()} in the Python implementation. These are not
#' the usual angles: roll is the smallest angle to the xz plane (between -90
#' and 90 degrees), pitch is between -180 and 180 degrees; both are 0 at the
#' north pole (+z).
#'
#' @param X Matrix with 3 columns (x, y, z).
#' @param degrees Logical (default \code{TRUE}): degrees, else radians.
#'
#' @return A matrix with columns \code{roll} and \code{pitch}.
#'
#' @examples
#' tilt_from_euclidean(rbind(c(0, 0, 1), c(1, 0, 0), c(0, 1, 1) / sqrt(2)))
#'
#' @export
tilt_from_euclidean <- function(X, degrees = TRUE) {
  X <- matrix(as.numeric(as.matrix(X)), ncol = 3)
  theta1 <- atan2(X[, 2], X[, 3])
  theta2 <- atan2(X[, 2], -X[, 3])
  roll <- ifelse(abs(theta1) < abs(theta2), theta1, theta2)
  pitch <- atan2(X[, 1], X[, 3])
  out <- cbind(roll = roll, pitch = pitch)
  if (degrees) out * 180 / pi else out
}

# Mean direction and concentration of a von Mises-Fisher distribution fitted
# to 3D vectors (approximation of Sra, 2011)
.fit_vmf <- function(X) {
  X <- X / sqrt(rowSums(X^2))
  X_av <- colMeans(X)
  R <- sqrt(sum(X_av^2))
  list(mu = X_av / R, kappa = R * (3 - R^2) / (1 - R^2))
}

#' von Mises-Fisher Features
#'
#' Fits a von Mises-Fisher distribution to 3D vectors (normalized first),
#' with the approximation of Sra (2011), and returns its dispersion
#' (\eqn{\sqrt{1/\kappa}}) and mean direction, as
#' \code{extract_vmf_features()} in the Python implementation.
#'
#' @param X Matrix with 3 columns.
#' @param prepend Prefix of the feature names.
#'
#' @return Named numeric vector: \code{dispersion}, \code{mux}, \code{muy},
#'   \code{muz}, each prefixed with \code{prepend}.
#'
#' @references Sra, S. (2011). A short note on parameter approximation for von
#'   Mises-Fisher distributions. Computational Statistics, 27(1), 177-190.
#'
#' @examples
#' set.seed(1)
#' X <- cbind(rnorm(100, sd = 0.1), rnorm(100, sd = 0.1), 1)
#' extract_vmf_features(X, prepend = "attitude_")
#'
#' @export
extract_vmf_features <- function(X, prepend = "") {
  fit <- .fit_vmf(matrix(as.numeric(as.matrix(X)), ncol = 3))
  stats::setNames(c(sqrt(1 / fit$kappa), fit$mu),
                  paste0(prepend, c("dispersion", "mux", "muy", "muz")))
}

#' Correlations Between the Columns of a Segment
#'
#' Pearson correlation of each pair of columns, as \code{compute_corr()} in
#' the Python implementation: the lower triangle of the correlation matrix,
#' named \code{corr_<c1>_<c2>} with \code{c2} before \code{c1} in \code{X}.
#' A constant column gives \code{NaN}, as \code{numpy.corrcoef()}.
#'
#' @param X Data frame, matrix or vector.
#' @param columns Column names (default: those of \code{X}, else
#'   \code{"0"}, \code{"1"}, ...).
#'
#' @return Named numeric vector.
#'
#' @examples
#' compute_corr(data.frame(a = 1:5, b = c(2, 4, 5, 4, 5), c = 5:1))
#'
#' @export
compute_corr <- function(X, columns = NULL) {
  X <- .as_feature_matrix(X, columns)
  columns <- colnames(X)
  Xc <- sweep(X, 2, colMeans(X))
  ss <- colSums(Xc^2)
  corr <- crossprod(Xc) / sqrt(outer(ss, ss))
  out <- numeric(0)
  for (i in seq_along(columns)) {
    for (j in seq_len(i - 1)) {
      out[paste0("corr_", columns[i], "_", columns[j])] <- corr[i, j]
    }
  }
  out
}

#' Coefficients of a Lag-1 Autoregressive Model
#'
#' Least-squares fit of \eqn{X_{t+1} = A X_t + b}, as
#' \code{compute_autoregressive_coef()} in the Python implementation (not
#' used in the article's features). \code{AR_<c1>_<c2>} is the coefficient of
#' column \code{c2} in the prediction of column \code{c1}. The robust
#' (Huber) option of the Python version is not ported.
#'
#' @inheritParams compute_corr
#' @param fit_intercept Logical (default \code{TRUE}): fit \eqn{b}.
#'
#' @return Named numeric vector.
#'
#' @examples
#' set.seed(1)
#' X <- cbind(x = cumsum(rnorm(100)), y = cumsum(rnorm(100)))
#' compute_autoregressive_coef(X)
#'
#' @export
compute_autoregressive_coef <- function(X, columns = NULL, fit_intercept = TRUE) {
  X <- .as_feature_matrix(X, columns)
  columns <- colnames(X)
  n <- nrow(X)
  past <- X[-n, , drop = FALSE]
  future <- X[-1, , drop = FALSE]
  design <- if (fit_intercept) cbind(1, past) else past
  beta <- qr.coef(qr(design), future)
  A <- t(beta[if (fit_intercept) -1 else seq_len(ncol(past)), , drop = FALSE])  # row i: prediction of column i
  out <- as.vector(t(A))
  names(out) <- paste0("AR_", rep(columns, each = length(columns)), "_", rep(columns, length(columns)))
  out
}

#' Basic Features of Each Column of a Segment
#'
#' Mean, standard deviation (population, as NumPy), minimum and maximum of
#' each column, optionally its quartiles (as \code{numpy.percentile()}) and
#' skewness and excess kurtosis (biased, as \code{scipy.stats}), as
#' \code{compute_basic_features()} in the Python implementation.
#'
#' @inheritParams compute_corr
#' @param compute_quartiles Logical (default \code{TRUE}): add
#'   \code{_p25}, \code{_median} and \code{_p75}.
#' @param compute_higher_moments Logical (default \code{TRUE}): add
#'   \code{_skew} and \code{_kurt}.
#'
#' @return Named numeric vector: \code{<column>_mean} for all the columns,
#'   then \code{_std}, \code{_min}, \code{_max}, the quartiles and the higher
#'   moments, in this order.
#'
#' @examples
#' compute_basic_features(data.frame(a = c(1, 3, 2, 8), b = c(0, 1, 0, 1)))
#'
#' @export
compute_basic_features <- function(X, columns = NULL, compute_quartiles = TRUE,
                                   compute_higher_moments = TRUE) {
  X <- .as_feature_matrix(X, columns)
  columns <- colnames(X)
  n <- nrow(X)
  mu <- colMeans(X)
  Xc <- sweep(X, 2, mu)
  m2 <- colSums(Xc^2) / n
  S <- apply(X, 2, sort, method = "radix")
  if (is.null(dim(S))) S <- matrix(S, nrow = n)
  out <- c(stats::setNames(mu, paste0(columns, "_mean")),
           stats::setNames(sqrt(m2), paste0(columns, "_std")),
           stats::setNames(S[1, ], paste0(columns, "_min")),
           stats::setNames(S[n, ], paste0(columns, "_max")))
  if (compute_quartiles) {
    for (q in list(c(0.25, "p25"), c(0.5, "median"), c(0.75, "p75"))) {
      p <- as.numeric(q[1])
      out <- c(out, stats::setNames(apply(S, 2, .percentile_sorted, p = p), paste0(columns, "_", q[2])))
    }
  }
  if (compute_higher_moments) {
    m3 <- colSums(Xc^3) / n
    m4 <- colSums(Xc^4) / n
    skew <- ifelse(m2 > 0, m3 / m2^1.5, NaN)
    kurt <- ifelse(m2 > 0, m4 / m2^2 - 3, NaN)
    hm <- as.vector(rbind(skew, kurt))
    names(hm) <- paste0(rep(columns, each = 2), c("_skew", "_kurt"))
    out <- c(out, hm)
  }
  out
}

#' Number of Crossings of a Value
#'
#' Counts the changes of sign of \code{x - m}, skipping the samples equal to
#' \code{m}: a passage through \code{m} (e.g. 1, 0, -1) counts as one
#' crossing and a touch (e.g. 1, 0, 1) as none, in both directions. As
#' \code{number_crossing_m()} in the Python implementation.
#'
#' The features of Fayat et al. (2025) counted a passage through exactly
#' \code{m} upwards but not downwards. The gyroscope data being quantized, it
#' is often exactly 0: the gyroscope zero-crossing features computed here
#' differ from the article's in a few percent of the segments (by a few
#' crossings).
#'
#' @param x Numeric vector.
#' @param m Value (default 0).
#'
#' @return Integer.
#'
#' @examples
#' number_crossing_m(c(1, 0, -1, -2, 0, -1, 3))
#'
#' @export
number_crossing_m <- function(x, m = 0) {
  s <- sign(as.numeric(x) - m)
  s <- s[s != 0]
  if (length(s) < 2) return(0L)
  as.integer(sum(s[-1] != s[-length(s)]))
}

#' Time-Series Features of Each Column of a Segment
#'
#' Number of zero crossings of each column (\code{<column>_zerocrossing}), as
#' \code{compute_ts_features()} in the Python implementation.
#'
#' @inheritParams compute_corr
#'
#' @return Named numeric vector.
#'
#' @examples
#' compute_ts_features(data.frame(gx = c(1, -1, 2), gy = c(0, 1, 2)))
#'
#' @export
compute_ts_features <- function(X, columns = NULL) {
  X <- .as_feature_matrix(X, columns)
  stats::setNames(as.numeric(apply(X, 2, number_crossing_m, m = 0)),
                  paste0(colnames(X), "_zerocrossing"))
}

#' Tilt, Azimuth and Earth-Frame Rotation Features
#'
#' Features of a segment computed from the attitude, as in the Python
#' implementation:
#' \itemize{
#'   \item \code{compute_tilt_features()}: from the gravitational
#'     acceleration (\code{ax_G}, \code{ay_G}, \code{az_G}): von Mises-Fisher
#'     features (\code{attitude_}), change between the first and last samples
#'     (components, angle in degrees and its speed in degrees/s), first and
#'     last values.
#'   \item \code{compute_azimuth_features()}: from the heading vector (the
#'     IMU's x axis in the Earth frame, see
#'     \code{imuAnalysis::heading_vector()}): von Mises-Fisher features
#'     (\code{azimuth_}), angle between the first and last samples and its
#'     speed.
#'   \item \code{compute_gyr_earth_features()}: from the angular velocity in
#'     the Earth frame: cumulative rotation around the vertical (degrees) and
#'     its speed, and basic features (with quartiles) of the cumulative
#'     rotation (\code{azimuth2d_change}).
#' }
#'
#' @param X Matrix with 3 columns: gravitational acceleration, heading
#'   vectors, or angular velocity in the Earth frame (degrees/s).
#' @param sr Sampling rate, in Hz (default \code{SR}, 300).
#'
#' @return Named numeric vector.
#'
#' @examples
#' X <- cbind(0, sin(seq(0, 1, length.out = 30)), cos(seq(0, 1, length.out = 30)))
#' compute_tilt_features(X)
#'
#' @name attitude_features
#' @export
compute_tilt_features <- function(X, sr = SR) {
  X <- matrix(as.numeric(as.matrix(X)), ncol = 3)
  n <- nrow(X)
  duration <- n / sr
  angle <- imuAnalysis::angle_between(X[1, ], X[n, ])
  c(extract_vmf_features(X, prepend = "attitude_"),
    tilt_change_x = X[n, 1] - X[1, 1],
    tilt_change_y = X[n, 2] - X[1, 2],
    tilt_change_z = X[n, 3] - X[1, 3],
    tilt_change_angle = angle,
    tilt_change_speed = angle / duration,
    tilt_start_x = X[1, 1], tilt_start_y = X[1, 2], tilt_start_z = X[1, 3],
    tilt_end_x = X[n, 1], tilt_end_y = X[n, 2], tilt_end_z = X[n, 3])
}

#' @rdname attitude_features
#' @export
compute_azimuth_features <- function(X, sr = SR) {
  X <- matrix(as.numeric(as.matrix(X)), ncol = 3)
  n <- nrow(X)
  angle <- imuAnalysis::angle_between(X[1, ], X[n, ])
  c(extract_vmf_features(X, prepend = "azimuth_"),
    azimuth3d_angle = angle,
    azimuth3d_speed = angle / (n / sr))
}

#' @rdname attitude_features
#' @export
compute_gyr_earth_features <- function(X, sr = SR) {
  X <- matrix(as.numeric(as.matrix(X)), ncol = 3)
  duration <- nrow(X) / sr
  change <- sum(X[, 3]) / sr
  c(azimuth2d_cumulative_change = change,
    azimuth2d_cumulative_speed = change / duration,
    compute_basic_features(cumsum(X[, 3] / sr), columns = "azimuth2d_change",
                           compute_quartiles = TRUE, compute_higher_moments = FALSE))
}

#' Rotate Vectors by Quaternions
#'
#' Applies the rotation of each quaternion to the vector of the same row, as
#' \code{scipy.spatial.transform.Rotation.from_quat(q).apply(v)}. With the
#' quaternions of an AHRS filter (sensor frame to Earth frame), this gives
#' the vectors in the Earth frame.
#'
#' @param Q Quaternions: matrix with 4 columns, normalized here.
#' @param V Vectors: matrix with 3 columns and as many rows as \code{Q}.
#' @param order Order of the quaternion components: \code{"xyzw"} (default,
#'   as \code{COL_QUAT} and SciPy) or \code{"wxyz"} (as the AHRS filters of
#'   \code{imuAnalysis}).
#'
#' @return Matrix with 3 columns.
#'
#' @examples
#' # 90 degrees around z: x becomes y
#' rotate_vectors(c(0, 0, sin(pi / 4), cos(pi / 4)), c(1, 0, 0))
#'
#' @export
rotate_vectors <- function(Q, V, order = c("xyzw", "wxyz")) {
  order <- match.arg(order)
  Q <- matrix(as.numeric(as.matrix(Q)), ncol = 4)
  V <- matrix(as.numeric(as.matrix(V)), ncol = 3)
  if (nrow(Q) != nrow(V)) stop("`Q` and `V` must have the same number of rows.", call. = FALSE)
  if (order == "wxyz") Q <- Q[, c(2, 3, 4, 1), drop = FALSE]
  Q <- Q / sqrt(rowSums(Q^2))
  x <- Q[, 1]; y <- Q[, 2]; z <- Q[, 3]; w <- Q[, 4]
  v1 <- V[, 1]; v2 <- V[, 2]; v3 <- V[, 3]
  cbind((1 - 2 * (y^2 + z^2)) * v1 + 2 * (x * y - z * w) * v2 + 2 * (x * z + y * w) * v3,
        2 * (x * y + z * w) * v1 + (1 - 2 * (x^2 + z^2)) * v2 + 2 * (y * z - x * w) * v3,
        2 * (x * z - y * w) * v1 + 2 * (y * z + x * w) * v2 + (1 - 2 * (x^2 + y^2)) * v3)
}

# Check that the columns are in the data
.check_columns <- function(imu, cols) {
  missing <- setdiff(cols, colnames(imu))
  if (length(missing)) {
    stop("Missing columns: ", paste(missing, collapse = ", "), ".", call. = FALSE)
  }
}

#' Kinematic Features of a Segment
#'
#' The features of one segment of an IMU recording, as in the Python
#' implementation:
#' \itemize{
#'   \item \code{compute_imu_features_basic()}: duration; basic features
#'     (with quartiles) of the angular velocity, the gravitational and
#'     residual accelerations, of their gradients and of the norms of the
#'     angular velocity and residual acceleration; zero crossings;
#'     correlations between the residual acceleration and angular velocity
#'     axes; sums of the norms (\code{gyr_energy}, \code{acc_R_energy}).
#'   \item \code{compute_imu_features_attitude()}: the features of
#'     \code{\link{compute_tilt_features}()},
#'     \code{\link{compute_azimuth_features}()} (heading vectors from the
#'     quaternions, the first one at azimuth 0) and
#'     \code{\link{compute_gyr_earth_features}()} (angular velocity rotated
#'     to the Earth frame by the quaternions).
#' }
#'
#' @param imu Data frame (or matrix with column names) of one segment, with
#'   the columns below, as returned by \code{\link{read_example_data}()}.
#' @param sr Sampling rate, in Hz (default \code{SR}, 300).
#' @param col_acc_G,col_gyr,col_acc_R,col_quat Columns of the gravitational
#'   acceleration, angular velocity, residual acceleration and quaternions
#'   (in the order x, y, z, w).
#'
#' @return Named numeric vector.
#'
#' @examples
#' \dontrun{
#' imu <- read_example_data("example_imu")
#' compute_imu_features_basic(imu[1:300, ])
#' compute_imu_features_attitude(imu[1:300, ])
#' }
#'
#' @name segment_features
#' @export
compute_imu_features_basic <- function(imu, sr = SR, col_acc_G = COL_ACC_G,
                                       col_gyr = COL_GYR, col_acc_R = COL_ACC_R) {
  .check_columns(imu, c(col_acc_G, col_gyr, col_acc_R))
  duration <- nrow(imu) / sr
  M <- .as_feature_matrix(imu[, c(col_gyr, col_acc_G, col_acc_R), drop = FALSE])
  G <- .gradient(M)
  colnames(G) <- paste0(colnames(M), "_gradient")
  gyr_norm <- sqrt(rowSums(M[, col_gyr, drop = FALSE]^2))
  acc_R_norm <- sqrt(rowSums(M[, col_acc_R, drop = FALSE]^2))
  c(duration = duration,
    duration_log10 = log10(duration),
    compute_basic_features(M, compute_quartiles = TRUE, compute_higher_moments = FALSE),
    compute_basic_features(G, compute_quartiles = TRUE, compute_higher_moments = FALSE),
    compute_basic_features(cbind(gyr_norm = gyr_norm, acc_R_norm = acc_R_norm),
                           compute_quartiles = TRUE, compute_higher_moments = FALSE),
    compute_ts_features(M[, c(col_gyr, col_acc_R, col_acc_G), drop = FALSE]),
    compute_corr(M[, c(col_acc_R, col_gyr), drop = FALSE]),
    gyr_energy = sum(gyr_norm),
    acc_R_energy = sum(acc_R_norm))
}

#' @rdname segment_features
#' @export
compute_imu_features_attitude <- function(imu, sr = SR, col_acc_G = COL_ACC_G,
                                          col_gyr = COL_GYR, col_quat = COL_QUAT) {
  .check_columns(imu, c(col_acc_G, col_gyr, col_quat))
  Q <- as.matrix(imu[, col_quat, drop = FALSE])
  # heading_vector() takes quaternions (w, x, y, z); DISSeCT stores (x, y, z, w)
  azimuth3d <- imuAnalysis::heading_vector(Q[, c(4, 1, 2, 3), drop = FALSE],
                                           first_sample_azimuth_zero = TRUE)
  gyr_earth <- rotate_vectors(Q, imu[, col_gyr, drop = FALSE])
  c(compute_tilt_features(imu[, col_acc_G, drop = FALSE], sr = sr),
    compute_azimuth_features(azimuth3d, sr = sr),
    compute_gyr_earth_features(gyr_earth, sr = sr))
}

#' Kinematic Features of All the Segments of a Recording
#'
#' Computes \code{\link{compute_imu_features_basic}()} and
#' \code{\link{compute_imu_features_attitude}()} on each segment, as
#' \code{compute_feature_all()} in the Python implementation (notebook
#' \code{02_features}). The time-frequency features are computed separately.
#'
#' @inheritParams segment_features
#' @param imu Data frame of the whole recording.
#' @param chpt Change points: the end (excluded, 0-based) of each segment,
#'   i.e. the 1-based index of its last row, the last one being
#'   \code{nrow(imu)}, as returned by \code{\link{kernel_cpd_parallel}()}
#'   or in the \code{iloc_end} column of the \code{example_chpt} data.
#' @param cores Number of cores (default 1), see
#'   \code{\link{split_and_map}()}.
#'
#' @return A data frame with one row per segment and 198 columns, in the
#'   order of the Python implementation.
#'
#' @examples
#' \dontrun{
#' imu <- read_example_data("example_imu")
#' chpt <- read_example_data("example_chpt")$iloc_end
#' features <- compute_feature_all(imu, chpt)
#' dim(features)
#' }
#'
#' @export
compute_feature_all <- function(imu, chpt, sr = SR, col_acc_G = COL_ACC_G, col_gyr = COL_GYR,
                                col_acc_R = COL_ACC_R, col_quat = COL_QUAT, cores = 1) {
  chpt <- as.integer(chpt)
  if (utils::tail(chpt, 1) != nrow(imu)) stop("The last change point must be nrow(imu).", call. = FALSE)
  cols <- unique(c(col_gyr, col_acc_G, col_acc_R, col_quat))
  .check_columns(imu, cols)
  M <- .as_feature_matrix(imu[, cols, drop = FALSE])  # faster to split than a data frame
  rows <- split_and_map(M, chpt[-length(chpt)], function(s) {
    c(compute_imu_features_basic(s, sr = sr, col_acc_G = col_acc_G, col_gyr = col_gyr, col_acc_R = col_acc_R),
      compute_imu_features_attitude(s, sr = sr, col_acc_G = col_acc_G, col_gyr = col_gyr, col_quat = col_quat))
  }, cores = cores)
  out <- do.call(rbind, rows)
  as.data.frame(out, optional = TRUE)
}

#' Kinematic Features Without Quaternions
#'
#' For recordings whose attitude is known only by the gravitational
#' acceleration: the 192 kinematic features of
#' \code{\link{compute_feature_all}()} that need no quaternions, i.e. all
#' but the 6 heading features (\code{HEADING_FEATURES}).
#' \code{compute_imu_features_gravity()} gives those of
#' \code{\link{compute_imu_features_attitude}()} for one segment: the
#' vertical angular velocity in the Earth frame, the only one used by
#' \code{\link{compute_gyr_earth_features}()}, is the angular velocity
#' projected on the direction of gravity, equal to the one obtained with the
#' quaternions. Same as \code{compute_feature_without_quaternions()} in the
#' Python implementation.
#'
#' @inheritParams compute_feature_all
#' @inheritParams segment_features
#'
#' @return \code{compute_feature_without_quaternions()}: a data frame with
#'   one row per segment and 192 columns, in the order of
#'   \code{compute_feature_all()}. \code{compute_imu_features_gravity()}: a
#'   named numeric vector.
#'
#' @examples
#' HEADING_FEATURES
#'
#' @export
compute_feature_without_quaternions <- function(imu, chpt, sr = SR, col_acc_G = COL_ACC_G,
                                                col_gyr = COL_GYR, col_acc_R = COL_ACC_R, cores = 1) {
  chpt <- as.integer(chpt)
  if (utils::tail(chpt, 1) != nrow(imu)) stop("The last change point must be nrow(imu).", call. = FALSE)
  cols <- unique(c(col_gyr, col_acc_G, col_acc_R))
  .check_columns(imu, cols)
  M <- .as_feature_matrix(imu[, cols, drop = FALSE])
  rows <- split_and_map(M, chpt[-length(chpt)], function(s) {
    c(compute_imu_features_basic(s, sr = sr, col_acc_G = col_acc_G, col_gyr = col_gyr, col_acc_R = col_acc_R),
      compute_imu_features_gravity(s, sr = sr, col_acc_G = col_acc_G, col_gyr = col_gyr))
  }, cores = cores)
  as.data.frame(do.call(rbind, rows), optional = TRUE)
}

#' @rdname compute_feature_without_quaternions
#' @export
compute_imu_features_gravity <- function(imu, sr = SR, col_acc_G = COL_ACC_G, col_gyr = COL_GYR) {
  .check_columns(imu, c(col_acc_G, col_gyr))
  g <- as.matrix(imu[, col_acc_G, drop = FALSE])
  vertical <- rowSums(as.matrix(imu[, col_gyr, drop = FALSE]) * g) / sqrt(rowSums(g^2))
  c(compute_tilt_features(g, sr = sr),
    compute_gyr_earth_features(cbind(0, 0, vertical), sr = sr))
}

#' @rdname compute_feature_without_quaternions
#' @export
HEADING_FEATURES <- c("azimuth_dispersion", "azimuth_mux", "azimuth_muy", "azimuth_muz",
                      "azimuth3d_angle", "azimuth3d_speed")
