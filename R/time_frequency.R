# Time-frequency features ----
#
# Continuous wavelet transform (Morlet wavelet) computed with the FFT, after
# Torrence & Compo (1998), with the conventions of the R package WaveletComp
# that was used for the article (Fayat et al.): the signal is standardized
# and padded with zeros to twice the nearest power of 2, the period of a
# scale s is 2 * pi * s / omega0 and the power is |W|^2 / s (Liu et al.,
# 2007). The Python implementation of DISSeCT uses ssqueezepy instead and
# averages |W|, so its values differ from the article's.

.OMEGA0 <- 6  # Morlet wavelet's central angular frequency

# Scales of the transform between two periods (WaveletComp's grid): the
# smallest scale has period lower_period, then dj octaves between scales,
# up to upper_period
.cwt_scales <- function(lower_period, upper_period, dj) {
  ff <- 2 * pi / .OMEGA0  # period / scale
  s0 <- lower_period / ff
  J <- as.integer(log2(upper_period / lower_period) / dj)
  scales <- s0 * 2^((0:J) * dj)
  list(scales = scales, periods = ff * scales)
}

#' Continuous Wavelet Transform of a Signal
#'
#' Morlet continuous wavelet transform (\eqn{\omega_0 = 6}) of a 1D signal,
#' computed with the FFT after Torrence & Compo (1998), with the conventions
#' of \code{WaveletComp::analyze.wavelet()} used for the article: the signal
#' is standardized (with \code{sd()}) and padded with zeros, the period of a
#' scale \eqn{s} is \eqn{2 \pi s / \omega_0}{2 pi s / omega0}, and the power
#' is \eqn{|W|^2 / s}, rectified for the bias towards low frequencies (Liu et
#' al., 2007). The result is that of \code{WaveletComp::analyze.wavelet(x,
#' dt = 1 / sr, dj = dj, lowerPeriod = 1 / fmax, upperPeriod = 1 / fmin,
#' loess.span = 0, make.pval = FALSE)}, whose \code{Power} has the scales in
#' rows.
#'
#' The Python implementation of DISSeCT computes its transform with
#' ssqueezepy (different scales and normalization).
#'
#' @param x Numeric vector, without missing values.
#' @param sr Sampling rate, in Hz (default \code{SR}, 300).
#' @param fmin,fmax Lowest and highest frequencies, in Hz (default 2.5 and
#'   20): the scales go from the period \code{1 / fmax} to \code{1 / fmin},
#'   by \code{dj} octaves.
#' @param dj Spacing between the scales, in octaves (default 1/20: 20 voices
#'   per octave).
#' @param quantity \code{"power"} (default: \eqn{|W|^2 / s}),
#'   \code{"amplitude"} (\eqn{|W| / \sqrt{s}}{|W| / sqrt(s)}),
#'   \code{"modulus"} (\eqn{|W|}) or \code{"complex"} (\eqn{W}).
#'
#' @return A list with \code{values}, a matrix with one row per sample and
#'   one column per scale (from the highest frequency to the lowest), and the
#'   \code{frequency} (Hz), \code{period} (s) and \code{scale} of each
#'   column.
#'
#' @references
#' Torrence, C., & Compo, G. P. (1998). A practical guide to wavelet
#' analysis. Bulletin of the American Meteorological Society, 79(1), 61-78.
#'
#' Liu, Y., Liang, X. S., & Weisberg, R. H. (2007). Rectification of the bias
#' in the wavelet power spectrum. Journal of Atmospheric and Oceanic
#' Technology, 24(12), 2093-2102.
#'
#' Roesch, A., & Schmidbauer, H. (2018). WaveletComp: Computational wavelet
#' analysis. R package version 1.1.
#'
#' @examples
#' t <- seq(0, 10, by = 1 / 300)
#' x <- sin(2 * pi * 8 * t)
#' w <- compute_cwt(x)
#' w$frequency[which.max(colMeans(w$values))]  # about 8 Hz
#'
#' @export
compute_cwt <- function(x, sr = SR, fmin = 2.5, fmax = 20, dj = 1 / 20,
                        quantity = c("power", "amplitude", "modulus", "complex")) {
  quantity <- match.arg(quantity)
  x <- as.numeric(x)
  if (anyNA(x)) stop("`x` has missing values.", call. = FALSE)
  if (!(fmin > 0 && fmax > fmin)) stop("Expected 0 < fmin < fmax.", call. = FALSE)
  n <- length(x)
  dt <- 1 / sr
  grid <- .cwt_scales(1 / fmax, 1 / fmin, dj)

  # Standardize, pad with zeros to twice the nearest power of 2
  N <- 2^(trunc(log2(n) + 0.5) + 1)
  x <- (x - mean(x)) / stats::sd(x)
  fx <- stats::fft(c(x, numeric(N - n)))

  # Angular frequencies of the FFT
  k <- seq_len(floor(N / 2)) * 2 * pi / (N * dt)
  omega <- c(0, k, -k[rev(seq_len(floor((N - 1) / 2)))])
  positive <- omega > 0
  omega_pos <- omega[positive]

  values <- matrix(if (quantity == "complex") 0i else 0, n, length(grid$scales))
  for (j in seq_along(grid$scales)) {
    s <- grid$scales[j]
    # Normalized Morlet wavelet in Fourier space (Torrence & Compo, eq. 6 and table 1)
    daughter <- numeric(N)
    daughter[positive] <- pi^(-1 / 4) * sqrt(2 * pi * s / dt) * exp(-(s * omega_pos - .OMEGA0)^2 / 2)
    W <- stats::fft(fx * daughter, inverse = TRUE)[seq_len(n)] / N
    values[, j] <- switch(quantity,
                          power = (Re(W)^2 + Im(W)^2) / s,
                          amplitude = Mod(W) / sqrt(s),
                          modulus = Mod(W),
                          complex = W)
  }
  list(values = values, frequency = 1 / grid$periods, period = grid$periods, scale = grid$scales)
}

# Names of the frequency bands, as in Python ("2.5-5.0")
.band_names <- function(bins) {
  sprintf("%.1f-%.1f", bins[-length(bins)], bins[-1])
}

#' Wavelet Power in Linearly Spaced Frequency Bands
#'
#' Average of the wavelet power (see \code{\link{compute_cwt}()}) over the
#' scales whose frequency is in each band \eqn{[f_{low}, f_{high})}, as
#' \code{get_linearly_spaced_cwt()} in the Python implementation, which
#' averages \eqn{|W|} instead (use \code{quantity = "modulus"} for that
#' quantity; its scales differ).
#'
#' @inheritParams compute_cwt
#' @param nbins Number of bands (default 7) between \code{fmin} and
#'   \code{fmax}.
#' @param quantity \code{"power"} (default, as in the article),
#'   \code{"amplitude"} or \code{"modulus"}.
#' @param prefix Prefix of the column names (e.g. \code{"gx-"}).
#'
#' @return A matrix with one row per sample and one column per band, named
#'   \code{<prefix><f_low>-<f_high>} (e.g. \code{2.5-5.0}).
#'
#' @examples
#' t <- seq(0, 10, by = 1 / 300)
#' b <- get_linearly_spaced_cwt(sin(2 * pi * 8 * t))
#' colMeans(b)  # highest in 7.5-10 Hz
#'
#' @export
get_linearly_spaced_cwt <- function(x, fmin = 2.5, fmax = 20, nbins = 7, sr = SR, dj = 1 / 20,
                                    quantity = c("power", "amplitude", "modulus"), prefix = "") {
  quantity <- match.arg(quantity)
  w <- compute_cwt(x, sr = sr, fmin = fmin, fmax = fmax, dj = dj, quantity = quantity)
  bins <- seq(fmin, fmax, length.out = nbins + 1)
  out <- vapply(seq_len(nbins), function(b) {
    selected <- w$frequency >= bins[b] & w$frequency < bins[b + 1]
    if (!any(selected)) return(rep(NaN, nrow(w$values)))
    rowMeans(w$values[, selected, drop = FALSE])
  }, numeric(nrow(w$values)))
  if (is.null(dim(out))) out <- matrix(out, nrow = nrow(w$values))
  colnames(out) <- paste0(prefix, .band_names(bins))
  out
}

#' Time-Frequency Features of All the Segments of a Recording
#'
#' The 42 time-frequency features of the article: for each channel (angular
#' velocity and residual acceleration), the wavelet power of the whole
#' recording averaged in 7 bands of 2.5 Hz between 2.5 and 20 Hz
#' (\code{\link{get_linearly_spaced_cwt}()}), its median over each segment,
#' then its \code{log10}. With the default arguments, this reproduces the
#' article's features (columns \code{gx-2.5-5.0} to \code{az_R-17.5-20.0}
#' of \code{read_example_data("features")}), which were computed with
#' WaveletComp.
#'
#' \code{compute_feature_cwt()} in the Python implementation computes a
#' different quantity (see \code{\link{compute_cwt}()}): its values differ
#' from the article's.
#'
#' @inheritParams compute_feature_all
#' @inheritParams get_linearly_spaced_cwt
#' @param col_gyr,col_acc_R Columns of the angular velocity and residual
#'   acceleration.
#' @param cores Number of cores (default 1): the channels are processed in
#'   parallel (each uses about 1 GB of memory for the example recording).
#'
#' @return A data frame with one row per segment and \code{nbins} columns per
#'   channel, named \code{<channel>-<f_low>-<f_high>}, the angular velocity
#'   first (as in the article's table).
#'
#' @examples
#' \dontrun{
#' imu <- read_example_data("example_imu")
#' chpt <- read_example_data("example_chpt")$iloc_end
#' tf <- compute_feature_cwt(imu, chpt)
#' dim(tf)  # 3294 segments, 42 features
#' }
#'
#' @export
compute_feature_cwt <- function(imu, chpt, sr = SR, col_gyr = COL_GYR, col_acc_R = COL_ACC_R,
                                fmin = 2.5, fmax = 20, nbins = 7, cores = 1) {
  chpt <- as.integer(chpt)
  if (utils::tail(chpt, 1) != nrow(imu)) stop("The last change point must be nrow(imu).", call. = FALSE)
  cols <- c(col_gyr, col_acc_R)
  .check_columns(imu, cols)
  per_channel <- .map_cores(cols, function(col) {
    banded <- get_linearly_spaced_cwt(imu[[col]], fmin = fmin, fmax = fmax, nbins = nbins, sr = sr,
                                      prefix = paste0(col, "-"))
    medians <- split_and_map(banded, chpt[-length(chpt)], function(s) apply(s, 2, stats::median))
    do.call(rbind, medians)
  }, cores = cores)
  as.data.frame(log10(do.call(cbind, per_channel)), optional = TRUE)
}
