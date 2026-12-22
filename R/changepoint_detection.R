# Segmentation: kernel change point detection ----
#
# Same functions as dissect/changepoint_detection.py in the Python
# implementation. The detection itself (src/ekcpd.cpp) is a port of
# ruptures' KernelCPD with a penalty (PELT), and gives the same change points.

#' Standardize Columns (z-scores with the Population SD)
#'
#' Subtracts the mean of each column and divides by its standard deviation
#' computed with denominator \eqn{n} (as scikit-learn's \code{StandardScaler},
#' used in the Python implementation), not \eqn{n - 1} as \code{scale()}.
#' Columns with zero variance are only centred.
#'
#' @param X Numeric matrix or data frame.
#' @param center,scale Optional means and standard deviations to use (e.g.
#'   computed on another recording); by default those of \code{X}.
#'
#' @return A numeric matrix, with attributes \code{"center"} and
#'   \code{"scale"}.
#'
#' @examples
#' standardize(cbind(a = 1:5, b = c(2, 4, 6, 8, 10)))
#'
#' @export
standardize <- function(X, center = NULL, scale = NULL) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  if (is.null(center)) center <- colMeans(X)
  if (is.null(scale)) scale <- sqrt(colMeans(sweep(X, 2, center)^2))
  scale_used <- ifelse(scale == 0, 1, scale)
  Z <- sweep(sweep(X, 2, center), 2, scale_used, "/")
  attr(Z, "center") <- center
  attr(Z, "scale") <- scale
  Z
}

.sq_distances_median <- function(X) {
  d <- stats::dist(X)
  stats::median(as.vector(d)^2)
}

#' Bandwidth of the Gaussian Kernel (Median Heuristic)
#'
#' The inverse of the median squared Euclidean distance between the samples
#' (rows of \code{X}), computed on \code{n_max} samples drawn at random if
#' \code{X} has more. Used as \code{gamma} by \code{kernel_cpd(kernel =
#' "rbf")}.
#'
#' Same as \code{approximate_gamma()} in the Python implementation, but the
#' random subsample differs (R's and NumPy's random generators differ), so
#' the value differs slightly for more than \code{n_max} samples. To reproduce
#' a segmentation of the Python implementation exactly, pass its
#' \code{gamma}.
#'
#' @param X Numeric matrix (samples in rows) or vector.
#' @param n_max Maximum number of samples used.
#' @param seed Seed of the random subsample (\code{NULL}: R's current random
#'   state). The random state of the session is restored afterwards.
#'
#' @return Numeric scalar (1 if the median distance is 0).
#'
#' @examples
#' set.seed(1)
#' approximate_gamma(matrix(rnorm(3000), ncol = 3))
#'
#' @export
approximate_gamma <- function(X, n_max = 10000, seed = 0) {
  X <- as.matrix(X)
  n <- nrow(X)
  if (n > n_max) {
    if (!is.null(seed)) {
      if (exists(".Random.seed", envir = globalenv())) {
        old_seed <- get(".Random.seed", envir = globalenv())
        on.exit(assign(".Random.seed", old_seed, envir = globalenv()))
      } else {
        on.exit(rm(".Random.seed", envir = globalenv()))
      }
      set.seed(seed)
    }
    X <- X[sort(sample.int(n, n_max)), , drop = FALSE]
  }
  m <- .sq_distances_median(X)
  if (m != 0) 1 / m else 1
}

#' Kernel Change Point Detection
#'
#' Segments a multivariate signal by kernel change point detection: the
#' change points minimize the sum, over the segments, of a kernel cost (the
#' dispersion of the samples of the segment in the feature space of the
#' kernel), plus \code{pen} per change point (PELT algorithm).
#' \code{kernel_cpd()} segments the whole signal; \code{kernel_cpd_parallel()}
#' cuts it into chunks of \code{n_points_chunk} samples, segments each chunk
#' (optionally on several cores), and joins the results, as in the article.
#' As in the Python implementation, the end of each chunk is not kept as a
#' change point: the last segment of a chunk and the first of the next are
#' joined.
#'
#' A port of \code{ruptures.KernelCPD(kernel, min_size, params).fit_predict(X,
#' pen)} (ruptures 1.1.10) and of \code{kernelcpd()} /
#' \code{kernelcpd_parallel()} of the Python implementation: with the same
#' signal and parameters (including \code{gamma}), the change points are the
#' same.
#'
#' @param X Numeric matrix (samples in rows, e.g. standardized with
#'   \code{standardize()}) or vector.
#' @param pen Penalty per change point (> 0): larger values give fewer,
#'   longer segments.
#' @param kernel \code{"linear"}, \code{"rbf"} (Gaussian kernel
#'   \eqn{k(x, y) = \exp(-\gamma \|x - y\|^2)}) or \code{"cosine"}.
#' @param min_size Minimum segment length, in samples.
#' @param gamma Bandwidth of the rbf kernel. \code{kernel_cpd()}: by default,
#'   the median heuristic on the whole signal, as ruptures (memory grows with
#'   the square of the number of samples). \code{kernel_cpd_parallel()}: by
#'   default \code{approximate_gamma(X, seed = seed)}, the same for all chunks.
#' @param n_points_chunk Number of samples per chunk.
#' @param cores Number of cores (see \code{split_and_map()}).
#' @param seed Seed of \code{approximate_gamma()}, when \code{gamma} is not
#'   given.
#'
#' @return Integer vector of change points: the ends of the segments
#'   (excluded, 0-based, i.e. the 1-based last row of each segment), the last
#'   one being \code{nrow(X)}, as in Python. Segment \code{i} is rows
#'   \code{(chpt[i - 1] + 1):chpt[i]} (with \code{chpt[0] = 0}).
#'
#' @examples
#' set.seed(1)
#' X <- rbind(matrix(rnorm(300), ncol = 3), matrix(rnorm(300, mean = 3), ncol = 3))
#' kernel_cpd(X, pen = 5, kernel = "rbf", min_size = 10)
#' kernel_cpd_parallel(X, pen = 5, n_points_chunk = 100, kernel = "rbf", min_size = 10)
#'
#' @seealso \code{chpt_to_label()}, \code{randindex_adjusted()}
#' @export
kernel_cpd <- function(X, pen, kernel = c("linear", "rbf", "cosine"), min_size = 2, gamma = NULL) {
  kernel <- match.arg(kernel)
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  if (!is.numeric(pen) || length(pen) != 1 || !(pen > 0)) {
    stop("The penalty must be positive: ", format(pen), call. = FALSE)
  }
  n <- nrow(X)
  min_size <- max(as.integer(min_size), 1L)  # the costs of ruptures have min_size 1
  # sanity check of ruptures (one change point, jump 1)
  if (n < 1 || min_size + min_size > n) {
    stop(sprintf("Not enough samples (%d) for segments of at least %d samples.", n, min_size), call. = FALSE)
  }
  if (anyNA(X)) stop("`X` contains missing values.", call. = FALSE)
  if (kernel == "rbf" && is.null(gamma)) {
    m <- .sq_distances_median(X)
    gamma <- if (m != 0) 1 / m else 1
  }
  kernel_id <- match(kernel, c("linear", "rbf", "cosine")) - 1L
  path <- .ekcpd_pelt(as.vector(t(X)), n, ncol(X), as.double(pen), min_size, kernel_id,
                      if (is.null(gamma)) 0 else as.double(gamma))
  # backtracking, from the last sample
  bkps <- integer(0)
  ind <- n
  while (ind > 0) {
    bkps <- c(ind, bkps)
    ind <- path[ind + 1L]
  }
  bkps
}

#' @rdname kernel_cpd
#' @export
kernel_cpd_parallel <- function(X, pen, n_points_chunk = 10000, kernel = c("linear", "rbf", "cosine"),
                                min_size = 2, gamma = NULL, cores = 1, seed = 0) {
  kernel <- match.arg(kernel)
  X <- as.matrix(X)
  if (kernel == "rbf" && is.null(gamma)) gamma <- approximate_gamma(X, seed = seed)
  n <- nrow(X)
  starts <- seq(n_points_chunk, n - 1, by = n_points_chunk)
  starts <- starts[starts < n]
  chpt_all <- split_and_map(X, starts, function(x) kernel_cpd(x, pen = pen, kernel = kernel,
                                                               min_size = min_size, gamma = gamma),
                            cores = cores)
  offsets <- c(0L, as.integer(starts))
  out <- unlist(lapply(seq_along(chpt_all), function(i) {
    ch <- chpt_all[[i]]
    utils::head(ch, -1) + offsets[i]
  }))
  as.integer(c(out, n))
}

#' Adjusted Rand Index Between Two Segmentations
#'
#' Agreement between two segmentations of the same signal, given as change
#' points (see \code{kernel_cpd()}): the adjusted Rand index of the segment
#' labels of the samples, 1 for identical segmentations, about 0 for
#' unrelated ones.
#'
#' Same as \code{randindex_adjusted()} in the Python implementation
#' (\code{sklearn.metrics.adjusted_rand_score} of the labels).
#'
#' @param chpt1,chpt2 Change points of the two segmentations (same last
#'   value: the number of samples).
#'
#' @return Numeric scalar.
#'
#' @examples
#' randindex_adjusted(c(4, 10), c(5, 10))
#'
#' @export
randindex_adjusted <- function(chpt1, chpt2) {
  a <- chpt_to_label(chpt1)
  b <- chpt_to_label(chpt2)
  if (length(a) != length(b)) stop("The two segmentations must cover the same number of samples.", call. = FALSE)
  n <- as.numeric(length(a))
  # Pair confusion matrix and formula of scikit-learn (adjusted_rand_score)
  tab <- unclass(table(a, b))
  storage.mode(tab) <- "double"
  n_c <- rowSums(tab)
  n_k <- colSums(tab)
  sum_squares <- sum(tab^2)
  tp <- sum_squares - n
  fp <- sum(tab %*% n_k) - sum_squares
  fn <- sum(t(tab) %*% n_c) - sum_squares
  tn <- n^2 - fp - fn - sum_squares
  if (fn == 0 && fp == 0) return(1)
  2 * (tp * tn - fn * fp) / ((tp + fn) * (fn + tn) + (tp + fp) * (fp + tn))
}
