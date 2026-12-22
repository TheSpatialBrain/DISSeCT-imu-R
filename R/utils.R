# Utilities ----

#' Apply a Function to the Segments of a Recording
#'
#' Splits the rows of \code{X} into consecutive segments and applies
#' \code{FUN} to each, optionally on several cores.
#'
#' The segments are given as in the Python implementation
#' (\code{split_and_map()} of DISSeCT): \code{split_index} holds the 0-based
#' row positions where segments start, i.e. the ends (excluded) of the
#' previous segments. With change points \code{chpt} (the ends of the
#' segments, the last one being \code{nrow(X)}), use
#' \code{split_index = chpt[-length(chpt)]}, as \code{chpt[:-1]} in Python.
#' These positions are also the 1-based index of the last row of each
#' segment.
#'
#' @param X A data frame, matrix or vector.
#' @param split_index Integer vector: 0-based row positions where new
#'   segments start (increasing, between 1 and \code{nrow(X) - 1}).
#' @param FUN Function applied to each segment (a data frame, matrix or
#'   vector of the same kind as \code{X}).
#' @param cores Number of cores (default 1). With more than one core, the
#'   segments are processed in parallel: with forked processes on Linux and
#'   macOS (\code{parallel::mclapply()}), with a local cluster on Windows.
#' @param ... Further arguments passed to \code{FUN}.
#'
#' @return A list with one element per segment.
#'
#' @examples
#' X <- data.frame(a = 1:10, b = 11:20)
#' split_and_map(X, c(4, 7), function(s) colMeans(s))
#'
#' @export
split_and_map <- function(X, split_index, FUN, cores = 1, ...) {
  n <- if (is.null(dim(X))) length(X) else nrow(X)
  split_index <- as.integer(split_index)
  if (any(diff(split_index) <= 0) || any(split_index < 1) || any(split_index >= n)) {
    stop("`split_index` must be increasing, between 1 and nrow(X) - 1.", call. = FALSE)
  }
  bounds <- c(0L, split_index, n)
  rows <- lapply(seq_len(length(bounds) - 1), function(i) (bounds[i] + 1L):bounds[i + 1L])
  segment <- if (is.null(dim(X))) function(r) X[r] else function(r) X[r, , drop = FALSE]
  task <- function(r) FUN(segment(r), ...)
  .map_cores(rows, task, cores)
}

# lapply() on one or several cores
.map_cores <- function(x, f, cores = 1) {
  cores <- as.integer(cores)
  if (is.na(cores) || cores <= 1 || length(x) < 2) return(lapply(x, f))
  if (.Platform$OS.type == "windows") {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl))
    return(parallel::parLapply(cl, x, f))
  }
  parallel::mclapply(x, f, mc.cores = cores)
}

#' Segment Index of Each Sample
#'
#' Converts change points (the ends of the segments, the last one being the
#' number of samples) to the index of the segment each sample belongs to.
#'
#' Same as \code{chpt_to_label()} in the Python implementation, but with
#' 1-based segment indices.
#'
#' @param chpt Integer vector of change points: the ends (excluded, 0-based,
#'   i.e. the 1-based last rows) of the segments, increasing.
#'
#' @return Integer vector of length \code{chpt[length(chpt)]}.
#'
#' @examples
#' chpt_to_label(c(4, 10))
#'
#' @export
chpt_to_label <- function(chpt) {
  chpt <- as.integer(chpt)
  rep(seq_along(chpt), diff(c(0L, chpt)))
}
