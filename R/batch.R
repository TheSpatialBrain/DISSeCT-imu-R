# DISSeCT on a batch of recordings ----
#
# Same functions as dissect/batch.py in the Python implementation: one
# segmentation model for all the recordings, change point detection of all
# their chunks, edge segments, features of the others.

# The signals of the change point detection (a function: columns.R is
# loaded after this file)
.signals <- function() c(COL_ACC_G, COL_GYR)

# Read a recording (or one part) with the options of check_recordings() (sr, max_fill, split)
.read <- function(path, read_options, part = NULL) {
  do.call(read_recording, c(list(path), read_options, list(part = part)))
}

.parts <- function(parts, paths) if (is.null(parts)) vector("list", length(paths)) else as.list(parts)

#' One Segmentation Model for a Batch of Recordings
#'
#' The means and standard deviations (population, as
#' \code{\link{standardize}()}) of the gravitational acceleration and angular
#' velocity, computed over all the samples of all the recordings, and the
#' bandwidth of the Gaussian kernel (\code{gamma}): the median heuristic of
#' \code{\link{approximate_gamma}()} on \code{n_gamma} samples of the
#' z-scored signals drawn at random over all the recordings, each recording
#' in proportion to its length. The article computed them once and used them
#' for all its data; on the example recording alone, the Python
#' implementation gives the article's gamma exactly.
#'
#' As \code{approximate_gamma()}, the random samples differ from those of the
#' Python implementation, so gamma differs slightly for more than
#' \code{n_gamma} samples in all; the means and standard deviations are the
#' same. To reproduce a segmentation of the Python implementation, use its
#' model (saved, e.g., by DISSeCT-imu-gui in \code{settings.json}).
#'
#' @param paths Paths of the recordings (accepted by
#'   \code{\link{check_recordings}()}).
#' @param n_gamma Number of samples for gamma.
#' @param seed Seed of the random samples. The session's random state is
#'   left untouched.
#' @param progress Optional function \code{(done, total)}, called after each
#'   recording is read.
#' @param read_options List of arguments of \code{\link{read_recording}()}
#'   (\code{sr} for recordings without a time column, \code{max_fill},
#'   \code{split}), the same as for \code{check_recordings()}.
#' @param parts The part of each recording (the \code{part} column of
#'   \code{check_recordings()}, for recordings split at long gaps), or
#'   \code{NULL} for the whole recordings.
#' @param X Numeric matrix of the signals (columns \code{ax_G}, \code{ay_G},
#'   \code{az_G}, \code{gx}, \code{gy}, \code{gz}).
#' @param model A model from \code{fit_shared_model()}.
#'
#' @return \code{fit_shared_model()}: a list with \code{mean}, \code{std},
#'   \code{gamma}, \code{columns}, \code{samples} and \code{recordings}.
#'   \code{zscore()}: the z-scored matrix.
#'
#' @examples
#' \dontrun{
#' paths <- find_files("my_recordings", "csv")
#' model <- fit_shared_model(paths)
#' model$gamma
#' }
#'
#' @export
fit_shared_model <- function(paths, n_gamma = 10000, seed = 0, progress = NULL, read_options = NULL,
                             parts = NULL) {
  parts <- .parts(parts, paths)
  signals <- .signals()
  n <- 0
  total <- 0
  total_sq <- 0
  draws <- list()
  weights <- list()
  .with_seed(seed, {
    for (i in seq_along(paths)) {
      X <- as.matrix(.read(paths[i], read_options, parts[[i]])[, signals])
      n <- n + nrow(X)
      total <- total + colSums(X)
      total_sq <- total_sq + colSums(X^2)
      k <- min(nrow(X), n_gamma)
      draws[[i]] <- X[sort(sample.int(nrow(X), k)), , drop = FALSE]
      weights[[i]] <- rep(nrow(X) / k, k)  # each sample stands for nrow / k samples
      if (!is.null(progress)) progress(i, length(paths))
    }
    mean <- total / n
    std <- sqrt(pmax(total_sq / n - mean^2, 0))
    std[std == 0] <- 1
    pool <- do.call(rbind, draws)
    p <- unlist(weights)
    k <- min(n_gamma, nrow(pool))
    pick <- if (k == nrow(pool)) seq_len(k) else sort(sample.int(nrow(pool), k, prob = p / sum(p)))
    gamma <- approximate_gamma(sweep(sweep(pool[pick, , drop = FALSE], 2, mean), 2, std, "/"),
                               n_max = n_gamma, seed = NULL)
  })
  list(mean = unname(mean), std = unname(std), gamma = gamma, columns = signals,
       samples = as.integer(n), recordings = length(paths))
}

#' @rdname fit_shared_model
#' @export
zscore <- function(X, model) {
  sweep(sweep(as.matrix(X), 2, unlist(model$mean)), 2, unlist(model$std), "/")
}

#' Change Points of a Batch of Recordings
#'
#' \code{segment_recordings()} segments each recording with the shared model
#' (\code{\link{fit_shared_model}()}), by kernel change point detection as
#' \code{\link{kernel_cpd_parallel}()}: each recording is cut into chunks,
#' the end of a chunk is not a change point. The chunks of all the recordings
#' are processed together, \code{cores} at a time, so that the cores are busy
#' whether the batch has one long recording or many short ones (running
#' several recordings at once, each with its own parallel chunks, would only
#' make them compete for the same cores). The recordings are read a few at a
#' time.
#'
#' \code{chunk_bounds()} gives the chunks of a recording: of
#' \code{n_points_chunk} samples, as \code{kernel_cpd_parallel()}, except
#' that a last chunk too short for two segments of \code{min_size} samples
#' (where the detection would fail) is joined to the one before it.
#'
#' Same as \code{segment_recordings()} and \code{chunk_bounds()} in the
#' Python implementation: with the same model, the change points are the
#' same.
#'
#' @param paths Paths of the recordings.
#' @param model A model from \code{fit_shared_model()}.
#' @param pen,min_size,n_points_chunk Parameters of the detection (defaults
#'   of notebook 01: 14, 10 and 18,000).
#' @param cores Number of cores (see \code{\link{split_and_map}()}).
#' @param progress Optional function \code{(done, total)}, called as chunks
#'   end.
#' @param read_options,parts See \code{\link{fit_shared_model}()}. The
#'   change points count the rows of the recordings as read (or of their
#'   part), missing samples filled.
#' @param return_positions Logical: also return the positions of the
#'   segments in the files (\code{\link{file_positions}()}), for
#'   \code{\link{segments_table}()}.
#' @param n Number of samples of a recording.
#'
#' @return \code{segment_recordings()}: a list with one integer vector of
#'   change points per recording, ending with its number of samples; with
#'   \code{return_positions}, a list with \code{chpts} and \code{positions}
#'   (a data frame per recording).
#'   \code{chunk_bounds()}: a matrix with columns \code{start} and
#'   \code{end} (0-based, end excluded).
#'
#' @examples
#' chunk_bounds(9015, 3000, 10)
#'
#' @export
segment_recordings <- function(paths, model, pen = 14, min_size = 10, n_points_chunk = 18000,
                               cores = 1, progress = NULL, read_options = NULL, parts = NULL,
                               return_positions = FALSE) {
  signals <- .signals()
  parts <- .parts(parts, paths)
  traces <- vector("list", length(paths))
  gamma <- model$gamma
  results <- vector("list", length(paths))
  queue <- list()
  done <- 0
  run <- function() {
    if (!length(queue)) return(invisible())
    out <- .map_cores(queue, function(task) {
      chpt <- kernel_cpd(task$X, pen = pen, kernel = "rbf", min_size = min_size, gamma = gamma)
      utils::head(chpt, -1) + task$start
    }, cores = cores)
    for (k in seq_along(queue)) {
      i <- queue[[k]]$i
      results[[i]][[queue[[k]]$j]] <<- as.integer(out[[k]])
    }
    done <<- done + length(queue)
    queue <<- list()
    if (!is.null(progress)) progress(done, NA)
  }
  lengths <- integer(length(paths))
  batch_size <- 4 * max(1L, as.integer(cores))
  for (i in seq_along(paths)) {
    imu <- .read(paths[i], read_options, parts[[i]])
    if (return_positions) traces[[i]] <- imu[, intersect(c("row", "counter"), names(imu)), drop = FALSE]
    Z <- zscore(as.matrix(imu[, signals]), model)
    rm(imu)
    lengths[i] <- nrow(Z)
    bounds <- chunk_bounds(nrow(Z), n_points_chunk, min_size)
    results[[i]] <- vector("list", nrow(bounds))
    for (j in seq_len(nrow(bounds))) {
      rows <- (bounds[j, "start"] + 1L):bounds[j, "end"]
      queue[[length(queue) + 1]] <- list(i = i, j = j, start = bounds[j, "start"],
                                         X = Z[rows, , drop = FALSE])
    }
    if (length(queue) >= batch_size) run()
  }
  run()
  chpts <- lapply(seq_along(paths), function(i) as.integer(c(unlist(results[[i]]), lengths[i])))
  if (!return_positions) return(chpts)
  list(chpts = chpts, positions = lapply(seq_along(paths), function(i) file_positions(traces[[i]], chpts[[i]])))
}

#' @rdname segment_recordings
#' @export
chunk_bounds <- function(n, n_points_chunk, min_size) {
  starts <- seq(0, n - 1, by = n_points_chunk)
  if (length(starts) > 1 && n - starts[length(starts)] < 2 * min_size) starts <- starts[-length(starts)]
  cbind(start = as.integer(starts), end = as.integer(c(starts[-1], n)))
}

#' Segments of a Batch of Recordings
#'
#' One row per segment. The first and last segments of each recording are
#' cut by its limits, not by a change of behaviour: they are marked
#' \code{edge}, and \code{\link{compute_features_recordings}()} leaves them
#' out. Segments are named as in the article:
#' \code{<recording>-<start>-<end>} (\code{window_ids()}).
#'
#' @param names Names of the recordings (the \code{recording} column of
#'   \code{\link{check_recordings}()}).
#' @param chpts Change points of each recording (from
#'   \code{\link{segment_recordings}()}).
#' @param sr Sampling rate, in Hz.
#' @param positions Optional: the positions of the segments in the files,
#'   from \code{segment_recordings(..., return_positions = TRUE)}.
#' @param name Name of one recording.
#' @param chpt Its change points.
#'
#' @return \code{segments_table()}: a data frame with columns
#'   \code{window_id}, \code{recording}, \code{iloc_start}, \code{iloc_end}
#'   (0-based, end excluded, counting the rows of the recording as read, or
#'   of its part), \code{duration} (s) and \code{edge}; with
#'   \code{positions}, also \code{row_start} and \code{row_end} (the rows
#'   of the file) and \code{counter_start} and \code{counter_end}
#'   (\code{NA} for recordings without a counter).
#'   \code{window_ids()}: a character vector.
#'
#' @examples
#' segments_table(c("a", "b"), list(c(10, 25, 40), c(5, 30)), sr = 300)
#'
#' @export
segments_table <- function(names, chpts, sr, positions = NULL) {
  tables <- lapply(seq_along(names), function(k) {
    chpt <- as.integer(chpts[[k]])
    start <- c(0L, utils::head(chpt, -1))
    edge <- seq_along(chpt) %in% c(1L, length(chpt))
    data.frame(window_id = window_ids(names[k], chpt), recording = names[k], iloc_start = start,
               iloc_end = chpt, duration = (chpt - start) / sr, edge = edge,
               stringsAsFactors = FALSE)
  })
  if (!is.null(positions)) {
    columns <- unique(unlist(lapply(positions, names)))
    tables <- lapply(seq_along(tables), function(k) {
      for (column in columns) {
        tables[[k]][[column]] <- if (column %in% names(positions[[k]])) positions[[k]][[column]] else NA_real_
      }
      tables[[k]]
    })
  }
  out <- do.call(rbind, tables)
  rownames(out) <- NULL
  out
}

#' @rdname segments_table
#' @export
window_ids <- function(name, chpt) {
  chpt <- as.integer(chpt)
  sprintf("%s-%07d-%07d", name, c(0L, utils::head(chpt, -1)), chpt)
}

#' Features of the Segments of a Batch of Recordings
#'
#' \code{compute_segment_features()}: the features of all the segments of a
#' recording (walkthrough 2): with \code{quaternions} and quaternion
#' columns, the 198 kinematic features of the article
#' (\code{\link{compute_feature_all}()}), otherwise the 192 without the
#' heading (\code{\link{compute_feature_without_quaternions}()}); with
#' \code{time_frequency}, the 42 time-frequency features
#' (\code{\link{compute_feature_cwt}()}).
#'
#' \code{compute_features_recordings()}: the features of the segments of all
#' the recordings but the edge ones, one recording per core. With
#' \code{quaternions}, the heading features are computed for the recordings
#' that have quaternions: for all the segments to have the same features,
#' pass \code{FALSE} unless every recording has them. Recordings with fewer
#' than 3 segments have none to describe.
#'
#' @param imu A recording, from \code{\link{read_recording}()}.
#' @param chpt Its change points.
#' @param paths,chpts,names Paths, change points and names of the
#'   recordings.
#' @param sr Sampling rate, in Hz.
#' @param kinematic,time_frequency,quaternions Logical: the groups of
#'   features.
#' @param cores Number of cores (see \code{\link{split_and_map}()}).
#' @param progress Optional function \code{(done, total)}.
#' @param read_options,parts See \code{\link{fit_shared_model}()}.
#'
#' @return A data frame with one row per segment; for
#'   \code{compute_features_recordings()}, a first column \code{window_id}
#'   (as the article's features), or \code{NULL} if no recording has
#'   segments to describe.
#'
#' @export
compute_segment_features <- function(imu, chpt, sr, kinematic = TRUE, time_frequency = TRUE,
                                     quaternions = TRUE) {
  parts <- list()
  if (kinematic) {
    parts[[length(parts) + 1]] <- if (quaternions && has_quaternions(imu)) {
      compute_feature_all(imu, chpt, sr = sr)
    } else {
      compute_feature_without_quaternions(imu, chpt, sr = sr)
    }
  }
  if (time_frequency) parts[[length(parts) + 1]] <- compute_feature_cwt(imu, chpt, sr = sr)
  if (!length(parts)) stop("Choose at least one group of features.", call. = FALSE)
  out <- do.call(cbind, parts)
  rownames(out) <- NULL
  out
}

#' @rdname compute_segment_features
#' @export
compute_features_recordings <- function(paths, chpts, names, sr, kinematic = TRUE, time_frequency = TRUE,
                                        quaternions = TRUE, cores = 1, progress = NULL,
                                        read_options = NULL, parts = NULL) {
  parts <- .parts(parts, paths)
  keep <- which(lengths(chpts) >= 3)
  if (!length(keep)) return(NULL)
  parts <- .map_cores(keep, function(k) {
    chpt <- as.integer(chpts[[k]])
    features <- compute_segment_features(.read(paths[k], read_options, parts[[k]]), chpt, sr, kinematic,
                                         time_frequency, quaternions)
    features <- cbind(window_id = window_ids(names[k], chpt), features, stringsAsFactors = FALSE)
    features <- features[-c(1, nrow(features)), , drop = FALSE]  # not the edge segments
    if (!is.null(progress) && cores <= 1) progress(match(k, keep), length(keep))
    features
  }, cores = cores)
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

#' Run DISSeCT on a Folder of Recordings
#'
#' Finds the files of \code{file_type} in the folder and its subfolders
#' (\code{\link{find_files}()}), checks them
#' (\code{\link{check_recordings}()}), segments the accepted ones with one
#' model (\code{\link{fit_shared_model}()},
#' \code{\link{segment_recordings}()}) and computes the features of their
#' segments (\code{\link{compute_features_recordings}()}), the edge segments
#' left out, with their positions in the files. The heading features are computed if every accepted recording
#' has quaternions. \code{sr} is the sampling rate of the files without a
#' time column, \code{max_fill} the most missing samples filled in a row
#' (see \code{\link{check_recordings}()}). The clusters then come from
#' \code{\link{assign_to_article}()} or \code{\link{cluster_segments}()}.
#'
#' @param folder Path of the folder.
#' @param file_type See \code{\link{find_files}()}.
#' @param sr,max_fill,split See \code{\link{check_recordings}()}.
#' @inheritParams segment_recordings
#' @param kinematic,time_frequency Logical: the groups of features.
#' @param verbose Logical: report the steps.
#'
#' @return A list with \code{recordings} (the checks of the files),
#'   \code{sr}, \code{model}, \code{segments}, \code{features} and
#'   \code{read_options}.
#'
#' @examples
#' \dontrun{
#' result <- process_folder("my_recordings", "csv", cores = 4)
#' result$recordings[!result$recordings$ok, c("recording", "problem")]
#' dim(result$features)
#' }
#'
#' @export
process_folder <- function(folder, file_type = c("csv", "txt", "parquet", "rds"), sr = NULL, max_fill = 5,
                           split = TRUE, pen = 14, min_size = 10,
                           n_points_chunk = 18000, kinematic = TRUE, time_frequency = TRUE, cores = 1,
                           verbose = TRUE) {
  say <- if (verbose) function(...) message(...) else function(...) invisible()
  read_options <- list(sr = sr, max_fill = max_fill, split = split)
  table <- check_recordings(find_files(folder, file_type), folder, min_samples = 3 * min_size,
                            sr = sr, max_fill = max_fill, split = split)
  ok <- table[table$ok, , drop = FALSE]
  split_files <- length(unique(table$path[table$part > 1]))
  say(sprintf("%d of %d recordings accepted%s", nrow(ok), nrow(table),
              if (split_files) sprintf(" (%d files split at long gaps).", split_files) else "."))
  for (k in which(!table$ok)) say(sprintf("  Rejected %s: %s", table$recording[k], table$problem[k]))
  if (!nrow(ok)) stop("No recording accepted.", call. = FALSE)
  rate <- common_rate(table)
  filled <- sum(ok$filled)
  if (filled) say(sprintf("%d missing samples filled (%.2f%%).", filled, 100 * filled / sum(ok$samples)))
  model <- fit_shared_model(ok$path, read_options = read_options, parts = ok$part)
  say(sprintf("Shared model: gamma = %s.", .g(model$gamma, 6)))
  seg <- segment_recordings(ok$path, model, pen, min_size, n_points_chunk, cores,
                            read_options = read_options, parts = ok$part, return_positions = TRUE)
  chpts <- seg$chpts
  segments <- segments_table(ok$recording, chpts, rate, seg$positions)
  say(sprintf("%d segments (%d at the edges, left out).", sum(!segments$edge), sum(segments$edge)))
  features <- NULL
  if (kinematic || time_frequency) {
    features <- compute_features_recordings(ok$path, chpts, ok$recording, rate, kinematic, time_frequency,
                                            all(ok$quaternions), cores, read_options = read_options,
                                            parts = ok$part)
    say(sprintf("%d features per segment.", ncol(features) - 1L))
  }
  list(recordings = table, sr = rate, model = model, segments = segments, features = features,
       read_options = read_options)
}
