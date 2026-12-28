# Finding, reading and checking the recordings of a folder ----
#
# Same functions as dissect/recordings.py in the Python implementation, with
# the same column names, checks and messages. R reads .rds files where Python
# reads pickles.

#' Columns of a Recording
#'
#' A recording is a table with one row per sample and these columns:
#' \itemize{
#'   \item the time, in seconds: \code{time}, \code{t} or
#'     \code{timestamp}. Without it, the sampling rate must be given
#'     (\code{sr}): the time is then built from a sample counter
#'     (\code{counter}, \code{count}, \code{sample_index}, ...), which shows
#'     the samples lost, or else from the row number;
#'   \item the acceleration, in g: \code{ax}, \code{ay}, \code{az};
#'   \item the angular velocity, in degrees/s: \code{gx}, \code{gy},
#'     \code{gz} (or \code{wx}, \code{wy}, \code{wz});
#'   \item the gravitational acceleration, in g: \code{aGx}, \code{aGy},
#'     \code{aGz} (or \code{ax_G}, ...), or the quaternions;
#'   \item optionally, the quaternions of the attitude: \code{qw}, \code{qx},
#'     \code{qy}, \code{qz} (or \code{quat_w}, ..., \code{quaternion_w},
#'     ...), \code{qw} being the scalar part. They rotate the frame of the
#'     head into the Earth frame (z up): the gravitational acceleration,
#'     normalized, is the vertical (0, 0, 1) rotated back by each quaternion.
#'     Without gravitational acceleration columns, it is computed so, as in
#'     the example data. Numbered names (\code{q0}, ...) are not accepted: some tools put the
#'     scalar first, others last.
#' }
#'
#' Names are matched loosely: upper or lower case, with or without \code{_},
#' \code{-}, \code{.} or spaces anywhere (\code{aG_x}, \code{AG-X},
#' \code{a_g_x} and \code{ax_G} are all the gravitational acceleration along
#' x). Other columns are ignored. The attitude must be estimated beforehand
#' (it needs calibration data specific to the sensor and the experiment).
#'
#' Missing samples (a time step of k sampling periods, k > 1) are filled, up
#' to \code{max_fill} in a row (see \code{\link{fill_gaps}()}). At a longer
#' gap, the recording is split into parts (column \code{part}, from 1),
#' which are segmented separately: nothing is invented across the gap (with
#' \code{split = FALSE}, it is an error instead). The column \code{row}
#' keeps the row of each sample in the file (-1 for the samples filled), and
#' \code{counter} the sample counter, if any, so that segments can be traced
#' back to the file (\code{\link{file_positions}()}).
#'
#' \code{match_columns()} gives, for each column found, the name of the column
#' of the file. \code{standardize_recording()} returns the table with
#' DISSeCT's column names (\code{time}, \code{COL_ACC}, \code{COL_GYR},
#' \code{COL_ACC_G}, \code{COL_ACC_R}, \code{COL_QUAT}), the residual
#' acceleration (acceleration minus gravitational acceleration) added, and
#' the columns \code{row}, \code{counter} (if any) and \code{part}, and the
#' attributes \code{time_from} (\code{"time"}, \code{"counter"} or
#' \code{"rows"}), \code{filled} (the number of samples filled),
#' \code{parts} and \code{gravity_from_quaternions}. \code{read_recording()} reads a file (see \code{\link{find_files}()} for
#' the file types) and standardizes it.
#'
#' @param columns Character vector: the column names of a file.
#' @param table A data frame.
#' @param path Path of a file.
#' @param sr Sampling rate (Hz), needed only for a table without a time
#'   column.
#' @param max_fill The most missing samples filled in a row (default 5).
#' @param split Logical: split the recording into parts at longer gaps
#'   (default \code{TRUE}); otherwise a longer gap is an error.
#' @param part \code{read_recording()}: only this part (from 1), or
#'   \code{NULL} for the whole recording.
#' @param imu A data frame from \code{standardize_recording()}.
#'
#' @return \code{match_columns()}: a named character vector (names: DISSeCT's
#'   column names). \code{standardize_recording()}, \code{read_recording()}:
#'   a data frame. \code{has_quaternions()}: logical.
#'
#' @examples
#' match_columns(c("Time", "AX", "a_y", "az", "w_x", "wy", "wz", "aG_x", "aG_y", "aG_z"))
#'
#' @name recording_columns
#' @export
match_columns <- function(columns) {
  found <- character(0)
  for (column in columns) {
    key <- .normalize_name(column)
    for (standard in names(.ALIASES)) {
      if (key %in% .ALIASES[[standard]]) {
        if (standard %in% names(found)) {
          .recording_error(sprintf("two columns match '%s': '%s' and '%s'",
                                   standard, found[[standard]], column))
        }
        found[[standard]] <- column
      }
    }
  }
  found
}

.TIME <- "time"
.REQUIRED <- c("time", COL_ACC, COL_GYR, COL_ACC_G)
.STANDARD <- c(.REQUIRED, COL_ACC_R, COL_QUAT, "row", "counter", "part")

.ALIASES <- local({
  a <- list(time = c("time", "t", "timestamp"),
            counter = c("counter", "count", "samplecounter", "sampleindex", "samplenumber",
                        "imucounter", "framecounter"))
  for (axis in c("x", "y", "z")) {
    a[[paste0("a", axis)]] <- paste0("a", axis)
    a[[paste0("g", axis)]] <- paste0(c("g", "w"), axis)
    a[[paste0("a", axis, "_G")]] <- c(paste0("ag", axis), paste0("a", axis, "g"))
  }
  for (axis in c("w", "x", "y", "z")) {
    a[[paste0("q", axis)]] <- paste0(c("q", "quat", "quaternion"), axis)
  }
  a
})

.MAX_GAP <- 1.5            # a time step longer than this many sampling periods is a gap
.MAX_FILL <- 5             # missing samples filled in a row, by default
.MAX_RATE_SPREAD <- 0.01   # sampling rates may differ by 1% from the median rate
.MAX_QUAT_NORM_ERROR <- 1e-3
.MAX_GRAVITY_ANGLE <- 5    # degrees: median angle allowed between aG and the quaternions' vertical

# Lower case, without _, -, . and spaces: "aG_x" -> "agx"
.normalize_name <- function(name) tolower(gsub("[[:space:]_.-]+", "", name))

# Errors about a recording: their message is the problem of the file
.recording_error <- function(message) {
  stop(structure(class = c("dissect_recording_error", "error", "condition"),
                 list(message = message, call = NULL)))
}

# Numbers as Python's format(x, ".4g")
.g <- function(x, digits = 4) trimws(formatC(x, digits = digits, format = "g"))

#' Find the Recordings of a Folder
#'
#' The files of one type in a folder and its subfolders, sorted by their
#' paths (as strings, the same order as the Python implementation).
#'
#' @param folder Path of the folder.
#' @param file_type \code{"csv"} (.csv), \code{"txt"} (.txt, .tsv, .dat),
#'   \code{"parquet"} (.parquet) or \code{"rds"} (.rds). CSV and text files
#'   have a header line; their separator (comma, semicolon, tab or spaces)
#'   is detected from it. An .rds file holds a data frame, a list of
#'   columns or a matrix with column names. (The Python implementation reads
#'   pickles instead of .rds files.)
#'
#' @return Character vector of paths.
#'
#' @examples
#' folder <- tempfile()
#' dir.create(file.path(folder, "day2"), recursive = TRUE)
#' file.create(file.path(folder, c("a.csv", "day2/b.csv", "c.parquet")))
#' basename(find_files(folder, "csv"))
#'
#' @export
find_files <- function(folder, file_type = c("csv", "txt", "parquet", "rds")) {
  file_type <- match.arg(file_type)
  relative <- list.files(folder, recursive = TRUE, all.files = FALSE)
  extension <- paste0(".", tolower(tools::file_ext(relative)))
  relative <- relative[extension %in% .FILE_TYPES[[file_type]]]
  relative <- relative[order(relative, method = "radix")]  # C order, as Python
  file.path(folder, relative)
}

.FILE_TYPES <- list(csv = ".csv", txt = c(".txt", ".tsv", ".dat"), parquet = ".parquet", rds = ".rds")

.read_text <- function(path) {
  header <- readLines(path, n = 1, warn = FALSE)
  sep <- ""
  for (s in c(",", ";", "\t")) {
    if (grepl(s, header, fixed = TRUE)) {
      sep <- s
      break
    }
  }
  utils::read.table(path, header = TRUE, sep = sep, check.names = FALSE, quote = "\"",
                    comment.char = "", stringsAsFactors = FALSE)
}

.read_rds <- function(path) {
  obj <- readRDS(path)
  if (is.data.frame(obj)) return(obj)
  if (is.matrix(obj) && !is.null(colnames(obj))) return(as.data.frame(obj, optional = TRUE))
  if (is.list(obj) && !is.null(names(obj))) return(as.data.frame(obj, check.names = FALSE))
  .recording_error(sprintf(paste("the .rds file holds a %s, not a table with named columns",
                                 "(data frame, list of columns or matrix with column names)"),
                           class(obj)[1]))
}

# The table of a file, as it is
.read_table <- function(path) {
  extension <- paste0(".", tolower(tools::file_ext(path)))
  if (extension == ".parquet") return(as.data.frame(nanoparquet::read_parquet(path)))
  if (extension == ".rds") return(.read_rds(path))
  if (extension %in% c(.FILE_TYPES$csv, .FILE_TYPES$txt)) return(.read_text(path))
  .recording_error(paste("unknown file type:", extension))
}

#' @rdname recording_columns
#' @export
standardize_recording <- function(table, sr = NULL, max_fill = 5, split = TRUE) {
  found <- match_columns(names(table))
  some <- intersect(COL_QUAT, names(found))
  quaternions <- length(some) == 4
  if (length(some) && !quaternions) {
    absent <- setdiff(c("qw", "qx", "qy", "qz"), names(found))
    .recording_error(sprintf("incomplete quaternions: %s missing (found %s)",
                             paste(absent, collapse = ", "),
                             paste(found[some], collapse = ", ")))
  }
  missing <- character(0)
  time_from <- NULL
  if ("time" %in% names(found)) {
    time_from <- "time"
  } else if (is.null(sr)) {
    missing <- "time (or give the sampling rate)"
  } else {
    time_from <- if ("counter" %in% names(found)) "counter" else "rows"
  }
  missing <- c(missing, setdiff(c(COL_ACC, COL_GYR), names(found)))
  gravity <- all(COL_ACC_G %in% names(found))
  if (!gravity && !quaternions) {
    missing <- c(missing, paste(paste(setdiff(COL_ACC_G, names(found)), collapse = ", "),
                                "(or the quaternions)"))
  }
  if (length(missing)) .recording_error(paste("missing columns:", paste(missing, collapse = ", ")))
  columns <- c(switch(time_from, time = "time", counter = "counter", rows = NULL),
               COL_ACC, COL_GYR, if (gravity) COL_ACC_G, if (quaternions) COL_QUAT)
  out <- lapply(columns, function(name) suppressWarnings(as.numeric(table[[found[[name]]]])))
  names(out) <- columns
  out <- as.data.frame(out, check.names = FALSE)
  bad <- columns[vapply(out, anyNA, logical(1))]
  if (length(bad)) .recording_error(paste("missing or non-numeric values in:", paste(bad, collapse = ", ")))
  time <- switch(time_from,
                 time = out$time,
                 counter = (out$counter - out$counter[1]) / sr,
                 rows = (seq_len(nrow(out)) - 1) / sr)
  out <- cbind(time = time, out[, setdiff(names(out), "time"), drop = FALSE])
  out$row <- seq_len(nrow(out)) - 1L
  filled <- fill_gaps(out, if (time_from == "time") NULL else 1 / sr, max_fill, split = split)
  out <- filled$imu
  if (!gravity) {
    q <- as.matrix(out[, COL_QUAT])
    vertical <- .vertical_in_head(q)
    for (i in 1:3) out[[COL_ACC_G[i]]] <- vertical[, i]
  }
  for (i in 1:3) out[[COL_ACC_R[i]]] <- out[[COL_ACC[i]]] - out[[COL_ACC_G[i]]]
  out <- out[, intersect(.STANDARD, names(out)), drop = FALSE]
  attr(out, "time_from") <- time_from
  attr(out, "filled") <- filled$filled
  attr(out, "parts") <- max(out$part)
  attr(out, "gravity_from_quaternions") <- !gravity
  out
}

#' @rdname recording_columns
#' @export
read_recording <- function(path, sr = NULL, max_fill = 5, split = TRUE, part = NULL) {
  imu <- standardize_recording(.read_table(path), sr = sr, max_fill = max_fill, split = split)
  if (is.null(part)) return(imu)
  kept <- imu[imu$part == part, , drop = FALSE]
  rownames(kept) <- NULL
  for (a in c("time_from", "filled", "parts", "gravity_from_quaternions")) attr(kept, a) <- attr(imu, a)
  kept
}

# The vertical (0, 0, 1) rotated back by quaternions (x, y, z, w): the third
# row of their rotation matrices (normalized first, as SciPy's Rotation)
.vertical_in_head <- function(q) {
  q <- q / sqrt(rowSums(q^2))
  x <- q[, 1]
  y <- q[, 2]
  z <- q[, 3]
  w <- q[, 4]
  cbind(2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x^2 + y^2))
}

#' Fill the Missing Samples of a Recording
#'
#' A time step of k sampling periods (rounded) means k - 1 missing samples:
#' up to \code{max_fill} in a row, they are interpolated, linearly for the
#' time and the signals, along the shortest rotation (slerp) for the
#' quaternions (\code{qx}, \code{qy}, \code{qz}, \code{qw}, if any); the
#' samples read are kept as they are. A \code{row} column gets -1 for the
#' samples filled. At a longer gap, with \code{split}, a new part starts
#' (column \code{part}, from 1); without, an error. An error too if the time
#' does not always increase. Same as \code{fill_gaps()} in the Python
#' implementation (whose interpolated quaternions may have the opposite
#' sign: the same rotations).
#'
#' \code{file_positions()} gives the positions in the file of the segments
#' of a recording (or of one part): \code{row_start} and \code{row_end}, the
#' rows of the file (0-based, end excluded; a segment starting or ending on
#' a sample filled takes the next sample read), and \code{counter_start} and
#' \code{counter_end} (the counter of its first sample, and of its last
#' sample plus 1), if the recording has a counter.
#'
#' @param imu Data frame with a \code{time} column (s); for
#'   \code{file_positions()}, a recording from \code{\link{read_recording}()},
#'   with its \code{row} column (and \code{counter}, if any).
#' @param period Sampling period (s); by default, the median time step.
#' @param max_fill The most missing samples filled in a row.
#' @param split Logical: start a new part at a longer gap.
#' @param chpt Change points of the recording.
#'
#' @return \code{fill_gaps()}: a list with \code{imu}, the recording filled
#'   (with a \code{part} column), and \code{filled}, the number of samples
#'   filled. \code{file_positions()}: a data frame with one row per segment.
#'
#' @examples
#' imu <- data.frame(time = c(0, 1, 2, 4, 5) / 100, gx = c(0, 1, 2, 4, 5))
#' fill_gaps(imu)
#' file_positions(data.frame(row = c(0, 1, -1, 2, 3)), c(2, 5))
#'
#' @export
fill_gaps <- function(imu, period = NULL, max_fill = 5, split = FALSE) {
  time <- as.numeric(imu$time)
  if (length(time) < 2) .recording_error("fewer than 2 samples")
  step <- diff(time)
  if (any(step <= 0)) .recording_error("the time does not always increase")
  if (is.null(period)) period <- stats::median(step)
  k <- pmax(as.integer(round(step / period)), 1L)  # round half to even, as NumPy's rint
  long <- k - 1L > max_fill
  if (any(long) && !split) {
    i <- which.max(k)
    .recording_error(sprintf(paste("gap in the time: %s s at t = %s s (sampling period %s s,",
                                   "%d missing samples, at most %d filled)"),
                             .g(step[i]), .g(time[i]), .g(period), k[i] - 1L, as.integer(max_fill)))
  }
  part <- c(1L, 1L + cumsum(long))
  pieces <- lapply(seq_len(part[length(part)]), function(p) {
    rows <- which(part == p)
    piece <- .fill_part(imu[rows, , drop = FALSE], k[utils::head(rows, -1)])
    piece$imu$part <- rep(p, nrow(piece$imu))
    piece
  })
  out <- do.call(rbind, lapply(pieces, `[[`, "imu"))
  rownames(out) <- NULL
  list(imu = out, filled = as.integer(sum(vapply(pieces, `[[`, numeric(1), "filled"))))
}

# Fill one part: k[i] periods between samples i and i + 1
.fill_part <- function(imu, k) {
  rownames(imu) <- NULL
  filled <- sum(k - 1L)
  if (filled == 0) return(list(imu = imu, filled = 0))
  known <- c(0L, cumsum(k))
  grid <- seq(0L, known[length(known)])
  out <- imu[rep(1L, length(grid)), , drop = FALSE]
  rownames(out) <- NULL
  for (column in setdiff(names(imu), COL_QUAT)) {
    out[[column]] <- stats::approx(known, as.numeric(imu[[column]]), xout = grid)$y
  }
  if (has_quaternions(imu)) {
    q <- as.matrix(imu[, COL_QUAT])
    Q <- matrix(NA_real_, length(grid), 4)
    Q[known + 1L, ] <- q
    for (g in which(k > 1L)) {
      f <- seq_len(k[g] - 1L) / k[g]
      Q[known[g] + 1L + seq_along(f), ] <- .slerp(q[g, ], q[g + 1L, ], f)
    }
    for (i in 1:4) out[[COL_QUAT[i]]] <- Q[, i]
  }
  if ("row" %in% names(out)) {
    row <- rep(-1L, length(grid))
    row[known + 1L] <- as.integer(imu$row)
    out$row <- row
  }
  if ("counter" %in% names(out)) out$counter <- round(out$counter)
  list(imu = out, filled = filled)
}

#' @rdname fill_gaps
#' @export
file_positions <- function(imu, chpt) {
  chpt <- as.integer(chpt)
  start <- c(0L, utils::head(chpt, -1))
  row <- as.numeric(imu$row)
  # the row of the next sample read, at or after each sample (the last one is read)
  next_row <- row
  for (i in rev(seq_along(row))) if (row[i] < 0) next_row[i] <- next_row[i + 1L]
  next_row <- c(next_row, row[length(row)] + 1)
  out <- data.frame(row_start = next_row[start + 1L], row_end = next_row[chpt + 1L])
  if ("counter" %in% names(imu)) {
    counter <- as.numeric(imu$counter)
    out$counter_start <- counter[start + 1L]
    out$counter_end <- counter[chpt] + 1
  }
  out
}

# Quaternions between q0 and q1 (x, y, z, w), at the fractions f, along the
# shortest rotation
.slerp <- function(q0, q1, f) {
  d <- sum(q0 * q1)
  if (d < 0) {
    q1 <- -q1
    d <- -d
  }
  if (d > 1 - 1e-12) {
    Q <- outer(1 - f, q0) + outer(f, q1)
  } else {
    theta <- acos(min(d, 1))
    Q <- outer(sin((1 - f) * theta) / sin(theta), q0) + outer(sin(f * theta) / sin(theta), q1)
  }
  Q / sqrt(rowSums(Q^2))
}

#' @rdname recording_columns
#' @export
has_quaternions <- function(imu) all(COL_QUAT %in% names(imu))

#' Checks of a Recording
#'
#' \code{sampling_rate()}: the sampling rate (Hz) from the time column, an
#' error if the time does not always increase or has a gap (a step longer
#' than 1.5 sampling periods). \code{gravity_angle()}: the angles (degrees)
#' between the gravitational acceleration and the vertical given by the
#' quaternions, on at most \code{n_max} samples (every k-th).
#' \code{check_quaternions()}: an error if the quaternions are not unit
#' quaternions (norm 1 +- 0.001), or if they disagree with the gravitational
#' acceleration (median angle above 5 degrees: quaternions of the opposite
#' rotation, or with the scalar first, do); otherwise the median angle.
#'
#' @param time Numeric vector, in seconds.
#' @param imu A data frame from \code{\link{standardize_recording}()}, with
#'   quaternions.
#' @param n_max Maximum number of samples used.
#'
#' @return Numeric.
#'
#' @examples
#' sampling_rate(seq(0, 1, by = 1 / 300))
#'
#' @export
sampling_rate <- function(time) {
  time <- as.numeric(time)
  if (length(time) < 2) .recording_error("fewer than 2 samples")
  step <- diff(time)
  if (any(step <= 0)) .recording_error("the time does not always increase")
  period <- stats::median(step)
  longest <- max(step)
  if (longest > .MAX_GAP * period) {
    where <- time[which.max(step)]
    .recording_error(sprintf("gap in the time: %s s at t = %s s (sampling period %s s)",
                             .g(longest), .g(where), .g(period)))
  }
  1 / period
}

#' @rdname sampling_rate
#' @export
gravity_angle <- function(imu, n_max = 100000) {
  step <- max(1L, nrow(imu) %/% n_max)
  rows <- seq(1L, nrow(imu), by = step)
  q <- as.matrix(imu[rows, COL_QUAT, drop = FALSE])  # x, y, z, w
  vertical <- .vertical_in_head(q)
  g <- as.matrix(imu[rows, COL_ACC_G, drop = FALSE])
  cosine <- rowSums(vertical * g) / sqrt(rowSums(g^2))
  acos(pmin(pmax(cosine, -1), 1)) * 180 / pi
}

#' @rdname sampling_rate
#' @export
check_quaternions <- function(imu) {
  norm <- sqrt(rowSums(as.matrix(imu[, COL_QUAT, drop = FALSE])^2))
  error <- abs(norm - 1)
  if (max(error) > .MAX_QUAT_NORM_ERROR) {
    .recording_error(sprintf("the quaternions are not unit quaternions (norm up to %s)",
                             .g(norm[which.max(error)])))
  }
  angle <- stats::median(gravity_angle(imu))
  if (angle > .MAX_GRAVITY_ANGLE) {
    .recording_error(sprintf(paste(
      "the quaternions disagree with the gravitational acceleration (median %.1f degrees):",
      "they must rotate the head frame into the Earth frame (z up), with qw the scalar part,",
      "and come from the same attitude estimate"), angle))
  }
  angle
}

# The checks of one file: a data frame with one row per part of the recording
.describe <- function(path, recording, sr = NULL, max_fill = 5, split = TRUE) {
  row <- list(recording = recording, path = path, part = 1L, ok = FALSE, samples = 0L,
              duration_s = NA_real_, sr = NA_real_, time_from = "", filled = 0L, quaternions = FALSE,
              gravity_from_quaternions = FALSE, problem = "")
  imu <- tryCatch(read_recording(path, sr = sr, max_fill = max_fill, split = split),
                  error = function(e) conditionMessage(e))
  if (is.character(imu)) {
    row$problem <- imu
    return(as.data.frame(row, stringsAsFactors = FALSE))
  }
  parts <- attr(imu, "parts")
  row$time_from <- attr(imu, "time_from")
  row$gravity_from_quaternions <- attr(imu, "gravity_from_quaternions")
  rows <- lapply(seq_len(parts), function(p) {
    piece <- imu[imu$part == p, , drop = FALSE]
    r <- row
    r$part <- p
    r$samples <- nrow(piece)
    r$filled <- sum(piece$row < 0)
    if (parts > 1) r$recording <- sprintf("%s-part%d", recording, p)
    r <- tryCatch({
      r$sr <- sampling_rate(piece$time)
      r$quaternions <- has_quaternions(piece)
      r$duration_s <- nrow(piece) / r$sr
      norm <- stats::median(sqrt(rowSums(as.matrix(piece[, COL_ACC_G])^2)))
      if (!(norm > 0.9 && norm < 1.1)) {
        .recording_error(sprintf(paste("the gravitational acceleration is not about 1 (median norm %s):",
                                       "is it in g?"), .g(norm, 3)))
      }
      if (r$quaternions) check_quaternions(piece)
      r$ok <- TRUE
      r
    }, error = function(e) {
      r$problem <- conditionMessage(e)
      r
    })
    as.data.frame(r, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' Check the Recordings of a Folder
#'
#' One row per file, with \code{ok} and the \code{problem} of each rejected
#' file. A file is rejected if it cannot be read, lacks a required column
#' (see \code{\link{recording_columns}}), has missing or non-numeric values,
#' a time that does not increase regularly (see
#' \code{\link{sampling_rate}()}), a gravitational acceleration far from 1 g
#' (median norm outside 0.9-1.1), incomplete quaternions or quaternions that
#' fail \code{\link{check_quaternions}()}, fewer than \code{min_samples}
#' samples, or a sampling rate more than 1\% away from the median rate of the
#' others. Same checks and messages as \code{check_recordings()} in the
#' Python implementation.
#'
#' @param paths Paths of the files (e.g. from \code{\link{find_files}()}).
#' @param folder The folder they are in: the name of a recording
#'   (\code{recording}) is its path in the folder, without extension, with
#'   \code{/} separators.
#' @param min_samples Minimum number of samples.
#' @param progress Optional function \code{(done, total)}, called after each
#'   file.
#' @param sr Sampling rate (Hz) of the files without a time column.
#' @param max_fill The most missing samples filled in a row (default 5).
#' @param split Logical: split a recording with a longer gap into parts, one
#'   row each (\code{<recording>-part1}, ...), checked separately (default
#'   \code{TRUE}); otherwise the file is rejected.
#' @param table A data frame from \code{check_recordings()}.
#'
#' @return \code{check_recordings()}: a data frame with columns
#'   \code{recording} (with the part if there are several), \code{path},
#'   \code{part} (from 1), \code{ok}, \code{samples},
#'   \code{duration_s}, \code{sr} (Hz), \code{time_from} (\code{"time"},
#'   \code{"counter"} or \code{"rows"}), \code{filled} (samples filled),
#'   \code{quaternions}, \code{gravity_from_quaternions} and
#'   \code{problem}. \code{common_rate()}: the sampling rate of the accepted
#'   recordings (their median).
#'
#' @examples
#' \dontrun{
#' table <- check_recordings(find_files("my_recordings", "csv"), "my_recordings")
#' table[!table$ok, c("recording", "problem")]
#' # files without a time column, recorded at 300 Hz
#' table <- check_recordings(find_files("my_recordings", "csv"), "my_recordings", sr = 300)
#' }
#'
#' @export
check_recordings <- function(paths, folder, min_samples = 100, progress = NULL, sr = NULL, max_fill = 5,
                             split = TRUE) {
  root <- normalizePath(folder, winslash = "/")
  rows <- vector("list", length(paths))
  for (i in seq_along(paths)) {
    full <- normalizePath(paths[i], winslash = "/")
    relative <- if (startsWith(full, paste0(root, "/"))) substring(full, nchar(root) + 2) else basename(full)
    rows[[i]] <- .describe(paths[i], tools::file_path_sans_ext(relative), sr = sr, max_fill = max_fill,
                           split = split)
    if (!is.null(progress)) progress(i, length(paths))
  }
  table <- if (length(rows)) do.call(rbind, rows) else
    data.frame(recording = character(0), path = character(0), part = integer(0), ok = logical(0),
               samples = integer(0),
               duration_s = numeric(0), sr = numeric(0), time_from = character(0), filled = integer(0),
               quaternions = logical(0), gravity_from_quaternions = logical(0),
               problem = character(0), stringsAsFactors = FALSE)
  short <- table$ok & table$samples < min_samples
  table$problem[short] <- sprintf("fewer than %d samples", as.integer(min_samples))
  table$ok[short] <- FALSE
  if (any(table$ok)) {
    rate <- stats::median(table$sr[table$ok])
    off <- table$ok & abs(table$sr - rate) > .MAX_RATE_SPREAD * rate
    table$problem[off] <- sprintf("sampling rate %s Hz, the others %s Hz", .g(table$sr[off]), .g(rate))
    table$ok[off] <- FALSE
  }
  rownames(table) <- NULL
  table
}

#' @rdname check_recordings
#' @export
common_rate <- function(table) stats::median(table$sr[table$ok])
