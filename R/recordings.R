# Finding, reading and checking the recordings of a folder ----
#
# Same functions as dissect/recordings.py in the Python implementation, with
# the same column names, checks and messages. R reads .rds files where Python
# reads pickles.

#' Columns of a Recording
#'
#' A recording is a table with one row per sample and at least these columns:
#' \itemize{
#'   \item a time column, in seconds: \code{time}, \code{t} or
#'     \code{timestamp};
#'   \item the acceleration, in g: \code{ax}, \code{ay}, \code{az};
#'   \item the angular velocity, in degrees/s: \code{gx}, \code{gy},
#'     \code{gz} (or \code{wx}, \code{wy}, \code{wz});
#'   \item the gravitational acceleration, in g: \code{aGx}, \code{aGy},
#'     \code{aGz} (or \code{ax_G}, ...);
#'   \item optionally, the quaternions of the attitude: \code{qw}, \code{qx},
#'     \code{qy}, \code{qz} (or \code{quat_w}, ..., \code{quaternion_w},
#'     ...), \code{qw} being the scalar part. They rotate the frame of the
#'     head into the Earth frame (z up): the gravitational acceleration,
#'     normalized, is the vertical (0, 0, 1) rotated back by each quaternion.
#'     Numbered names (\code{q0}, ...) are not accepted: some tools put the
#'     scalar first, others last.
#' }
#'
#' Names are matched loosely: upper or lower case, with or without \code{_},
#' \code{-}, \code{.} or spaces anywhere (\code{aG_x}, \code{AG-X},
#' \code{a_g_x} and \code{ax_G} are all the gravitational acceleration along
#' x). Other columns are ignored. The attitude must be estimated beforehand
#' (it needs calibration data specific to the sensor and the experiment).
#'
#' \code{match_columns()} gives, for each column found, the name of the column
#' of the file. \code{standardize_recording()} returns the table with
#' DISSeCT's column names (\code{time}, \code{COL_ACC}, \code{COL_GYR},
#' \code{COL_ACC_G}, \code{COL_ACC_R}, \code{COL_QUAT}), the residual
#' acceleration (acceleration minus gravitational acceleration) added.
#' \code{read_recording()} reads a file (see \code{\link{find_files}()} for
#' the file types) and standardizes it.
#'
#' @param columns Character vector: the column names of a file.
#' @param table A data frame.
#' @param path Path of a file.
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
.STANDARD <- c(.REQUIRED, COL_ACC_R, COL_QUAT)

.ALIASES <- local({
  a <- list(time = c("time", "t", "timestamp"))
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
standardize_recording <- function(table) {
  found <- match_columns(names(table))
  missing <- setdiff(.REQUIRED, names(found))
  if (length(missing)) .recording_error(paste("missing columns:", paste(missing, collapse = ", ")))
  some <- intersect(COL_QUAT, names(found))
  quaternions <- length(some) == 4
  if (length(some) && !quaternions) {
    absent <- setdiff(c("qw", "qx", "qy", "qz"), names(found))
    .recording_error(sprintf("incomplete quaternions: %s missing (found %s)",
                             paste(absent, collapse = ", "),
                             paste(found[some], collapse = ", ")))
  }
  columns <- c(.REQUIRED, if (quaternions) COL_QUAT)
  out <- lapply(columns, function(name) suppressWarnings(as.numeric(table[[found[[name]]]])))
  names(out) <- columns
  out <- as.data.frame(out, check.names = FALSE)
  bad <- columns[vapply(out, anyNA, logical(1))]
  if (length(bad)) .recording_error(paste("missing or non-numeric values in:", paste(bad, collapse = ", ")))
  for (i in 1:3) out[[COL_ACC_R[i]]] <- out[[COL_ACC[i]]] - out[[COL_ACC_G[i]]]
  out[, intersect(.STANDARD, names(out)), drop = FALSE]
}

#' @rdname recording_columns
#' @export
read_recording <- function(path) standardize_recording(.read_table(path))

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
  x <- q[, 1]
  y <- q[, 2]
  z <- q[, 3]
  w <- q[, 4]
  # The vertical rotated back: the transpose of the rotation matrix applied
  # to (0, 0, 1), i.e. its third row
  vertical <- cbind(2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x^2 + y^2))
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

# The checks of one file: a one-row data frame
.describe <- function(path, recording) {
  row <- list(recording = recording, path = path, ok = FALSE, samples = 0L, duration_s = NA_real_,
              sr = NA_real_, quaternions = FALSE, problem = "")
  result <- tryCatch({
    imu <- read_recording(path)
    row$samples <- nrow(imu)
    row$sr <- sampling_rate(imu$time)
    row$quaternions <- has_quaternions(imu)
    row$duration_s <- nrow(imu) / row$sr
    norm <- stats::median(sqrt(rowSums(as.matrix(imu[, COL_ACC_G])^2)))
    if (!(norm > 0.9 && norm < 1.1)) {
      .recording_error(sprintf(paste("the gravitational acceleration is not about 1 (median norm %s):",
                                     "is it in g?"), .g(norm, 3)))
    }
    if (row$quaternions) check_quaternions(imu)
    row$ok <- TRUE
    row
  }, error = function(e) {
    row$problem <- conditionMessage(e)
    row
  })
  as.data.frame(result, stringsAsFactors = FALSE)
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
#' @param table A data frame from \code{check_recordings()}.
#'
#' @return \code{check_recordings()}: a data frame with columns
#'   \code{recording}, \code{path}, \code{ok}, \code{samples},
#'   \code{duration_s}, \code{sr} (Hz), \code{quaternions} and
#'   \code{problem}. \code{common_rate()}: the sampling rate of the accepted
#'   recordings (their median).
#'
#' @examples
#' \dontrun{
#' table <- check_recordings(find_files("my_recordings", "csv"), "my_recordings")
#' table[!table$ok, c("recording", "problem")]
#' }
#'
#' @export
check_recordings <- function(paths, folder, min_samples = 100, progress = NULL) {
  root <- normalizePath(folder, winslash = "/")
  rows <- vector("list", length(paths))
  for (i in seq_along(paths)) {
    full <- normalizePath(paths[i], winslash = "/")
    relative <- if (startsWith(full, paste0(root, "/"))) substring(full, nchar(root) + 2) else basename(full)
    rows[[i]] <- .describe(paths[i], tools::file_path_sans_ext(relative))
    if (!is.null(progress)) progress(i, length(paths))
  }
  table <- if (length(rows)) do.call(rbind, rows) else
    data.frame(recording = character(0), path = character(0), ok = logical(0), samples = integer(0),
               duration_s = numeric(0), sr = numeric(0), quaternions = logical(0),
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
