# Example data, downloaded from the Python repository ----

# Commit of TheSpatialBrain/DISSeCT-imu-python holding the Parquet files: a
# fixed commit, so that the data cannot change under a given version of the
# package. The MD5 checksums are checked after each download.
.DATA_REPOSITORY <- "TheSpatialBrain/DISSeCT-imu-python"
.DATA_REF <- "7e1bcd26c33143a859d9a115bf95953108d6b0d5"

#' Example Data of the Article
#'
#' The example data of Fayat et al. (2025), kept in the Python repository
#' (\url{https://github.com/TheSpatialBrain/DISSeCT-imu-python/tree/main/data})
#' as Parquet files, and downloaded by \code{download_example_data()}. The
#' full data set of the article is on EBRAINS
#' (\doi{10.25493/8ATR-V87}).
#'
#' \describe{
#'   \item{\code{example_imu}}{One recording of 39 minutes (session
#'     \code{20211222_AM-RF011-00}), 700,418 samples at 300 Hz:
#'     accelerometer (\code{ax}, ...), gyroscope (\code{gx}, ...), attitude
#'     quaternions of the article (\code{qx}, \code{qy}, \code{qz},
#'     \code{qw}), gravitational (\code{ax_G}, ...) and non-gravitational
#'     (\code{ax_R}, ...) acceleration, and the IMU sample counter
#'     (\code{counter}). 65 MB.}
#'   \item{\code{example_chpt}}{Segmentation of the article: start
#'     (\code{iloc_start}) and end (\code{iloc_end}, excluded) of each of the
#'     3,294 segments, as 0-based row positions in \code{example_imu}: segment
#'     \code{i} is rows \code{(iloc_start + 1):iloc_end} in R.}
#'   \item{\code{example_pose}}{3D pose estimate (anipose), one row per video
#'     frame: coordinates of 12 body parts (\code{snout_x}, ...), video chunk
#'     and frame number, and the IMU sample counter of the frame
#'     (\code{counter}). 23 MB.}
#'   \item{\code{features}}{Features of the 44,322 segments of 32 recordings
#'     of the article (198 kinematic, 42 time-frequency), identified by
#'     \code{window_id}. 88 MB.}
#'   \item{\code{summary_table}}{Clustering of the article: probability of
#'     each of the 48 clusters, outlier flag, cluster and UMAP coordinates of
#'     each segment (\code{window_id}). 19 MB.}
#' }
#'
#' @format \code{example_data_files}: a data frame with one row per file:
#'   \code{name}, \code{file}, \code{size} (bytes) and \code{md5} (checksum).
#'
#' @seealso \code{download_example_data()}, \code{read_example_data()}
#' @export
example_data_files <- data.frame(
  name = c("example_imu", "example_chpt", "example_pose", "features", "summary_table"),
  file = c("example_imu.parquet", "example_chpt.parquet", "example_pose.parquet",
           "features.parquet", "summary_table.parquet"),
  size = c(64591205, 23971, 22823999, 87919948, 18610259),
  md5 = c("0cc98ca9122796f96b9781e4ff9ad8c6", "48cf9163bf4b47b6f86060e6659e2464",
          "4eae0b316f494a65ab1f12026741e067", "ea6469e78bc966a6531d10ca076afc71",
          "fe79767ad960189b28137ea3df5f563d"),
  stringsAsFactors = FALSE
)

#' Download and Read the Example Data
#'
#' \code{download_example_data()} downloads the example data of the article
#' (see \code{example_data_files}) from the Python repository
#' (TheSpatialBrain/DISSeCT-imu-python), at a fixed commit, and checks each
#' file against its MD5 checksum. Files already present and intact are not
#' downloaded again. \code{read_example_data()} reads one of them as a data
#' frame, downloading it first if needed.
#'
#' @param names Names of the files (see \code{example_data_files}); default:
#'   all (about 195 MB).
#' @param name Name of one file.
#' @param dir Folder where the files are stored. Default: the user cache
#'   folder of the package (\code{tools::R_user_dir("dissect", "cache")}),
#'   shared by all projects. The option \code{dissect.data_dir} changes it.
#' @param overwrite Logical: download again even if the file is intact.
#' @param quiet Logical: no progress messages.
#' @param base_url Address of the folder holding the files. Default: the
#'   data folder of DISSeCT-imu-python at the commit used by this version of
#'   the package. A \code{file://} address can point to a local copy (e.g. a
#'   clone of DISSeCT-imu-python).
#'
#' @return \code{download_example_data()}: invisibly, the paths of the files.
#'   \code{read_example_data()}: a data frame.
#'
#' @examples
#' \dontrun{
#' download_example_data("example_chpt")
#' chpt <- read_example_data("example_chpt")
#' head(chpt)
#' imu <- read_example_data("example_imu")  # 65 MB, downloaded once
#' }
#'
#' @seealso \code{example_data_files}
#' @name example_data
NULL

#' @rdname example_data
#' @export
example_data_dir <- function() {
  getOption("dissect.data_dir", tools::R_user_dir("dissect", which = "cache"))
}

.default_base_url <- function() {
  sprintf("https://raw.githubusercontent.com/%s/%s/data", .DATA_REPOSITORY, .DATA_REF)
}

.file_is_intact <- function(path, md5) {
  file.exists(path) && unname(tools::md5sum(path)) == md5
}

#' @rdname example_data
#' @export
download_example_data <- function(names = example_data_files$name, dir = example_data_dir(),
                                  overwrite = FALSE, quiet = FALSE, base_url = .default_base_url()) {
  unknown <- setdiff(names, example_data_files$name)
  if (length(unknown)) {
    stop("Unknown example data: ", paste(unknown, collapse = ", "), ". Available: ",
         paste(example_data_files$name, collapse = ", "), ".", call. = FALSE)
  }
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  # Large files: allow at least 10 minutes per download
  old <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(old))
  paths <- character(0)
  for (nm in names) {
    info <- example_data_files[example_data_files$name == nm, ]
    path <- file.path(dir, info$file)
    if (!overwrite && .file_is_intact(path, info$md5)) {
      if (!quiet) message(sprintf("%s: already downloaded (%s)", nm, path))
    } else {
      if (!quiet) message(sprintf("%s: downloading %.1f MB ...", nm, info$size / 1e6))
      tmp <- paste0(path, ".part")
      status <- tryCatch(
        utils::download.file(paste0(base_url, "/", info$file), tmp, mode = "wb", quiet = TRUE),
        error = function(e) e)
      if (inherits(status, "error") || !.file_is_intact(tmp, info$md5)) {
        unlink(tmp)
        stop(sprintf("Download of %s failed%s. Check the internet connection, or download the file from %s ",
                     info$file, if (inherits(status, "error")) paste0(" (", conditionMessage(status), ")") else
                       " (wrong checksum)",
                     paste0("https://github.com/", .DATA_REPOSITORY, "/tree/main/data")),
             "and pass its folder as `dir`.", call. = FALSE)
      }
      file.rename(tmp, path)
    }
    paths <- c(paths, path)
  }
  invisible(stats::setNames(paths, names))
}

#' @rdname example_data
#' @export
read_example_data <- function(name, dir = example_data_dir(), base_url = .default_base_url()) {
  if (length(name) != 1) stop("`name` must be one name of example_data_files.", call. = FALSE)
  path <- download_example_data(name, dir = dir, quiet = TRUE, base_url = base_url)
  as.data.frame(nanoparquet::read_parquet(path))
}
