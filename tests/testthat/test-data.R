# Local copy of the example data: a clone of DISSeCT-imu-python, given by the
# environment variable DISSECT_DATA_DIR (its data/ folder). The download test
# needs the internet: set DISSECT_TEST_DOWNLOAD=true to run it.
local_data <- Sys.getenv("DISSECT_DATA_DIR")

test_that("example_data_files lists the five files", {
  expect_identical(example_data_files$name,
                   c("example_imu", "example_chpt", "example_pose", "features", "summary_table"))
  expect_true(all(nchar(example_data_files$md5) == 32))
})

test_that("the checksums match a local copy of DISSeCT-imu-python's data", {
  skip_if(local_data == "", "DISSECT_DATA_DIR not set")
  paths <- file.path(local_data, example_data_files$file)
  skip_if_not(all(file.exists(paths)), "files not found in DISSECT_DATA_DIR")
  expect_identical(unname(tools::md5sum(paths)), example_data_files$md5)
  expect_identical(unname(file.size(paths)), example_data_files$size)
})

test_that("download_example_data copies, checks and reads the files", {
  skip_if(local_data == "", "DISSECT_DATA_DIR not set")
  dir <- tempfile("dissect-data-")
  on.exit(unlink(dir, recursive = TRUE))
  base_url <- paste0("file://", normalizePath(local_data))
  expect_message(download_example_data("example_chpt", dir = dir, base_url = base_url), "downloading")
  expect_message(download_example_data("example_chpt", dir = dir, base_url = base_url), "already downloaded")
  chpt <- read_example_data("example_chpt", dir = dir, base_url = base_url)
  expect_identical(dim(chpt), c(3294L, 2L))
  expect_identical(names(chpt), c("iloc_start", "iloc_end"))
  expect_identical(chpt$iloc_start[-1], chpt$iloc_end[-nrow(chpt)])
  # a damaged file is downloaded again
  writeBin(as.raw(1:10), file.path(dir, "example_chpt.parquet"))
  expect_message(download_example_data("example_chpt", dir = dir, base_url = base_url), "downloading")
  expect_error(download_example_data("nonexistent", dir = dir), "Unknown example data")
  expect_error(download_example_data("example_chpt", dir = dir, overwrite = TRUE,
                                     base_url = "file:///nonexistent/folder", quiet = TRUE), "failed")
})

test_that("download_example_data downloads from GitHub", {
  skip_if_not(identical(Sys.getenv("DISSECT_TEST_DOWNLOAD"), "true"), "DISSECT_TEST_DOWNLOAD not set")
  dir <- tempfile("dissect-data-")
  on.exit(unlink(dir, recursive = TRUE))
  path <- download_example_data("example_chpt", dir = dir, quiet = TRUE)
  expect_identical(unname(tools::md5sum(path)), example_data_files$md5[2])
})
