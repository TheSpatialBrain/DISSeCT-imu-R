# Tests of the time-frequency features (R/time_frequency.R).
#
# fixtures/wavelet_reference.json: output of WaveletComp with the settings
# of the article, from dev/make_wavelet_reference.R.

local_data <- Sys.getenv("DISSECT_DATA_DIR")

test_that("compute_cwt gives the power of WaveletComp::analyze.wavelet", {
  skip_if_not_installed("jsonlite")
  ref <- jsonlite::fromJSON(test_path("fixtures", "wavelet_reference.json"))
  w <- compute_cwt(ref$x, sr = 300, fmin = 2.5, fmax = 20, dj = 1 / 20)
  expect_equal(w$period, ref$period, tolerance = 1e-14)
  expect_equal(w$frequency, 1 / ref$period, tolerance = 1e-14)
  expect_equal(w$values[ref$keep, ], ref$power, tolerance = 1e-12)
  expect_length(w$scale, 61)
})

test_that("compute_cwt: quantities, peak frequency and checks", {
  t <- (0:2999) / 300
  x <- sin(2 * pi * 8 * t)
  w <- compute_cwt(x, quantity = "complex")
  expect_true(is.complex(w$values))
  expect_equal(compute_cwt(x)$values, Mod(w$values)^2 / rep(w$scale, each = length(x)))
  expect_equal(compute_cwt(x, quantity = "amplitude")$values, Mod(w$values) / rep(sqrt(w$scale), each = length(x)))
  expect_equal(compute_cwt(x, quantity = "modulus")$values, Mod(w$values))
  peak <- w$frequency[which.max(colMeans(Mod(w$values[500:2500, ])^2 / rep(w$scale, each = 2001)))]
  expect_lt(abs(peak - 8), 0.3)
  # the standardization makes the transform independent of the units
  expect_equal(compute_cwt(3 * x + 10)$values, compute_cwt(x)$values)
  expect_error(compute_cwt(c(x, NA)), "missing")
  expect_error(compute_cwt(x, fmin = 20, fmax = 2.5), "fmin < fmax")
})

test_that("get_linearly_spaced_cwt averages the power in the bands", {
  t <- (0:2999) / 300
  x <- sin(2 * pi * 8 * t)
  w <- compute_cwt(x)
  b <- get_linearly_spaced_cwt(x, prefix = "gx-")
  expect_identical(colnames(b), paste0("gx-", c("2.5-5.0", "5.0-7.5", "7.5-10.0", "10.0-12.5",
                                                "12.5-15.0", "15.0-17.5", "17.5-20.0")))
  sel <- w$frequency >= 7.5 & w$frequency < 10
  expect_equal(unname(b[, 3]), rowMeans(w$values[, sel]))
  expect_identical(which.max(colMeans(b)), 3L, ignore_attr = TRUE)
  expect_identical(ncol(get_linearly_spaced_cwt(x, nbins = 2)), 2L)
})

test_that("compute_feature_cwt: medians per segment, log10, channel order", {
  set.seed(2)
  imu <- as.data.frame(matrix(stats::rnorm(6 * 1200), ncol = 6, dimnames = list(NULL, c(COL_GYR, COL_ACC_R))))
  chpt <- c(300L, 700L, 1200L)
  tf <- compute_feature_cwt(imu, chpt)
  expect_identical(dim(tf), c(3L, 42L))
  expect_identical(names(tf)[c(1, 8, 22, 42)], c("gx-2.5-5.0", "gy-2.5-5.0", "ax_R-2.5-5.0", "az_R-17.5-20.0"))
  b <- get_linearly_spaced_cwt(imu$gy, prefix = "gy-")
  expect_equal(unname(unlist(tf[2, 8:14])), unname(log10(apply(b[301:700, ], 2, stats::median))))
  skip_on_cran()
  expect_identical(compute_feature_cwt(imu, chpt, cores = 2), tf)
  expect_error(compute_feature_cwt(imu, c(300, 700)), "last change point")
})

test_that("compute_feature_cwt reproduces the article's features", {
  skip_on_cran()
  skip_if(local_data == "", "DISSECT_DATA_DIR not set")
  skip_if_not(all(file.exists(file.path(local_data, c("example_imu.parquet", "features.parquet")))))
  imu <- read_example_data("example_imu", dir = local_data)
  chpt <- read_example_data("example_chpt", dir = local_data)$iloc_end
  tf <- compute_feature_cwt(imu, chpt, cores = 2)
  article <- read_example_data("features", dir = local_data)
  article <- article[sub("-[0-9]{7}-[0-9]{7}$", "", article$window_id) == "20211222_AM-RF011-00", ]
  expect_identical(nrow(article), nrow(tf))
  expect_equal(as.matrix(tf), as.matrix(article[names(tf)]), tolerance = 1e-12, ignore_attr = TRUE)
})
