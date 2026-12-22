# Tests of the kinematic features (R/imu_feature_extraction.R).
#
# fixtures/features_*: outputs of the Python implementation, from
# dev/make_features_reference.py.

fixture <- function(name) test_path("fixtures", name)
# JSON null (Python NaN) -> NaN
num <- function(x) vapply(x, function(v) if (is.null(v)) NaN else as.numeric(v), numeric(1))
features_ref <- function() jsonlite::fromJSON(fixture("features_functions.json"), simplifyVector = FALSE)
as_mat <- function(rows, names = NULL) {
  m <- do.call(rbind, lapply(rows, num))
  colnames(m) <- names
  m
}

test_that("compute_feature_all gives the features of the Python implementation", {
  skip_if_not_installed("jsonlite")
  imu <- utils::read.csv(fixture("features_imu.csv.gz"))
  chpt <- unlist(jsonlite::fromJSON(fixture("features_chpt.json")))
  ref <- utils::read.csv(fixture("features_reference.csv.gz"), check.names = FALSE)
  f <- compute_feature_all(imu, chpt)
  expect_s3_class(f, "data.frame")
  expect_identical(names(f), names(ref))
  expect_identical(nrow(f), length(chpt))
  expect_equal(f, ref, tolerance = 1e-10, ignore_attr = TRUE)
  skip_on_cran()
  expect_identical(compute_feature_all(imu, chpt, cores = 2), f)
})

test_that("compute_feature_all checks its inputs", {
  imu <- utils::read.csv(fixture("features_imu.csv.gz"))
  expect_error(compute_feature_all(imu, c(100, 200)), "last change point")
  expect_error(compute_feature_all(imu[, -1], nrow(imu)), "Missing columns: gx")
})

test_that("compute_basic_features, compute_corr and compute_ts_features match Python", {
  skip_if_not_installed("jsonlite")
  ref <- features_ref()
  X <- as_mat(ref$X, c("a", "b", "c"))
  X_const <- as_mat(ref$X_const, c("a", "b", "c"))
  expect_equal(compute_basic_features(X), num(ref$basic), tolerance = 1e-12)
  expect_equal(compute_basic_features(X_const)[names(ref$basic_const)], num(ref$basic_const), tolerance = 1e-12)
  expect_equal(compute_corr(X), num(ref$corr), tolerance = 1e-12)
  expect_equal(compute_corr(X_const), num(ref$corr_const), tolerance = 1e-12)  # NaN for the constant column
  expect_equal(compute_ts_features(sweep(X, 2, colMeans(X))), num(ref$ts))
  # data frames, vectors and default names
  expect_identical(compute_corr(as.data.frame(X)), compute_corr(X))
  expect_named(compute_basic_features(1:4, compute_quartiles = FALSE, compute_higher_moments = FALSE),
               c("0_mean", "0_std", "0_min", "0_max"))
  expect_named(compute_corr(unname(X), columns = c("x", "y", "z")), c("corr_y_x", "corr_z_x", "corr_z_y"))
  expect_error(compute_corr(X, columns = c("x", "y")), "same length")
})

test_that("compute_autoregressive_coef matches LinearRegression", {
  skip_if_not_installed("jsonlite")
  ref <- features_ref()
  X <- as_mat(ref$X, c("a", "b", "c"))
  expect_equal(compute_autoregressive_coef(X), num(ref$ar), tolerance = 1e-10)
  expect_equal(compute_autoregressive_coef(X, fit_intercept = FALSE), num(ref$ar_no_intercept), tolerance = 1e-10)
})

test_that("extract_vmf_features, tilt_from_euclidean and number_crossing_m match Python", {
  skip_if_not_installed("jsonlite")
  ref <- features_ref()
  V <- as_mat(ref$V)
  expect_equal(extract_vmf_features(V, prepend = "attitude_"), num(ref$vmf), tolerance = 1e-12)
  expect_equal(unname(tilt_from_euclidean(V)), unname(as_mat(ref$tilt)), tolerance = 1e-12)
  expect_equal(tilt_from_euclidean(V, degrees = FALSE), tilt_from_euclidean(V) * pi / 180)
  crossings <- list(c(1, 0, -1, -2, 0, -1, 3), c(1, 0, 1), c(0, 0, 0), c(-1, 0, 0, 1), 2.5)
  expect_identical(vapply(crossings, number_crossing_m, integer(1)), as.integer(unlist(ref$crossings)))
  expect_identical(number_crossing_m(c(3, 1, 3, 1), m = 2), 3L)
})

test_that("rotate_vectors matches the rotation matrix of the quaternion", {
  set.seed(3)
  Q <- matrix(stats::rnorm(40), ncol = 4)
  V <- matrix(stats::rnorm(30), ncol = 3)
  R <- rotate_vectors(Q, V)
  expect_equal(sqrt(rowSums(R^2)), sqrt(rowSums(V^2)))  # rotations keep the norms
  # the x axis of the rotation is the heading vector of imuAnalysis
  expect_equal(rotate_vectors(Q, cbind(1, 0, 0)[rep(1, 10), ]),
               unname(imuAnalysis::heading_vector(Q[, c(4, 1, 2, 3)])), ignore_attr = TRUE)
  expect_equal(rotate_vectors(Q[, c(4, 1, 2, 3)], V, order = "wxyz"), R)
  expect_equal(rotate_vectors(c(0, 0, sin(pi / 4), cos(pi / 4)), c(1, 0, 0)), cbind(0, 1, 0))
  expect_error(rotate_vectors(Q, V[1:3, ]), "same number of rows")
})

test_that("the gradient is numpy.gradient", {
  X <- cbind(c(1, 2, 4, 7, 11), c(0, 0, 1, 0, 0))
  expect_equal(dissect:::.gradient(X), cbind(c(1, 1.5, 2.5, 3.5, 4), c(0, 0.5, 0, -0.5, 0)))
  expect_equal(dissect:::.gradient(X[1:2, ]), rbind(c(1, 0), c(1, 0)))
  expect_error(dissect:::.gradient(X[1, , drop = FALSE]), "At least 2")
})
