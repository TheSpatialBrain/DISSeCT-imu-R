# Tests of the segmentation (R/changepoint_detection.R, src/ekcpd.cpp).
#
# fixtures/cpd_*.json, ari_reference.json: outputs of the Python
# implementation (ruptures 1.1.10, scikit-learn), from dev/make_cpd_reference.py.

fixture <- function(name) test_path("fixtures", name)
synthetic <- function() as.matrix(utils::read.csv(fixture("cpd_synthetic.csv.gz")))

test_that("kernel_cpd gives the change points of ruptures (synthetic signal)", {
  skip_if_not_installed("jsonlite")
  ref <- jsonlite::fromJSON(fixture("cpd_synthetic_bkps.json"), simplifyVector = FALSE)
  X <- synthetic()
  for (case in ref$cases) {
    bkps <- kernel_cpd(X, pen = case$pen, kernel = case$kernel, min_size = case$min_size, gamma = case$gamma)
    expect_identical(bkps, as.integer(unlist(case$bkps)),
                     info = sprintf("%s, pen %g, min_size %d", case$kernel, case$pen, case$min_size))
  }
  ch <- ref$chunked
  expect_identical(kernel_cpd_parallel(X, pen = ch$pen, n_points_chunk = ch$n_points_chunk, kernel = ch$kernel,
                                       min_size = ch$min_size, gamma = ch$gamma),
                   as.integer(unlist(ch$bkps)))
})

test_that("kernel_cpd gives the change points of ruptures (example recording)", {
  skip_if_not_installed("jsonlite")
  ref <- jsonlite::fromJSON(fixture("cpd_example_bkps.json"))
  X <- as.matrix(utils::read.csv(fixture("cpd_example_X.csv.gz")))
  expect_identical(kernel_cpd(X, pen = ref$pen, kernel = "rbf", min_size = ref$min_size, gamma = ref$gamma),
                   as.integer(ref$bkps))
})

test_that("the default gamma of kernel_cpd is the median heuristic of ruptures", {
  skip_if_not_installed("jsonlite")
  ref <- jsonlite::fromJSON(fixture("cpd_synthetic_bkps.json"), simplifyVector = FALSE)
  case <- ref$cases[[length(ref$cases)]]
  expect_null(case$gamma)
  X <- synthetic()
  d2 <- as.vector(stats::dist(X))^2
  expect_equal(1 / stats::median(d2), case$gamma_used)
  expect_identical(kernel_cpd(X, pen = case$pen, kernel = "rbf", min_size = case$min_size),
                   as.integer(unlist(case$bkps)))
})

test_that("kernel_cpd_parallel: chunks, cores and gamma", {
  X <- synthetic()
  one <- kernel_cpd_parallel(X, pen = 5, n_points_chunk = 150, kernel = "rbf", min_size = 5, gamma = 0.25)
  expect_identical(utils::tail(one, 1), nrow(X))
  expect_true(all(diff(one) > 0))
  # as in Python, the end of each chunk is not kept as a change point
  expect_identical(one, sort(unique(c(
    utils::head(kernel_cpd(X[1:150, ], pen = 5, kernel = "rbf", min_size = 5, gamma = 0.25), -1),
    150L + utils::head(kernel_cpd(X[151:300, ], pen = 5, kernel = "rbf", min_size = 5, gamma = 0.25), -1),
    300L + utils::head(kernel_cpd(X[301:450, ], pen = 5, kernel = "rbf", min_size = 5, gamma = 0.25), -1),
    450L + kernel_cpd(X[451:600, ], pen = 5, kernel = "rbf", min_size = 5, gamma = 0.25)))))
  skip_on_cran()
  expect_identical(kernel_cpd_parallel(X, pen = 5, n_points_chunk = 150, kernel = "rbf", min_size = 5,
                                       gamma = 0.25, cores = 2), one)
  # without gamma, approximate_gamma(X) is used for all the chunks
  expect_identical(kernel_cpd_parallel(X, pen = 5, n_points_chunk = 150, kernel = "rbf", min_size = 5),
                   kernel_cpd_parallel(X, pen = 5, n_points_chunk = 150, kernel = "rbf", min_size = 5,
                                       gamma = approximate_gamma(X)))
})

test_that("kernel_cpd checks its inputs", {
  X <- synthetic()
  expect_error(kernel_cpd(X, pen = 0), "positive")
  expect_error(kernel_cpd(X[1:5, ], pen = 1, min_size = 3), "Not enough samples")
  expect_error(kernel_cpd(X, pen = 1, kernel = "nope"))
  X[3, 2] <- NA
  expect_error(kernel_cpd(X, pen = 1), "missing")
  expect_identical(kernel_cpd(1:20 + 0, pen = 1e6), 20L)  # a vector is one column
})

test_that("approximate_gamma: median heuristic, subsample and random state", {
  set.seed(42)
  X <- matrix(stats::rnorm(600), ncol = 3)
  expect_equal(approximate_gamma(X), 1 / stats::median(as.vector(stats::dist(X))^2))
  expect_identical(approximate_gamma(matrix(0, 10, 2)), 1)
  set.seed(7)
  g1 <- approximate_gamma(X, n_max = 50, seed = 1)
  after <- stats::runif(1)
  set.seed(7)
  expect_identical(stats::runif(1), after)  # the session's random state is untouched
  expect_identical(approximate_gamma(X, n_max = 50, seed = 1), g1)
  expect_false(identical(approximate_gamma(X, n_max = 50, seed = 2), g1))
})

test_that("randindex_adjusted is scikit-learn's adjusted_rand_score", {
  skip_if_not_installed("jsonlite")
  ref <- jsonlite::fromJSON(fixture("ari_reference.json"), simplifyVector = FALSE)
  for (r in ref) {
    expect_equal(randindex_adjusted(unlist(r$bkps1), unlist(r$bkps2)), r$ari, tolerance = 1e-12)
  }
  expect_error(randindex_adjusted(c(4, 10), c(4, 12)), "same number")
})

test_that("standardize uses the population SD, as StandardScaler", {
  skip_if_not_installed("jsonlite")
  X <- cbind(a = c(1, 2, 3, 4), b = c(2, 2, 2, 2))
  Z <- standardize(X)
  expect_equal(unname(Z[, "a"]), (X[, 1] - 2.5) / sqrt(1.25))
  expect_equal(unname(Z[, "b"]), rep(0, 4))
  expect_equal(attr(Z, "scale"), c(a = sqrt(1.25), b = 0))
  expect_equal(unname(standardize(X, center = c(0, 0), scale = c(2, 1))[, 1]), X[, 1] / 2)
  # the example chunk was z-scored with the mean and SD of the whole recording
  ref <- jsonlite::fromJSON(fixture("cpd_example_bkps.json"))
  Xe <- as.matrix(utils::read.csv(fixture("cpd_example_X.csv.gz")))
  raw <- sweep(sweep(Xe, 2, ref$sd, "*"), 2, ref$mean, "+")
  expect_equal(unname(standardize(raw, center = ref$mean, scale = ref$sd)), unname(Xe), ignore_attr = TRUE,
               tolerance = 1e-12)
})
