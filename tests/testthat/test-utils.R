test_that("split_and_map splits like the Python implementation", {
  X <- data.frame(a = 1:10, b = 11:20)
  out <- split_and_map(X, c(4, 7), function(s) s$a)
  expect_identical(out, list(1:4, 5:7, 8:10))
  expect_identical(split_and_map(1:10, c(4, 7), length), list(4L, 3L, 3L))
  m <- matrix(1:20, ncol = 2)
  expect_equal(split_and_map(m, 5, colSums), list(c(15, 65), c(40, 90)))
  expect_identical(split_and_map(X, integer(0), nrow), list(10L))
  expect_identical(split_and_map(X, c(4, 7), function(s, k) sum(s$a) * k, k = 2), list(20, 36, 54))
  expect_error(split_and_map(X, c(7, 4), nrow), "increasing")
  expect_error(split_and_map(X, 10, nrow), "between 1")
})

test_that("split_and_map gives the same results on several cores", {
  skip_on_cran()
  X <- data.frame(a = 1:100)
  idx <- seq(10, 90, by = 10)
  expect_identical(split_and_map(X, idx, function(s) sum(s$a), cores = 2),
                   split_and_map(X, idx, function(s) sum(s$a)))
})

test_that("chpt_to_label", {
  expect_identical(chpt_to_label(c(4, 10)), c(rep(1L, 4), rep(2L, 6)))
  expect_length(chpt_to_label(c(3, 5, 9)), 9)
})
