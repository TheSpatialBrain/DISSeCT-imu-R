test_that("column names and sampling rate are those of the Python implementation", {
  expect_identical(COL_ACC, c("ax", "ay", "az"))
  expect_identical(COL_GYR, c("gx", "gy", "gz"))
  expect_identical(COL_MAG, c("mx", "my", "mz"))
  expect_identical(COL_QUAT, c("qx", "qy", "qz", "qw"))
  expect_identical(COL_ACC_G, c("ax_G", "ay_G", "az_G"))
  expect_identical(COL_ACC_R, c("ax_R", "ay_R", "az_R"))
  expect_identical(SR, 300)
})
