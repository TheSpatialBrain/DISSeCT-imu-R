# Tests of the skeletons (R/skeleton.R) and plotting helpers (R/plotting.R).
#
# fixtures/skeleton_*: outputs of skeleton.py, from
# dev/make_skeleton_reference.py.

read_pose <- function() {
  utils::read.csv(test_path("fixtures", "skeleton_pose.csv.gz"), colClasses = c(chunk = "character"))
}

test_that("center_pose matches the Python implementation", {
  pose <- read_pose()
  ref <- utils::read.csv(test_path("fixtures", "skeleton_reference.csv.gz"), colClasses = "numeric")
  coords <- grep("_[xyz]$", names(pose), value = TRUE)
  last <- center_pose(pose, how = "last")
  middle <- center_pose(pose, how = "middle")
  expect_equal(unname(as.matrix(last[coords])), unname(as.matrix(ref[paste0(coords, "_last")])), tolerance = 1e-12)
  expect_equal(unname(as.matrix(middle[coords])), unname(as.matrix(ref[paste0(coords, "_middle")])), tolerance = 1e-12)
  expect_identical(last$chunk, pose$chunk)  # other columns kept
  # the reference frame: tail base above the origin, tail base-neck axis towards +x
  expect_lt(max(abs(c(last$tailBase_x[15], last$tailBase_y[15], last$neck_y[15]))), 1e-15)
  expect_gt(last$neck_x[15], 0)
  expect_identical(center_pose(pose, how = 15), last)
  expect_lt(abs(center_pose(pose)$tailBase_x[1]), 1e-15)
  expect_error(center_pose(pose, how = "nope"), "first")
})

test_that("bodyparts, points and skeleton", {
  pose <- read_pose()
  bps <- bodyparts_from_scheme(SCHEME)
  expect_identical(bps, c("snout", "earBaseR", "earBaseL", "neck", "forePawR", "forePawL", "middleSpine",
                          "tailBase", "tailMiddle", "tailTip", "hindPawR", "hindPawL"))
  P <- get_points(pose[1, ], bps)
  expect_identical(dim(P), c(12L, 3L))
  expect_equal(unname(P["neck", ]), c(pose$neck_x[1], pose$neck_y[1], pose$neck_z[1]))
  S <- get_skeleton(pose[1, ])
  expect_identical(dim(S), c(14L, 2L, 3L))
  expect_equal(unname(S["neck-middleSpine", "end", ]), unname(P["middleSpine", ]))
  expect_identical(get_points(unlist(pose[1, -(1:2)]), bps), P)
  expect_identical(bodyparts_from_scheme(list(c("a", "b"), c("b", "c"))), c("a", "b", "c"))
  expect_error(get_points(pose[1, ], "tail"), "Missing columns")
  expect_identical(translate_pose(pose, z = 1)$snout_z, pose$snout_z + 1)
})

test_that("skeleton_colors samples the colormaps as seaborn", {
  expect_identical(skeleton_colors("autumn_r"), grDevices::rgb(1, 1 - (1:6) / 7, 0))
  expect_identical(rev(skeleton_colors("winter")), skeleton_colors("winter_r"))
  expect_length(skeleton_colors(n = 3), 3)
})

test_that("the skeleton and window plots draw without errors", {
  pose <- read_pose()
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(new_skeleton_plot(pose))
  expect_silent(plot_skeleton(pose[1, ]))
  expect_silent(plot_skeleton_gradient(pose[2, ], colors = skeleton_colors("winter_r")))
  centered <- center_pose(pose, how = "last")
  new_skeleton_plot(centered, phi = 30)
  expect_silent(plot_skeleton_gradient_timeseries(centered, alpha_vmin = 0.01))
  imu <- as.data.frame(matrix(stats::rnorm(9 * 600), ncol = 9, dimnames = list(NULL, c(COL_ACC_G, COL_ACC_R, COL_GYR))))
  expect_silent(plot_imu_window(imu, 101:500, chpt = c(150, 300, 550)))
  expect_error(plot_imu_window(imu[, -1], 1:10), "Missing columns")
})
