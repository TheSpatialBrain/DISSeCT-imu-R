# Finding, reading and checking recordings. fixtures/batch_checks and
# fixtures/batch_reference.json are made by dev/make_batch_reference.py with
# the Python implementation: the checks and their messages are the same.

batch_reference <- function() jsonlite::read_json(test_path("fixtures", "batch_reference.json"))

test_that("column names are matched loosely, as in Python", {
  for (case in batch_reference()$match_columns) {
    found <- match_columns(unlist(case$names))
    expected <- unlist(case$found)
    expect_equal(found[order(names(found))], expected[order(names(expected))])
  }
  expect_equal(length(match_columns(c("q0", "q1", "q2", "q3", "w"))), 0)
  expect_error(match_columns(c("gx", "wx")), "two columns match 'gx': 'gx' and 'wx'")
})

test_that("check_recordings gives the same checks and messages as Python", {
  ref <- batch_reference()$checks
  folder <- test_path("fixtures", "batch_checks")
  table <- check_recordings(find_files(folder, "csv"), folder)
  expect_equal(table$recording, unlist(ref$recording))
  expect_equal(table$ok, unlist(ref$ok))
  expect_equal(table$problem, unlist(ref$problem))
  expect_equal(table$samples, unlist(ref$samples))
  ok <- table$ok
  expect_equal(table$sr[ok], unlist(ref$sr[ok]), tolerance = 1e-9)
  expect_equal(table$quaternions, unlist(ref$quaternions))
  expect_equal(common_rate(table), 100, tolerance = 1e-9)
})

test_that("each file type is read, with its columns standardized", {
  csv <- test_path("fixtures", "batch_checks", "with_q.csv")
  table <- utils::read.csv(csv, check.names = FALSE)
  folder <- temp_folder()
  utils::write.table(table, file.path(folder, "a.txt"), sep = "\t", row.names = FALSE)
  utils::write.table(table, file.path(folder, "a.dat"), sep = " ", row.names = FALSE, quote = FALSE)
  utils::write.table(table, file.path(folder, "a.csv"), sep = ";", row.names = FALSE)
  saveRDS(table, file.path(folder, "a.rds"))
  saveRDS(as.list(table), file.path(folder, "list.rds"))
  saveRDS(as.matrix(table), file.path(folder, "matrix.rds"))
  file.copy(test_path("fixtures", "batch", "rec_a.parquet"), file.path(folder, "a.parquet"))
  expected <- standardize_recording(table)
  expect_equal(names(expected), c("time", COL_ACC, COL_GYR, COL_ACC_G, COL_ACC_R, COL_QUAT))
  expect_equal(expected$ax_R, table$ax - table$ax_G)
  for (name in c("a.txt", "a.dat", "a.csv", "a.rds", "list.rds", "matrix.rds")) {
    expect_equal(read_recording(file.path(folder, name)), expected, info = name)
  }
  expect_equal(nrow(read_recording(file.path(folder, "a.parquet"))), 2400)
  saveRDS(unname(as.matrix(table)), file.path(folder, "bare.rds"))
  expect_error(read_recording(file.path(folder, "bare.rds")), "not a table with named columns")
  expect_equal(basename(find_files(folder, "rds")), c("a.rds", "bare.rds", "list.rds", "matrix.rds"))
  expect_equal(basename(find_files(folder, "txt")), c("a.dat", "a.txt"))
})

test_that("find_files searches the subfolders, in the order of Python", {
  folder <- temp_folder()
  for (name in c("a.csv", "sub/b.CSV", "sub/deeper/c.csv", "d.txt", "a-b.csv", "sub/e.parquet")) {
    dir.create(dirname(file.path(folder, name)), recursive = TRUE, showWarnings = FALSE)
    file.create(file.path(folder, name))
  }
  found <- substring(find_files(folder, "csv"), nchar(folder) + 2)
  expect_equal(found, c("a-b.csv", "a.csv", "sub/b.CSV", "sub/deeper/c.csv"))
})

test_that("quaternions are checked against the gravitational acceleration", {
  imu <- read_recording(test_path("fixtures", "batch", "rec_a.parquet"))
  ref <- batch_reference()$batch
  expect_equal(stats::median(gravity_angle(imu)), ref$gravity_angle_median, tolerance = 1e-6)
  expect_lt(check_quaternions(imu), 1e-4)
  flipped <- imu
  flipped[, c("qx", "qy", "qz")] <- -flipped[, c("qx", "qy", "qz")]
  expect_error(check_quaternions(flipped), "disagree with the gravitational")
  partial <- imu[, setdiff(names(imu), "qw")]
  expect_error(standardize_recording(partial), "incomplete quaternions: qw missing \\(found qx, qy, qz\\)")
})

test_that("sampling_rate rejects irregular time", {
  expect_equal(sampling_rate(seq(0, 1, by = 0.01)), 100, tolerance = 1e-9)
  expect_error(sampling_rate(c(0, 0.01, 0.005)), "does not always increase")
  expect_error(sampling_rate(c(0, 0.01, 0.02, 0.05)), "gap in the time: 0.03 s at t = 0.02 s")
  expect_error(sampling_rate(1), "fewer than 2 samples")
})
