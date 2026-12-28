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

expect_same_checks <- function(table, ref) {
  for (column in c("recording", "part", "ok", "problem", "samples", "time_from", "filled", "quaternions",
                   "gravity_from_quaternions")) {
    expect_equal(table[[column]], unlist(ref[[column]]), info = column)
  }
  ok <- table$ok
  expect_equal(table$sr[ok], unlist(ref$sr[ok]), tolerance = 1e-9)
}

test_that("check_recordings gives the same checks and messages as Python", {
  folder <- test_path("fixtures", "batch_checks")
  table <- check_recordings(find_files(folder, "csv"), folder)
  expect_same_checks(table, batch_reference()$checks)
  expect_equal(common_rate(table), 100, tolerance = 1e-9)
  # with a sampling rate for the files without a time column
  table <- check_recordings(find_files(folder, "csv"), folder, sr = 100)
  expect_same_checks(table, batch_reference()$checks_sr)
})

test_that("a file without time nor gravity is read as in Python, lost samples filled", {
  path <- test_path("fixtures", "batch_checks", "counter.csv")
  expect_error(read_recording(path), "missing columns: time \\(or give the sampling rate\\)")
  imu <- read_recording(path, sr = 100)
  expected <- utils::read.csv(test_path("fixtures", "batch_counter_read.csv.gz"))
  expect_equal(attr(imu, "time_from"), "counter")
  expect_equal(attr(imu, "filled"), 4L)
  expect_true(attr(imu, "gravity_from_quaternions"))
  expect_equal(attr(imu, "parts"), 1L)
  expect_equal(names(imu), names(expected))
  others <- setdiff(names(imu), COL_QUAT)
  expect_equal(imu[, others], expected[, others], tolerance = 1e-12)
  # the same rotations (a quaternion or its opposite; the file has 8 digits)
  unit <- function(q) q / sqrt(rowSums(q^2))
  d <- abs(rowSums(unit(as.matrix(imu[, COL_QUAT])) * unit(as.matrix(expected[, COL_QUAT]))))
  expect_equal(d, rep(1, nrow(imu)), tolerance = 1e-12)
})

test_that("fill_gaps interpolates up to max_fill missing samples", {
  imu <- data.frame(time = c(0, 1, 2, 4, 5, 8) / 100, gx = c(0, 1, 2, 4, 5, 8))
  res <- fill_gaps(imu)
  expect_equal(res$filled, 3L)
  expect_equal(res$imu$gx, 0:8)
  expect_equal(res$imu$time, (0:8) / 100)
  expect_error(fill_gaps(imu, max_fill = 1), "2 missing samples, at most 1 filled")
  expect_equal(fill_gaps(imu[1:3, ])$filled, 0L)
  # quaternions along the shortest rotation: half way between 0 and 90 degrees about z
  q <- data.frame(time = c(0, 2) / 100, qx = 0, qy = 0, qz = c(0, -sin(pi / 4)), qw = c(1, -cos(pi / 4)))
  half <- fill_gaps(q, period = 0.01)$imu[2, COL_QUAT]
  expect_equal(abs(unlist(half)), c(0, 0, sin(pi / 8), cos(pi / 8)), ignore_attr = TRUE)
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
  expect_equal(names(expected), c("time", COL_ACC, COL_GYR, COL_ACC_G, COL_ACC_R, COL_QUAT, "row", "part"))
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


test_that("a long gap splits a recording into parts, as in Python", {
  path <- test_path("fixtures", "batch_checks", "gap.csv")
  expect_error(read_recording(path, split = FALSE), "10 missing samples, at most 5 filled")
  imu <- read_recording(path)
  expect_equal(attr(imu, "parts"), 2L)
  expect_equal(as.vector(table(imu$part)), c(100L, 190L))
  two <- read_recording(path, part = 2)
  expect_equal(nrow(two), 190L)
  expect_equal(two$row[1], 100)
  ref <- jsonlite::read_json(test_path("fixtures", "batch_reference.json"))$split
  folder <- test_path("fixtures", "batch_checks")
  checks <- check_recordings(find_files(folder, "csv"), folder, sr = 100)
  gap <- checks[startsWith(checks$recording, "gap"), ]
  model <- lapply(ref$model[c("mean", "std", "gamma")], unlist)
  seg <- segment_recordings(gap$path, model, pen = 5, min_size = 10, n_points_chunk = 1000,
                            read_options = list(sr = 100), parts = gap$part, return_positions = TRUE)
  expect_equal(seg$chpts, lapply(ref$chpts, function(x) as.integer(unlist(x))))
  for (k in 1:2) {
    expect_equal(seg$positions[[k]]$row_start, unlist(ref$positions[[k]]$row_start))
    expect_equal(seg$positions[[k]]$row_end, unlist(ref$positions[[k]]$row_end))
  }
  segments <- segments_table(gap$recording, seg$chpts, 100, seg$positions)
  expect_equal(unique(segments$recording), c("gap-part1", "gap-part2"))
  expect_equal(sum(segments$edge), 3)  # part 1 is one segment, both first and last
})

test_that("file_positions gives the rows and counter of the file, as in Python", {
  imu <- read_recording(test_path("fixtures", "batch_checks", "counter.csv"), sr = 100)
  ref <- jsonlite::read_json(test_path("fixtures", "batch_reference.json"))$counter_positions
  pos <- file_positions(imu, c(50, 100, 101, 102, nrow(imu)))
  for (column in names(ref)) expect_equal(pos[[column]], unlist(ref[[column]]), info = column)
  small <- file_positions(data.frame(row = c(0, 1, -1, -1, 2, 3, -1, 4, 5)), c(2, 3, 7, 9))
  expect_equal(small$row_start, c(0, 2, 2, 4))
  expect_equal(small$row_end, c(2, 2, 4, 6))
})
