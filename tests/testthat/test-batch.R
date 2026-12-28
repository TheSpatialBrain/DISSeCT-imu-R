# A batch of recordings. fixtures/batch, batch_reference.json and
# batch_features*.csv.gz are made by dev/make_batch_reference.py with the
# Python implementation: the model, the change points and the features are
# the same.

batch_fixture <- function() {
  folder <- test_path("fixtures", "batch")
  ref <- jsonlite::read_json(test_path("fixtures", "batch_reference.json"))$batch
  list(folder = folder, paths = find_files(folder, "parquet"), ref = ref)
}

test_that("the recordings of the batch are checked as in Python", {
  b <- batch_fixture()
  table <- check_recordings(b$paths, b$folder)
  expect_equal(table$recording, unlist(b$ref$recordings$recording))
  expect_equal(table$quaternions, c(TRUE, FALSE))
  expect_true(all(table$ok))
})

test_that("the shared model pools the recordings, as in Python", {
  b <- batch_fixture()
  model <- fit_shared_model(b$paths, n_gamma = 1e6)  # all the samples: no random draw
  expect_equal(model$mean, unlist(b$ref$model$mean), tolerance = 1e-12)
  expect_equal(model$std, unlist(b$ref$model$std), tolerance = 1e-12)
  expect_equal(model$gamma, b$ref$model$gamma, tolerance = 1e-10)
  expect_equal(model$samples, 4200L)
  # With 1000 random samples: close, and reproducible
  small <- fit_shared_model(b$paths, n_gamma = 1000)
  expect_equal(small$gamma, model$gamma, tolerance = 0.1)
  expect_identical(fit_shared_model(b$paths, n_gamma = 1000)$gamma, small$gamma)
})

test_that("segment_recordings gives the change points of Python", {
  b <- batch_fixture()
  model <- lapply(b$ref$model[c("mean", "std", "gamma")], unlist)
  seg <- b$ref$segmentation
  for (cores in c(1, 2)) {
    chpts <- segment_recordings(b$paths, model, pen = seg$pen, min_size = seg$min_size,
                                n_points_chunk = seg$n_points_chunk, cores = cores)
    expect_equal(chpts, lapply(b$ref$chpts, function(x) as.integer(unlist(x))))
  }
  # The same as kernel_cpd_parallel on each recording
  Z <- zscore(as.matrix(read_recording(b$paths[1])[, c(COL_ACC_G, COL_GYR)]), model)
  expect_equal(chpts[[1]], kernel_cpd_parallel(Z, pen = 14, n_points_chunk = 1000, kernel = "rbf",
                                               min_size = 10, gamma = model$gamma))
  segments <- segments_table(c("rec_a", "sub/rec_b"), chpts, 300)
  expect_equal(names(segments), c("window_id", "recording", "iloc_start", "iloc_end", "duration", "edge"))
  expect_equal(sum(segments$edge), 4)
  expect_equal(segments$window_id[1:3], unlist(b$ref$window_ids))
  a <- segments[segments$recording == "rec_a", ]
  expect_true(a$edge[1] && a$edge[nrow(a)] && !any(a$edge[2:(nrow(a) - 1)]))
})

test_that("chunk_bounds joins a short last chunk, as in Python", {
  ref <- jsonlite::read_json(test_path("fixtures", "batch_reference.json"))$chunk_bounds
  for (n in names(ref)) {
    expected <- do.call(rbind, lapply(ref[[n]], unlist))
    expect_equal(unname(chunk_bounds(as.integer(n), 3000, 10)), unname(expected), info = n)
  }
})

test_that("the features of the batch are those of Python, edges left out", {
  b <- batch_fixture()
  chpts <- lapply(b$ref$chpts, function(x) as.integer(unlist(x)))
  names <- c("rec_a", "sub/rec_b")
  expected <- utils::read.csv(test_path("fixtures", "batch_features.csv.gz"), check.names = FALSE)
  features <- compute_features_recordings(b$paths, chpts, names, 300, quaternions = FALSE)
  expect_equal(names(features), names(expected))
  expect_equal(features$window_id, expected$window_id)
  expect_equal(ncol(features), 235)  # window_id and 234 features
  expect_equal(features[, -1], expected[, -1], tolerance = 1e-6)
  expected_a <- utils::read.csv(test_path("fixtures", "batch_features_a.csv.gz"), check.names = FALSE)
  features_a <- compute_features_recordings(b$paths[1], chpts[1], names[1], 300)
  expect_equal(ncol(features_a), 241)
  expect_equal(features_a[, -1], expected_a[, -1], tolerance = 1e-6)
  # in parallel, the same
  expect_equal(compute_features_recordings(b$paths, chpts, names, 300, time_frequency = FALSE,
                                           quaternions = FALSE, cores = 2),
               compute_features_recordings(b$paths, chpts, names, 300, time_frequency = FALSE,
                                           quaternions = FALSE))
})

test_that("compute_feature_without_quaternions matches compute_feature_all", {
  imu <- read_recording(test_path("fixtures", "batch", "rec_a.parquet"))
  chpt <- seq(300L, nrow(imu), by = 300L)
  full <- compute_feature_all(imu, chpt)
  without <- compute_feature_without_quaternions(imu, chpt)
  expect_equal(dim(without), c(length(chpt), 192L))
  expect_setequal(setdiff(names(full), names(without)), HEADING_FEATURES)
  expect_equal(without, full[, names(without)], tolerance = 1e-8)
  expect_error(compute_segment_features(imu, chpt, 300, FALSE, FALSE), "at least one group")
})

test_that("process_folder runs it all", {
  folder <- temp_folder()
  dir.create(file.path(folder, "sub"))
  file.copy(test_path("fixtures", "batch", "rec_a.parquet"), folder)
  file.copy(test_path("fixtures", "batch", "sub", "rec_b.parquet"), file.path(folder, "sub"))
  bad <- read_recording(test_path("fixtures", "batch", "rec_a.parquet"))
  nanoparquet::write_parquet(bad[, -1], file.path(folder, "no_time.parquet"))
  result <- process_folder(folder, "parquet", n_points_chunk = 1000, time_frequency = FALSE,
                           verbose = FALSE)
  expect_equal(result$recordings$ok, c(FALSE, TRUE, TRUE))
  expect_equal(result$read_options, list(sr = NULL, max_fill = 5, split = TRUE))
  expect_true(all(c("row_start", "row_end") %in% names(result$segments)))
  expect_equal(result$segments$row_start, result$segments$iloc_start)  # nothing filled
  expect_equal(result$sr, 300, tolerance = 1e-9)
  expect_equal(unique(result$segments$recording), c("rec_a", "sub/rec_b"))
  expect_equal(ncol(result$features), 193)  # rec_b has no quaternions: no heading
})

test_that("assign_to_article puts the segments in the clusters of a model", {
  set.seed(2)
  n <- 600
  centers <- matrix(rnorm(18, sd = 5), 3)
  group <- sample(3, n, replace = TRUE)
  features <- data.frame(centers[group, ] + matrix(rnorm(n * 6), n))
  names(features) <- paste0("f", 0:5)
  features$gyr_norm_mean <- 100 + rnorm(n)
  features$gyr_energy <- 5000 + rnorm(n)
  features$duration <- 1 + rnorm(n)
  features <- cbind(window_id = sprintf("w%03d", seq_len(n)), features)
  P <- matrix(0, n, 3, dimnames = list(NULL, c("00", "01", "02")))
  P[cbind(seq_len(n), group)] <- 1
  summary_table <- data.frame(P, is_outlier = FALSE, cluster = group - 1L, check.names = FALSE)
  model <- article_model(features, summary_table, n_components = 4)
  expect_s3_class(model, "dissect_article_model")
  expect_equal(length(model$columns), 9)
  new <- features[1:50, ]
  res <- assign_to_article(new, model)
  expect_equal(names(res$summary), c("00", "01", "02", "is_outlier", "cluster", "window_id"))
  expect_equal(res$summary$cluster, group[1:50] - 1L)
  expect_equal(res$summary$window_id, new$window_id)
  expect_equal(dim(res$Z), c(50L, 9L))
  expect_error(assign_to_article(new[, names(new) != "f0"], model), "need 9 features: 1 missing")
  fewer <- article_model(features, summary_table, columns = setdiff(names(features), "f5"),
                         n_components = 4)
  expect_false("f5" %in% fewer$columns)
  expect_gt(mean(assign_to_article(new, fewer)$summary$cluster == group[1:50] - 1L), 0.9)
})
