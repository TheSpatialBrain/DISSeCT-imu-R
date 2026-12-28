# 6. DISSeCT on a batch of recordings: the dataset of the article

Walkthroughs 1 to 3 run the pipeline on one recording. This one runs it on all the recordings of the article, as they are published on EBRAINS: *3D pose and head accelerometer-gyroscope data from freely moving rats* (Fayat & Dugué, 2025, [doi:10.25493/8ATR-V87](https://doi.org/10.25493/8ATR-V87), CC BY 4.0). Its 32 IMU recordings (4 rats, about 8.5 h at 300 Hz) are those of the article's summary table.

1. `check_recordings()` checks the files of a folder (and its subfolders).
2. `fit_shared_model()` computes one segmentation model over all the accepted recordings (z-scores and kernel bandwidth), `segment_recordings()` segments each recording with it, and `compute_features_recordings()` computes the features of the segments.
3. `assign_to_article()` puts the segments in the clusters of the article (or `cluster_segments()` fits a new mixture).

This walkthrough follows the Python notebook `notebooks/06_batch.ipynb` of [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python), and gives the same results (but for the kernel bandwidth, estimated on random samples: see section 3).

**What a recording must contain.** One table per file (CSV, text, Parquet or `.rds`), one row per sample, with these columns:

| Columns | Content | Other accepted names |
| --- | --- | --- |
| `time` | time, in s (or the sampling rate given) | `t`, `timestamp` |
| `ax`, `ay`, `az` | acceleration, in g | |
| `gx`, `gy`, `gz` | angular velocity, in degrees/s | `wx`, `wy`, `wz` |
| `aGx`, `aGy`, `aGz` | gravitational acceleration, in g (or computed from the quaternions) | `ax_G`, `ay_G`, `az_G` |
| `qw`, `qx`, `qy`, `qz` | attitude quaternions, optional (`qw` the scalar part) | `quat_w`, ..., `quaternion_w`, ... |

Names are matched loosely: upper or lower case, with or without `_`, `-` or `.` (`aG_x`, `AG-X` and `a_g_x` all work). The attitude (gravitational acceleration, or quaternions) must be estimated beforehand, with the calibration of the sensor: see [walkthrough 0](0_attitude_estimation.md) and IMU-analysis. The quaternions must rotate the frame of the head into the Earth frame (z up), as those of the example data. Without quaternions, the 6 heading features (`HEADING_FEATURES`) cannot be computed; the 192 other kinematic features can, and the 42 time-frequency features.

**Without a time column**, give the sampling rate (`sr = 300`): the time is then built from a sample counter (`counter`, `count`, `sample_index`, ...) if there is one, which shows the samples lost, or from the row number. **Missing samples** are filled, up to `max_fill` in a row (5 by default): the signals are interpolated linearly, the quaternions along the shortest rotation. **At a longer gap**, the recording is split into parts (`<recording>-part1`, `-part2`, ...), segmented separately (`split = FALSE` rejects the file instead). **Without gravitational acceleration columns**, it is computed from the quaternions.

The EBRAINS files have a counter, the accelerometer, the gyroscope and the quaternions: no time, no gravitational acceleration.

---

## 1. Downloading the recordings

The 32 CSV files (1.6 GB) are downloaded once from the EBRAINS data proxy into the cache folder of the package, and checked against the sizes of the listing. To run on part of the dataset, set `percent`: that share of the recordings is picked at random (reproducibly, with `seed`), downloaded and analysed; for instance `percent <- 25` picks 8 recordings, and the walkthrough then takes about a quarter of the time. R's random generator is not NumPy's, so the recordings picked differ from those of the notebook for the same seed. Or set `recordings` to a vector of names, such as `"20211222_AM-RF011-00"`.

```R
library(dissect)
bucket <- "https://data-proxy.ebrains.eu/api/v1/buckets/d-07cc3f2e-a924-4054-afa2-c3ca85c6f195"
percent <- 100     # share of the recordings used, picked at random (100: all of them)
seed <- 0          # seed of the random pick
recordings <- NULL # or a vector of names (then percent is not used)
folder <- file.path(tools::R_user_dir("dissect", "cache"), "ebrains")
dir.create(folder, recursive = TRUE, showWarnings = FALSE)

listing <- jsonlite::fromJSON(paste0(bucket, "?prefix=data/IMU/&limit=1000"))$objects
listing <- listing[endsWith(listing$name, ".csv"), ]
if (!is.null(recordings)) {
  listing <- listing[tools::file_path_sans_ext(basename(listing$name)) %in% recordings, ]
} else if (percent < 100) {
  set.seed(seed)
  listing <- listing[sort(sample(nrow(listing), max(1, round(nrow(listing) * percent / 100)))), ]
  message(percent, "% of the recordings, picked at random: ",
          paste(tools::file_path_sans_ext(basename(listing$name)), collapse = ", "))
}
selected <- tools::file_path_sans_ext(basename(listing$name))
options(timeout = 3600)
for (k in seq_len(nrow(listing))) {
  path <- file.path(folder, basename(listing$name[k]))
  if (!file.exists(path) || file.size(path) != listing$bytes[k]) {
    message("Downloading ", basename(path))
    utils::download.file(paste0(bucket, "/", listing$name[k]), path, mode = "wb", quiet = TRUE)
  }
  stopifnot(file.size(path) == listing$bytes[k])
}
sprintf("%d recordings, %.2f GB", nrow(listing), sum(listing$bytes) / 1e9)
utils::read.csv(file.path(folder, basename(listing$name[1])), nrows = 3)
```

---

## 2. Checking the recordings

`check_recordings()` gives one row per recording (or per part). A file is rejected if it cannot be read, lacks a column, has missing values, has a time that does not always increase, has a gravitational acceleration far from 1 g, has quaternions that are incomplete, not of unit norm or that disagree with its gravitational acceleration, or has a sampling rate more than 1% away from the others'. The time comes from the counter (`time_from`); `filled` counts the samples filled.

```R
paths <- find_files(folder, "csv")
paths <- paths[tools::file_path_sans_ext(basename(paths)) %in% selected]  # the recordings picked above
read_options <- list(sr = 300, max_fill = 5)
checks <- check_recordings(paths, folder, sr = 300, max_fill = 5)
checks[, c("recording", "part", "ok", "samples", "duration_s", "time_from", "filled", "gravity_from_quaternions")]
```

```R
ok <- checks[checks$ok, ]
sr <- common_rate(checks)
sprintf("%d recordings accepted, %.2f h at %g Hz; %d samples filled (%.2f%%), up to %.1f%% in a recording",
        nrow(ok), sum(ok$duration_s) / 3600, sr, sum(ok$filled), 100 * sum(ok$filled) / sum(ok$samples),
        100 * max(ok$filled / ok$samples))
```

Half the recordings lost almost no samples, a third about 3.5% (wireless transmission). One, `20211215_PM-RF012-00`, has a gap of 0.86 s (256 samples): it is split there into two parts.

The article used the rows of the files as recorded, without filling the lost samples: the example recording of the other walkthroughs (`read_example_data("example_imu")`) is the file `20211222_AM-RF011-00.csv`, row for row.

---

## 3. One segmentation model for all the recordings

The means and standard deviations of the gravitational acceleration and angular velocity, and the bandwidth of the Gaussian kernel (gamma, median heuristic on 10,000 samples drawn over all the recordings), are computed once, then each recording is segmented with this model (walkthrough 1's parameters: penalty 14, segments of at least 10 samples, chunks of 18,000 samples). The chunks of all the recordings are processed together, on `cores` cores. The random samples differ from those of the Python implementation, so gamma differs a little from the notebook's (a 10,000-sample estimate varies by a few percent), and so does the segmentation; the means and standard deviations are the same. To reproduce a segmentation of the Python implementation exactly, use its model. This takes a few minutes.

```R
cores <- max(1, parallel::detectCores() - 1)
model <- fit_shared_model(ok$path, read_options = read_options, parts = ok$part)
model$gamma
seg <- segment_recordings(ok$path, model, cores = cores, read_options = read_options, parts = ok$part,
                          return_positions = TRUE)
segments <- segments_table(ok$recording, seg$chpts, sr, seg$positions)
sprintf("%d segments, %d at the edges of the recordings", nrow(segments), sum(segments$edge))
head(segments)
```

`iloc_start` and `iloc_end` count the rows of each recording as read (lost samples filled). `row_start` and `row_end` are the rows of the file, and `counter_start` and `counter_end` the counter: they link each segment to the file and, through the counter, to the video frames (`exports/IMU-video_frame_correspondence_table.csv` of the dataset). The first and last segments of each recording are cut by its limits: they are marked `edge`, and get no features.

---

## 4. Features

One recording per core; all the recordings have quaternions, so the 240 features of the article are computed. This takes a while (about 25 minutes on 2 cores).

```R
features <- compute_features_recordings(ok$path, seg$chpts, ok$recording, sr, quaternions = all(ok$quaternions),
                                        cores = cores, read_options = read_options, parts = ok$part)
dim(features)  # window_id and the features
```

---

## 5. The clusters of the article

`article_model()` rebuilds the mixture of the article from its summary table, in the space of the features computed, and `assign_to_article()` places the segments with its z-scores and PCA (walkthrough 3, section 4). Outliers are judged against the article's segments.

```R
article <- read_example_data("summary_table")
model_article <- article_model(read_example_data("features"), article, columns = names(features)[-1])
res <- assign_to_article(features, model_article)
s <- res$summary
sprintf("%d segments in %d clusters, %d outliers", sum(!s$is_outlier),
        length(unique(s$cluster[s$cluster >= 0])), sum(s$is_outlier))
```

The article's segments are named after their rows in the file: `<recording>-<start>-<end>`. Named the same way from `row_start` and `row_end`, the segments found here can be compared with the article's. The segmentation differs (more segments here: see walkthrough 1), but about half of the article's segments have the same boundaries, and those almost all land in the same cluster.

```R
named <- segments[match(s$window_id, segments$window_id), ]
as_article <- sprintf("%s-%07d-%07d", sub("-part[0-9]+$", "", named$recording),
                      as.integer(named$row_start), as.integer(named$row_end))
picked <- article[sub("-[0-9]+-[0-9]+$", "", article$window_id) %in% selected, ]  # of the recordings picked
both <- as_article %in% picked$window_id
same <- mean(s$cluster[both] == picked$cluster[match(as_article[both], picked$window_id)])
sprintf("%d segments here, %d in the article; %d with the article's boundaries (%.1f%% of the article's): %.1f%% in the same cluster",
        nrow(s), nrow(picked), sum(both), 100 * sum(both) / nrow(picked), 100 * same)
```

---

## All at once

`process_folder()` runs sections 2 to 4, with the positions in the files (it computes the heading features only if every accepted recording has quaternions):

```
result <- process_folder(folder, "csv", sr = 300, cores = cores)
result$recordings; result$segments; result$features
```

The clusters then come from `assign_to_article()` as above, or from a new mixture fitted on all the segments with `cluster_segments(result$features)`.
