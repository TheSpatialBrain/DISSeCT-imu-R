# 6. DISSeCT on a batch of recordings

Walkthroughs 1 to 3 run the pipeline on one recording. This one runs it on a folder of recordings, with one model for all of them, as in the article:

1. `check_recordings()` checks the files of a folder (and its subfolders).
2. `fit_shared_model()` computes one segmentation model over all the accepted recordings (z-scores and kernel bandwidth), `segment_recordings()` segments each recording with it, and `compute_features_recordings()` computes the features of the segments.
3. `assign_to_article()` puts the segments in the clusters of the article (or `cluster_segments()` fits a new mixture).

This walkthrough follows the Python notebook `notebooks/06_batch.ipynb` of [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python), and gives the same results.

**What a recording must contain.** One table per file (CSV, text, Parquet or `.rds`), one row per sample, with these columns:

| Columns | Content | Other accepted names |
| --- | --- | --- |
| `time` | time, in s (or the sampling rate given) | `t`, `timestamp` |
| `ax`, `ay`, `az` | acceleration, in g | |
| `gx`, `gy`, `gz` | angular velocity, in degrees/s | `wx`, `wy`, `wz` |
| `aGx`, `aGy`, `aGz` | gravitational acceleration, in g (or computed from the quaternions) | `ax_G`, `ay_G`, `az_G` |
| `qw`, `qx`, `qy`, `qz` | attitude quaternions, optional (`qw` the scalar part) | `quat_w`, ..., `quaternion_w`, ... |

Names are matched loosely: upper or lower case, with or without `_`, `-` or `.` (`aG_x`, `AG-X` and `a_g_x` all work). The attitude (gravitational acceleration, and quaternions if any) must be estimated beforehand, with the calibration of the sensor: see [walkthrough 0](0_attitude_estimation.md) and IMU-analysis. The quaternions must rotate the frame of the head into the Earth frame (z up), as those of the example data.

Without quaternions, the 6 heading features (`HEADING_FEATURES`) cannot be computed; the 192 other kinematic features can, and the 42 time-frequency features.

**Without a time column**, give the sampling rate (`sr = 300`, in `check_recordings()` and `process_folder()`): the time is then built from a sample counter (`counter`, `count`, `sample_index`...) if there is one, which shows the samples lost, or from the row number. This is the case of the CSV files of the EBRAINS dataset of the article ([10.25493/8ATR-V87](https://doi.org/10.25493/8ATR-V87)), which have a counter, the accelerometer, the gyroscope and the quaternions. **Missing samples** (a time or counter step of more than one sample) are filled, up to `max_fill` in a row (5 by default): the signals are interpolated linearly, the quaternions along the shortest rotation; a longer gap rejects the file. **Without gravitational acceleration columns**, it is computed from the quaternions, as in the example data. The table of `check_recordings()` tells, for each file, where its time comes from (`time_from`), how many samples were filled (`filled`) and whether the gravitational acceleration was computed (`gravity_from_quaternions`).

---

## 1. A folder of recordings

As an example, the example recording (39 min) is written as two recordings of about 20 min, in a temporary folder, with a time column. A third file, without its time column, will be rejected.

```R
library(dissect)
imu <- read_example_data("example_imu")
table <- cbind(time = (seq_len(nrow(imu)) - 1) / SR, imu[, c(COL_ACC, COL_GYR, COL_ACC_G, COL_QUAT)])

folder <- file.path(tempdir(), "recordings")
dir.create(file.path(folder, "session2"), recursive = TRUE, showWarnings = FALSE)
half <- nrow(table) %/% 2
nanoparquet::write_parquet(table[1:half, ], file.path(folder, "part1.parquet"))
# Another spelling of the column names, as another software could write them
part2 <- table[(half + 1):nrow(table), ]
names(part2) <- c("Time", COL_ACC, "w_x", "w_y", "w_z", "aG_x", "aG_y", "aG_z", COL_QUAT)
nanoparquet::write_parquet(part2, file.path(folder, "session2", "part2.parquet"))
nanoparquet::write_parquet(table[1:1000, -1], file.path(folder, "no_time.parquet"))
substring(find_files(folder, "parquet"), nchar(folder) + 2)
```

``` console
[1] "no_time.parquet"        "part1.parquet"          "session2/part2.parquet"
```

---

## 2. Checking the recordings

`check_recordings()` gives one row per file. A file is rejected if it cannot be read, lacks a column, has missing values, has a time that does not always increase or has gaps, has a gravitational acceleration far from 1 g, has quaternions that are incomplete, not of unit norm or that disagree with its gravitational acceleration, or has a sampling rate more than 1% away from the others'.

```R
recordings <- check_recordings(find_files(folder, "parquet"), folder)
recordings[, names(recordings) != "path"]
```

``` console
       recording    ok samples duration_s  sr time_from filled quaternions
1        no_time FALSE       0         NA  NA                0       FALSE
2          part1  TRUE  350209   1167.363 300      time      0        TRUE
3 session2/part2  TRUE  350209   1167.363 300      time      0        TRUE
  gravity_from_quaternions                                           problem
1                    FALSE missing columns: time (or give the sampling rate)
2                    FALSE                                                  
3                    FALSE                                                  
```

```R
ok <- recordings[recordings$ok, ]
sr <- common_rate(recordings)
sprintf("%d recordings accepted, %.1f min at %g Hz", nrow(ok), sum(ok$duration_s) / 60, sr)
```

``` console
[1] "2 recordings accepted, 38.9 min at 300 Hz"
```

---

## 3. One segmentation model for all the recordings

The means and standard deviations of the gravitational acceleration and angular velocity, and the bandwidth of the Gaussian kernel (gamma, median heuristic on 10,000 samples drawn over all the recordings), are computed once. The random samples differ from those of the Python implementation, so gamma differs a little from the notebook's (0.1170 there, 0.1218 here: a 10,000-sample estimate varies by a few percent), and the segmentation slightly (3,840 segments here, 3,762 in the notebook); the means and standard deviations are the same. Both are close to the article's gamma (0.1192, walkthrough 1). To reproduce a segmentation of the Python implementation exactly, use its model.

```R
model <- fit_shared_model(ok$path)
model$gamma
```

``` console
[1] 0.1218007
```

Each recording is then segmented with this model (the parameters of walkthrough 1: penalty 14, segments of at least 10 samples, chunks of 18,000 samples). The chunks of all the recordings are processed together, on `cores` cores. The first and last segments of each recording are cut by its limits: they are marked `edge`, and get no features.

```R
cores <- max(1, parallel::detectCores() - 1)
chpts <- segment_recordings(ok$path, model, cores = cores)
segments <- segments_table(ok$recording, chpts, sr)
sprintf("%d segments, %d at the edges of the recordings", nrow(segments), sum(segments$edge))
head(segments)
```

``` console
[1] "3840 segments, 4 at the edges of the recordings"
              window_id recording iloc_start iloc_end  duration  edge
1 part1-0000000-0000198     part1          0      198 0.6600000  TRUE
2 part1-0000198-0000244     part1        198      244 0.1533333 FALSE
3 part1-0000244-0000300     part1        244      300 0.1866667 FALSE
4 part1-0000300-0000344     part1        300      344 0.1466667 FALSE
5 part1-0000344-0000457     part1        344      457 0.3766667 FALSE
6 part1-0000457-0000561     part1        457      561 0.3466667 FALSE
```

---

## 4. Features

One recording per core. Both recordings have quaternions, so the 240 features of the article are computed (with `quaternions = FALSE`, 234). This takes a few minutes.

```R
features <- compute_features_recordings(ok$path, chpts, ok$recording, sr, quaternions = all(ok$quaternions),
                                        cores = cores)
dim(features)  # window_id and the features
```

``` console
[1] 3836  241
```

---

## 5. The clusters of the article

`article_model()` rebuilds the mixture of the article from its summary table, in the space of the features computed, and `assign_to_article()` places the segments with its z-scores and PCA (walkthrough 3, section 4). Outliers are judged against the article's segments.

```R
model_article <- article_model(read_example_data("features"), read_example_data("summary_table"),
                               columns = names(features)[-1])
res <- assign_to_article(features, model_article)
s <- res$summary
sprintf("%d segments in %d clusters, %d outliers", sum(!s$is_outlier),
        length(unique(s$cluster[s$cluster >= 0])), sum(s$is_outlier))
```

``` console
[1] "3787 segments in 48 clusters, 49 outliers"
```

The segmentation differs from the article's (whose model was computed on all its recordings), but many segments have the same boundaries. Their names start with the name of their recording, here `part1` or `session2/part2`: once renamed after the example recording, they can be compared with the article.

```R
article <- read_example_data("summary_table")
offset <- c(part1 = 0, "session2/part2" = half)
parts <- do.call(rbind, strsplit(s$window_id, "-(?=[0-9]+-[0-9]+$)|-(?=[0-9]+$)", perl = TRUE))
renamed <- sprintf("20211222_AM-RF011-00-%07d-%07d", as.integer(parts[, 2]) + offset[parts[, 1]],
                   as.integer(parts[, 3]) + offset[parts[, 1]])
both <- intersect(renamed, article$window_id)
same <- mean(s$cluster[match(both, renamed)] == article$cluster[match(both, article$window_id)])
sprintf("%d segments with the article's boundaries: %.1f%% in the same cluster", length(both), 100 * same)
```

``` console
[1] "1591 segments with the article's boundaries: 99.2% in the same cluster"
```

---

## All at once

`process_folder()` runs sections 2 to 4 (it computes the heading features only if every accepted recording has quaternions):

```
result <- process_folder(folder, "parquet", cores = cores)
result$recordings; result$segments; result$features
```

The clusters then come from `assign_to_article()` as above, or from a new mixture fitted on all the segments with `cluster_segments(result$features)` (a batch of recordings gives more segments than one recording, for 48 clusters in 30 dimensions).
