# 1. Change point detection

The second step of the pipeline cuts the recording into segments of homogeneous movement, by kernel change point detection: a port of the code of [Charles Truong](https://charles.doffy.net/) (see [this review](https://doi.org/10.1016/j.sigpro.2019.107299) and the [ruptures package](https://centre-borelli.github.io/ruptures-docs/)). With the same data and parameters, it gives the same change points as the Python implementation.

This walkthrough follows the Python notebook `notebooks/01_changepoint.ipynb` of [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python).

---

## 1. Data

The preprocessed example recording (see [walkthrough 0](0_attitude_estimation.md)): 39 min at 300 Hz.

```R
library(dissect)
imu <- read_example_data("example_imu")
nrow(imu) / SR / 60  # duration, in min
```

---

## 2. Change point detection

The segmentation uses the gravitational acceleration and the angular velocity, z-scored. `standardize()` computes z-scores as scikit-learn's `StandardScaler` (with the population standard deviation; R's `scale()` uses n − 1).

```R
X <- standardize(imu[c(COL_ACC_G, COL_GYR)])
dim(X)
```

The detection uses a Gaussian (`"rbf"`) kernel, whose bandwidth `gamma` is estimated by `approximate_gamma()` with the median heuristic on a random subsample of 10,000 samples. Its `seed` makes the estimate reproducible. The penalty `pen` sets how many change points are detected (the larger, the fewer), and `min_size` the minimum length of a segment, in samples. `kernel_cpd_parallel()` processes the recording in chunks of `n_points_chunk` samples, optionally on several cores (`cores`).

```R
gamma <- approximate_gamma(X, seed = 0)
gamma
system.time(
  chpt <- kernel_cpd_parallel(X, pen = 14, n_points_chunk = 18000, kernel = "rbf",
                              min_size = 10, gamma = gamma)
)
length(chpt)  # number of segments
head(chpt)
```

`chpt` holds the end of each segment: its last row (1-based), which is also the start of the next segment in 0-based positions, as in Python. The last one is `nrow(imu)`.

**N.B.** The Python implementation draws another random subsample, so its `gamma` is slightly different (0.1192, against 0.1199 here): it finds 3,802 segments. With its `gamma`, the R version finds the same 3,802 change points. `randindex_adjusted()` compares two segmentations (1 if identical):

```R
chpt_python_gamma <- kernel_cpd_parallel(X, pen = 14, n_points_chunk = 18000, kernel = "rbf",
                                         min_size = 10, gamma = 0.11920939806808553)
length(chpt_python_gamma)
randindex_adjusted(chpt, chpt_python_gamma)
```

The example data `example_chpt`, used in the next walkthrough, holds the segmentation of the article (Fayat et al., 2025). There, `gamma` was computed once on another recording and used for all recordings, so the change points detected here differ from it:

```R
chpt_article <- read_example_data("example_chpt")$iloc_end
length(chpt_article)
randindex_adjusted(chpt, chpt_article)
```

---

## 3. The segments

A data frame of the segments, with their start, end and duration:

```R
segments <- data.frame(iloc_start = c(0L, chpt[-length(chpt)]), iloc_end = chpt)
segments$duration <- (segments$iloc_end - segments$iloc_start) / SR  # in s
segments$t_start <- segments$iloc_start / SR
segments$t_end <- segments$iloc_end / SR
head(segments)
summary(segments$duration)
```

`chpt_to_label()` gives the segment of each sample:

```R
label <- chpt_to_label(chpt)
table(label)[1:5]
```

Five seconds of the recording, with the change points as dashed lines:

<!-- figure: walkthrough1_segments.png 1100 800 | Gravitational acceleration, residual acceleration and angular velocity over 5 s, with the change points. -->
```R
plot_imu_window(imu, 26001:27500, chpt = chpt)
```

Next: [2. Features](2_features.md).
