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

``` console
[1] 38.91211
```

---

## 2. Change point detection

The segmentation uses the gravitational acceleration and the angular velocity, z-scored. `standardize()` computes z-scores as scikit-learn's `StandardScaler` (with the population standard deviation; R's `scale()` uses n − 1).

```R
X <- standardize(imu[c(COL_ACC_G, COL_GYR)])
dim(X)
```

``` console
[1] 700418      6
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

``` console
[1] 0.1199226
   user  system elapsed 
  6.109   0.000   6.179 
[1] 3810
[1] 198 244 300 344 457 561
```

`chpt` holds the end of each segment: its last row (1-based), which is also the start of the next segment in 0-based positions, as in Python. The last one is `nrow(imu)`.

**N.B.** The Python implementation draws another random subsample, so its `gamma` is slightly different (0.1192, against 0.1199 here): it finds 3,802 segments. With its `gamma`, the R version finds the same 3,802 change points. `randindex_adjusted()` compares two segmentations (1 if identical):

```R
chpt_python_gamma <- kernel_cpd_parallel(X, pen = 14, n_points_chunk = 18000, kernel = "rbf",
                                         min_size = 10, gamma = 0.11920939806808553)
length(chpt_python_gamma)
randindex_adjusted(chpt, chpt_python_gamma)
```

``` console
[1] 3802
[1] 0.9993438
```

The example data `example_chpt`, used in the next walkthrough, holds the segmentation of the article (Fayat et al., 2025). There, `gamma` was computed once on another recording and used for all recordings, so the change points detected here differ from it:

```R
chpt_article <- read_example_data("example_chpt")$iloc_end
length(chpt_article)
randindex_adjusted(chpt, chpt_article)
```

``` console
[1] 3294
[1] 0.9307095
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

``` console
  iloc_start iloc_end  duration   t_start     t_end
1          0      198 0.6600000 0.0000000 0.6600000
2        198      244 0.1533333 0.6600000 0.8133333
3        244      300 0.1866667 0.8133333 1.0000000
4        300      344 0.1466667 1.0000000 1.1466667
5        344      457 0.3766667 1.1466667 1.5233333
6        457      561 0.3466667 1.5233333 1.8700000
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
 0.0600  0.1833  0.3167  0.6128  0.6567 21.4867 
```

`chpt_to_label()` gives the segment of each sample:

```R
label <- chpt_to_label(chpt)
table(label)[1:5]
```

``` console
label
  1   2   3   4   5 
198  46  56  44 113 
```

Five seconds of the recording, with the change points as dashed lines:

```R
plot_imu_window(imu, 26001:27500, chpt = chpt)
```

<p align="center">
  <img src="../pictures/walkthrough1_segments.png" alt="Gravitational acceleration, residual acceleration and angular velocity over 5 s, with the change points." width="800" />
</p>

Next: [2. Features](2_features.md).
