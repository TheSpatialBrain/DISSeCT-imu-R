# 2. Features of the segments

The third step describes each segment by 240 features: 198 kinematic features (statistics of the signals, correlations, tilt and heading of the head) and 42 time-frequency features (wavelet transform). With the segmentation of the article, they reproduce the article's features.

This walkthrough follows the Python notebook `notebooks/02_features.ipynb` of [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python).

---

## 1. Data

The preprocessed example recording (see [walkthrough 0](0_attitude_estimation.md)) and the segmentation of the article (see [walkthrough 1](1_changepoint.md)).

```R
library(dissect)
imu <- read_example_data("example_imu")
chpt <- read_example_data("example_chpt")$iloc_end
length(chpt)  # number of segments
```

``` console
[1] 3294
```

---

## 2. Kinematic features

`compute_feature_all()` computes the kinematic features of each segment:

- the mean, standard deviation, minimum, maximum and quartiles of the angular velocity, of the gravitational and residual accelerations, of their gradients, and of the norms of the angular velocity and residual acceleration;
- the zero crossings of these signals, and the correlations between the axes of the residual acceleration and angular velocity;
- the tilt of the head (from the gravitational acceleration), its heading (from the quaternions, with `heading_vector()` of IMU-analysis) and its rotation around the vertical.

```R
system.time(features <- compute_feature_all(imu, chpt))
dim(features)  # one row per segment
features[1:3, 1:6]
```

``` console
   user  system elapsed 
 19.902   0.120  20.141 
[1] 3294  198
   duration duration_log10   gx_mean     gy_mean   gz_mean  ax_G_mean
1 0.6600000     -0.1804561 -6.283847   -7.425790  8.337618 -0.8581514
2 0.1533333     -0.8143634  9.501582 -472.663548 34.122633 -0.1915611
3 0.1866667     -0.7289332 17.908914    5.161285 15.580314  0.4980226
```

`cores` shares the work between several cores. The functions that compute each group of features (`compute_basic_features()`, `compute_tilt_features()`, ...) can also be used on their own: see `?compute_feature_all` and `?segment_features`.

---

## 3. Time-frequency features

The time-frequency features use a continuous wavelet transform (Morlet wavelet), computed by `compute_cwt()`. Here, its modulus |W| over 5 s of the angular velocity around y, between 1 and 20 Hz (computed on one minute of the signal around them, as the transform is less precise near the ends of the signal):

```R
rows <- 20001:35000                   # one minute
shown <- 6001:7500                    # 5 s of it
w <- compute_cwt(imu$gy[rows], fmin = 1, fmax = 20, quantity = "modulus")
time <- (rows[shown[1]] - 1) / SR + (seq_along(shown) - 1) / SR
freq <- rev(w$frequency)              # increasing frequencies
modulus <- w$values[shown, rev(seq_along(w$frequency))]

layout(matrix(1:2), heights = c(1, 1.3))
par(mar = c(0.5, 4.5, 2, 1))
plot(time, imu$gy[rows][shown], type = "l", xaxs = "i", xaxt = "n", ylim = c(-600, 600),
     ylab = "gy (deg/s)", main = "Angular velocity around y")
par(mar = c(4, 4.5, 2, 1))
image(time, seq_along(freq), modulus, col = hcl.colors(100, "Inferno"), yaxt = "n", useRaster = TRUE,
      xlab = "Time (s)", ylab = "Frequency (Hz)", main = "Modulus of the wavelet transform, 1-20 Hz")
ticks <- seq(1, length(freq), by = 10)
axis(2, at = ticks, labels = round(freq[ticks], 1), las = 1)
```

<p align="center">
  <img src="../pictures/walkthrough2_cwt.png" alt="Angular velocity around y over 5 s, and the modulus of its wavelet transform between 1 and 20 Hz." width="800" />
</p>

`compute_feature_cwt()` computes the 42 features of the article: for each channel of the angular velocity and residual acceleration, the wavelet power of the whole recording averaged in 7 bands of 2.5 Hz between 2.5 and 20 Hz (`get_linearly_spaced_cwt()`), its median over each segment, then its log10. It takes about a minute, and about 1 GB of memory per channel; `cores` processes the channels in parallel.

```R
system.time(features_tf <- compute_feature_cwt(imu, chpt))
dim(features_tf)
round(features_tf[1:3, 1:4], 3)
```

``` console
   user  system elapsed 
 61.807   1.737  63.964 
[1] 3294   42
  gx-2.5-5.0 gx-5.0-7.5 gx-7.5-10.0 gx-10.0-12.5
1      0.297      0.382       0.293        0.052
2      0.662      1.349       1.390        1.325
3      0.735      1.605       1.534        1.329
```

**N.B.** The article computed these features with the R package [WaveletComp](https://CRAN.R-project.org/package=WaveletComp): `compute_cwt()` is an independent implementation of the same transform, which reproduces them. The Python implementation uses another transform (ssqueezepy), so its values differ.

---

## 4. Comparison with the article

The features of the article are in the example data `features`, for several recordings: the example recording is `20211222_AM-RF011-00`.

```R
article <- read_example_data("features")
article <- article[startsWith(article$window_id, "20211222_AM-RF011-00"), ]
all_features <- cbind(features, features_tf)
dim(all_features)
same <- sapply(names(all_features), function(col) {
  isTRUE(all.equal(all_features[[col]], article[[col]], tolerance = 1e-10))
})
sum(same)          # features identical to the article's
names(which(!same))
```

``` console
[1] 3294  240
[1] 237
[1] "gx_zerocrossing" "gy_zerocrossing" "gz_zerocrossing"
```

The zero crossings of the angular velocity differ from the article's in a few percent of the segments: the article counted a passage through exactly 0 upwards but not downwards, and the gyroscope data, being quantized, is often exactly 0 (see `?number_crossing_m`).

```R
round(sapply(names(which(!same)), function(col) mean(all_features[[col]] != article[[col]])), 3)
```

``` console
gx_zerocrossing gy_zerocrossing gz_zerocrossing 
          0.045           0.026           0.038 
```

Next: [3. Clustering](3_clustering.md).
