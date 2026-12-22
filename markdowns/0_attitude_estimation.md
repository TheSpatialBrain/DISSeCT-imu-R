# 0. Attitude estimation

The first step of the DISSeCT pipeline estimates the attitude of the head from the IMU: its orientation at each sample (quaternions), then the gravitational acceleration (the direction of gravity in the head's reference frame, which describes the tilt of the head) and the non-gravitational, or residual, acceleration. The next walkthroughs use these columns.

The attitude is estimated with the Extended Kalman Filter (EKF) of [IMU-analysis](https://github.com/TheSpatialBrain/IMU-analysis) (R package `imuAnalysis`, installed with `dissect`). Its [walkthrough 4](https://github.com/TheSpatialBrain/IMU-analysis/blob/main/analysis/R/markdowns/4_running_ahrs_filters.md) explains the attitude filters and their parameters in more detail.

This walkthrough follows the Python notebook `notebooks/00_attitude_estimation.ipynb` of [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python).

**N.B.** The offsets of the example data were already subtracted, and its axes rotated to match our head reference frame (x towards the snout, y to the left of the head, z to the top of the head). With new recordings, subtract the offsets and align the axes first, as in sections 2 and 3 of IMU-analysis' walkthrough 4.

---

## 1. Example data

`read_example_data()` downloads the example data the first time (about 190 MB in all, see the README), then reads it from a local copy. `example_imu` is a 39-minute recording of a freely moving rat at 300 Hz, already preprocessed: here we keep only the raw accelerometer (in g) and gyroscope (in degrees/s) columns, and the first five minutes.

```R
library(dissect)
library(imuAnalysis)

imu <- read_example_data("example_imu")
df <- imu[1:(5 * 60 * SR), c(COL_ACC, COL_GYR)]  # first five minutes; SR = 300 Hz
dim(df)
head(df, 3)
```

``` console
[1] 90000     6
          ax          ay        az        gx       gy       gz
1 -0.4372012  0.12442773 0.5291875 -51.78833 74.55444 15.10620
2 -0.4872500  0.11441797 0.4691289 -61.30981 59.32617 13.82446
3 -0.5939395 -0.02913672 0.4063848 -63.07983 46.93604 13.21411
```

`plot_imu_window()` plots a window of the signals (here 5 s), one panel per group of columns. The colors of the x, y and z axes are `RGB`.

```R
plot_imu_window(df, 26001:27500,
                panels = list("Acceleration (g)" = COL_ACC, "Angular velocity (deg/s)" = COL_GYR),
                ylim = list(c(-2, 2), c(-1000, 1000)))
```

<p align="center">
  <img src="../pictures/walkthrough0_raw.png" alt="Accelerometer and gyroscope signals over 5 s." width="800" />
</p>

---

## 2. Attitude estimate

The EKF of IMU-analysis takes the angular velocity in **rad/s** and the acceleration in g. We use the parameters chosen in [Fayat et al., 2021](https://doi.org/10.3390/s21186318) for head-mounted IMUs in rodents: `var_acc = 2e-3` and `var_gyr = 0.75` (see the [associated code](https://github.com/rfayat/sensors_IMU_head_tilt_rodents) for their justification).

`frame = "NED"` sets the reference of gravity to `(0, 0, 1)`, which matches the accelerometer of a level head at rest (+1 g along z). `gravity_in_sensor_frame()` then gives the direction of gravity in the head reference frame at each sample: the gravitational acceleration, in g. Subtracting it from the accelerometer gives the residual acceleration.

```R
gyr <- as.matrix(df[COL_GYR]) * pi / 180  # in rad/s
acc <- as.matrix(df[COL_ACC])             # in g
system.time(
  Q <- ekf(gyr, acc, frequency = SR, frame = "NED", var_acc = 2e-3, var_gyr = 0.75)
)
acc_G <- gravity_in_sensor_frame(Q)  # gravitational acceleration, in g
acc_R <- acc - acc_G                 # residual acceleration, in g
```

``` console
   user  system elapsed 
  0.021   0.000   0.021 
```

`ekf()` returns the quaternions in the order `(w, x, y, z)`; DISSeCT stores them in the order `(x, y, z, w)` (`COL_QUAT`), as the example data and the Python implementation.

```R
df[COL_QUAT] <- Q[, c(2, 3, 4, 1)]  # (w, x, y, z) -> (x, y, z, w)
df[COL_ACC_G] <- acc_G
df[COL_ACC_R] <- acc_R
round(head(df[c(COL_QUAT, COL_ACC_G, COL_ACC_R)], 3), 4)
```

``` console
      qx     qy      qz     qw    ax_G   ay_G   az_G   ax_R    ay_R    az_R
1 0.1087 0.3300 -0.0383 0.9369 -0.6267 0.1784 0.7586 0.1895 -0.0539 -0.2294
2 0.1084 0.3825 -0.0417 0.9166 -0.7102 0.1668 0.6839 0.2230 -0.0524 -0.2148
3 0.3222 0.1780 -0.7685 0.5233 -0.6815 0.0636 0.7290 0.0876 -0.0927 -0.3227
```

The attitude columns of the example data come from the preprocessing of the article, which used the EKF of the Python package [ahrs](https://github.com/Mayitzin/ahrs) version 0.3.0, whose measurement Jacobian is incorrect (fixed in version 0.4.0, which IMU-analysis follows): they differ from the ones computed here. The direction of gravity differs by a few degrees (`angle_between()` of IMU-analysis gives the angle between two directions, in degrees):

```R
angle <- angle_between(acc_G, as.matrix(imu[1:nrow(df), COL_ACC_G]))
round(quantile(angle, c(0.5, 0.9, 0.99)), 1)
```

``` console
 50%  90%  99% 
 5.9 14.5 26.8 
```

The next walkthroughs use the columns of the example data, to reproduce the results of the article. With your own recordings, use the columns computed as above.

The same window as above, now with the gravitational acceleration, the residual acceleration and the angular velocity: the default panels of `plot_imu_window()`.

```R
plot_imu_window(df, 26001:27500)
```

<p align="center">
  <img src="../pictures/walkthrough0_attitude.png" alt="Gravitational acceleration, residual acceleration and angular velocity over 5 s." width="800" />
</p>

Next: [1. Change point detection](1_changepoint.md).
