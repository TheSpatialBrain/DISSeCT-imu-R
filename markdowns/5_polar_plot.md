# 5. Tilt and heading on the sphere

During a segment, the tilt of the head (the direction of gravity in the head's frame) and its heading (the direction the head points to) move on the unit sphere. This walkthrough draws them for one segment, in 3D and on a flat map of the sphere, with the functions of [IMU-analysis](https://github.com/TheSpatialBrain/IMU-analysis) (see its [walkthrough 5](https://github.com/TheSpatialBrain/IMU-analysis/blob/main/analysis/R/markdowns/5_visualizing_orientations.md) for more).

It follows the Python notebook `notebooks/05_polar_plot.ipynb` of [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python).

---

## 1. A segment

The preprocessed example recording, and the segmentation of the article.

```R
library(dissect)
library(imuAnalysis)
imu <- read_example_data("example_imu")
segments <- read_example_data("example_chpt")
head(segments, 3)
```

``` console
  iloc_start iloc_end
1          0      198
2        198      244
3        244      300
```

Segment 52 (51 in Python, which counts from 0), with 0.5 s before and after it: its boundaries are the dashed lines.

```R
seg <- 52
rows <- (segments$iloc_start[seg] + 1):segments$iloc_end[seg]  # the rows of the segment
margin <- 150
plot_imu_window(imu, (rows[1] - margin):(rows[length(rows)] + margin),
                chpt = c(segments$iloc_start[seg], segments$iloc_end[seg]),
                ylim = list(c(-1.05, 1.05), c(-1.5, 1.5), c(-750, 750)))
```

<p align="center">
  <img src="../pictures/walkthrough5_segment.png" alt="Gravitational acceleration, residual acceleration and angular velocity around segment 52, with its boundaries." width="800" />
</p>

---

## 2. Tilt and heading

The tilt is the gravitational acceleration. The heading is the direction of the IMU's x axis in the Earth frame, from the quaternions, with `heading_vector()`: it takes them in the order `(w, x, y, z)`, while DISSeCT stores `(x, y, z, w)`. Without a magnetometer, the heading is relative: `first_sample_azimuth_zero = TRUE` turns it around the vertical so that it starts at azimuth 0.

```R
tilt <- as.matrix(imu[rows, COL_ACC_G])
Q <- as.matrix(imu[rows, COL_QUAT])[, c(4, 1, 2, 3)]  # (x, y, z, w) -> (w, x, y, z)
heading <- heading_vector(Q, first_sample_azimuth_zero = TRUE)
dim(heading)
```

``` console
[1] 26  3
```

In 3D, on the unit sphere, with the x, y and z axes:

```R
par(mfrow = c(1, 2), mar = c(0, 0, 2, 0))
for (v in list(list(tilt, PURPLE, "Tilt"), list(heading, RGB[1], "Heading"))) {
  new_plot_3d(theta = 20, phi = 20, main = v[[3]])
  plot_sphere_3d(col = "black", alpha = 0.1)
  plot_xyz_3d()
  plot_gradient(v[[1]], palette = v[[2]], lwd = 2)
}
```

<p align="center">
  <img src="../pictures/walkthrough5_sphere_3d.png" alt="The tilt and the heading of the head during segment 52, on the unit sphere." width="800" />
</p>

---

## 3. On a map of the sphere

`sphere_map()` draws the sphere seen from above +z, flattened with the Lambert azimuthal equal-area projection: +z at the centre, the equator on the middle circle, −z on the outline. `plot_sphere_map()` draws paths on it.

```R
par(mar = c(1, 1, 1, 1))
sphere_map()
plot_sphere_map(tilt, col = PURPLE, lwd = 2)
plot_sphere_map(heading, col = RGB[1], lwd = 2)
legend("bottomleft", c("tilt", "heading"), col = c(PURPLE, RGB[1]), lwd = 2, bty = "n")
```

<p align="center">
  <img src="../pictures/walkthrough5_sphere_map.png" alt="The tilt and the heading of the head during segment 52, on a map of the sphere." width="600" />
</p>

The same, with colors from the start (light) to the end (dark) of the segment:

```R
par(mar = c(1, 1, 1, 1))
sphere_map()
plot_sphere_map_gradient(tilt, palette = c("#B878FF", "#4A3066"), lwd = 2)
plot_sphere_map_gradient(heading, palette = c("#FF7000", "#723100"), lwd = 2)
```

<p align="center">
  <img src="../pictures/walkthrough5_sphere_map_gradient.png" alt="The tilt and the heading of the head during segment 52, colored from start to end." width="600" />
</p>
