# 4. Skeletons in 3D

The example data includes the 3D pose of the rat, estimated from videos with [anipose](https://anipose.readthedocs.io/), during part of the recording: it shows what the animal does during a segment. This walkthrough draws skeletons from it.

It follows the Python notebook `notebooks/04_plot_skeleton.ipynb` of [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python). The plots use the 3D scenes of IMU-analysis: static plots with base graphics (default), or, with `engine = "rgl"` and the [rgl](https://cran.r-project.org/package=rgl) package installed, interactive windows.

---

## 1. Pose data

One row per video frame, with the coordinates (in m) of 12 body parts: `<bodypart>_x`, `_y` and `_z`. `counter` is the sample counter of the IMU at that frame (the example recording starts at 703455), and `chunk` and `fnum` identify the video and the frame. `SCHEME` lists the bones of the skeleton, the pairs of body parts they join.

```R
library(dissect)
pose <- read_example_data("example_pose")
dim(pose)
pose[1:3, c("chunk", "fnum", "snout_x", "snout_y", "snout_z", "counter")]
bodyparts_from_scheme(SCHEME)
```

``` console
[1] 66658    39
   chunk fnum   snout_x   snout_y     snout_z counter
1 000000    0 0.4383916 0.4970155 0.009763747  703486
2 000000    1 0.4381325 0.4976749 0.009861839  703494
3 000000    2 0.4376067 0.4984155 0.009871229  703504
 [1] "snout"       "earBaseR"    "earBaseL"    "neck"        "forePawR"   
 [6] "forePawL"    "middleSpine" "tailBase"    "tailMiddle"  "tailTip"    
[11] "hindPawR"    "hindPawL"   
```

---

## 2. One skeleton

`new_skeleton_plot()` starts a 3D scene fitted to poses, and `plot_skeleton_gradient()` draws the skeleton of one frame, with colors from the snout to the tail (`skeleton_colors()`; `plot_skeleton()` uses one color).

```R
new_skeleton_plot(pose[1, ], theta = 30, phi = 20)
plot_skeleton_gradient(pose[1, ], colors = skeleton_colors("winter_r"))
```

<p align="center">
  <img src="../pictures/walkthrough4_skeleton.png" alt="Skeleton of the rat in one frame, colored from the snout to the tail." width="800" />
</p>

---

## 3. A movement

`center_pose()` translates and rotates poses so that, in a reference frame (here the last one), the tail base is above the origin and the tail base-neck axis points towards +x. `plot_skeleton_gradient_timeseries()` then overlays the skeletons of successive frames, more and more opaque (after Weinreb et al., 2024, figure 6k): here 15 frames, half a second.

```R
pose_to_plot <- center_pose(pose[1001:1015, ], how = "last")
new_skeleton_plot(pose_to_plot, theta = 30, phi = 30)
plot_skeleton_gradient_timeseries(pose_to_plot, colors = skeleton_colors("winter_r"), alpha_vmin = 0.01)
```

<p align="center">
  <img src="../pictures/walkthrough4_movement.png" alt="Skeletons of 15 successive frames, overlaid, the last one opaque." width="800" />
</p>

In an interactive rgl window, which can be turned with the mouse:

```R
if (requireNamespace("rgl", quietly = TRUE)) {
  new_skeleton_plot(pose_to_plot, engine = "rgl")
  plot_skeleton_gradient_timeseries(pose_to_plot, colors = skeleton_colors("winter_r"), alpha_vmin = 0.01)
}
```

Next: [5. Tilt and heading on the sphere](5_polar_plot.md).
