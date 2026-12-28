# dissect 0.2.0 (2026-12-28)

Adds the processing of a batch of recordings, for new data, such as the dataset of the article on EBRAINS (walkthrough 6), as `dissect.recordings` and `dissect.batch` in the Python implementation. Results of the existing functions are unchanged.

* **Recordings**: `find_files()` finds the files of a folder and its subfolders (CSV, text, Parquet, `.rds`); `match_columns()`, `standardize_recording()` and `read_recording()` match their column names loosely (time; acceleration; angular velocity `g` or `w`; gravitational acceleration `aG` or `_G`; optional quaternions `q`, `quat`, `quaternion`); `check_recordings()` checks each file: columns, missing values, a time that increases without gaps (`sampling_rate()`), a sampling rate common to all the files (`common_rate()`), a gravitational acceleration in g, quaternions complete, of unit norm and agreeing with the gravitational acceleration (`check_quaternions()`, `gravity_angle()`). The attitude is estimated beforehand.
* **Batch**: one segmentation model for all the recordings (`fit_shared_model()`, `zscore()`); change point detection of the chunks of all the recordings together (`segment_recordings()`, `chunk_bounds()`: a last chunk too short for two segments is joined to the previous one); the first and last segments of each recording marked `edge` (`segments_table()`, `window_ids()`) and left out of the features (`compute_features_recordings()`, `compute_segment_features()`); `process_folder()` runs it all.
* `compute_feature_without_quaternions()` and `compute_imu_features_gravity()`: the 192 kinematic features that need no quaternions, the same as those of `compute_feature_all()`; `HEADING_FEATURES`, the 6 that need them.
* `article_model()` and `assign_to_article()`: put new segments in the clusters of the article, its mixture rebuilt in the space of the features available.
* Walkthrough 6: the pipeline on the whole dataset of the article, downloaded from EBRAINS (32 recordings, 1.6 GB, into the cache folder of the package), with comparisons to the article's clusters.
* Recordings without a time column (such as those of the EBRAINS dataset of the article, 10.25493/8ATR-V87, which have a sample counter): with the sampling rate given (`sr`), the time is built from a counter column or from the row number. Missing samples are filled, up to `max_fill` in a row (5 by default: `fill_gaps()`, linear interpolation, slerp for the quaternions); longer gaps split the recording into parts (`<recording>-part1`...; `split = FALSE` rejects the file instead). Without gravitational acceleration columns, it is computed from the quaternions. `check_recordings()` gives one row per recording or part, with `part`, `time_from`, `filled` and `gravity_from_quaternions`; `process_folder()` and the batch functions take `sr`, `max_fill` and `split` (`read_options`) and the `parts` to read.
* Positions of the segments in the files: a recording as read keeps the `row` of each sample in the file (-1 if filled), its `counter` if any, and its `part`; `file_positions()`, `segment_recordings(..., return_positions = TRUE)` and `segments_table(..., positions)` give `row_start`, `row_end`, `counter_start` and `counter_end` of each segment. `process_folder()` gives them.
* Tests against the Python implementation (`dev/make_batch_reference.py`): the same checks and messages, model, change points and features.

# dissect 0.1.0 (2026-12-22)

First release of the R implementation of DISSeCT. It ports the Python implementation, [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python) (itself a fork of [rfayat/DISSeCT](https://github.com/rfayat/DISSeCT) by Romain Fayat), and uses the same example data.

## The pipeline

* **Example data**: `download_example_data()` and `read_example_data()` download the example data of DISSeCT-imu-python (Parquet files, checked by MD5) once, then read it from a local copy.
* **Segmentation**: `kernel_cpd()` and `kernel_cpd_parallel()`, kernel change point detection ported from ruptures (C++, BSD 2-Clause License), with `approximate_gamma()`, `standardize()`, `randindex_adjusted()` and `chpt_to_label()`.
* **Kinematic features**: `compute_feature_all()`, the 198 kinematic features of each segment, and the functions that compute each group of them.
* **Time-frequency features**: `compute_cwt()`, the Morlet wavelet transform used for the article (WaveletComp's conventions, after Torrence & Compo, 1998), `get_linearly_spaced_cwt()` and `compute_feature_cwt()`, the 42 time-frequency features.
* **Clustering**: `cluster_segments()`, with `detect_outliers()`, `fit_pca()`, `fit_gmm()` (mclust), `umap_embedding()` (uwot), and `gmm_from_probabilities()` to rebuild the mixture of the article from its probabilities.
* **Plots**: `plot_imu_window()`, and the 3D skeletons of the pose data (`new_skeleton_plot()`, `plot_skeleton_gradient()`, ...), with base graphics or rgl.
* **Walkthroughs**: six walkthroughs in `markdowns/`, one per notebook of the Python implementation.

## Agreement with the Python implementation and the article

* Segmentation: the same change points as the Python implementation, with the same parameters.
* Kinematic features: the same as the Python implementation's (to within 1e-12), and as the article's, except the gyroscope zero crossings in a few percent of the segments.
* Time-frequency features: the same as the article's (to within 1e-13), as those of DISSeCT-imu-python 0.1.0.
* Clustering: the same outliers and PCA as the Python implementation. A Gaussian mixture with 48 components depends on its starting point, so no fit reproduces the article's clusters; the article's mixture can be rebuilt from its probabilities.
