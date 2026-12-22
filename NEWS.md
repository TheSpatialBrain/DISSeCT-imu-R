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
