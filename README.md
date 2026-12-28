# DISSeCT-imu-R

<img src="pictures/logo.png" alt="DISSeCT-imu-R logo" align="right" height="300">

R implementation of DISSeCT ("Decomposition of Inertial Sequences by Segmentation and Clustering in Tandem"): behavioural mapping from a head-mounted inertial measurement unit (IMU), as described in [Fayat et al., PLoS Biology, 2025](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3003431).

> **Prefer Python?** [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python) implements the same pipeline as a Python package, `dissect`, with the same example data and one notebook per walkthrough of this repository.

The pipeline:

1. **Attitude estimation**: orientation of the head from the IMU, then its gravitational and non-gravitational acceleration, with the attitude filters of [IMU-analysis](https://github.com/TheSpatialBrain/IMU-analysis) (R package `imuAnalysis`).
2. **Segmentation** of the recording by kernel change point detection.
3. **Features** of each segment: kinematic (statistics, correlations, tilt, heading) and time-frequency (wavelet transform).
4. **Clustering** of the segments into behavioural motifs.

It is a port of the Python implementation, [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python), itself a fork of [rfayat/DISSeCT](https://github.com/rfayat/DISSeCT) by Romain Fayat. The R package is called `dissect`, as the Python one.

## Walkthroughs

Seven walkthroughs, in [`markdowns/`](markdowns), go through the pipeline on the example data, one per notebook of the Python implementation:

0. [Attitude estimation](markdowns/0_attitude_estimation.md): orientation, gravitational and residual acceleration, with the EKF of IMU-analysis.
1. [Change point detection](markdowns/1_changepoint.md): segmentation of the recording.
2. [Features](markdowns/2_features.md): the 240 features of each segment.
3. [Clustering](markdowns/3_clustering.md): outliers, PCA, Gaussian mixture, UMAP, and the clusters of the article.
4. [Skeletons in 3D](markdowns/4_plot_skeleton.md): the pose of the rat, from videos.
5. [Tilt and heading on the sphere](markdowns/5_polar_plot.md): one segment in 3D and on a map of the sphere.
6. [A batch of recordings](markdowns/6_batch.md): the whole dataset of the article, downloaded from [EBRAINS](https://doi.org/10.25493/8ATR-V87) (1.6 GB): a folder of files checked, segmented with one model, described and put in the clusters of the article.

## Your own recordings

To run DISSeCT on a folder of your recordings, see [walkthrough 6](markdowns/6_batch.md). In short, each file (CSV, text, Parquet or `.rds`, in the folder or its subfolders) is a table with one row per sample and the columns `time` (s), `ax`, `ay`, `az` (g), `gx`, `gy`, `gz` (degrees/s, or `wx`...), `aGx`, `aGy`, `aGz` (the gravitational acceleration, in g, or `ax_G`...) and optionally the quaternions `qw`, `qx`, `qy`, `qz` (the gravitational acceleration is computed from them if its columns are missing). Without a time column, give the sampling rate (`sr = 300`): the time is then built from a sample counter (`counter`...) or the row number. Missing samples are filled, up to 5 in a row (`max_fill`); at a longer gap, the recording is split into parts. The segments table gives the rows of each segment in its file, and its counter. The attitude is estimated beforehand (walkthrough 0). Then:

```r
result <- process_folder("my_recordings", "csv", cores = 4)  # sr = 300 if no time column
result$recordings  # the files, accepted or rejected, and why
result$segments    # one model segments all the recordings; edge segments marked
result$features    # 240 features per segment (234 without quaternions)
clusters <- assign_to_article(result$features,
                              article_model(read_example_data("features"), read_example_data("summary_table"),
                                            columns = names(result$features)[-1]))
```

`check_recordings()` matches the column names loosely and checks each file (columns, values, regular time, the same sampling rate for all, the quaternions against the gravitational acceleration), with the same messages as the Python implementation. `fit_shared_model()` computes the z-scores and the kernel bandwidth of the change point detection once over all the recordings, as the article did for its data; the first and last segments of each recording, cut by its limits, are left out of the features. The Python implementation reads pickles where R reads `.rds` files.

## Agreement with the Python implementation and the article

- **Segmentation:** the same change points as the Python implementation, with the same parameters.
- **Kinematic features:** the same as the Python implementation's (to within 1e-12), and as the article's, except the zero crossings of the angular velocity in a few percent of the segments.
- **Time-frequency features:** the same as the article's (to within 1e-13); the Python implementation computes another quantity.
- **Batches of recordings:** the same checks and messages, the same change points (with the same model), the same features (to within 1e-7) and the same clusters of the article as the Python implementation, on the example recording; the kernel bandwidth estimated from random samples differs by a few percent.
- **Clustering:** the same outliers and PCA as the Python implementation. A Gaussian mixture with 48 components depends on its starting point, so no fit reproduces the article's clusters; the article's mixture can be rebuilt from its probabilities.

The walkthroughs are rendered from `dev/walkthroughs/` by `dev/render_walkthroughs.R`, and the reference outputs of the tests are made by the scripts of `dev/`.

---|---|---|
| 1 | Package, example data, column names, utilities | done |
| 2 | Segmentation (kernel change point detection, ported from [ruptures](https://github.com/deepcharles/ruptures)) | done |
| 3 | Kinematic features of the segments | done |
| 4 | Time-frequency features (wavelet transform, as in the article) | done |
| 5 | Clustering (Gaussian mixture, UMAP) | done |
| 6 | 3D pose plots, and the walkthroughs (one per step of the pipeline) | to do |

Each stage is checked against the Python implementation, and the time-frequency features against the values of the article.

---

## 1. Prerequisites

Install **R** (4.1 or later; a recent version is recommended), an editor (**RStudio** or **Positron**), and a **C++ compiler**: `imuAnalysis`, which `dissect` uses, contains C++ code that is compiled when it is installed.

* **Windows**: install **R** from [CRAN for Windows](https://cran.r-project.org/bin/windows/base/), then **Rtools** from [CRAN Rtools](https://cran.r-project.org/bin/windows/Rtools/), the version matching your R version (R 4.5 and 4.6 use Rtools45), with the default options. Restart RStudio or Positron afterwards.
* **macOS**: install **R** from [CRAN for macOS](https://cran.r-project.org/bin/macosx/) (Apple Silicon `arm64` or Intel `x86_64`), then the Xcode Command Line Tools, in Terminal (click **Install** in the window that opens):
  ```bash
  xcode-select --install
  ```
* **Linux (Ubuntu / Debian)**:
  ```bash
  sudo apt-get update
  sudo apt-get install -y r-base r-base-dev
  ```

In R, `pkgbuild::has_build_tools(debug = TRUE)` (after `install.packages("pkgbuild")`) should print `TRUE`. More details, and help when it fails, are in the [installation guide of IMU-analysis](https://github.com/TheSpatialBrain/IMU-analysis/blob/main/analysis/R/README.md#1-prerequisites).

## 2. Installation

In R:

```r
install.packages("pak")  # once
pak::pak("TheSpatialBrain/DISSeCT-imu-R")
```

This installs `dissect` and the packages it needs, including `imuAnalysis` from GitHub (compiled, which takes a minute or two). If your project uses `renv`, use `renv::install("TheSpatialBrain/DISSeCT-imu-R")` then `renv::snapshot()` instead.

**Versions.** Each release has a version number and a tag (`v0.1.0`, `v0.2.0`, ...); [`NEWS.md`](NEWS.md) lists what changed. To reproduce an analysis with a given version, install that version instead of the latest code: `pak::pak("TheSpatialBrain/DISSeCT-imu-R@v0.2.0")`. `packageVersion("dissect")` gives the installed version.

To work on the package itself, clone this repository, open it in RStudio or Positron, and install it from the clone with `pak::local_install()` (or load it without installing with `devtools::load_all()`).

## 3. Example data

The example data of the article (one 39-minute recording, its segmentation and 3D pose, and the features and clustering of the article for 32 recordings) is kept, as Parquet files, in [DISSeCT-imu-python](https://github.com/TheSpatialBrain/DISSeCT-imu-python/tree/main/data): see its [description](https://github.com/TheSpatialBrain/DISSeCT-imu-python/blob/main/data/README.md). The R package downloads it, once, into a cache folder of your computer (about 195 MB in all), and checks each file:

```r
library(dissect)
download_example_data()                  # all files, once
imu  <- read_example_data("example_imu")  # 700,418 samples at 300 Hz
chpt <- read_example_data("example_chpt") # segmentation of the article
head(imu[, c(COL_ACC, COL_GYR)])
```

`read_example_data()` downloads a file first if needed. `example_data_files` lists the files, and `example_data_dir()` gives the folder (change it with `options(dissect.data_dir = "...")`). The data is always downloaded from the same version of DISSeCT-imu-python, so the results do not change under a given version of the package.

**Row positions.** As in Python, `example_chpt` gives the segments as 0-based positions: segment `i` is rows `(iloc_start + 1):iloc_end` in R. Functions taking change points, such as `split_and_map()` and `chpt_to_label()`, use the same numbers as their Python equivalents.

## 4. Segmentation

`kernel_cpd_parallel()` segments a recording as in the article (notebook `01_changepoint` of the Python implementation): kernel change point detection with a Gaussian kernel, on the standardized gravitational acceleration and angular velocity, in chunks of 18,000 samples.

```r
imu <- read_example_data("example_imu")
X <- standardize(imu[, c(COL_ACC_G, COL_GYR)])  # z-scores, as scikit-learn's StandardScaler
chpt <- kernel_cpd_parallel(X, pen = 14, n_points_chunk = 18000, kernel = "rbf", min_size = 10)
length(chpt)  # number of segments
```

The detection is a port of [ruptures](https://github.com/deepcharles/ruptures) (C++): with the same data and parameters, it gives the same change points as the Python implementation (3,802 segments on the example recording, in about 6 s). `gamma`, the bandwidth of the kernel, is estimated by `approximate_gamma()` on a random subsample, which differs from Python's: pass Python's `gamma` to reproduce its segmentation exactly. `randindex_adjusted()` compares two segmentations, and `chpt_to_label()` gives the segment of each sample.

## 5. Kinematic features

`compute_feature_all()` computes the 198 kinematic features of each segment, as in the article (notebook `02_features` of the Python implementation). These are statistics of the angular velocity, of the gravitational and residual accelerations and of their gradients, zero crossings and correlations, and features of the head's attitude: its tilt, its heading and its rotation around the vertical.

```r
chpt <- read_example_data("example_chpt")$iloc_end  # the article's segmentation
features <- compute_feature_all(imu, chpt)          # one row per segment
dim(features)  # 3294 segments, 198 features
```

On the example recording, the features match the Python implementation's to within 1e-12 (relative), and it takes about 16 s (Python: about 29 s). Use `cores` to share the work between several cores. They also match the article's (`read_example_data("features")`), except the zero crossings of the angular velocity in 3-5% of the segments. The article counted a passage through exactly 0 upwards but not downwards (see `?number_crossing_m`).

## 6. Time-frequency features

`compute_feature_cwt()` computes the article's 42 time-frequency features. For each channel of the angular velocity and residual acceleration, it averages the wavelet power of the whole recording in 7 bands of 2.5 Hz between 2.5 and 20 Hz, takes the median over each segment, then the log10.

```r
tf <- compute_feature_cwt(imu, chpt)  # 3294 segments, 42 features
all_features <- cbind(features, tf)   # the 240 features of the article
```

The article computed these features with the R package [WaveletComp](https://CRAN.R-project.org/package=WaveletComp). `compute_cwt()` is an independent implementation of the same Morlet transform, after Torrence & Compo (1998), with WaveletComp's conventions. It reproduces the article's features to within 1e-13, in about a minute for the example recording (about 1 GB of memory per channel; `cores` processes channels in parallel). The Python implementation uses ssqueezepy and averages the modulus instead of the power, so its values differ from the article's.

## 7. Clustering

`cluster_segments()` runs the article's clustering pipeline (notebook `03_clustering` of the Python implementation):

1. `detect_outliers()` flags segments far from the others (robust z-scores above 35), and the segments just before and after putative wet-dog shakes.
2. `standardize()` and `fit_pca()` compute z-scores and a PCA to 30 dimensions, fitted on the other segments.
3. `fit_gmm()` fits a Gaussian mixture with 48 components and full covariance matrices ([mclust](https://mclust-org.github.io/mclust/)), started from k-means as in scikit-learn.
4. `umap_embedding()` computes a 2D UMAP embedding ([uwot](https://github.com/jlmelville/uwot)) to look at the clusters.

```r
features <- read_example_data("features")  # the 44,322 segments of the article
res <- cluster_segments(features)          # about 6 minutes
head(res$summary)                          # laid out as read_example_data("summary_table")
plot(res$summary$umap1, res$summary$umap2, col = res$summary$cluster + 2, pch = ".")
```

Clusters are numbered from 0, and outliers are -1, as in the article's summary table. The outliers and the PCA are identical to the Python implementation's.

A mixture of 48 Gaussians in 30 dimensions has many solutions, so the partition depends on the starting point: two fits agree with an adjusted Rand index of about 0.5-0.6. This holds between the Python notebook and the article, between two seeds, and between R and either of them. `seed` makes a fit reproducible in R. To use the article's clusters instead, rebuild its mixture from the probabilities in its summary table, then assign segments to it:

```r
summary_table <- read_example_data("summary_table")
ok <- !summary_table$is_outlier
P <- as.matrix(summary_table[ok, sprintf("%02d", 0:47)])
article_gmm <- gmm_from_probabilities(res$scores[ok, ], P)
article <- cluster_segments(features, gmm = article_gmm, umap = FALSE)
mean(article$summary$cluster == summary_table$cluster)  # 0.992
```

The UMAP layout is random, so it differs from the article's, but it keeps the neighbourhoods of the segments as well.

## 8. Tests

From the folder of the repository, in R: `testthat::test_local()`. Two groups of tests need more:

* the example data from a local clone of DISSeCT-imu-python: set the environment variable `DISSECT_DATA_DIR` to its `data` folder (e.g. `Sys.setenv(DISSECT_DATA_DIR = "~/Documents/DISSeCT-imu-python/data")`);
* a real download from GitHub: `Sys.setenv(DISSECT_TEST_DOWNLOAD = "true")`.

## 9. Credits and license

DISSeCT was written by Romain Fayat (original Python implementation, [rfayat/DISSeCT](https://github.com/rfayat/DISSeCT)); this R implementation is maintained by [TheSpatialBrain](https://github.com/TheSpatialBrain). Released under the [MIT License](LICENSE.md). The change point detection is ported from [ruptures](https://github.com/deepcharles/ruptures) (BSD 2-Clause License, see `inst/THIRD_PARTY_LICENSES.md`). The clustering uses the R packages mclust (GPL >= 2) and uwot (GPL-3) as dependencies.

If you use DISSeCT, please cite: Fayat R. et al. (2025), PLoS Biology, [doi:10.1371/journal.pbio.3003431](https://doi.org/10.1371/journal.pbio.3003431).
