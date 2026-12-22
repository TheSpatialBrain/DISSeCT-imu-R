"""Reference outputs of the clustering steps of notebook 03_clustering, for the R tests.

Run with the environment of DISSeCT-imu-python (https://github.com/TheSpatialBrain/DISSeCT-imu-python):

    cd DISSeCT-imu-python
    uv run python ../DISSeCT-imu-R/dev/make_clustering_reference.py ../DISSeCT-imu-R/tests/testthat/fixtures

Writes clustering_features.csv.gz (a synthetic feature table with planted
outliers and a putative wet-dog shake) and clustering_reference.csv.gz: the
robust-scaled features, the outliers and the PCA scores (5 components), with
the steps of the notebook.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import RobustScaler, StandardScaler

out = Path(sys.argv[1])
rng = np.random.default_rng(1)
n = 400
latent = rng.normal(size=(n, 3))
X = latent @ rng.normal(size=(3, 9)) + 0.3 * rng.normal(size=(n, 9))
features = pd.DataFrame(X, columns=[f"f{i}" for i in range(9)])
features["gyr_norm_mean"] = rng.uniform(50, 300, n)
features["gyr_energy"] = rng.uniform(1000, 10000, n)
features["duration"] = rng.uniform(0.05, 2, n)
features["constant"] = 1.0  # zero interquartile range
features.loc[17, "f3"] = 500.0  # an outlier
features.loc[[120, 250], ["gyr_norm_mean", "gyr_energy", "duration"]] = [[20000.0, 900000.0, 0.5], [20000.0, 900000.0, 1.5]]
# 120 is a putative wet-dog shake (119 and 121 excluded too), 250 too long
features.to_csv(out / "clustering_features.csv.gz", index=False, float_format="%.17g")

# Notebook 03_clustering
abs_robust = np.abs(RobustScaler().fit_transform(features.values))
is_outlier = np.any(abs_robust > 35, axis=1)
wds = is_outlier & (features.gyr_norm_mean.values > 600) & (features.gyr_energy.values > 20000) & (features.duration.values < 1)
is_outlier = is_outlier | np.append(False, wds[:-1]) | np.append(wds[1:], False)
Z = StandardScaler().fit(features[~is_outlier]).transform(features)
scores = PCA(n_components=5, random_state=42).fit(Z[~is_outlier]).transform(Z)

ref = pd.DataFrame(RobustScaler().fit_transform(features.values), columns=[f"robust_{c}" for c in features])
ref["is_outlier"] = is_outlier
for i in range(5):
    ref[f"PC{i + 1}"] = scores[:, i]
ref.to_csv(out / "clustering_reference.csv.gz", index=False, float_format="%.17g")
print(is_outlier.sum(), "outliers:", np.flatnonzero(is_outlier))
