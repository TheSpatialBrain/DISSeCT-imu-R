"""Reference outputs of the Python feature extraction, for the R tests.

Run with the environment of DISSeCT-imu-python (https://github.com/TheSpatialBrain/DISSeCT-imu-python):

    cd DISSeCT-imu-python
    uv run python ../DISSeCT-imu-R/dev/make_features_reference.py . ../DISSeCT-imu-R/tests/testthat/fixtures

Writes:
- features_imu.csv.gz: the first segments of the example recording (columns
  used by the features), and features_chpt.json their change points;
- features_reference.csv.gz: compute_feature_all() on these segments;
- features_functions.json: the other functions on small synthetic inputs.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from dissect.data_loading import COL_ACC_G, COL_ACC_R, COL_GYR, COL_QUAT
from dissect.imu_feature_extraction import (
    compute_autoregressive_coef,
    compute_basic_features,
    compute_corr,
    compute_feature_all,
    compute_ts_features,
    extract_vmf_features,
    number_crossing_m,
    tilt_from_euclidean,
)

repo, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)

# First segments of the example recording (about 3000 samples)
imu = pd.read_parquet(repo / "data" / "example_imu.parquet")
chpt = pd.read_parquet(repo / "data" / "example_chpt.parquet").iloc_end.values
chpt = chpt[chpt <= 3000]
cols = COL_GYR + COL_ACC_G + COL_ACC_R + COL_QUAT
sub = imu.iloc[: chpt[-1]][cols].reset_index(drop=True)
sub.to_csv(out / "features_imu.csv.gz", index=False, float_format="%.17g")
json.dump([int(c) for c in chpt], open(out / "features_chpt.json", "w"))
compute_feature_all(sub, chpt, sr=300.).to_csv(
    out / "features_reference.csv.gz", index=False, float_format="%.17g")

# The other functions
rng = np.random.default_rng(0)
X = pd.DataFrame(rng.normal(size=(50, 3)).cumsum(axis=0), columns=["a", "b", "c"])
X_const = X.assign(c=1.0)
V = rng.normal(size=(40, 3)) * 0.2 + [0, 0, 1]


def as_json(d):
    return {k: (None if np.isnan(v) else float(v)) for k, v in d.items()}


ref = {
    "X": X.values.tolist(),
    "X_const": X_const.values.tolist(),
    "V": V.tolist(),
    "basic": as_json(compute_basic_features(X)),
    "basic_const": as_json(compute_basic_features(X_const)),
    "corr": as_json(compute_corr(X)),
    "corr_const": as_json(compute_corr(X_const)),
    "ar": as_json(compute_autoregressive_coef(X)),
    "ar_no_intercept": as_json(compute_autoregressive_coef(X, fit_intercept=False)),
    "ts": as_json(compute_ts_features(X - X.mean())),
    "vmf": as_json(extract_vmf_features(V, prepend="attitude_")),
    "tilt": tilt_from_euclidean(V).tolist(),
    "crossings": [number_crossing_m(x) for x in
                  ([1, 0, -1, -2, 0, -1, 3], [1, 0, 1], [0, 0, 0], [-1, 0, 0, 1], [2.5])],
}
json.dump(ref, open(out / "features_functions.json", "w"))
print(len(chpt), "segments,", chpt[-1], "samples")
