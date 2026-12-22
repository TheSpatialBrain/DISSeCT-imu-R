"""Reference outputs of the Python implementation for the segmentation tests.

Run with the environment of DISSeCT-imu-python (dissect, ruptures), from the
root of DISSeCT-imu-R:

    uv run --project ~/Git/DISSeCT-imu-python python dev/make_cpd_reference.py ~/Git/DISSeCT-imu-python

Writes tests/testthat/fixtures/:

- cpd_synthetic.csv.gz: a synthetic signal (600 samples, 3 dimensions, 5
  regimes), and cpd_synthetic_bkps.json: the change points found by
  ruptures' KernelCPD (PELT) for the three kernels and several penalties and
  minimum sizes.
- cpd_example_X.csv.gz: the first 18,000 samples of the example recording,
  standardized as in notebook 01 (gravitational acceleration and gyroscope,
  z-scored over the whole recording with StandardScaler), and
  cpd_example_bkps.json: the change points of this chunk (rbf kernel, pen 14,
  min_size 10, gamma of approximate_gamma on the whole recording), the
  gamma, and the mean and SD used for the z-scores.
- ari_reference.json: adjusted Rand indices between pairs of segmentations.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import ruptures as rpt
from sklearn.metrics import adjusted_rand_score
from sklearn.preprocessing import StandardScaler

from dissect import changepoint_detection as cpd

OUT = Path("tests/testthat/fixtures")
COLS = ["ax_G", "ay_G", "az_G", "gx", "gy", "gz"]


def main(python_repo: Path) -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    # Synthetic signal
    rng = np.random.default_rng(20261222)
    sizes = [130, 90, 160, 70, 150]
    means = rng.normal(0, 2, size=(5, 3))
    scales = rng.uniform(0.3, 1.5, size=5)
    X = np.vstack([m + s * rng.normal(size=(n, 3)) for n, m, s in zip(sizes, means, scales)])
    pd.DataFrame(X, columns=["x1", "x2", "x3"]).to_csv(OUT / "cpd_synthetic.csv.gz", index=False, float_format="%.17g")
    gamma = 0.25
    cases = []
    for kernel in ["linear", "rbf", "cosine"]:
        for pen in [1.0, 5.0, 20.0, 100.0]:
            for min_size in [2, 10, 30]:
                params = {"gamma": gamma} if kernel == "rbf" else None
                bkps = rpt.KernelCPD(kernel=kernel, min_size=min_size, params=params).fit_predict(X, pen=pen)
                cases.append({"kernel": kernel, "pen": pen, "min_size": min_size,
                              "gamma": gamma if kernel == "rbf" else None, "bkps": [int(b) for b in bkps]})
    # rbf with gamma from ruptures' median heuristic (whole signal)
    est = rpt.KernelCPD(kernel="rbf", min_size=5)
    bkps = est.fit_predict(X, pen=5.0)
    cases.append({"kernel": "rbf", "pen": 5.0, "min_size": 5, "gamma": None,
                  "gamma_used": float(est.cost.gamma), "bkps": [int(b) for b in bkps]})
    # parallel version in chunks of 200 samples
    chunked = cpd.kernelcpd_parallel(X, pen=5.0, n_points_chunk=200, kernel="rbf", min_size=5,
                                     params={"gamma": gamma}, n_jobs=1)
    (OUT / "cpd_synthetic_bkps.json").write_text(json.dumps(
        {"cases": cases, "chunked": {"pen": 5.0, "n_points_chunk": 200, "kernel": "rbf", "min_size": 5,
                                     "gamma": gamma, "bkps": [int(b) for b in chunked]}}, indent=1))

    # Example recording, first chunk of notebook 01
    imu = pd.read_parquet(python_repo / "data" / "example_imu.parquet")
    Xall = imu[COLS].to_numpy()
    scaler = StandardScaler().fit(Xall)
    X_z = scaler.transform(Xall)
    gamma = cpd.approximate_gamma(X_z, random_state=0)
    chunk = X_z[:18000]
    bkps = rpt.KernelCPD(kernel="rbf", min_size=10, params={"gamma": gamma}).fit_predict(chunk, pen=14)
    pd.DataFrame(chunk, columns=COLS).to_csv(OUT / "cpd_example_X.csv.gz", index=False, float_format="%.17g")
    (OUT / "cpd_example_bkps.json").write_text(json.dumps({
        "columns": COLS, "pen": 14, "min_size": 10, "gamma": float(gamma),
        "mean": scaler.mean_.tolist(), "sd": scaler.scale_.tolist(),
        "n_samples": len(chunk), "bkps": [int(b) for b in bkps]}, indent=1))

    # Adjusted Rand index
    pairs = [([4, 10], [4, 10]), ([4, 10], [5, 10]), ([3, 6, 10], [5, 10]), ([10], [2, 4, 6, 8, 10]),
             ([100, 250, 400, 600], [120, 250, 380, 600]), ([600], [600])]
    ari = [{"bkps1": a, "bkps2": b, "ari": float(cpd.randindex_adjusted(a, b))} for a, b in pairs]
    (OUT / "ari_reference.json").write_text(json.dumps(ari, indent=1))
    print(f"{len(cases)} synthetic cases; example chunk: {len(bkps)} segments, gamma {gamma:.6g}")


if __name__ == "__main__":
    main(Path(sys.argv[1]).expanduser())
