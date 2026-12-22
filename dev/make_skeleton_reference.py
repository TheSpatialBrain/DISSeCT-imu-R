"""Reference outputs of the pose transforms of skeleton.py, for the R tests.

Run with the environment of DISSeCT-imu-python (https://github.com/TheSpatialBrain/DISSeCT-imu-python):

    cd DISSeCT-imu-python
    uv run python ../DISSeCT-imu-R/dev/make_skeleton_reference.py . ../DISSeCT-imu-R/tests/testthat/fixtures

Writes skeleton_pose.csv.gz (frames 1000 to 1014 of the example pose data,
as in notebook 04_plot_skeleton) and skeleton_reference.csv.gz: these frames
centred on the last one (center_pose(how="last")) and on the middle one.
"""
import sys
from pathlib import Path

import pandas as pd

from dissect import skeleton

repo, out = Path(sys.argv[1]), Path(sys.argv[2])
pose = pd.read_parquet(repo / "data" / "example_pose.parquet").iloc[1000:1015].reset_index(drop=True)
pose.to_csv(out / "skeleton_pose.csv.gz", index=False, float_format="%.17g")
last = skeleton.center_pose(pose, how="last").add_suffix("_last")
middle = skeleton.center_pose(pose, how="middle").add_suffix("_middle")
pd.concat([last, middle], axis=1).to_csv(out / "skeleton_reference.csv.gz", index=False, float_format="%.17g")
