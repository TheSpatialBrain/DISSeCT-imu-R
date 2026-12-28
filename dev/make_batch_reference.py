"""Reference outputs of dissect.recordings and dissect.batch, for the R tests.

Run with the environment of DISSeCT-imu-python (https://github.com/TheSpatialBrain/DISSeCT-imu-python):

    cd DISSeCT-imu-python
    uv run python ../DISSeCT-imu-R/dev/make_batch_reference.py ../DISSeCT-imu-R/tests/testthat/fixtures

Writes, in the fixtures folder:

- batch/: two synthetic recordings as Parquet files (rec_a.parquet, 8 s with
  quaternions; sub/rec_b.parquet, 6 s, no quaternions, other column names),
  made with tests/helpers.py of DISSeCT-imu-python;
- batch_checks/: small CSV recordings (100 Hz), good and bad, for
  check_recordings(), without and with a sampling rate given (sr = 100):
  among them, a file laid out as those of the EBRAINS dataset of the article
  (a counter with lost samples, quaternions, no time and no gravitational
  acceleration) and a file with lost samples to fill;
- batch_counter_read.csv.gz: that EBRAINS-like file as read (sr = 100),
  missing samples filled and gravitational acceleration computed, and the
  positions in the file of a few segments of it; and the segments of
  gap.csv, split at its gap, with their positions in the file;
- batch_reference.json: the column matching of a few spellings, the checks
  of both folders, the shared model (gamma on all the samples, so that it
  does not depend on the random generator), the change points, the window
  ids and the gravity angle of rec_a;
- batch_features.csv.gz: the features of the segments of batch/ (234,
  without quaternions; and the 240 of rec_a).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from dissect import batch
from dissect import recordings as rec

sys.path.insert(0, str(Path(batch.__file__).parents[2] / "tests"))
from helpers import recording  # noqa: E402

out = Path(sys.argv[1])
SEG = {"pen": 14.0, "min_size": 10, "n_points_chunk": 1000}

# A batch of two recordings
folder = out / "batch"
(folder / "sub").mkdir(parents=True, exist_ok=True)
recording(8, seed=3, tilt=30).to_parquet(folder / "rec_a.parquet", index=False)
recording(6, seed=4, quaternions=False, tilt=20).rename(
    columns={"time": "Time", "gx": "w_x", "gy": "w_y", "gz": "w_z",
             "ax_G": "aG_x", "ay_G": "aG_y", "az_G": "aG_z"}
).to_parquet(folder / "sub" / "rec_b.parquet", index=False)

paths = rec.find_files(folder, "parquet")
table = rec.check_recordings(paths, folder)
names = table.recording.tolist()
model = batch.fit_shared_model(paths, n_gamma=10**6)  # all the samples
chpts = batch.segment_recordings(paths, model, n_jobs=1, **SEG)
features = batch.compute_features_recordings(paths, chpts, names, 300, quaternions=False, n_jobs=1)
features_a = batch.compute_features_recordings(paths[:1], chpts[:1], names[:1], 300, n_jobs=1)
features.to_csv(out / "batch_features.csv.gz", index_label="window_id", float_format="%.17g")
features_a.to_csv(out / "batch_features_a.csv.gz", index_label="window_id", float_format="%.17g")

# Small recordings to check, at 100 Hz
checks = out / "batch_checks"
checks.mkdir(exist_ok=True)
good = recording(3, sr=100, seed=5, quaternions=False)
with_q = recording(3, sr=100, seed=6, tilt=60)
gap = good.drop(index=range(100, 110))
backwards = good.copy()
backwards.loc[10, "time"] = 0
nan = good.copy()
nan.loc[5, "gy"] = np.nan
not_g = good.copy()
not_g[["ax_G", "ay_G", "az_G"]] *= 9.81
flipped = with_q.copy()
flipped[["qx", "qy", "qz"]] *= -1
scaled = with_q.copy()
scaled[["qx", "qy", "qz", "qw"]] *= 1.01
files = {
    "good": good, "with_q": with_q, "gap": gap, "backwards": backwards, "nan": nan,
    "not_g": not_g, "flipped": flipped, "scaled": scaled,
    "partial_q": with_q.drop(columns="qz"), "no_time": good.drop(columns="time"),
    "two_gx": good.assign(wx=good.gx), "short": good.iloc[:50],
    "rate": recording(3, sr=50, seed=7, quaternions=False),
    "filled": good.drop(index=[50, 51, 200]),
    "counter": with_q.drop(columns=["time", "ax_G", "ay_G", "az_G"]).assign(
        counter=np.arange(len(with_q)) + 831811).drop(index=[20, 21, 22, 150]),
}
for name, t in files.items():
    t.to_csv(checks / f"{name}.csv", index=False, float_format="%.8g")
check_table = rec.check_recordings(rec.find_files(checks, "csv"), checks)
check_table_sr = rec.check_recordings(rec.find_files(checks, "csv"), checks, sr=100)
counter_read = rec.read_recording(checks / "counter.csv", sr=100)
counter_read.to_csv(out / "batch_counter_read.csv.gz", index=False, float_format="%.17g")
# A recording split at a long gap (gap.csv: 10 samples lost), its segments and their positions
gap = check_table_sr[check_table_sr.recording.str.startswith("gap")]
gap_paths, gap_parts = gap.path.tolist(), gap.part.tolist()
gap_model = batch.fit_shared_model(gap_paths, n_gamma=10**6, read_options={"sr": 100}, parts=gap_parts)
gap_chpts, gap_positions = batch.segment_recordings(
    gap_paths, gap_model, pen=5.0, min_size=10, n_points_chunk=1000, n_jobs=1,
    read_options={"sr": 100}, parts=gap_parts, return_positions=True)
counter_positions = rec.file_positions(counter_read, [50, 100, 101, 102, len(counter_read)])

spellings = [
    ["time", "ax", "ay", "az", "gx", "gy", "gz", "aGx", "aGy", "aGz"],
    ["Time", "AX", "a_y", "a-z", "w_x", "WY", "w-z", "aG_x", "AG-Y", "a_G_z"],
    ["t", "ax", "ay", "az", "g_x", "g_y", "g_z", "ax_G", "ay-G", "AZG"],
    ["Timestamp", "a x", "a.y", "az", "gx", "gy", "gz", "ag_x", "agy", "agz",
     "quat_w", "Quaternion-X", "q_y", "QZ", "extra", "q0"],
]

reference = {
    "match_columns": [{"names": s, "found": rec.match_columns(s)} for s in spellings],
    "batch": {
        "recordings": table.drop(columns="path").to_dict("list"),
        "model": model,
        "segmentation": SEG,
        "chpts": [c.tolist() for c in chpts],
        "window_ids": batch.window_ids(names[0], chpts[0])[:3],
        "gravity_angle_median": float(np.median(rec.gravity_angle(rec.read_recording(paths[0])))),
    },
    "checks": check_table.drop(columns="path").replace({np.nan: None}).to_dict("list"),
    "checks_sr": check_table_sr.drop(columns="path").replace({np.nan: None}).to_dict("list"),
    "chunk_bounds": {f"{n}": batch.chunk_bounds(n, 3000, 10) for n in (9000, 9015, 9020, 15)},
    "split": {"model": gap_model, "chpts": [c.tolist() for c in gap_chpts],
              "positions": [p.to_dict("list") for p in gap_positions]},
    "counter_positions": counter_positions.astype(float).to_dict("list"),
}
(out / "batch_reference.json").write_text(json.dumps(reference, indent=1) + "\n")
print(table.drop(columns="path"))
print(check_table[["recording", "ok", "problem"]].to_string())
print(check_table_sr[["recording", "ok", "time_from", "filled", "problem"]].to_string())
print("model:", model["gamma"], "chpts:", [len(c) for c in chpts], "features:", features.shape)
