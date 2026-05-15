"""
Sleep spindle detection across subjects using YASA and/or OpenSpindleNet.

Usage examples
--------------
# Both detectors, all subjects, thresholds 0.1–1.0 (default):
python s2_human_7_spindle_detect.py

# YASA only:
python s2_human_7_spindle_detect.py --run yasa

# OSN only:
python s2_human_7_spindle_detect.py --run openspindlenet

# Limit subjects and thresholds:
python s2_human_7_spindle_detect.py --run yasa --idx-start 1 --idx-end 10 --threshold 0.5 0.7 0.9

Output
------
data/processed/s2_7_spindle_detect_idx{start}_{end}.csv
  row, data.ID, episode, [yasa_{k},] [openspindlenet_{k}]  for each enabled detector × threshold k
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from tqdm import tqdm

sys.path.insert(0, str(Path(__file__).parent))
from s0_functions import (
    ANNOTATED_PATH,
    METADATA_PATH,
    _fmt_thr,
    process_subject,
)

RESULTS_DIR = Path(__file__).parent.parent.parent / "data/processed"
DEFAULT_THRESHOLDS = [round(x, 2) for x in np.arange(0.1, 1.01, 0.1)]


def main():
    parser = argparse.ArgumentParser(
        description="Spindle detection with YASA and OpenSpindleNet."
    )
    parser.add_argument("--idx-start", type=int, default=None,
                        help="First metadata idx to process (1-indexed, inclusive). Default: 1.")
    parser.add_argument("--idx-end", type=int, default=None,
                        help="Last metadata idx to process (1-indexed, inclusive). Default: all.")
    parser.add_argument("--threshold", type=float, nargs="+", default=None,
                        metavar="K",
                        help="Threshold value(s). YASA: corr (0–1); OSN: confidence (0–1). "
                             "Default: 0.1 0.2 ... 1.0")
    parser.add_argument("--run", nargs="+",
                        choices=["yasa", "openspindlenet"],
                        default=["yasa", "openspindlenet"],
                        metavar="DETECTOR",
                        help="Detectors to run: yasa openspindlenet (default: both).")
    parser.add_argument("--out", default=None,
                        help="Output CSV path. Auto-generated if omitted.")
    args = parser.parse_args()

    thresholds = sorted(set(args.threshold)) if args.threshold else DEFAULT_THRESHOLDS
    run = set(args.run)

    metadata = pd.read_csv(METADATA_PATH)
    annotated = pd.read_csv(ANNOTATED_PATH)

    idx_start = args.idx_start if args.idx_start is not None else 1
    idx_end = args.idx_end if args.idx_end is not None else len(metadata)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = (
        Path(args.out) if args.out
        else RESULTS_DIR / f"s2_7_spindle_detect_idx{idx_start}_{idx_end}.csv"
    )

    thr_display = " ".join(_fmt_thr(t) for t in thresholds)
    run_display = " ".join(sorted(run))
    print(f"detectors: {run_display}  |  idx: {idx_start} – {idx_end}  |  thresholds: {thr_display}")
    print(f"Output: {out_path}\n")

    all_rows: list[dict] = []
    bar = tqdm(
        range(idx_start, idx_end + 1),
        bar_format="{n_fmt}/{total_fmt} done | processing: {desc}",
        desc=str(idx_start),
    )
    for idx in bar:
        bar.set_description(str(idx))
        all_rows.extend(process_subject(idx, metadata, annotated, thresholds, run))

    # Build column order: row, data.ID, episode, then enabled detector columns
    cols = ["row", "data.ID", "episode"]
    for thr in thresholds:
        s = _fmt_thr(thr)
        if "yasa" in run:
            cols.append(f"yasa_{s}")
        if "openspindlenet" in run:
            cols.append(f"openspindlenet_{s}")

    df = pd.DataFrame(all_rows, columns=cols)
    df.to_csv(out_path, index=False)

    print(f"\nTotal windows: {len(df)}")
    print(f"Saved: {out_path}")
    print(df.head(5).to_string())


if __name__ == "__main__":
    main()
