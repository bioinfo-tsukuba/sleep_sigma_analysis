"""
Shared Python utility functions for EEG spindle detection.
Python equivalents / companions to s0_functions.R.
"""

import warnings
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
import rdata
import scipy.signal
import yasa
from openspindlenet import detect as osn_detect

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
DATA_ROOT = Path("/home/iharuto/Projects/Sigma_state_space")
RDS_DIR = DATA_ROOT / "data/original/s2_0_human_individuals_rds"
METADATA_PATH = DATA_ROOT / "data/original/0_human_metadata_ver2.csv"
ANNOTATED_PATH = DATA_ROOT / "data/processed/s2_0_noise_artifact_metadata_ver3.csv"

# ---------------------------------------------------------------------------
# OpenSpindleNet constants
# ---------------------------------------------------------------------------
OSN_SF = 250        # required sampling rate (Hz)
OSN_WINDOW = 7500   # required input length = 30 sec × 250 Hz
OSN_CHUNK_ROWS = 3  # rows per OSN window: 3 × 10 sec = 30 sec
WINDOW_SEC = 10.0   # seconds per row in the signal matrix


# ---------------------------------------------------------------------------
# label.modification (Python equivalent of R's label.modification())
# ---------------------------------------------------------------------------
def label_modification(labels: np.ndarray) -> pd.DataFrame:
    """Python equivalent of R's label.modification().

    episode : 1-indexed epoch number where the current contiguous run started.
              Matches the episode values used in the annotated metadata CSV.
    duration: number of epochs in that episode.
    epoch   : 1-indexed row index in the signal matrix.
    """
    n = len(labels)
    initial = np.ones(n, dtype=int)
    episode = np.ones(n, dtype=int)

    for i in range(1, n):
        if labels[i] == labels[i - 1]:
            initial[i] = initial[i - 1] + 1
            episode[i] = episode[i - 1]
        else:
            initial[i] = 1
            episode[i] = i + 1  # 1-indexed epoch where this new run starts

    ep_max: dict[int, int] = {}
    for i in range(n):
        ep = int(episode[i])
        ep_max[ep] = max(ep_max.get(ep, 0), int(initial[i]))

    return pd.DataFrame([
        {"label": labels[i], "duration": ep_max[int(episode[i])],
         "epoch": i + 1, "episode": int(episode[i])}
        for i in range(n)
    ])


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------
def load_rds_subject(
    idx: int,
    metadata: pd.DataFrame,
) -> Optional[tuple[np.ndarray, float, str, np.ndarray]]:
    """Load RDS for one metadata row (idx is 1-indexed, matching R).

    Returns (signal_mat, sf, data_id, labels) or None if the RDS file is missing.
      signal_mat : ndarray (n_epochs, n_samples_per_epoch), unit µV
      sf         : sampling rate (Hz)
      data_id    : string identifier
      labels     : ndarray of string sleep-stage labels, length n_epochs
    """
    meta_row = metadata.iloc[idx - 1]
    data_id = str(meta_row["Data_ID"])
    sf = float(meta_row["Sampling_rate"])

    rds_path = RDS_DIR / f"{data_id}.rds"
    if not rds_path.exists():
        return None

    converted = rdata.conversion.convert(rdata.parser.parse_file(str(rds_path)))
    channels = [k for k in converted.keys() if k != "Label"]
    operation = str(meta_row.get("Operation", ""))

    if operation == "-" and len(channels) >= 2:
        signal_mat = converted[channels[0]] - converted[channels[1]]
    else:
        signal_mat = converted[channels[0]]

    labels = np.array(converted["Label"], dtype=str)
    return signal_mat, sf, data_id, labels


def filter_n2_epochs(
    label_df: pd.DataFrame,
    annotated: pd.DataFrame,
    data_id: str,
) -> pd.DataFrame:
    """Filter label_df to N2 epochs that belong to:
      - episodes with duration >= 10 windows
      - episodes marked Pred == 'Normal' in the annotated metadata
    """
    df = label_df[(label_df["label"] == "N2") & (label_df["duration"] >= 10)].copy()
    if df.empty:
        return df

    normal_eps = set(
        annotated[(annotated["data.ID"] == data_id) & (annotated["Pred"] == "Normal")]["episode"]
    )
    return df[df["episode"].isin(normal_eps)]


# ---------------------------------------------------------------------------
# YASA spindle detection
# ---------------------------------------------------------------------------
def yasa_on_episode(
    signal_rows: np.ndarray,
    sf: float,
    threshold: float,
) -> dict[int, list[float]]:
    """Run YASA on the full concatenated episode signal.

    threshold: waveform–template correlation threshold (0–1, higher = stricter).
               Corresponds to thresh['corr'] in yasa.spindles_detect().
               rel_pow and rms are fixed at their defaults (0.20 and 1.5).

    Returns {row_index_within_episode: [peak_times_sec_within_that_row]}.
    """
    signal_flat = signal_rows.flatten().astype(np.float64)

    sp = yasa.spindles_detect(
        signal_flat,
        sf=sf,
        freq_sp=(12, 15),
        duration=(0.5, 2.0),
        thresh={"rel_pow": 0.20, "corr": threshold, "rms": 1.5},
        remove_outliers=False,
        verbose="ERROR",
    )
    if sp is None:
        return {}

    result: dict[int, list[float]] = {}
    for peak in sp.summary()["Peak"].tolist():
        row_idx = min(int(peak // WINDOW_SEC), len(signal_rows) - 1)
        result.setdefault(row_idx, []).append(peak - row_idx * WINDOW_SEC)
    return result


# ---------------------------------------------------------------------------
# OpenSpindleNet spindle detection
# ---------------------------------------------------------------------------
def osn_chunks_raw(
    signal_rows: np.ndarray,
    sf: float,
) -> list[tuple[int, np.ndarray]]:
    """Run OSN with each target row placed at the CENTER of a 30-second window.

    pywt.cwt zero-pads beyond the window boundary, creating spurious sigma-band
    energy in the last ~1-2 seconds of every 30-second window.  Placing each
    target row in the middle ensures it is never at the CWT boundary.

    Window assignment:
      row 0        → window [0, 1, 2],       target at position 0 (unavoidable)
      row 1…n-2    → window [i-1, i, i+1],   target at position 1 (center)
      row n-1      → window [n-3, n-2, n-1], target at position 2 (unavoidable)

    Runs detect() once per row at confidence_threshold≈0 so all candidate
    intervals are retained for later filtering.  This is 3× more OSN calls than
    a non-overlapping strategy, but eliminates boundary false positives.

    Returns list of (target_row_idx, intervals) where
      intervals: ndarray [N, 3] = (start_sample, end_sample, confidence)
                 in samples within the TARGET ROW's 10-second window at 250 Hz
                 (i.e. row-local coordinates, range 0 – 2499).
    """
    n_rows = len(signal_rows)
    samples_per_row_osn = int(WINDOW_SEC * OSN_SF)  # 2500
    raw: list[tuple[int, np.ndarray]] = []

    for i in range(n_rows):
        if i == 0:
            win_start, target_pos = 0, 0
        elif i >= n_rows - 1:
            win_start = max(0, n_rows - OSN_CHUNK_ROWS)
            target_pos = i - win_start
        else:
            win_start, target_pos = i - 1, 1

        chunk = signal_rows[win_start: win_start + OSN_CHUNK_ROWS].flatten()
        chunk_250 = scipy.signal.resample(chunk, OSN_WINDOW).astype(np.float32)

        intervals_raw = osn_detect(
            chunk_250, model_type="eeg", confidence_threshold=1e-3
        ).get("detection_intervals", [])

        if len(intervals_raw) == 0:
            continue

        # Keep only detections whose midpoint falls in the target row's time band,
        # then convert to row-local sample coordinates.
        row_lo = target_pos * samples_per_row_osn
        row_hi = row_lo + samples_per_row_osn

        row_intervals: list[list[float]] = []
        for det in np.asarray(intervals_raw, dtype=np.float64):
            start_s, end_s, conf = float(det[0]), float(det[1]), float(det[2])
            mid_s = (start_s + end_s) / 2.0
            if row_lo <= mid_s < row_hi:
                row_intervals.append([
                    max(0.0, start_s - row_lo),
                    min(float(samples_per_row_osn), end_s - row_lo),
                    conf,
                ])

        if row_intervals:
            raw.append((i, np.array(row_intervals, dtype=np.float64)))

    return raw


def osn_filter_threshold(
    raw_chunks: list[tuple[int, np.ndarray]],
    threshold: float,
) -> dict[int, list[float]]:
    """Filter raw OSN chunk results by confidence threshold.

    Returns {row_index_within_episode: [midpoint_times_sec_within_that_row]}.
    Intervals in raw_chunks are already in row-local sample coordinates (0–2499).
    """
    result: dict[int, list[float]] = {}

    for target_row, intervals in raw_chunks:
        for det in intervals:
            start_s, end_s, conf = float(det[0]), float(det[1]), float(det[2])
            if conf < threshold:
                continue
            mid_s = (start_s + end_s) / 2.0
            midpoint_sec = mid_s / OSN_SF
            result.setdefault(target_row, []).append(midpoint_sec)

    return result


# ---------------------------------------------------------------------------
# Subject-level processing
# ---------------------------------------------------------------------------
def process_subject(
    idx: int,
    metadata: pd.DataFrame,
    annotated: pd.DataFrame,
    thresholds: list[float],
    run: set[str] | None = None,
) -> list[dict]:
    """Process one subject (metadata row, 1-indexed) across all thresholds.

    run: set of detector names to run, e.g. {"yasa"}, {"openspindlenet"}, or both.
         Defaults to both when None.

    Returns a list of dicts, one per 10-sec window, with columns for each
    enabled detector × threshold.
    """
    if run is None:
        run = {"yasa", "openspindlenet"}

    result = load_rds_subject(idx, metadata)
    if result is None:
        print(f"  [SKIP] RDS not found for idx {idx}")
        return []

    signal_mat, sf, data_id, labels = result
    label_df = filter_n2_epochs(label_modification(labels), annotated, data_id)

    if label_df.empty:
        print(f"  [SKIP] No valid N2 epochs for {data_id}")
        return []

    row_num = 0
    all_rows: list[dict] = []

    for episode_id, ep_df in label_df.groupby("episode", sort=True):
        epochs = ep_df["epoch"].tolist()
        signal_rows = signal_mat[[e - 1 for e in epochs]].astype(np.float64)

        # OSN: run once per episode (all candidates), then filter per threshold
        if "openspindlenet" in run:
            osn_raw = osn_chunks_raw(signal_rows, sf)
            osn_maps = {thr: osn_filter_threshold(osn_raw, thr) for thr in thresholds}

        # YASA: must run per threshold (threshold changes the detection algorithm)
        if "yasa" in run:
            yasa_maps = {thr: yasa_on_episode(signal_rows, sf, thr) for thr in thresholds}

        for local_idx in range(len(epochs)):
            row_num += 1
            row_dict: dict = {"row": row_num, "data.ID": data_id, "episode": int(episode_id)}
            for thr in thresholds:
                thr_str = _fmt_thr(thr)
                if "yasa" in run:
                    row_dict[f"yasa_{thr_str}"] = ";".join(
                        f"{t:.6f}" for t in sorted(yasa_maps[thr].get(local_idx, []))
                    )
                if "openspindlenet" in run:
                    row_dict[f"openspindlenet_{thr_str}"] = ";".join(
                        f"{t:.6f}" for t in sorted(osn_maps[thr].get(local_idx, []))
                    )
            all_rows.append(row_dict)

    return all_rows


def _fmt_thr(thr: float) -> str:
    """Format threshold float as a clean string suitable for column names."""
    return f"{thr:.2f}".rstrip("0").rstrip(".")
