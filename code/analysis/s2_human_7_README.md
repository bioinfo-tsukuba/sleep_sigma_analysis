# s2_human_7 — Sleep Spindle Detection

Scripts: `s2_human_7_spindle_detect.py`, `s0_functions.py`  
Output: `data/processed/s2_7_spindle_detect_idx{start}_{end}.csv`

---

## Overview

Detects sleep spindles in N2 epochs for each subject using two methods:

- **YASA** — rule-based detector; swept parameter is the waveform–template **correlation** threshold
- **OpenSpindleNet (OSN)** — pretrained neural network detector; swept parameter is the model **confidence** score

Each output row represents one 10-second window. Spindle times within that window (semicolon-separated seconds) are stored for each method × threshold combination.

---

## Input

- `data/original/0_human_metadata_ver2.csv` — subject metadata (sampling rate, channels, etc.)
- `data/processed/s2_0_noise_artifact_metadata_ver3.csv` — annotated episode quality (`Pred == "Normal"`)
- `data/original/s2_0_human_individuals_rds/*.rds` — per-subject EEG matrices

**Signal matrix format:** rows = 10-second epochs, columns = samples (µV).  
For a 256 Hz recording, each row has 2560 columns. Bipolar derivations are applied where `Operation == "-"`.

**Epoch selection:** only N2 epochs that belong to episodes with duration ≥ 10 windows and marked `Pred == "Normal"` in the artifact metadata are processed.

---

## Detection Algorithms

### YASA

Runs on the full concatenated N2 episode signal at the **original sampling rate**.

**Steps:**
1. Bandpass-filter to the sigma band (12–15 Hz).
2. Compute a 0.3-second moving-window RMS of the filtered signal.
3. Mark a candidate when all three criteria are met:
   - **RMS** (fixed): `moving_RMS > mean(RMS) + 1.5 × trimbothstd(RMS)`, capped at 10 µV
   - **Relative power** (fixed): sigma-band relative power ≥ 0.20
   - **Correlation** (swept): waveform–template Pearson correlation ≥ `k`
4. Accept events with duration 0.5–2.0 s.
5. Report the **peak time** (time of maximum sigma amplitude) within each accepted spindle.

**Why `corr` is the swept parameter:**  
`thresh['rms']` in YASA computes the effective threshold as `mean(RMS) + k × trimbothstd(RMS)`.
`trimbothstd` trims the top/bottom 10% before computing SD, which removes the spindle peaks and
leaves only the stable baseline variance. The resulting trimmed SD is very small (~0.1–0.3 µV),
so varying `k` from 0.1 to 1.0 changes the absolute threshold by only ~0.01–0.3 µV — well below
typical spindle RMS amplitude. The RMS criterion is therefore never the binding filter in this range.
`corr` is a natural 0–1 quantity that directly controls how spindle-shaped a candidate must be,
and produces clearly varying detection rates across 0.5–0.9.

**Threshold `k` (`thresh['corr']`):**

| k | Interpretation |
|---|---|
| 0.1 | Very permissive; almost any sigma burst accepted |
| 0.5 | Moderate; conventional midpoint |
| 0.9 | Strict; only highly spindle-shaped waveforms |

Fixed parameters: `rel_pow = 0.20`, `rms = 1.5` (YASA defaults).

---

### OpenSpindleNet (OSN)

A pretrained ONNX neural network that operates on **30-second, 250 Hz** windows (7500 samples), using a **sliding window** with stride = 1 row (10 sec).

**Sliding window strategy (one call per row):**  
For each target row `i`, assemble a 30-second window with the target row at the **center**:

| Row position | Window used | Target position |
|---|---|---|
| `i == 0` | `[0, 1, 2]` | position 0 (first third) |
| `1 ≤ i ≤ n-2` | `[i-1, i, i+1]` | position 1 (center) |
| `i == n-1` | `[n-3, n-2, n-1]` | position 2 (last third) |

Centering the target row avoids CWT boundary artifacts (see note below).

**Detection steps:**
1. Resample the 30-second window to 7500 samples (250 Hz) via FFT resampling.
2. Normalize the raw signal to zero-mean / unit-variance.
3. Compute a CWT scalogram using Shannon wavelets (`shan6-13`) at 15 log-spaced scales (135–270), capturing approximately 12–24 Hz.
4. Normalize the scalogram independently.
5. Feed both into the ONNX model; decode 30 one-second output segments (confidence, center offset, sigmoided duration) into `[start_sample, end_sample, confidence]` intervals via NMS (IoU ≥ 0.3).
6. Retain only intervals whose midpoint falls within the **target row's** time band; convert to row-local sample coordinates.
7. At threshold filtering time, keep intervals with `confidence ≥ k`.

**Why centering matters — CWT boundary artifact:**  
`pywt.cwt` zero-pads beyond the 30-second window. At the largest scale (~270, capturing ~12 Hz), the
wavelet support is ~2 seconds, so the last ~2 seconds of every window suffer from spurious sigma-band
energy. In a naive non-overlapping 3-row chunking scheme, the last row of every chunk always lands
in this artifact zone, producing false positives at ~9.7 s in every third row. Centering the target
row eliminates this for all interior rows of each episode.

**Threshold `k` (confidence score):**

| k | Interpretation |
|---|---|
| 0.1 | Low-confidence detections included |
| 0.5 | Conventional confidence midpoint |
| 0.9 | High-confidence detections only |

---

## Threshold Comparison

Both `k` values share the range 0.1–1.0 but measure different quantities:

| | YASA `yasa_{k}` | OSN `openspindlenet_{k}` |
|---|---|---|
| **Swept parameter** | `thresh['corr']` — waveform–template correlation | Model confidence score (sigmoid output) |
| **Fixed parameters** | `rel_pow = 0.20`, `rms = 1.5` | NMS IoU ≥ 0.3 |
| **k = 0.1** | Accepts any sigma burst regardless of shape | Accepts low-confidence model detections |
| **k = 0.9** | Requires highly spindle-shaped waveform | Requires high-confidence model prediction |

Both parameters are naturally in [0, 1] and reflect "how spindle-like is this event", but from different
perspectives (signal shape vs. model posterior). `yasa_0.5` and `openspindlenet_0.5` are **not**
equivalent in absolute detection sensitivity.

---

## Output Format

```
row, data.ID, episode, yasa_0.1, openspindlenet_0.1, yasa_0.2, openspindlenet_0.2, ..., yasa_1, openspindlenet_1
```

- `row`: sequential 1-indexed window number within the subject (resets per subject)
- `data.ID`: subject identifier from metadata
- `episode`: 1-indexed epoch number where the N2 episode starts (from `label_modification()`)
- `yasa_{k}` / `openspindlenet_{k}`: semicolon-separated peak/midpoint times in seconds within the 10-second window, or empty if no spindle detected

**Example:**
```
4,4_Rezaei_Healthy_1,322,1.242188,0.610551;1.462460,1.242188,0.610551;1.462460,...
```
Row 4, episode 322; YASA detects at 1.242 s for k=0.1 and k=0.2; OSN detects at 0.611 s and 1.463 s for the same thresholds.

---

## Usage

```bash
# All subjects, all thresholds (0.1–1.0)
python s2_human_7_spindle_detect.py

# Subjects 1–10 only
python s2_human_7_spindle_detect.py --idx-start 1 --idx-end 10

# Specific thresholds
python s2_human_7_spindle_detect.py --idx-start 1 --idx-end 10 --threshold 0.5 0.7 0.9

# Custom output path
python s2_human_7_spindle_detect.py --out results/my_output.csv
```

**Runtime note:** OSN makes one model call per 10-second row (sliding window). For a subject with
500 N2 windows this is 500 OSN calls, vs. ~167 with non-overlapping chunks. Runtime is roughly 3×
longer per subject for OSN.
