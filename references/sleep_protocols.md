# Sleep protocols: defaults, definitions and rationale

| | |
|---|---|
| **Applies to** | `scripts/run_sleep.py` |
| **Source of truth** | `SleepPipelineConfig` in `scripts/_common.py`. Every value is a validated, bounded field; `--print-default-config` prints them all |
| **Reporting rule** | State any non-default value in the methods |
| **Companion files** | Wording: [`interpretation_guidelines.md`](interpretation_guidelines.md) §6 · Tutorial: [`docs/sleep_tutorial.md`](../docs/sleep_tutorial.md) |

**Contents:** [1 Why a separate pipeline](#1-why-a-separate-pipeline) · [2 Loading](#2-loading) · [3 Staging](#3-staging) · [4 Architecture](#4-sleep-architecture) · [5 QC](#5-sleep-qc) · [6 Spectra](#6-stage-specific-spectra) · [7 Events](#7-events) · [8 Validation](#8-validation) · [References](#references)

### At a glance

| Step | Key default |
|---|---|
| Filter | 0.3–35 Hz zero-phase FIR; no ICA, no re-reference |
| Epoch | 30 s (AASM) |
| Artifact rule | \|robust z\| of log(epoch SD) > 4 (two-sided), **within stage** |
| QC fail | > 20 % of scored epochs flagged as artifact, too short, sampling rate too low, or flat staging EEG |
| PSD | Welch, 4-s Hamming windows, 50 % overlap (0.25 Hz resolution) |
| SWA | 0.5–4.5 Hz over N2 + N3 |
| Spindles | 12–15 Hz, 0.5–2 s, N2 + N3 |
| Slow waves | 0.3–1.5 Hz, 75–350 µV peak-to-peak, N3 |
| Minimum data | 10 clean epochs per stage, otherwise "not estimable" |

---

## 1. Why a separate pipeline

The resting-state defaults are wrong for sleep EEG:

| Resting-state default | Effect on sleep data | Sleep pipeline |
|---|---|---|
| 1 Hz high-pass | Removes slow oscillations (< 1 Hz) | 0.3 Hz high-pass; the config refuses an `l_freq` above the slow-wave band |
| Reject epochs > 150 µV peak-to-peak | Deletes genuine N3 slow waves (≥ 75 µV) | An artifact is an outlier **relative to epochs of the same stage** |
| ICA + average reference | Not meaningful for 2–6-channel PSG montages | None; derivations (e.g. `C4-M1`) are kept as recorded |
| Robust z / correlation across channels | Meaningless with 1–3 EEG channels | Per-channel and per-epoch criteria |

See also [ADR-0002](../docs/decisions/0002-separate-sleep-pipeline.md).

## 2. Loading

| Item | Default | Notes |
|---|---|---|
| Channel names | Derivations kept (`Fpz-Cz`, `C4-M1`) | Always on in the sleep pipeline (not a user setting); the reference electrode defines the signal |
| Channel types | Inferred from the **original** name (`EOG horizontal` → eog, `EMG submental` → emg) | Override with `load.channel_types` |
| Montage | None | Bipolar and mastoid-referenced derivations have no single scalp position |

## 3. Staging

| Item | Default | Rationale |
|---|---|---|
| Epoch | 30 s, fixed | AASM scoring epoch (Berry et al., 2020) |
| Source | Expert scoring when supplied (`--hypnogram`), otherwise automatic | Expert scoring remains the reference standard |
| R&K → AASM | S3 + S4 → N3; `?` and movement time → unscored (UNS) | Iber et al. (2007). Unscored epochs are excluded from every stage total but remain in TIB |
| Numeric stage codes in a CSV | Refused | `4` is S4 in R&K but REM in YASA: ambiguous |
| Annotation alignment | Onsets must fall on the 30-s grid from recording start; EDF+ hypnogram start times are aligned to the recording's | Misaligned scoring is refused, never shifted silently |
| Automatic staging | YASA `SleepStaging` (Vallat & Walker, 2021), pinned to 0.8.1 | Pretrained LightGBM classifier; per-epoch probabilities (hypnodensity) are saved |
| Staging EEG | First available of C4-M1, C3-M2, C4-A1, C3-A2, C4, C3, Fpz-Cz, Cz, Fz | YASA was trained mainly on central derivations; any other channel raises a warning |
| EMG | Used only if ≥ 1 % of its power lies above 10 Hz | A slow envelope (e.g. a 1 Hz RMS trace upsampled on reading) is not a chin EMG signal |
| Confidence | Maximum class probability per epoch; the fraction below 0.5 is reported | **Confidence is not accuracy:** on 6 h of white noise the classifier still reports a median confidence of 0.80 (`test_confidence_is_high_on_pure_noise`) |
| Agreement | Accuracy, Cohen's κ, per-stage F1 and confusion matrix, over epochs scored in both hypnograms inside the analysis window | κ is reported because stage prevalence is unbalanced (N2 dominates) |

> [!NOTE]
> **Known caveat (YASA 0.8.1 with scikit-learn ≥ 1.x).** Loading the bundled classifier raises `InconsistentVersionWarning`, because a label encoder was saved with scikit-learn 0.24.2. The warning is copied into `provenance.json`. Whether it affects staging is established empirically by the Sleep-EDF benchmark (§8), not assumed.

## 4. Sleep architecture

`sleep_architecture.py`. All values are in minutes (1 epoch = 0.5 min). The definitions follow the AASM summary statistics (Berry et al., 2020).

| Measure | Definition |
|---|---|
| Analysis window | Lights-off → lights-on (whole epochs inside); otherwise the whole recording (with a warning), or the recording trimmed to `tib.trim_wake_min` of wake around sleep. `window.start_reference` records which; a lights-on after the end of the recording is clipped with a warning |
| TIB | Length of the analysis window, including unscored epochs |
| Sleep onset | First epoch of N1, N2, N3 or R |
| SOL | Lights-off → sleep onset. Without lights-off: from the recording start (flagged). With `trim_wake_min`: **null**, because the trim would fix its value. SOL and SE enter `group_features.csv` only when lights-off is known |
| SPT | Sleep onset → end of the last sleep epoch |
| TST | (N1 + N2 + N3 + R epochs) × 0.5 |
| WASO | Wake epochs within SPT (YASA convention). Excludes wake after the final awakening; reports that use TIB − SOL − TST include it, so state the definition when comparing |
| SE | TST / TIB × 100; **null** with `trim_wake_min` |
| SME | TST / SPT × 100 |
| Stage % | Stage minutes / TST × 100 |
| Stage latency | First epoch of the stage, reported **both** from sleep onset (the AASM REM-latency convention; `latency_from_onset_min`) and from the window start (`latency_from_window_start_min`; null with `trim_wake_min`) |
| Awakenings | Runs of ≥ 1 wake epoch within SPT; unscored epochs are skipped, so W–UNS–W is one awakening. Unscored epochs inside SPT count in neither TST nor WASO |
| Stage shifts / transitions | Consecutive pairs of scored epochs |

> [!WARNING]
> YASA's `sleep_statistics()["Lat_REM"]` is measured from the **start of the hypnogram**, not from sleep onset. This skill names both latencies explicitly, and a test pins the difference.

## 5. Sleep QC

`sleep_qc.py`

| Check | Default | Notes |
|---|---|---|
| Duration | ≥ 4 h | `qc.min_duration_h`; shorter recordings (naps) only by explicit choice |
| Sampling rate | ≥ 100 Hz | YASA staging and spindle detection need ≥ 100 Hz |
| Flat channel | Robust SD (1.4826 × MAD) of the 0.3–35 Hz signal < 0.5 µV | |
| Clipping | > 0.1 % of samples at the channel extreme | |
| Line noise | 50/60 Hz peak ≥ 10 dB above the flanks; drives the automatic notch | Not assessable when Nyquist ≤ 57 Hz (e.g. Sleep-EDF at 100 Hz); this is reported |
| Epoch artifact | \|Robust z\| of log(epoch SD) > 4 on any analysed channel (two-sided: unusually large or small), **within stage**; MAD floored at 0.1 log units, so an epoch must differ ≥ ~1.5× in amplitude; a stage with < 5 epochs gets only the flat / non-finite checks; or a flat or non-finite epoch | N3 is compared with N3, so large slow waves are kept, also when N3 is short (tested). Any cross-stage reference flags a short N3 entirely |
| Status | **`fail`:** too short, sampling rate too low, staging EEG flat, or > 20 % of scored epochs flagged as artifact. **`warn`:** any other issue | On `fail` the pipeline stops after writing QC, the hypnogram and the report (exit 3), unless `--force` is given |

## 6. Stage-specific spectra

`sleep_spectral.py`

| Item | Default | Rationale |
|---|---|---|
| Filter | 0.3–35 Hz zero-phase FIR (Hamming); notch only if line noise is detected | Keeps slow oscillations; no ICA, no re-reference |
| PSD | Welch per 30-s epoch, 4-s Hamming windows, 50 % overlap (0.25 Hz resolution) | Welch (1967) |
| Epochs used | Inside the analysis window, scored, not artifact | |
| Bands | SO 0.5–1 · δ 1–4 · θ 4–8 · α 8–12 · σ 12–16 · β 16–30 Hz | Common sleep conventions; edges vary across the literature, so report them |
| SWA | 0.5–4.5 Hz absolute power over N2 + N3 | Reported as its own row, `NREM(N2+N3)` |
| Relative power | Band / 0.5–30 Hz power | |
| Uncertainty | 95 % percentile bootstrap over epochs, 2000 resamples, fixed seed | Within-night precision only. Epochs are resampled as if independent; consecutive epochs within a bout are autocorrelated, so the intervals are **too narrow** (a block bootstrap is on the roadmap). Never use them for between-person inference |
| Minimum epochs | 10 clean epochs per stage, otherwise "not estimable" | Avoids unstable numbers from a few epochs |

## 7. Events

`sleep_events.py`

| Event | Default | Reference |
|---|---|---|
| Spindles | YASA `spindles_detect`, N2 + N3, 12–15 Hz, 0.5–2 s, YASA default thresholds | Lacourse et al. (2019) |
| Slow waves | YASA `sw_detect`, N3, 0.3–1.5 Hz, peak-to-peak 75–350 µV, YASA default half-wave criteria | Massimini et al. (2004); Carrier et al. (2011) |
| Rapid eye movements | **Experimental.** YASA `rem_detect` on LOC + ROC in REM; skipped (with the reason) without two EOG channels. Tested on planted synthetic saccades only | Agarwal et al. (2005) |
| Density | Events per minute of artifact-free epochs of the searched stages | |
| Waveforms | Peak-locked (spindles) or negative-peak-locked (slow waves) averages per channel | |

> [!NOTE]
> YASA's default spindle stages are N1 + N2 + N3. This skill passes N2 + N3 explicitly.

## 8. Validation

**Synthetic ground truth** (`tests/test_sleep.py`)

| Test | Ground truth |
|---|---|
| Hand-built 34-epoch hypnogram | TIB 17, SOL 2, SPT 14, TST 13, WASO 1 min; SE = 13/17; REM latency 9 min from onset and 11 min from window start; 1 awakening; 7 stage shifts |
| Cross-check with YASA | TIB, SPT, WASO, TST, SOL, SE, SME identical; YASA `Lat_REM` equals our window-start latency, not our onset latency |
| Unscored epochs | Stay in TIB; excluded from TST and stage % (which sum to 100) |
| R&K mapping; misaligned or numeric scoring | S3/S4 → N3; misaligned onsets and numeric codes refused |
| Planted spindles (13 Hz, 1 s, 35 µV, 60 events) | Recall and precision ≥ 0.9 (peak within 0.2 s); mean frequency 13 ± 0.3 Hz |
| Planted slow waves (0.8 Hz, 150 µV p-p, 480 cycles) | Count and mean peak-to-peak within ± 10 % |
| Planted saccades (anti-phase LOC/ROC, 120 µV, 0.5 s, 60 in REM + 1 in N2) | Recall and precision ≥ 0.9; the N2 deflection is not counted |
| Short N3 (8 epochs in a 188-epoch night) | No N3 epoch flagged as artifact |
| Scoring outside the recording; overlapping stages; Excel BOM; short CSV | Clipped with a warning; refused; read; padded with a warning |
| Planted 0.8 Hz power | N3 − N2 (0.5–4 Hz) equals A²/2 = 2812.5 µV² within ± 10 % |
| Genuine N3 slow waves | Never flagged as artifact; a 20× amplitude burst in one epoch is flagged |
| End to end | All outputs written; inputs hashed and unchanged; no clinical vocabulary in the findings |
| Reproducibility | Two runs give byte-identical tables |

**Real data** (`validation/sleep_edf_benchmark.py`)

| | |
|---|---|
| Data | Sleep-EDF Expanded, expert R&K scoring; night 1 of SC4001–SC4091 (10 nights, 9,913 epochs); Fpz-Cz + horizontal EOG |
| Accuracy | Median 80.9 % (IQR 77.6–84.2) |
| Cohen's κ | Median 0.729 (IQR 0.687–0.782) |
| Median F1 | W 0.81 · N1 0.43 · N2 0.84 · N3 0.84 · REM 0.84 |
| Expectations set before the run | All 4 met on medians; 2 and 3 miss on one night (SC4051) |
| Files | Results in `validation/results/`; interpretation in `docs/sleep_tutorial.md` §9 |

## References

- Agarwal R, Takeuchi T, Laroche S, Gotman J (2005). Detection of rapid-eye movements in sleep studies. *IEEE Trans Biomed Eng* 52:1390–1396.
- Agnew HW, Webb WB, Williams RL (1966). The first night effect: an EEG study of sleep. *Psychophysiology* 2:263–266.
- Berry RB et al. (2020). *The AASM Manual for the Scoring of Sleep and Associated Events*, version 2.6. American Academy of Sleep Medicine.
- Carrier J et al. (2011). Sleep slow wave changes during the middle years of life. *Eur J Neurosci* 33:758–766.
- Gramfort A et al. (2013). MEG and EEG data analysis with MNE-Python. *Front Neurosci* 7:267.
- Iber C et al. (2007). *The AASM Manual for the Scoring of Sleep and Associated Events*, 1st ed. American Academy of Sleep Medicine.
- Kemp B, Zwinderman AH, Tuk B, Kamphuisen HAC, Oberyé JJL (2000). Analysis of a sleep-dependent neuronal feedback loop: the slow-wave microcontinuity of the EEG. *IEEE Trans Biomed Eng* 47:1185–1194.
- Lacourse K, Delfrate J, Beaudry J, Peppard P, Warby SC (2019). A sleep spindle detection algorithm that emulates human expert spindle scoring. *J Neurosci Methods* 316:3–11.
- Massimini M, Huber R, Ferrarelli F, Hill S, Tononi G (2004). The sleep slow oscillation as a traveling wave. *J Neurosci* 24:6862–6870.
- Rechtschaffen A, Kales A (1968). *A Manual of Standardized Terminology, Techniques and Scoring System for Sleep Stages of Human Subjects*. US Government Printing Office.
- Rosenberg RS, Van Hout S (2013). The American Academy of Sleep Medicine inter-scorer reliability program: sleep stage scoring. *J Clin Sleep Med* 9:81–87.
- Vallat R, Walker MP (2021). An open-source, high-performance tool for automated sleep staging. *eLife* 10:e70092.
- Welch PD (1967). The use of fast Fourier transform for the estimation of power spectra. *IEEE Trans Audio Electroacoust* 15:70–73.
