# Sleep protocols: defaults, definitions and rationale

Applies to `scripts/run_sleep.py`. Every value below is a validated, bounded
field of `SleepPipelineConfig` (`_common.py`); `--print-default-config` prints
them all. State any non-default value in the methods.

## Why a separate pipeline
The resting-state defaults are wrong for sleep EEG:

| Resting default | Effect on sleep data | Sleep pipeline |
|---|---|---|
| 1 Hz high-pass | removes slow oscillations (< 1 Hz) | 0.3 Hz high-pass; config refuses `l_freq` above the slow-wave band |
| reject epochs > 150 µV peak-to-peak | deletes genuine N3 slow waves (≥ 75 µV) | artifact = outlier **relative to epochs of the same stage** |
| ICA + average reference | not meaningful for 2–6 channel PSG montages | none; derivations (e.g. `C4-M1`) are kept as recorded |
| robust-z / correlation across channels | meaningless with 1–3 EEG channels | per-channel and per-epoch criteria |

## Loading
| Item | Default | Notes |
|---|---|---|
| Channel names | derivations kept (`Fpz-Cz`, `C4-M1`) | `load.keep_derivation_names=true`; the reference electrode defines the signal |
| Channel types | inferred from the original name (`EOG horizontal` → eog, `EMG submental` → emg) | Override with `load.channel_types` |
| Montage | none | Bipolar / mastoid-referenced derivations have no single scalp position |

## Staging
| Item | Default | Rationale |
|---|---|---|
| Epoch | 30 s, fixed | AASM scoring epoch (Berry et al., 2020) |
| Source | expert scoring when supplied (`--hypnogram`), otherwise automatic | Expert scoring remains the reference standard |
| R&K → AASM | S3 + S4 → N3; `?`, movement time → unscored (UNS) | Iber et al. (2007); unscored epochs are excluded from every stage total but remain in TIB |
| Numeric stage codes in CSV | refused | `4` is S4 in R&K but REM in YASA: ambiguous |
| Annotation alignment | onsets must fall on the 30-s grid from the recording start; EDF+ hypnogram start times are aligned to the recording's | Misaligned scoring is refused, never shifted silently |
| Automatic staging | YASA `SleepStaging` (Vallat & Walker, 2021), version pinned (0.8.1) | Pretrained LightGBM classifier. The per-epoch probabilities are saved (hypnodensity) |
| Staging EEG | first available of C4-M1, C3-M2, C4-A1, C3-A2, C4, C3, Fpz-Cz, Cz, Fz | YASA was trained mainly on central derivations; any other channel raises a warning |
| EMG | used only if it carries ≥ 1 % of its power above 10 Hz | A slow envelope (e.g. a 1 Hz RMS trace upsampled on reading) is not a chin EMG signal |
| Confidence | max class probability per epoch; fraction below 0.5 reported | **Confidence is not accuracy**: on pure noise the classifier still reported a median confidence of 0.89 |
| Agreement | accuracy, Cohen's κ, per-stage F1, confusion matrix over epochs scored in both, inside the analysis window | κ is reported because stage prevalence is unbalanced (N2 dominates) |

Known caveat (YASA 0.8.1 with scikit-learn ≥ 1.x): loading the bundled
classifier raises `InconsistentVersionWarning` (a label encoder saved with
scikit-learn 0.24.2). The warning is copied into `provenance.json`. Whether
it affects staging is established empirically by the Sleep-EDF benchmark,
not assumed.

## Sleep architecture (`sleep_architecture.py`)
All values are in minutes; one epoch = 0.5 min. The definitions follow the AASM summary
statistics (Berry et al., 2020).

| Measure | Definition |
|---|---|
| Analysis window | lights-off → lights-on (whole epochs inside); else the whole recording (warning), or the recording trimmed to `tib.trim_wake_min` of wake around sleep |
| TIB | length of the analysis window, including unscored epochs |
| Sleep onset | first epoch of N1, N2, N3 or R |
| SOL | window start → sleep onset |
| SPT | sleep onset → end of the last sleep epoch |
| TST | number of N1 + N2 + N3 + R epochs × 0.5 |
| WASO | wake epochs within SPT |
| SE | TST / TIB × 100 |
| SME | TST / SPT × 100 |
| Stage % | stage minutes / TST × 100 |
| Stage latency | first epoch of the stage, reported **both** from sleep onset (AASM REM-latency convention) and from window start |
| Awakenings | runs of ≥ 1 wake epoch within SPT |
| Stage shifts / transitions | consecutive pairs of scored epochs |

YASA's own `sleep_statistics()["Lat_REM"]` is measured from the start of the
hypnogram, **not** from sleep onset. This skill names both latencies
explicitly, and a test pins the difference.

## Sleep QC (`sleep_qc.py`)
| Check | Default | Notes |
|---|---|---|
| Duration | ≥ 4 h | `qc.min_duration_h`; shorter (naps) only by explicit choice |
| Sampling rate | ≥ 100 Hz | YASA staging and spindle detection need ≥ 100 Hz |
| Flat channel | robust SD (1.4826 × MAD) of the 0.3–35 Hz signal < 0.5 µV | |
| Clipping | > 0.1 % of samples at the channel extreme | |
| Line noise | 50/60 Hz peak ≥ 10 dB above flanks; drives the automatic notch | Not assessable when Nyquist ≤ 57 Hz (e.g. Sleep-EDF at 100 Hz); this is reported |
| Epoch artifact | robust z of log(epoch SD) > 4 on any analysed channel, **within stage** (pooled reference for stages with < 10 epochs); or a flat or non-finite epoch | Stage-wise reference: N3 is compared with N3, so large slow waves are kept (tested) |
| Status | `fail`: too short, sfreq too low, staging EEG flat, or > 20 % of scored epochs are artifact; `warn`: any other issue | On `fail` the pipeline stops after writing QC, the hypnogram and the report (exit 3) unless `--force` is given |

## Stage-specific spectra (`sleep_spectral.py`)
| Item | Default | Rationale |
|---|---|---|
| Filter | 0.3–35 Hz zero-phase FIR (Hamming), notch only if line noise is detected | Keeps slow oscillations; no ICA, no re-reference |
| PSD | Welch per 30-s epoch, 4-s Hamming windows, 50 % overlap (0.25 Hz resolution) | Welch (1967) |
| Epochs used | inside the analysis window, scored, not artifact | |
| Bands | SO 0.5–1, δ 1–4, θ 4–8, α 8–12, σ 12–16, β 16–30 Hz | Common sleep conventions; edges vary across the literature, so report them |
| SWA | 0.5–4.5 Hz absolute power over N2 + N3 | Reported as its own row, `NREM(N2+N3)` |
| Relative power | band / 0.5–30 Hz power | |
| Uncertainty | 95 % percentile bootstrap over epochs, 2000 resamples, fixed seed | Within-night precision only |
| Minimum epochs | 10 clean epochs per stage, otherwise "not estimable" | Avoids unstable numbers from a few epochs |

## Events (`sleep_events.py`)
| Event | Default | Reference |
|---|---|---|
| Spindles | YASA `spindles_detect`, N2 + N3, 12–15 Hz, 0.5–2 s, YASA default thresholds | Lacourse et al. (2019) |
| Slow waves | YASA `sw_detect`, N3, 0.3–1.5 Hz, peak-to-peak 75–350 µV, YASA default half-wave criteria | Massimini et al. (2004); Carrier et al. (2011) |
| REMs | YASA `rem_detect` on LOC + ROC in REM; skipped (with the reason) without two EOG channels | Agarwal et al. (2005) |
| Density | events per minute of artifact-free epochs of the searched stages | |
| Waveforms | peak-locked (spindles) or negative-peak-locked (slow waves) averages per channel | |

YASA's default spindle stages are N1 + N2 + N3. This skill passes N2 + N3
explicitly.

## Validation
| Test (`tests/test_sleep.py`) | Ground truth |
|---|---|
| Hand-built 34-epoch hypnogram | TIB 17, SOL 2, SPT 14, TST 13, WASO 1 min; SE = 13/17; REM latency 9 min from onset and 11 min from lights-off; 1 awakening; 7 stage shifts |
| Cross-check with YASA | TIB, SPT, WASO, TST, SOL, SE, SME identical; YASA `Lat_REM` equals our lights-off latency, not our onset latency |
| Unscored epochs | stay in TIB, leave TST and stage % (which sum to 100) |
| R&K mapping, misaligned or numeric scoring | S3/S4 → N3; misaligned onsets and numeric codes refused |
| Planted spindles (13 Hz, 1 s, 35 µV, 60 events) | recall and precision ≥ 0.9 (peak within 0.2 s); mean frequency 13 ± 0.3 Hz |
| Planted slow waves (0.8 Hz, 150 µV p-p, 480 cycles) | count and mean peak-to-peak within ± 10 % |
| Planted 0.8 Hz power | N3 − N2 (0.5–4 Hz) equals A²/2 = 2812.5 µV² within ± 10 % |
| Genuine N3 slow waves | never flagged as artifact; a 20× amplitude burst in one epoch is flagged |
| End to end | all outputs written; inputs hashed and unchanged; no clinical vocabulary in the findings |
| Reproducibility | two runs give byte-identical tables |
| Real data | `validation/sleep_edf_benchmark.py` (Sleep-EDF Expanded, expert R&K scoring). Night 1 of SC4001–SC4091 (10 nights, 9,913 epochs; Fpz-Cz + horizontal EOG): median accuracy 80.9 % (IQR 77.6–84.2), median κ 0.729 (IQR 0.687–0.782); median F1: W 0.81, N1 0.43, N2 0.84, N3 0.84, REM 0.84. All 4 pre-registered expectations met. Results in `validation/results/`; interpretation in `docs/sleep_tutorial.md` §9 |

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
