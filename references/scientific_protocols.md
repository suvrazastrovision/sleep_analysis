# Scientific protocols: defaults, rationale and validation

| | |
|---|---|
| **Applies to** | `scripts/run_pipeline.py` (resting-state and task EEG). For sleep, see [`sleep_protocols.md`](sleep_protocols.md) |
| **Source of truth** | `PipelineConfig` in `scripts/_common.py` |
| **Provenance** | The resolved values of every run are saved in `config_used.json` |
| **Companion file** | Wording and reporting: [`interpretation_guidelines.md`](interpretation_guidelines.md) |

**Contents:** [1 Ingestion](#1-data-ingestion) · [2 QC](#2-quality-control-qc) · [3 Preprocessing](#3-preprocessing-preprocess) · [4 Spectra](#4-spectral-analysis-spectral) · [5 Connectivity](#5-connectivity-connectivity-off-by-default) · [6 Group statistics](#6-group-statistics-group_statisticspy) · [7 Validation](#7-validation-suite-tests) · [References](#references)

### At a glance

| Step | Key default |
|---|---|
| Band-pass | 1–45 Hz zero-phase FIR; notch only if line noise is detected |
| ICA | Extended Infomax, 99 % variance, seed 97; at most 30 % of components removed |
| Reference | Common average, after interpolation |
| Epochs | 2 s; reject > 150 µV or < 1 µV peak-to-peak |
| PSD | Hamming periodogram per 2-s epoch, averaged over epochs (Welch with epochs as segments; 0.5 Hz resolution) |
| Bands | δ 1–4 · θ 4–8 · α 8–13 · β 13–30 · γ 30–45 Hz |
| Uncertainty | 95 % bootstrap over epochs (2000 resamples) |
| Group statistics | Welch t / Mann-Whitney / paired t / Wilcoxon; Hedges' g; Benjamini–Hochberg FDR |

---

## 1. Data ingestion

| Item | Default | Rationale |
|---|---|---|
| Formats | EDF/EDF+, BDF, FIF, BrainVision (.vhdr), EEG-BIDS | Read with the MNE-Python and MNE-BIDS readers; the file is opened read-only |
| Channel names | EDF prefixes and suffixes stripped (`EEG Fp1-REF` → `Fp1`), case matched to the montage | Needed for positions, interpolation and topomaps |
| Channel types | Names containing `EOG`, `LOC/ROC/E1/E2` → eog; `ECG/EKG` → ecg; `EMG` → emg | EDF does not store channel types reliably. Override with `load.channel_types` |
| Montage | `standard_1020` (template positions) | Adequate for sensor-space interpolation and topomaps, but **not** for source modelling |
| Integrity | SHA-256 of every source file before and after the run | Proves the original data were not modified |
| Privacy | Acquisition date, subject block, experimenter and device IDs are removed from the `.fif` derivatives; `recording.json` records only whether a date existed; provenance stores no file times | Data minimisation (tested by reloading the derivatives). `provenance.json` and `config_used.json` keep the input **paths** so that a run can be repeated: remove them before sharing outputs if file names identify people |

## 2. Quality control (`qc`)

| Check | Default | Notes |
|---|---|---|
| Flat channel | Robust SD (1.4826 × MAD) of the 1–40 Hz signal < 0.5 µV | Disconnected electrode or saturated amplifier |
| High amplitude | Robust z of log robust SD > 4 | Median and MAD, so a few bad channels cannot mask each other. Robust SD ignores sparse transients (blinks), which ICA handles instead |
| Low correlation | Maximum \|r\| with any other channel < 0.4 in > 25 % of 1-s windows | The "correlation" criterion of the PREP pipeline (Bigdely-Shamlo et al., 2015) |
| HF noise | Robust z of log(power 55–100 Hz / power 1–40 Hz) > 4 | Line harmonics excluded. Indicates EMG or poor contact |
| Clipping | > 0.1 % of samples at the channel extreme | |
| Line noise | 50/60 Hz peak ≥ 10 dB above the median of the ±2–6 Hz flanks | The detected frequency drives the automatic notch |
| Status | **`fail`:** > 20 % of channels bad, or < 4 good. **`warn`:** any bad channel or other issue | On `fail` the pipeline stops, unless `--force` is given |

## 3. Preprocessing (`preprocess`)

| Step | Default | Rationale |
|---|---|---|
| Notch | Auto: the detected line frequency and its harmonics below Nyquist | Applied only when line noise is detected |
| Band-pass | 1–45 Hz, zero-phase FIR, Hamming window, firwin design | A 1 Hz high-pass improves ICA decomposition (Winkler et al., 2015); zero-phase filtering adds no latency shift (Widmann et al., 2015) |
| Resample | 250 Hz (never below 2.5 × h_freq) | Speed; no loss below 45 Hz |
| ICA | Extended Infomax (Lee et al., 1999), components explaining 99 % of variance, seed 97, fitted on good channels, decimated to ~100 Hz | A fixed seed gives a reproducible decomposition |
| Ocular ICs | Adaptive z of the correlation with EOG > 3 **or** \|r\| ≥ 0.6. Without an EOG channel, Fp1/Fp2 serve as proxies: \|r\| ≥ 0.7 **and** the component must be blink-like (excess kurtosis ≥ 3) | The z criterion alone cannot fire with few components (max z = (n−1)/√n), so an absolute floor is added. A proxy is itself part of the mixture, so correlation alone also picks frontal brain components; the kurtosis condition prevents that (tested without blinks) |
| Cardiac ICs | MNE `find_bads_ecg` (correlation, automatic threshold), only when an ECG channel exists | |
| Muscle ICs | MNE `find_bads_muscle` (spectral slope, focal topography, low smoothness; Dharmaprani et al., 2016), threshold 0.9 | |
| Safety cap | At most 30 % of components removed (the strongest are kept) | Prevents over-cleaning; a warning is raised when the cap applies |
| Bad channels | Spherical-spline interpolation (Perrin et al., 1989) after ICA | Dropped instead if positions are missing |
| Reference | Common average, after interpolation | Standard for spectral topography; it lowers broadly distributed power |
| Epochs | 2 s, non-overlapping; reject peak-to-peak > 150 µV or < 1 µV | 0.5 Hz resolution; the channels causing rejections are logged |

> [!WARNING]
> **Slow-wave or infra-slow work:** the 1 Hz high-pass removes the signal. Lower `l_freq` and disable ICA, or fit ICA on a 1 Hz copy (roadmap). For sleep, use `run_sleep.py`.

## 4. Spectral analysis (`spectral`)

| Item | Default | Rationale |
|---|---|---|
| Estimator | Welch (1967) with the 2-s epochs as segments: one Hamming-windowed periodogram per epoch, averaged over clean epochs. `welch_overlap` applies only when `welch_window_s` is shorter than the epoch; `spectral.json` records `segments_per_epoch` and the methods text follows it | Standard resting-state PSD; 0.5 Hz resolution |
| Bands | δ 1–4 · θ 4–8 · α 8–13 · β 13–30 · γ 30–45 Hz | Conventional bands (cf. Babiloni et al., 2020). Edges vary across the literature, so state them. Consider individual bands anchored to the alpha peak (Klimesch, 1999) |
| Band power | Trapezoid integral with exact band edges, µV² | Adjacent bands add up exactly (tested) |
| Relative power | Band / power over 1–45 Hz, per channel on the epoch-averaged PSD (ratio of means); global and regional values are channel means of that ratio, and the bootstrap recomputes exactly that | Reduces between-subject differences due to skull and impedance. Every band must lie inside `relative_to`, and every band inside the preprocessing pass-band (validated) |
| Uncertainty | 95 % percentile bootstrap over epochs, 2000 resamples, fixed seed | Within-recording precision; **not** between-subject variability |
| Alpha peak | Local maximum in 7–14 Hz of the PSD residual above the 1/f fit, required to exceed 0.05 log10 units; also the centre of gravity | Reported as absent when no peak rises above the background (Corcoran et al., 2018). The peak is a PSD bin, so its precision is the 0.5 Hz resolution whatever the printed decimals |
| Aperiodic exponent | Linear fit of log10 PSD vs log10 f over 2–40 Hz, excluding 7–14 Hz | Simplified; for hypothesis tests about the 1/f component use specparam (Donoghue et al., 2020) |
| Gamma | Reported, with caution | Scalp gamma is strongly contaminated by muscle activity (Whitham et al., 2007; Muthukumaraswamy, 2013) |
| Time-frequency | Spectrogram, 2-s Hamming, 50 % overlap, channel mean | Overview of non-stationarity (drowsiness, state changes) |

## 5. Connectivity (`connectivity`, off by default)

| Item | Default |
|---|---|
| Estimator | Multitaper cross-spectra averaged within bands (MNE-Connectivity) |
| Metrics | Debiased squared wPLI (Vinck et al., 2011) and \|imaginary coherency\| (Nolte et al., 2004). Neither is driven by zero-lag volume conduction |
| Null (optional) | Independent epoch shuffling per channel; 95th-percentile threshold per edge, **uncorrected** (about 5 % of edges exceed it under the null) |
| Low frequencies | Multitaper estimates need ≥ 5 cycles per epoch: with 2-s epochs, values below 2.5 Hz (most of delta) are unreliable. Use longer epochs (`preprocess.epoch_length_s`) for delta connectivity |
| Tested | Instantaneous mixing yields wPLI ≈ 0, while coherence is inflated |

For interpretation pitfalls, see Bastos & Schoffelen (2016).

## 6. Group statistics (`group_statistics.py`)

| Item | Default |
|---|---|
| Measure | log10 absolute power (approximately normal) or relative power |
| Unit | Global, region or channel |
| Tests | Welch t (unequal variances), Mann-Whitney U, paired t, Wilcoxon signed-rank |
| Effect sizes | Hedges' g with an approximate 95 % CI (Hedges, 1981); d_z for paired designs (Lakens, 2013); rank-biserial r for Mann-Whitney and matched-pairs rank-biserial r = (W+ − W−)/(W+ + W−) for Wilcoxon (Kerby, 2014) |
| Multiple comparisons | Benjamini–Hochberg FDR by default (Benjamini & Hochberg, 1995), or Holm (1979) or Bonferroni, across all bands × units in one family |
| Design checks | A `group` manifest needs an independent test and a `condition` manifest a paired one; duplicate rows and subjects in both groups are refused |
| Calibration | Under the null, the per-test false-positive rate is ≤ α over 30 simulated studies (a smoke test: it would not detect a subtly wrong correction) |

> [!NOTE]
> **Not yet implemented:** cluster-based permutation over sensors (Maris & Oostenveld, 2007), which is preferred for channel-level inference, and mixed models for repeated measures.

## 7. Validation suite (`tests/`)

| Test | Ground truth |
|---|---|
| Pure 10 Hz sine, amplitude 10 µV | Absolute α power = 50 µV² (±3 %), relative α > 99 %, peak at 10 Hz |
| White noise, σ = 5 µV | Relative power ∝ bandwidth (±5 %), β power = σ²·17/125, exponent ≈ 0, no α peak |
| Pink background + posterior 10.5 Hz alpha | Peak 10.5 ± 0.5 Hz, occipital α > 2× frontal, exponent ≈ 1 |
| Planted flat (F7), noisy (T8), 50 Hz, blinks | QC flags exactly F7 and T8 and finds 50 Hz; Fp1/Fp2 not flagged; ICA removes the ocular IC; Fp1 blink amplitude falls by > 50 % |
| 20 ms-lagged alpha coupling O1–F4 | wPLI > 0.5 for that pair in α; ≈ 0 elsewhere and in β |
| Format round-trips | EDF, FIF and BrainVision load with identical signals (r > 0.999); BIDS loads with the expected channels and protects the dataset root |
| Reproducibility | Re-running from `config_used.json` gives a byte-identical `band_power.csv` |
| Security | No shell or dynamic code in scripts; outputs cannot land in, or around, the data folder; path traversal, unknown keys and out-of-range parameters are rejected; inputs are hashed and verified unchanged (a change is exit code 1); derivatives carry no date or subject block |

> [!IMPORTANT]
> **Benchmarks to add before relying on the resting-state pipeline in a study:**
> - EEG Motor Movement/Imagery (PhysioNet; eyes-open vs eyes-closed alpha)
> - MNE `sample` and `eegbci`
> - An OpenNeuro resting-state dataset with published band-power values
>
> Compare against an independent pipeline (e.g. EEGLAB + clean_rawdata) and report the agreement.

## References

- Babiloni C et al. (2020). IFCN recommendations on frequency and topographic analysis of resting state EEG rhythms. *Clin Neurophysiol* 131:285–307.
- Bastos AM, Schoffelen J-M (2016). A tutorial review of functional connectivity analysis methods and their interpretational pitfalls. *Front Syst Neurosci* 9:175.
- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate. *J R Stat Soc B* 57:289–300.
- Bigdely-Shamlo N et al. (2015). The PREP pipeline. *Front Neuroinform* 9:16.
- Corcoran AW et al. (2018). Toward a reliable, automated method of individual alpha frequency quantification. *Psychophysiology* 55:e13064.
- Dharmaprani D et al. (2016). A comparison of independent component analysis algorithms and measures to discriminate between EEG and artifact components. *IEEE EMBC*.
- Donoghue T et al. (2020). Parameterizing neural power spectra into periodic and aperiodic components. *Nat Neurosci* 23:1655–1665.
- Gramfort A et al. (2013). MEG and EEG data analysis with MNE-Python. *Front Neurosci* 7:267.
- Hedges LV (1981). *J Educ Stat* 6:107–128.
- Holm S (1979). *Scand J Stat* 6:65–70.
- Kerby DS (2014). The simple difference formula: an approach to teaching nonparametric correlation. *Compr Psychol* 3:11.IT.3.1.
- Klimesch W (1999). EEG alpha and theta oscillations reflect cognitive and memory performance. *Brain Res Rev* 29:169–195.
- Lakens D (2013). Calculating and reporting effect sizes. *Front Psychol* 4:863.
- Lee T-W, Girolami M, Sejnowski TJ (1999). Extended infomax. *Neural Comput* 11:417–441.
- Maris E, Oostenveld R (2007). Nonparametric statistical testing of EEG- and MEG-data. *J Neurosci Methods* 164:177–190.
- Muthukumaraswamy SD (2013). High-frequency brain activity and muscle artifacts in MEG/EEG. *Front Hum Neurosci* 7:138.
- Nolte G et al. (2004). Identifying true brain interaction from EEG data using the imaginary part of coherency. *Clin Neurophysiol* 115:2292–2307.
- Pernet C et al. (2019). EEG-BIDS. *Sci Data* 6:103.
- Pernet C et al. (2020). Issues and recommendations from the OHBM COBIDAS MEEG committee. *Nat Neurosci* 23:1473–1483.
- Perrin F et al. (1989). Spherical splines for scalp potential and current density mapping. *Electroencephalogr Clin Neurophysiol* 72:184–187.
- Vinck M et al. (2011). An improved index of phase-synchronization (debiased wPLI). *NeuroImage* 55:1548–1565.
- Welch PD (1967). *IEEE Trans Audio Electroacoust* 15:70–73.
- Whitham EM et al. (2007). Scalp electrical recording during paralysis. *Clin Neurophysiol* 118:1877–1888.
- Widmann A, Schröger E, Maess B (2015). Digital filter design for electrophysiological data. *J Neurosci Methods* 250:34–46.
- Winkler I et al. (2015). On the influence of high-pass filtering on ICA-based artifact reduction in EEG-ERP. *IEEE EMBC*.
