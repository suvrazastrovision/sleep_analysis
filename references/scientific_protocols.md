# Scientific protocols: defaults, rationale and validation

Each default below is a field in `PipelineConfig` (`scripts/_common.py`). The
resolved values of every run are saved in `config_used.json`.

## 1. Data ingestion
| Item | Default | Rationale |
|---|---|---|
| Formats | EDF/EDF+, BDF, FIF, BrainVision (.vhdr), EEG-BIDS | Read with MNE-Python and MNE-BIDS readers; the file is opened read-only |
| Channel names | EDF prefixes/suffixes stripped (`EEG Fp1-REF` → `Fp1`), case matched to the montage | Needed for positions, interpolation and topomaps |
| Channel types | names containing `EOG`, `LOC/ROC/E1/E2` → eog; `ECG/EKG` → ecg; `EMG` → emg | EDF does not store channel types reliably. Override with `load.channel_types` |
| Montage | `standard_1020` (template positions) | Template positions are adequate for sensor-space interpolation and topomaps. They are not adequate for source modelling |
| Integrity | SHA-256 of every source file before and after the run | Proves the original data were not modified |
| Privacy | acquisition date and subject info are not copied to outputs | Data minimisation |

## 2. Quality control (`qc`)
| Check | Default | Notes |
|---|---|---|
| Flat channel | robust SD (1.4826 × MAD) of the 1–40 Hz signal < 0.5 µV | Disconnected electrode or saturated amplifier |
| High amplitude | robust z of log robust SD > 4 | Uses the median/MAD, so a few bad channels cannot mask each other. Robust SD ignores sparse transients (blinks), which ICA handles instead |
| Low correlation | max \|r\| with any other channel < 0.4 in > 25 % of 1-s windows | "Correlation" criterion of the PREP pipeline (Bigdely-Shamlo et al., 2015) |
| HF noise | robust z of log(power 55–100 Hz / power 1–40 Hz) > 4 | Line harmonics excluded. EMG or poor contact |
| Clipping | > 0.1 % of samples at the channel extreme | |
| Line noise | 50/60 Hz peak ≥ 10 dB above the median of ±2–6 Hz flanks | The detected frequency drives the automatic notch filter |
| Status | `fail` if > 20 % of channels are bad or < 4 are good; `warn` for any bad channel or issue | When QC fails, the pipeline stops unless `--force` is given |

## 3. Preprocessing (`preprocess`)
| Step | Default | Rationale |
|---|---|---|
| Notch | auto (detected line frequency + harmonics < Nyquist) | Applied only when line noise is detected |
| Band-pass | 1–45 Hz, zero-phase FIR, Hamming window, firwin design | A 1 Hz high-pass improves ICA decomposition (Winkler et al., 2015). Zero-phase filtering adds no latency shift (Widmann et al., 2015). For slow-wave or infra-slow work, lower `l_freq` and disable ICA, or fit ICA on a 1 Hz copy (roadmap) |
| Resample | 250 Hz (never below 2.5 × h_freq) | Speed; no loss below 45 Hz |
| ICA | extended Infomax (Lee et al., 1999), components explaining 99 % of variance, seed 97, fit on good channels, decimated to ~100 Hz | Deterministic seed → reproducible decomposition |
| Ocular ICs | adaptive z of the correlation with EOG > 3 **or** \|r\| ≥ 0.6 (≥ 0.7 when Fp1/Fp2 serve as proxies) | The z criterion alone cannot fire with few components (max z = (n−1)/√n), so an absolute floor is added |
| Cardiac ICs | MNE `find_bads_ecg` (correlation, auto threshold), only when an ECG channel exists | |
| Muscle ICs | MNE `find_bads_muscle` (spectral slope, focal topography and low smoothness; Dharmaprani et al., 2016), threshold 0.9 | |
| Safety cap | at most 30 % of components removed (strongest kept) | Prevents over-cleaning; a warning is raised when the cap applies |
| Bad channels | spherical-spline interpolation (Perrin et al., 1989) after ICA | Dropped instead if positions are missing |
| Reference | common average, after interpolation | Standard for spectral topography. Note that it lowers broadly distributed power |
| Epochs | 2-s non-overlapping, reject peak-to-peak > 150 µV or < 1 µV | Gives 0.5 Hz resolution. Channels causing rejections are logged |

## 4. Spectral analysis (`spectral`)
| Item | Default | Rationale |
|---|---|---|
| Estimator | Welch (1967): 2-s Hamming segments, 50 % overlap, averaged over epochs | Standard resting-state PSD; resolution 0.5 Hz |
| Bands | δ 1–4, θ 4–8, α 8–13, β 13–30, γ 30–45 Hz | Conventional bands (cf. Babiloni et al., 2020). Edges vary across the literature, so state them in methods. Consider individual bands anchored to the alpha peak (Klimesch, 1999) |
| Band power | trapezoid integral with exact band edges, µV² | Adjacent bands add up exactly (tested) |
| Relative power | band / power over 1–45 Hz | Reduces between-subject differences in skull and impedance |
| Uncertainty | 95 % percentile bootstrap over epochs, 2000 resamples, fixed seed | Within-recording precision; this is not between-subject variability |
| Alpha peak | local maximum in 7–14 Hz of the PSD residual above the 1/f fit, required to be > 0.05 log10 units; also centre of gravity | Reported as absent when no peak rises above the background (Corcoran et al., 2018) |
| Aperiodic exponent | linear fit of log10 PSD vs log10 f over 2–40 Hz excluding 7–14 Hz | Simplified. For hypothesis tests about the 1/f component use specparam (Donoghue et al., 2020) |
| Gamma | reported, with caution | Scalp gamma is strongly contaminated by muscle activity (Whitham et al., 2007; Muthukumaraswamy, 2013) |
| Time-frequency | spectrogram, 2-s Hamming, 50 % overlap, channel mean | Overview of non-stationarity (drowsiness, state changes) |

## 5. Connectivity (`connectivity`, off by default)
Multitaper cross-spectra averaged within bands (MNE-Connectivity). The default
metrics are debiased squared wPLI (Vinck et al., 2011) and |imaginary
coherency| (Nolte et al., 2004). Neither is driven by zero-lag volume
conduction; a test confirms that instantaneous mixing yields wPLI ≈ 0 while
coherence is inflated. The optional null uses independent epoch shuffling per
channel, with a 95th-percentile threshold per edge. See Bastos & Schoffelen
(2016) for interpretation pitfalls.

## 6. Group statistics (`group_statistics.py`)
- Measure: log10 absolute power (approximately normal) or relative power. Unit: global, region or channel.
- Tests: Welch t (unequal variances), Mann-Whitney U, paired t, Wilcoxon signed-rank.
- Effect sizes: Hedges' g with an approximate 95 % CI (Hedges, 1981); d_z for paired designs (Lakens, 2013); rank-biserial r for the rank tests.
- Multiple comparisons: Benjamini–Hochberg FDR by default (Benjamini & Hochberg, 1995), or Holm (1979) or Bonferroni, across all bands × units in one family.
- Calibration test: under the null, the per-test false-positive rate is ≤ α over 30 simulated studies.
- Not yet implemented: cluster-based permutation over sensors (Maris & Oostenveld, 2007), which is preferred for channel-level inference; and mixed models for repeated measures.

## 7. Validation suite (`tests/`)
| Test | Ground truth |
|---|---|
| Pure 10 Hz sine, amplitude 10 µV | absolute α power = 50 µV² (±3 %), relative α > 99 %, peak 10 Hz |
| White noise σ = 5 µV | relative power ∝ bandwidth (±5 %), β power = σ²·17/125, exponent ≈ 0, no α peak |
| Pink background + posterior 10.5 Hz alpha | peak 10.5 ± 0.5 Hz, occipital α > 2× frontal, exponent ≈ 1 |
| Planted flat (F7), noisy (T8), 50 Hz, blinks | QC flags exactly F7 and T8 and finds 50 Hz; Fp1/Fp2 are not flagged; ICA removes the ocular IC; Fp1 blink amplitude falls by > 50 % |
| 20 ms-lagged alpha coupling O1–F4 | wPLI > 0.5 for that pair in α, ≈ 0 elsewhere and in β |
| Format round-trips | EDF, FIF, BrainVision and BIDS load with identical signals (r > 0.999) |
| Reproducibility | re-running from `config_used.json` gives byte-identical `band_power.csv` |
| Security | no shell or dynamic code in scripts; outputs cannot land in the data folder; path traversal, unknown keys and out-of-range parameters are rejected; inputs are hashed and verified unchanged |

Benchmark datasets to add before relying on the skill in a study: EEG Motor
Movement/Imagery (PhysioNet; eyes-open vs eyes-closed alpha), MNE `sample`
and `eegbci`, and an OpenNeuro resting-state dataset with published
band-power values. Compare against an independent pipeline (for example
EEGLAB + clean_rawdata) and report the agreement.

## References
- Babiloni C. et al. (2020) IFCN recommendations on frequency and topographic analysis of resting state EEG rhythms. *Clin Neurophysiol* 131:285–307.
- Bastos A.M., Schoffelen J.-M. (2016) A tutorial review of functional connectivity analysis methods and their interpretational pitfalls. *Front Syst Neurosci* 9:175.
- Benjamini Y., Hochberg Y. (1995) *J R Stat Soc B* 57:289–300.
- Bigdely-Shamlo N. et al. (2015) The PREP pipeline. *Front Neuroinform* 9:16.
- Corcoran A.W. et al. (2018) Toward a reliable, automated method of individual alpha frequency quantification. *Psychophysiology* 55:e13064.
- Dharmaprani D. et al. (2016) A comparison of independent component analysis algorithms and measures to discriminate between EEG and artifact components. *IEEE EMBC*.
- Donoghue T. et al. (2020) Parameterizing neural power spectra into periodic and aperiodic components. *Nat Neurosci* 23:1655–1665.
- Gramfort A. et al. (2013) MEG and EEG data analysis with MNE-Python. *Front Neurosci* 7:267.
- Hedges L.V. (1981) *J Educ Stat* 6:107–128. Holm S. (1979) *Scand J Stat* 6:65–70.
- Klimesch W. (1999) EEG alpha and theta oscillations reflect cognitive and memory performance. *Brain Res Rev* 29:169–195.
- Lakens D. (2013) Calculating and reporting effect sizes. *Front Psychol* 4:863.
- Lee T.-W., Girolami M., Sejnowski T.J. (1999) Extended infomax. *Neural Comput* 11:417–441.
- Maris E., Oostenveld R. (2007) Nonparametric statistical testing of EEG- and MEG-data. *J Neurosci Methods* 164:177–190.
- Muthukumaraswamy S.D. (2013) High-frequency brain activity and muscle artifacts in MEG/EEG. *Front Hum Neurosci* 7:138.
- Nolte G. et al. (2004) Identifying true brain interaction from EEG data using the imaginary part of coherency. *Clin Neurophysiol* 115:2292–2307.
- Pernet C. et al. (2019) EEG-BIDS. *Sci Data* 6:103.
- Pernet C. et al. (2020) Issues and recommendations from the OHBM COBIDAS MEEG committee. *Nat Neurosci* 23:1473–1483.
- Perrin F. et al. (1989) Spherical splines for scalp potential and current density mapping. *Electroencephalogr Clin Neurophysiol* 72:184–187.
- Vinck M. et al. (2011) An improved index of phase-synchronization (debiased wPLI). *NeuroImage* 55:1548–1565.
- Welch P. (1967) *IEEE Trans Audio Electroacoust* 15:70–73.
- Whitham E.M. et al. (2007) Scalp electrical recording during paralysis. *Clin Neurophysiol* 118:1877–1888.
- Widmann A., Schröger E., Maess B. (2015) Digital filter design for electrophysiological data. *J Neurosci Methods* 250:34–46.
- Winkler I. et al. (2015) On the influence of high-pass filtering on ICA-based artifact reduction in EEG-ERP. *IEEE EMBC*.
