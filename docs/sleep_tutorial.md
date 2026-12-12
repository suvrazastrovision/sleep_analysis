# Sleep EEG analysis with eeg-analysis-skill: a step-by-step tutorial

This tutorial takes you from an overnight recording to a results section you can put in a
manuscript. It covers REM/NREM staging, sleep architecture, stage-specific spectral power, sleep
spindles and slow waves. The worked example is a real, public night: Sleep-EDF Expanded,
recording **SC4001**. Every number quoted below comes from the files the pipeline wrote for that
night; none was typed by hand.

> **Scope.** This skill is for research only. It describes signal properties. It does not diagnose
> sleep disorders, it does not analyse respiration or SpO2, and automatic staging is not a substitute
> for scoring by a qualified sleep technologist.

---

## Contents
1. [What you need](#1-what-you-need)
2. [Get data](#2-get-data)
3. [Inspect the recording before analysing it](#3-inspect-the-recording-before-analysing-it)
4. [Decide the analysis parameters](#4-decide-the-analysis-parameters)
5. [Run the pipeline](#5-run-the-pipeline)
6. [What the pipeline wrote](#6-what-the-pipeline-wrote)
7. [Interpret the results, section by section (worked example)](#7-interpret-the-results-section-by-section-worked-example)
8. [Group comparisons](#8-group-comparisons)
9. [How good is the automatic staging? (benchmark)](#9-how-good-is-the-automatic-staging-benchmark)
10. [Write it up as a scientific report (worked example)](#10-write-it-up-as-a-scientific-report-worked-example)
11. [Checklist and common mistakes](#11-checklist-and-common-mistakes)

---

## 1. What you need

| Requirement | Detail |
|---|---|
| Python | 3.10 or newer |
| Install | `pip install -e ".[sleep,test]"` from the repository root. `[sleep]` installs the pinned YASA 0.8.1 |
| Check the install | `python -m pytest` runs every validation test, resting and sleep. All must pass before you trust any output |
| Recording | EDF/EDF+, BDF, FIF or BrainVision; overnight (≥ 4 h by default); sampling rate ≥ 100 Hz |
| Channels | at least one EEG derivation. Central (`C4-M1`, `C3-M2`) is preferred for automatic staging. Optional: EOG (needed for automatic REM/N1 discrimination; **two** EOG channels, LOC and ROC, for rapid-eye-movement detection) and a chin EMG |
| Expert hypnogram (optional, recommended) | EDF+ annotation file (e.g. Sleep-EDF `*-Hypnogram.edf`), or a CSV with a `stage` column: one row per 30-s epoch from the recording start, labels `W, N1, N2, N3, R` (or R&K `S1–S4`, `?`, `Movement time`) |
| Lights-off / lights-on (recommended) | in seconds from the recording start. Usually taken from the lab log |

Run every command from the repository root. The scripts live in `scripts/`.

---

## 2. Get data

### 2a. Public data: Sleep-EDF Expanded (used in this tutorial)
Sleep-EDF Expanded (Kemp et al., 2000; PhysioNet; licence ODC-By 1.0). Each Sleep Cassette (SC)
night is a ~20-h ambulatory recording of a healthy adult. It has:
- **EEG:** Fpz-Cz and Pz-Oz at 100 Hz.
- **EOG:** one horizontal channel.
- **EMG:** a chin channel stored as a slow envelope.
- **Scoring:** expert Rechtschaffen & Kales hypnograms.

MNE downloads it into its own data folder (`~/mne_data`), outside the repository:

```python
import mne
files = mne.datasets.sleep_physionet.age.fetch_data(subjects=[0], recording=[1])
psg, hypnogram = files[0]   # .../SC4001E0-PSG.edf, .../SC4001EC-Hypnogram.edf
```

> **Licence.** Cite Kemp et al. (2000) and Goldberger et al. (2000, PhysioNet) in any output that
> uses these data.

### 2b. Your own data
- Export the recording to EDF+ (most PSG systems can). Keep the original file untouched: the
  pipeline opens it read-only, records its SHA-256 before and after the run, and refuses to write
  anything into its folder.
- Export the expert scoring with the same start time as the recording. Misaligned scoring is
  **refused**, never silently shifted.
- **Never** use integer stage codes in a CSV. `4` means S4 in R&K but REM in YASA, so the skill
  rejects them as ambiguous.
- Do not commit patient recordings to git. `.gitignore` already excludes `*.edf`, `*.bdf`,
  `*.fif` and `*.vhdr`.

---

## 3. Inspect the recording before analysing it

Two commands read the file and print a summary. They write nothing.

```bash
python scripts/load_data.py ~/mne_data/physionet-sleep-data/SC4001E0-PSG.edf --montage none --keep-derivation-names
python scripts/sleep_staging.py ~/mne_data/physionet-sleep-data/SC4001E0-PSG.edf \
       --hypnogram ~/mne_data/physionet-sleep-data/SC4001EC-Hypnogram.edf
```

Check four things:
1. **Channel types.** `EEG Fpz-Cz` becomes `Fpz-Cz` (eeg), `EOG horizontal` becomes `horizontal`
   (eog), `EMG submental` becomes `submental` (emg), and `Resp oro-nasal` and `Temp rectal` are
   typed `misc`. If anything is typed wrongly, fix it with `load.channel_types` in a config file.
2. **Duration and sampling rate** are adequate.
3. **Hypnogram stage counts.** No stage should be implausibly empty.
4. **Derivation names are intact** (`Fpz-Cz`, not `Fpz`). The reference electrode defines the
   signal.

---

## 4. Decide the analysis parameters

Make these decisions **before** you look at any result, and record them, for example in a
pre-registration or analysis plan.

| Decision | Options | Recommendation |
|---|---|---|
| Hypnogram source | `expert`, `auto`, `both` | If expert scoring exists, use `both`: expert stages drive every result and automatic staging is reported only as agreement |
| Analysis window | lights-off/on; or `--trim-wake-min N`; or whole recording | Lights-off/on from the lab log. Without them, TIB, sleep onset latency and sleep efficiency depend on an arbitrary window (a warning is raised). Sleep-EDF SC files have no lights times, so the example uses `--trim-wake-min 30` |
| Staging EEG | default preference C4-M1 > C3-M2 > … > Fpz-Cz | Use a central derivation if you have one. YASA was trained mainly on central EEG |
| Analysed EEG | default: all EEG channels | List them explicitly (`--eeg`) so that auxiliary channels can never slip in |
| Age, sex | `--age`, `--sex` | Pass them if known; the classifier uses them as features |
| Bands, detectors | defaults in `references/sleep_protocols.md` | Change only with a reason, and report the change |

For any non-default setting, start from the printed default configuration and edit only what you
need:
```bash
python scripts/run_sleep.py --input night.edf --out tmp --print-default-config > sleep.json
```
Unknown keys and out-of-range values are rejected. For example, `spectral.l_freq` above the
slow-wave band is refused because it would remove the slow waves you want to measure.

---

## 5. Run the pipeline

### Command line (the worked example)
```bash
python scripts/run_sleep.py \
  --input     ~/mne_data/physionet-sleep-data/SC4001E0-PSG.edf \
  --hypnogram ~/mne_data/physionet-sleep-data/SC4001EC-Hypnogram.edf \
  --staging both --eeg Fpz-Cz Pz-Oz --staging-eeg Fpz-Cz --eog horizontal \
  --trim-wake-min 30 \
  --out results/SC4001
```

Exit codes:

| Code | Meaning |
|---|---|
| `0` | Success |
| `2` | Bad input or parameters; the JSON `error` says why |
| `3` | QC failed. QC, hypnogram and report are written; spectra and events are not. Read `sleep_qc.json`, then decide whether `--force` is justified |
| `1` | Unexpected error, with a traceback |

### Through Claude (the skill)
Ask in plain language, for example: *"Analyse the REM and NREM sleep in
~/mne_data/physionet-sleep-data/SC4001E0-PSG.edf using the expert hypnogram SC4001EC-Hypnogram.edf;
no lights-off times are available."*

Claude chooses `run_sleep.py`, runs it, and summarises `findings.json`. It reports QC first, then
the hypnogram source, then the results and every warning. It never computes or invents a number
itself.

### Re-running exactly
`results/SC4001/config_used.json` holds every resolved parameter. To reproduce the run, change
`output_dir` and run `python scripts/run_sleep.py --config results/SC4001/config_used.json`. The
tables are byte-identical; a test checks this.

---

## 6. What the pipeline wrote

| File | What it is | Use it for |
|---|---|---|
| `report.html` | Self-contained report: findings, tables, figures, methods, provenance | Reading and sharing |
| `findings.json` | Rule-generated findings, warnings, **methods paragraph** | Quoting into a manuscript |
| `sleep_qc.json` | QC status, fatal issues, artifact epochs per stage, channel flags | Data-quality section |
| `sleep_staging.json` | Hypnogram source, staging channels, YASA version, confidence | Methods; limitations |
| `sleep_architecture.json` | TIB, TST, SE, SOL, WASO, SPT, SME, stage minutes and %, latencies, awakenings, transitions | Table 1 |
| `stage_spectra.json`, `tables/stage_band_power.csv` | Band power per stage and channel with 95 % CIs; NREM SWA | Table 2, Figure 3 |
| `sleep_events.json`, `tables/spindles.csv`, `slow_waves.csv`, `rems.csv` | Event summaries, and one row per detected event | Table 3, Figure 4 |
| `agreement.json` | Expert vs automatic: accuracy, κ, F1 per stage, confusion matrix | Staging validity |
| `tables/hypnogram.csv`, `hypnodensity.csv` | Per-epoch stage, artifact flag, automatic probabilities | Custom plots; audits |
| `tables/group_features.csv` | One row per feature, for `group_statistics.py --source sleep` | Group studies |
| `figures/*.png` + `*.pdf` | 300-dpi PNG and vector PDF | Manuscript figures |
| `provenance.json`, `config_used.json` | Input hashes, package versions, every step and parameter, warnings | Supplementary material; reproducibility |

---

## 7. Interpret the results, section by section (worked example)

Read the sections **in this order**. Each later section is only as trustworthy as the earlier
ones.

### 7.1 Data quality (`sleep_qc.json`)
SC4001 status: **warn**. The two issues were:
- Line noise is not assessable: the Nyquist frequency is 50 Hz at 100 Hz sampling, so 50/60 Hz
  cannot be checked.
- 52 of 841 epochs in the analysis window (6.2 % of scored epochs) were flagged as artifact.

| Stage | Epochs | Artifact epochs |
|---|---|---|
| W | 188 | 45 |
| N1 | 58 | 4 |
| N2 | 250 | 1 |
| N3 | 220 | 0 |
| R | 125 | 2 |

How to read this:
- **Wake carries most artifacts.** That is expected: wake has movement. Wake spectra are
  therefore based on the cleaner subset (143 epochs).
- **No N3 epoch was rejected.** The artifact rule compares each epoch with epochs of the **same
  stage**, so high-amplitude slow waves are not mistaken for artifact. The resting-state rule
  (150 µV) would have removed a large part of N3.
- **If QC is `fail`**, report no spectral or event results. Report the reason instead.

### 7.2 Where the stages came from (`sleep_staging.json`, `agreement.json`)
In this run the **expert hypnogram drives every result**. Automatic staging was run alongside and
compared with it.

| Measure | SC4001 |
|---|---|
| Epochs compared (analysis window, scored in both) | 841 |
| Accuracy | 78.5 % |
| Cohen's κ | 0.72 |
| F1: W / N1 / N2 / N3 / REM | 0.80 / 0.40 / 0.83 / 0.87 / 0.62 |
| Median classifier confidence | 0.94 |

The confusion matrix shows what is behind those numbers:
- **N1 is the weakest stage**, as it is for human scorers.
- **REM is often called wake:** 40 of 125 expert-REM epochs were scored W. This is plausible
  because only one horizontal EOG channel and no usable chin EMG were available, so REM loses its
  defining EMG atonia cue.

Two cautions:
- **Confidence is not accuracy.** The classifier was 94 % confident on the median epoch, yet it
  agreed with the expert on only 78.5 % of epochs.
- **Fpz-Cz is not what the classifier was mainly trained on.** The pipeline says so in a warning.

If you have **no** expert scoring, every number below rests on automatic stages. Say so explicitly,
and read Section 9 for how much that can be trusted.

### 7.3 Sleep architecture (`sleep_architecture.json`)
| Measure | SC4001 | Definition |
|---|---|---|
| Time in bed (TIB) | 420.5 min | analysis window (here: 30 min of wake kept either side of sleep) |
| Total sleep time (TST) | 326.5 min | N1 + N2 + N3 + REM |
| Sleep efficiency (SE) | 77.6 % | TST / TIB |
| Sleep onset latency (SOL) | 30.0 min | window start → first sleep epoch |
| Wake after sleep onset (WASO) | 34.0 min | wake between first and last sleep epochs |
| Sleep maintenance efficiency | 90.6 % | TST / sleep period time |
| N1 / N2 / N3 / REM (% TST) | 8.9 / 38.3 / 33.7 / 19.1 | |
| REM latency **from sleep onset** | 89.0 min | 119.0 min from window start |
| Awakenings | 10 | runs of wake within the sleep period |

How to read this:
- **SOL = 30.0 min and SE = 77.6 % are partly artefacts of the window choice.** With
  `--trim-wake-min 30`, SOL can never exceed 30 min, and SE is diluted by the 2 × 30 min of
  wake kept around sleep. With real lights-off/on times, both would change. **Always report how
  the window was defined.**
- **REM latency is given from sleep onset**, following the AASM convention. YASA's own
  `sleep_statistics()` measures it from the start of the hypnogram. Here that would be 119.0 min,
  not 89.0 min. Always state the reference point.
- **N3 = 33.7 % comes from R&K scoring.** S3 + S4 were merged into N3. R&K-derived N3 is not
  identical to AASM-scored N3, so do not compare it directly with AASM-scored data.
- **No normal/abnormal labels.** To place values in context, compare them with age-matched
  normative data (e.g. the meta-analysis by Ohayon et al., 2004). Even then, a single night is
  descriptive, and a first laboratory night can differ from habitual sleep (first-night effect).

### 7.4 Stage-specific spectral power (`stage_spectra.json`, `figures/stage_psd.png`)
Absolute power, mean of Fpz-Cz and Pz-Oz, 95 % bootstrap CI over epochs:

| Stage (clean epochs) | SO 0.5–1 Hz | δ 1–4 Hz | σ 12–16 Hz | Relative σ |
|---|---|---|---|---|
| N2 (249) | 43.7 µV² [40.5, 47.1] | 100.4 [95.2, 105.9] | 3.1 [2.9, 3.3] | 2.0 % |
| N3 (220) | 212.6 [198.9, 227.4] | 365.6 [344.5, 389.2] | 2.5 [2.3, 2.6] | 0.5 % |
| REM (123) | 15.6 [14.4, 16.9] | 26.0 [24.5, 27.5] | 1.0 [0.9, 1.0] | 1.6 % |
| NREM SWA (N2+N3, 0.5–4.5 Hz) | 353.1 µV² [327.4, 379.4], 469 epochs | | | |

How to read this:
- **These are the expected physiological signatures, which is a sanity check on the whole chain.**
  - Slow-wave and delta power are highest in N3.
  - The N2 spectrum (and the N3 spectrum) has a peak near 13 Hz: the spindle (sigma) band, visible
    in `stage_psd.png`.
  - REM has the lowest slow-wave power.
- **The CIs measure precision within this night only.** They say nothing about whether a value is
  typical for a population.
- **Absolute power depends on derivation, amplifier and inter-electrode distance.** Compare it only
  within one montage and system. Relative power is more robust but not immune.

### 7.5 Sleep events (`sleep_events.json`, `tables/spindles.csv`, `tables/slow_waves.csv`)

| Event | Channel | n | Density | Property |
|---|---|---|---|---|
| Spindles (N2+N3, 234.5 min searched) | Fpz-Cz | 103 | 0.44 /min | mean 12.91 Hz |
| | Pz-Oz | 36 | 0.15 /min | mean 12.85 Hz |
| Slow waves (N3, 110.0 min searched) | Fpz-Cz | 1302 | 11.84 /min | mean 110.2 µV peak-to-peak |
| | Pz-Oz | 327 | 2.97 /min | mean 98.7 µV peak-to-peak |
| Rapid eye movements | | not analysed | | needs two EOG channels (LOC and ROC) |

How to read this:
- **Event density depends strongly on the derivation and on the detector's thresholds.** The two
  channels here differ about three-fold for spindles and four-fold for slow waves.
- These are bipolar derivations (Fpz-Cz, Pz-Oz), so do **not** compare these densities with
  published values from mastoid-referenced central channels or from other detectors. Compare only
  like with like: the same derivation, detector and parameters.
- **Density is per minute of artifact-free epochs of the searched stages.** Report that
  denominator.

### 7.6 Warnings (`provenance.json → warnings`)
SC4001 raised six warnings. Each belongs in the limitations or methods:
- **R&K stages 3 and 4 merged into AASM N3 (220 epochs).** Goes in the methods.
- **EMG `submental` is a slow envelope and was not used for staging.** A limitation of the
  automatic staging.
- **YASA's classifier was saved with scikit-learn 0.24.2.** Version information. The benchmark is
  what establishes accuracy.
- **Automatic staging used Fpz-Cz,** a non-central derivation. A limitation.
- **The analysis window was trimmed; lights times are unknown.** A limitation for SOL and SE.
- **REM detection was skipped** because there is only one EOG channel. A limitation.

---

## 8. Group comparisons

1. Run `run_sleep.py` on every night with **the same configuration**. Only `--input`,
   `--hypnogram`, `--out` and the lights times should change.
2. Write a manifest CSV:
   ```csv
   subject,group,result_dir
   s01,control,results/s01
   s02,patient,results/s02
   ...
   ```
   For paired designs (e.g. night 1 vs night 2, drug vs placebo), use a `condition` column and one
   row per subject × condition.
3. Choose the features **before** looking at the data. They form the multiple-comparison family.
   The available names are in any `tables/group_features.csv`, for example:
   - `pct_tst_R`
   - `latency_from_onset_R`
   - `SE_pct`
   - `abs_sigma_N2`
   - `abs_swa_NREM(N2+N3)`
   - `spindles_density_per_min`
4. Run:
   ```bash
   python scripts/group_statistics.py manifest.csv --out results/group --source sleep \
          --features pct_tst_R abs_swa_NREM(N2+N3) spindles_density_per_min \
          --test welch --correction fdr_bh
   ```
   Use `--test paired_t` or `wilcoxon` for paired designs, and `mannwhitney` for skewed measures
   such as SOL or WASO.
5. Report for each feature: n per group, mean ± SD, the test, the effect size (Hedges' g or d_z) with
   its 95 % CI, the FDR-adjusted p, and the size of the family. Report **all** pre-specified tests,
   significant or not. With fewer than 10 subjects per group, state that the study is underpowered.

---

## 9. How good is the automatic staging? (benchmark)

Before you trust the automatic hypnogram on your own data, see how it performs against expert
scoring on data you did not tune on. The repository ships a benchmark for exactly this purpose.

### 9.1 What was run

```bash
python validation/sleep_edf_benchmark.py --n-subjects 10 --out <folder outside the repo>
```

- **Data.** Sleep-EDF Expanded, Sleep Cassette subset (Kemp et al., 2000). Night 1 of
  subjects 0–9 (SC4001–SC4091): 10 healthy adults aged 25–34 years. Nights were not
  selected for quality.
- **Reference.** The dataset's expert hypnograms (R&K; S3 + S4 → N3, `?` and movement
  time → unscored).
- **Automatic staging.** YASA 0.8.1 on Fpz-Cz with horizontal EOG. No EMG was used (it is a
  slow envelope in these files) and no age or sex metadata.
- **Analysis window.** Expert hypnogram trimmed to 30 min of wake either side of sleep.
  Only epochs scored in both hypnograms are compared.
- **Pre-registration.** The expectations were written down before any night was run, in
  [`validation/sleep_expectations.md`](../validation/sleep_expectations.md).
- **Tuning.** None on these nights.

Raw outputs: [`validation/results/benchmark_per_night.csv`](../validation/results/benchmark_per_night.csv)
and [`validation/results/benchmark_summary.json`](../validation/results/benchmark_summary.json).
Every number below is copied from these two files.

### 9.2 Results per night

All 10 nights finished with exit code 0, and 9,913 epochs were compared in total.

| Night | Epochs | Accuracy | κ | F1 W | F1 N1 | F1 N2 | F1 N3 | F1 REM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SC4001 | 841 | 78.5 % | 0.716 | 0.805 | 0.400 | 0.832 | 0.875 | 0.618 |
| SC4011 | 1103 | 83.7 % | 0.769 | 0.831 | 0.555 | 0.891 | 0.819 | 0.899 |
| SC4021 | 1025 | 75.2 % | 0.655 | 0.827 | 0.420 | 0.794 | 0.555 | 0.903 |
| SC4031 | 952 | 81.8 % | 0.741 | 0.904 | 0.375 | 0.843 | 0.498 | 0.953 |
| SC4041 | 1235 | 77.3 % | 0.681 | 0.778 | 0.362 | 0.880 | 0.727 | 0.775 |
| SC4051 | 672 | 68.5 % | 0.577 | 0.789 | 0.477 | 0.744 | 0.398 | 0.733 |
| SC4061 | 843 | 87.8 % | 0.825 | 0.812 | 0.580 | 0.935 | 0.917 | 0.846 |
| SC4071 | 976 | 84.3 % | 0.786 | 0.816 | 0.160 | 0.892 | 0.899 | 0.889 |
| SC4081 | 1134 | 84.7 % | 0.795 | 0.914 | 0.536 | 0.792 | 0.871 | 0.844 |
| SC4091 | 1132 | 80.0 % | 0.706 | 0.792 | 0.444 | 0.835 | 0.869 | 0.713 |

### 9.3 Summary across nights

| Metric | Median | IQR | Range |
|---|---:|---|---|
| Accuracy | 80.9 % | 77.6 – 84.2 % | 68.5 – 87.8 % |
| Cohen's κ | 0.729 | 0.687 – 0.782 | 0.577 – 0.825 |
| F1 wake | 0.814 | 0.795 – 0.830 | 0.778 – 0.914 |
| F1 N1 | 0.432 | 0.381 – 0.521 | 0.160 – 0.580 |
| F1 N2 | 0.839 | 0.804 – 0.888 | 0.744 – 0.935 |
| F1 N3 | 0.844 | 0.598 – 0.874 | 0.398 – 0.917 |
| F1 REM | 0.845 | 0.744 – 0.897 | 0.618 – 0.953 |

Pooled over all 9,913 epochs: accuracy 80.5 %, κ 0.733.

**Pooled confusion matrix.** Rows are the expert stage and columns the automatic stage. The
last column is the percentage of each expert stage that the automatic stager labelled the same.

| Expert ↓ / Automatic → | W | N1 | N2 | N3 | REM | Total | Agreement |
|---|---:|---:|---:|---:|---:|---:|---:|
| **W** | **1548** | 80 | 18 | 14 | 100 | 1760 | 88.0 % |
| **N1** | 284 | **288** | 90 | 6 | 96 | 764 | 37.7 % |
| **N2** | 59 | 148 | **3537** | 426 | 142 | 4312 | 82.0 % |
| **N3** | 9 | 0 | 230 | **1244** | 0 | 1483 | 83.9 % |
| **REM** | 62 | 39 | 132 | 1 | **1360** | 1594 | 85.3 % |

### 9.4 The pre-registered expectations

| # | Expectation (written before running) | Observed | Verdict |
|---|---|---|---|
| 1 | Median κ ≥ 0.60 | 0.729 | **Met** |
| 2 | N1 has the lowest per-stage F1 | Median N1 F1 0.432; the next lowest is W at 0.814 | **Met** |
| 3 | N2 and wake F1 ≥ 0.75 | Medians: N2 0.839, W 0.814 | **Met** (on medians; one night, SC4051, has N2 F1 0.744) |
| 4 | No night crashes | 10/10 exit code 0 | **Met** |

Two results are reported here even though no expectation covered them. One night (SC4051)
had κ below 0.60, at 0.577. N3 F1 varied widely, from 0.398 to 0.917.

### 9.5 How to read this

1. **Overall agreement is "substantial", not "expert-level".**
   - The median κ of 0.73 falls in the 0.61–0.80 band that Landis and Koch (1977) call
     substantial.
   - The median accuracy of 80.9 % is below the roughly 83 % average agreement between human
     scorers in the AASM inter-scorer reliability programme (Rosenberg & Van Hout, 2013). That
     is a reference point, not a head-to-head comparison: different scorers, different data.
   - It is also below the roughly 87 % median accuracy that Vallat & Walker (2021) report on
     central derivations. That was expected: these nights use a frontal derivation, Fpz-Cz,
     which the classifier was not mainly trained on, and no EMG.
2. **N1 is unreliable, as it is for human scorers.**
   - Only 37.7 % of expert N1 epochs were labelled N1, and 37.2 % (284 of 764) were labelled
     wake.
   - **Never draw a conclusion from N1 minutes or N1 % based on automatic staging.**
3. **The N2/N3 boundary is the second main source of error.**
   - 426 expert N2 epochs were labelled N3, and 230 expert N3 epochs were labelled N2.
   - N3 F1 is the least stable metric across nights (IQR 0.60–0.87).
   - This is consistent with the 75 µV amplitude criterion for N3 being sensitive to the
     derivation: the experts scored from the recorded montage, and the classifier only sees
     Fpz-Cz. This benchmark cannot establish the cause.
   - **Treat automatic N3 minutes, and any SWA restricted to N3, as approximate.** The
     pipeline's NREM SWA (N2 + N3 together) avoids depending on this boundary, which is why it
     is the default SWA measure.
4. **Wake and REM are usually good, but not always.**
   - REM F1 ranges from 0.62 to 0.95.
   - The lowest value, SC4001, is the night in §7.2 where many expert REM epochs were labelled
     wake. Without chin EMG, REM and quiet wake can look similar on EEG and one EOG channel.
5. **Nights differ.**
   - The worst night (SC4051: κ 0.58, accuracy 68.5 %) is also the shortest (672 epochs).
   - Agreement on one night tells you little about the next. That is why the report gives
     per-night confidence and the hypnodensity, and why §4 recommends `both` whenever expert scoring
     exists.

**What this means for your study.**
- **Expert hypnogram available:** use it (`--staging expert` or `both`). The automatic stager is
  then a cross-check, and its agreement with the experts is reported in every run.
- **Automatic staging only:**
  - Report it as automatic.
  - Quote this benchmark, or better, one run on a subset of your own nights that has been
    expert-scored.
  - Restrict the main conclusions to W, N2, REM and NREM-level measures.
  - Avoid N1 entirely, and present N3-specific values as approximate.

### 9.6 Example: the validation paragraph in a paper

> **Validation of automatic staging.** Before analysis, we evaluated the automatic sleep stager
> (YASA 0.8.1; Vallat & Walker, 2021) against expert scoring on an independent public dataset.
> We used the first night of 10 healthy adults (aged 25–34 years) from the Sleep Cassette
> subset of Sleep-EDF Expanded (Kemp et al., 2000), with the configuration used in this study
> (Fpz-Cz EEG, horizontal EOG, no EMG, no tuning on these data). Expert R&K hypnograms were
> mapped to AASM stages (S3 + S4 → N3). Agreement was computed on the 9,913 epochs scored by
> both methods. Expectations were pre-registered before the evaluation.
>
> Median epoch-by-epoch accuracy was 80.9 % (IQR 77.6–84.2 %; range 68.5–87.8 %), and median
> Cohen's κ was 0.73 (IQR 0.69–0.78; range 0.58–0.83). Median per-stage F1 scores were:
> wake 0.81, N1 0.43, N2 0.84, N3 0.84, REM 0.84. N1 was the least reliable stage: 37 % of
> expert N1 epochs were classified as wake. Disagreements on N3 occurred mostly at the
> N2/N3 boundary. All pre-registered expectations were met (median κ ≥ 0.60; lowest F1 for N1;
> median F1 ≥ 0.75 for N2 and wake; no failed runs). We therefore report N1 only
> descriptively, and we base slow-wave measures on NREM (N2 + N3) rather than on N3 alone.

Change the last sentence to match the decisions you actually made. Cite the benchmark by
repository version or commit, so a reader can re-run exactly this evaluation.

---

## 10. Write it up as a scientific report (worked example)

The text below is a complete example for SC4001, written only from the output files. Copy the
structure; replace the numbers with yours. Text in *italics* is what you must add yourself: the
pipeline cannot know it.

### Methods

> **Participants and recording.** *[Describe participants, consent, ethics approval.]* We
> analysed night 1 of subject SC4001 from the Sleep Cassette subset of the Sleep-EDF Expanded
> database (Kemp et al., 2000; Goldberger et al., 2000). The ambulatory recording (22.08 h) included
> Fpz-Cz and Pz-Oz EEG and horizontal EOG sampled at 100 Hz. Sleep stages had been scored visually
> in 30-s epochs according to Rechtschaffen and Kales (1968). Stages 3 and 4 were merged into AASM
> stage N3 (Iber et al., 2007); unscored and movement-time epochs were excluded from all stage totals.
>
> **Analysis window.** Lights-off and lights-on times were not available. The analysis window
> therefore comprised the sleep period plus 30 min of wake before the first and after the last
> sleep epoch (TIB = 420.5 min).
>
> **Signal processing.** Analyses used eeg-analysis-skill 0.1.0 with MNE-Python 1.13.2 (Gramfort
> et al., 2013) and YASA 0.8.1 (Vallat & Walker, 2021).
> - EEG was band-pass filtered at 0.3–35 Hz (zero-phase, Hamming-windowed FIR), without
>   re-referencing or ICA.
> - A 30-s epoch was excluded as artifact when the robust z-score of its log standard deviation,
>   computed relative to epochs of the same stage, exceeded 4 on either channel, or when it was flat
>   (SD < 0.5 µV).
> - Power spectral density was estimated per epoch with Welch's method (4-s Hamming windows, 50 %
>   overlap) and averaged within each stage over artifact-free epochs.
> - Band power was obtained by trapezoidal integration, and relative power as a fraction of
>   0.5–30 Hz power. 95 % confidence intervals were obtained by bootstrapping epochs (2000 resamples).
> - Spindles were detected in N2+N3 (12–15 Hz, 0.5–2 s; Lacourse et al., 2019). Slow waves were
>   detected in N3 (0.3–1.5 Hz, 75–350 µV peak-to-peak; Massimini et al., 2004; Carrier et al.,
>   2011). Event density was expressed per minute of artifact-free epochs of the searched stages.
>
> **Sleep architecture.** TST was the sum of N1, N2, N3 and REM epochs; sleep onset latency was
> measured from the start of the analysis window to the first epoch of any sleep stage; sleep
> efficiency was TST/TIB; WASO was wake between the first and last sleep epochs; REM latency was
> measured from sleep onset (Berry et al., 2020).
>
> **Automatic staging (comparison only).** The pretrained YASA classifier was applied to Fpz-Cz and
> the horizontal EOG. The chin EMG is stored as a slow envelope in this dataset and was not used.
> Agreement with expert scoring was assessed with accuracy, Cohen's κ and per-stage F1 over epochs
> scored in both hypnograms within the analysis window.
>
> **Reproducibility.** All parameters, input-file hashes and software versions are provided in the
> supplementary `config_used.json` and `provenance.json`.

Most of this text is generated for you in `findings.json → methods`. Edit it for style, never for
numbers.

### Results

> **Data quality.** 52 of 841 epochs (6.2 %) in the analysis window were excluded as artifact
> (wake 45, N1 4, N2 1, N3 0, REM 2).
>
> **Sleep architecture (Table 1, Figure 1).** TST was 326.5 min (SE 77.6 %; SOL 30.0 min; WASO
> 34.0 min; 10 awakenings). N1, N2, N3 and REM made up 8.9 %, 38.3 %, 33.7 % and 19.1 % of TST.
> The first REM epoch occurred 89.0 min after sleep onset.
>
> **Stage-specific spectra (Table 2, Figure 2).** NREM (N2+N3) slow-wave activity (0.5–4.5 Hz)
> was 353.1 µV² (95 % CI 327.4–379.4; 469 epochs). Delta power (1–4 Hz) was 365.6 µV²
> [344.5, 389.2] in N3, 100.4 µV² [95.2, 105.9] in N2 and 26.0 µV² [24.5, 27.5] in REM. The N2
> spectrum showed a sigma-band peak near 13 Hz (relative sigma power 2.0 %, 95 % CI 1.9–2.1 %).
>
> **Sleep events (Table 3).** In 234.5 min of artifact-free N2+N3, 103 spindles were detected at
> Fpz-Cz (0.44/min; mean frequency 12.91 Hz) and 36 at Pz-Oz (0.15/min). In 110.0 min of N3,
> 1302 slow waves were detected at Fpz-Cz (11.84/min; mean peak-to-peak 110.2 µV) and 327 at
> Pz-Oz (2.97/min; 98.7 µV). Rapid eye movements were not analysed: only one EOG channel was
> available.
>
> **Automatic vs expert staging.** Over 841 epochs, automatic staging agreed with expert scoring on
> 78.5 % of epochs (κ = 0.72). Per-stage F1 was 0.80 (W), 0.40 (N1), 0.83 (N2), 0.87 (N3) and
> 0.62 (REM). The most frequent error was REM scored as wake (40 of 125 REM epochs).

Write the results **descriptively**. A single night supports no inferential statement such as
"elevated" or "reduced". Those words need a reference group and a test.

### Figures and tables
| Item | File | Suggested caption |
|---|---|---|
| Figure 1 | `figures/hypnogram.pdf` | Expert (top) and automatic (middle) hypnograms and the automatic per-epoch stage probabilities (bottom). Grey: outside the analysis window. REM is highlighted. |
| Figure 2 | `figures/stage_psd.pdf` | Welch power spectra by stage (artifact-free epochs, mean of Fpz-Cz and Pz-Oz). Note the 13-Hz sigma peak in N2/N3. |
| Figure 3 | `figures/spectrogram.pdf` | Whole-recording spectrogram of Fpz-Cz with the expert hypnogram. |
| Figure 4 | `figures/event_waveforms.pdf` | Peak-locked spindle and negative-peak-locked slow-wave averages per channel. |
| Figure S1 | `figures/confusion_matrix.pdf` | Expert vs automatic staging, row-normalised, with counts. |
| Table 1 | `sleep_architecture.json` | Sleep architecture with definitions |
| Table 2 | `tables/stage_band_power.csv` | Band power per stage with 95 % CIs |
| Table 3 | `sleep_events.json` | Spindle and slow-wave counts, densities and properties |
| Supplement | `config_used.json`, `provenance.json` | Full parameters, software versions and input hashes |

Use the PDF versions for submission: they are vector graphics. Use the 300-dpi PNGs for slides.

### Limitations paragraph (from the warnings)
> Lights-off/on times were unavailable, so time in bed, sleep onset latency and sleep efficiency
> depend on the analysis-window definition. Sleep was scored with Rechtschaffen & Kales rules and
> converted to AASM N3, so N3 may not be directly comparable with AASM-scored data. Spectral and
> event measures were obtained from bipolar frontal-central and parietal-occipital derivations and
> are not directly comparable with mastoid-referenced central derivations. Automatic staging was
> evaluated on a frontal derivation without chin EMG, outside the conditions the classifier was
> mainly trained on. A single night is subject to night-to-night variability.

---

## 11. Checklist and common mistakes

**Before submission, confirm that you have reported each of the following:**
- [ ] Hypnogram source (expert / automatic), scoring rules (AASM version or R&K + conversion)
- [ ] Analysis-window definition (lights-off/on, or how it was approximated)
- [ ] Every derivation used, for staging and for analysis
- [ ] Artifact rule and the number of excluded epochs per stage
- [ ] Filter, PSD method, band edges, absolute/relative definition, CI method
- [ ] Detector, stages searched, parameters, and the density denominator
- [ ] For automatic staging: classifier and version, and agreement or benchmark evidence
- [ ] Software versions and `config_used.json` / `provenance.json` as supplementary material
- [ ] For groups: pre-specified features, test, effect sizes with CIs, correction family, n per group

**Common mistakes**

| Mistake | Why it is wrong | Instead |
|---|---|---|
| Running sleep data through `run_pipeline.py` | 1 Hz high-pass and 150 µV rejection remove slow waves | Use `run_sleep.py` |
| Quoting YASA's `Lat_REM` as REM latency | Measured from lights-off, not sleep onset | Use `latency_from_onset_min.R` |
| Treating classifier confidence as accuracy | High confidence on wrong stages is common (median 0.94 vs 78.5 % agreement here) | Report agreement or benchmark results |
| Comparing spindle densities across montages or detectors | Density depends on derivation and thresholds | Compare like with like |
| Calling a value "abnormal" or "reduced" from one night | No norm, no test | Descriptive wording; compare with age-matched norms or a control group |
| Testing every feature in `group_features.csv` | Large families dilute power and invite fishing | Pre-specify a few features |
| Inferring apnoea, insomnia or narcolepsy | Respiration and SpO2 are not analysed, and diagnosis needs clinical review | Do not |

---

## References
- Berry RB et al. (2020). *The AASM Manual for the Scoring of Sleep and Associated Events*, v2.6. AASM.
- Carrier J et al. (2011). Sleep slow wave changes during the middle years of life. *Eur J Neurosci* 33:758–766.
- Goldberger AL et al. (2000). PhysioBank, PhysioToolkit, and PhysioNet. *Circulation* 101:e215–e220.
- Gramfort A et al. (2013). MEG and EEG data analysis with MNE-Python. *Front Neurosci* 7:267.
- Iber C et al. (2007). *The AASM Manual for the Scoring of Sleep and Associated Events*, 1st ed. AASM.
- Kemp B et al. (2000). Analysis of a sleep-dependent neuronal feedback loop: the slow-wave microcontinuity of the EEG. *IEEE Trans Biomed Eng* 47:1185–1194.
- Lacourse K et al. (2019). A sleep spindle detection algorithm that emulates human expert spindle scoring. *J Neurosci Methods* 316:3–11.
- Landis JR, Koch GG (1977). The measurement of observer agreement for categorical data. *Biometrics* 33:159–174.
- Massimini M et al. (2004). The sleep slow oscillation as a traveling wave. *J Neurosci* 24:6862–6870.
- Ohayon MM, Carskadon MA, Guilleminault C, Vitiello MV (2004). Meta-analysis of quantitative sleep parameters from childhood to old age in healthy individuals. *Sleep* 27:1255–1273.
- Rechtschaffen A, Kales A (1968). *A Manual of Standardized Terminology, Techniques and Scoring System for Sleep Stages of Human Subjects*.
- Rosenberg RS, Van Hout S (2013). The AASM inter-scorer reliability program: sleep stage scoring. *J Clin Sleep Med* 9:81–87.
- Vallat R, Walker MP (2021). An open-source, high-performance tool for automated sleep staging. *eLife* 10:e70092.
