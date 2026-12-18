# Sleep EEG tutorial: from an overnight recording to a results section

<table>
<tr>
<td width="62%">

**You will learn to:**
- run REM/NREM staging, sleep architecture, stage-specific spectra, spindles and slow waves;
- read every output in the right order;
- judge how far automatic staging can be trusted;
- write Methods, Results and Limitations from the output files.

**Worked example:** Sleep-EDF Expanded, night **SC4001**. Every result for SC4001 is copied from the pipeline's output files. The few derived figures (percentages of the confusion matrix in §9) are computed from `validation/results/` and say so.

</td>
<td width="38%">

| Night SC4001 | |
|---|---|
| TST | **326.5 min** |
| Time in bed (trimmed window) | **420.5 min** |
| REM latency (from onset) | **89.0 min** |
| NREM SWA | **353.1 µV²** |
| Auto vs expert κ | **0.72** |

</td>
</tr>
</table>

> [!IMPORTANT]
> **Research use only.** The skill describes signal properties. It does not diagnose sleep disorders and does not analyse respiration or SpO₂. Automatic staging does not replace a qualified scorer.

```mermaid
flowchart LR
    A[1 Setup] --> B[2 Data] --> C[3 Inspect] --> D[4 Decide<br/>parameters] --> E[5 Run]
    E --> F[6 Outputs] --> G[7 Interpret] --> H[8 Groups]
    G --> I[9 Benchmark] --> J[10 Write up] --> K[11 Checklist]
```

**Contents**  
[1 Setup](#1-setup) · [2 Get data](#2-get-data) · [3 Inspect](#3-inspect-the-recording) · [4 Parameters](#4-decide-the-parameters-first) · [5 Run](#5-run-the-pipeline) · [6 Outputs](#6-outputs) · [7 Interpret](#7-interpret-the-results-worked-example) · [8 Groups](#8-group-comparisons) · [9 Benchmark](#9-how-good-is-the-automatic-staging-benchmark) · [10 Write-up](#10-write-the-report-worked-example) · [11 Checklist](#11-checklist-and-common-mistakes) · [References](#references)

---

## 1. Setup

| | |
|---|---|
| **Python** | 3.11 or newer (YASA 0.8.1 requires it) |
| **Install** | `pip install -e ".[sleep,test]"` from the repository root. `[sleep]` pins YASA 0.8.1 |
| **Verify** | `python -m pytest`. All tests must pass before you trust any output |
| **Recording** | EDF/EDF+, BDF, FIF or BrainVision; ≥ 4 h; sampling rate ≥ 100 Hz |
| **Channels** | ≥ 1 EEG derivation (central `C4-M1` or `C3-M2` preferred). Optional: EOG (needed for REM/N1 discrimination; **LOC and ROC** for rapid-eye-movement detection) and chin EMG |
| **Expert hypnogram** *(recommended)* | EDF+ annotations (e.g. `*-Hypnogram.edf`), or a CSV with a `stage` column, one row per 30-s epoch from recording start, labels `W N1 N2 N3 R` (or R&K `S1–S4`, `?`, `Movement time`) |
| **Lights-off / lights-on** *(recommended)* | Seconds from recording start, from the lab log |

Run all commands from the repository root.

---

## 2. Get data

**Public data: Sleep-EDF Expanded** (Kemp et al., 2000; PhysioNet; ODC-By 1.0)

| | Sleep Cassette (SC) night |
|---|---|
| Length | ~22 h ambulatory (SC4001: 22.1 h), healthy adults |
| EEG | Fpz-Cz, Pz-Oz at 100 Hz |
| EOG / EMG | 1 horizontal EOG; chin EMG stored as a slow envelope |
| Scoring | Expert Rechtschaffen & Kales (R&K) |

```python
import mne
files = mne.datasets.sleep_physionet.age.fetch_data(subjects=[0], recording=[1])
psg, hypnogram = files[0]   # SC4001E0-PSG.edf, SC4001EC-Hypnogram.edf (stored in ~/mne_data)
```

> [!NOTE]
> Cite Kemp et al. (2000) and Goldberger et al. (2000) in anything that uses these data.

**Your own data**

| Rule | Why |
|---|---|
| Export to EDF+; keep the original untouched | The pipeline opens inputs read-only, hashes them (SHA-256) before and after the run, and refuses to write into their folder |
| Export scoring with the recording's start time | Misaligned scoring is **refused**, never shifted |
| Never use integer stage codes | `4` means S4 in R&K but REM in YASA, so numeric codes are rejected as ambiguous |
| Never commit recordings | `.gitignore` already excludes `*.edf`, `*.bdf`, `*.fif`, `*.vhdr` |

---

## 3. Inspect the recording

These two commands print a summary and write nothing:

```bash
python scripts/load_data.py ~/mne_data/physionet-sleep-data/SC4001E0-PSG.edf --montage none --keep-derivation-names
python scripts/sleep_staging.py ~/mne_data/physionet-sleep-data/SC4001E0-PSG.edf \
       --hypnogram ~/mne_data/physionet-sleep-data/SC4001EC-Hypnogram.edf
```

| Check | Expected for SC4001 |
|---|---|
| **Channel types** | `Fpz-Cz` → eeg, `horizontal` → eog, `submental` → emg, `Resp oro-nasal` and `Temp rectal` → misc. Fix any error with `load.channel_types` in a config file |
| **Derivation names intact** | `Fpz-Cz`, not `Fpz`; the reference electrode defines the signal |
| **Duration and sampling rate** | Adequate for the analysis |
| **Hypnogram stage counts** | No stage implausibly empty |

---

## 4. Decide the parameters first

> [!IMPORTANT]
> Fix these **before** looking at any result, and record them in a pre-registration or analysis plan.

| Decision | Options | Recommendation |
|---|---|---|
| **Hypnogram source** | `expert` · `auto` · `both` | `both` when expert scoring exists: expert drives results, automatic is reported as agreement |
| **Analysis window** | lights-off/on · `--trim-wake-min N` · whole recording | Lights-off/on from the lab log. Without them, SOL and SE are measured from the recording start (flagged), and with `--trim-wake-min` they are not estimable (null). Sleep-EDF has no lights times, so the example uses `--trim-wake-min 30` |
| **Staging EEG** | default preference C4-M1 > C3-M2 > … > Fpz-Cz | A central derivation; YASA was trained mainly on central EEG |
| **Analysed EEG** | default: all EEG channels | List them with `--eeg`, so auxiliary channels cannot slip in |
| **Age, sex** | `--age`, `--sex` | Pass them if known; the classifier uses them |
| **Bands, detectors** | defaults in [`sleep_protocols.md`](../references/sleep_protocols.md) | Change only with a reason, and report it |

For non-default settings, edit the printed default configuration:

```bash
python scripts/run_sleep.py --input night.edf --out tmp --print-default-config > sleep.json
```

Unknown keys and out-of-range values are rejected. For example, a `spectral.l_freq` above the slow-wave band is refused.

---

## 5. Run the pipeline

```bash
python scripts/run_sleep.py \
  --input     ~/mne_data/physionet-sleep-data/SC4001E0-PSG.edf \
  --hypnogram ~/mne_data/physionet-sleep-data/SC4001EC-Hypnogram.edf \
  --staging both --eeg Fpz-Cz Pz-Oz --staging-eeg Fpz-Cz --eog horizontal \
  --trim-wake-min 30 \
  --out results/SC4001
```

| Exit code | Meaning |
|---|---|
| `0` | Success |
| `2` | Bad input or parameters; the JSON `error` field says why |
| `3` | QC failed: QC, hypnogram and report are written, but spectra and events are not. Read `sleep_qc.json` before considering `--force` |
| `1` | Unexpected error (traceback) |

**Through Claude.** Ask in plain language, for example: *"Analyse REM and NREM sleep in SC4001E0-PSG.edf using the expert hypnogram SC4001EC-Hypnogram.edf; no lights-off times are available."* Claude runs `run_sleep.py` and summarises `findings.json`: QC first, then the hypnogram source, then the results and every warning. It never computes a number itself.

**Reproduce exactly.** Change `output_dir` in `results/SC4001/config_used.json`, then run `python scripts/run_sleep.py --config results/SC4001/config_used.json`. The tables are byte-identical, and a test checks this.

---

## 6. Outputs

| File | Contents | Use for |
|---|---|---|
| `report.html` | Self-contained report: findings, tables, figures, methods, provenance | Reading and sharing |
| `findings.json` | Rule-generated findings, warnings and **methods paragraph** | Quoting into a manuscript |
| `sleep_qc.json` | QC status, issues, artifact epochs per stage, channel flags | Data quality |
| `sleep_staging.json` | Hypnogram source, channels, YASA version, confidence | Methods and limitations |
| `sleep_architecture.json` | TIB, TST, SE, SOL, WASO, SPT, SME, stage minutes and %, latencies, transitions | Table 1 |
| `stage_spectra.json`, `tables/stage_band_power.csv` | Band power per stage and channel, with 95 % CIs; NREM SWA | Table 2 |
| `sleep_events.json`, `tables/{spindles,slow_waves,rems}.csv` | Event summaries and one row per event | Table 3 |
| `agreement.json` | Expert vs automatic: accuracy, κ, F1 per stage, confusion matrix | Staging validity |
| `tables/hypnogram.csv`, `hypnodensity.csv` | Per-epoch stage, artifact flag, stage probabilities | Custom plots and audits |
| `tables/group_features.csv` | One row per feature | Group studies (§8) |
| `figures/*.png` + `*.pdf` | 300-dpi PNG and vector PDF | Slides and manuscript |
| `provenance.json`, `config_used.json` | Input hashes, versions, every step and parameter, warnings | Supplement and reproducibility |

---

## 7. Interpret the results (worked example)

> [!TIP]
> Read the sections **in order**: each one is only as trustworthy as the ones before it.

### 7.1 Data quality · `sleep_qc.json`

**Status: warn.** Two reasons:
- Line noise cannot be assessed: at 100 Hz sampling the Nyquist frequency is 50 Hz.
- 52 of 841 epochs (6.2 %) were flagged as artifact.

| Stage | W | N1 | N2 | N3 | R |
|---|---:|---:|---:|---:|---:|
| Epochs | 188 | 58 | 250 | 220 | 125 |
| Artifact | 45 | 4 | 1 | **0** | 2 |

- **Wake carries most artifacts**, as expected from movement; wake spectra use the 143 clean epochs.
- **No N3 epoch was rejected.** Each epoch is compared with epochs of the *same stage*, so slow waves are not mistaken for artifact. An absolute amplitude rule, such as the resting pipeline's 150 µV peak-to-peak limit, would also hit N3, where slow waves alone reach 75–350 µV.
- **If QC is `fail`:** report the reason, and no spectral or event results.

### 7.2 Where the stages came from · `sleep_staging.json`, `agreement.json`

The **expert hypnogram drives every result**; automatic staging is the cross-check.

<table><tr><td width="45%">

| Measure | SC4001 |
|---|---|
| Epochs compared | 841 |
| Accuracy | 78.5 % |
| Cohen's κ | 0.72 |
| F1 W / N1 / N2 / N3 / REM | 0.80 / 0.40 / 0.83 / 0.87 / 0.62 |
| Median confidence | 0.94 |

</td><td>

<img src="../examples/sleep_SC4001/figures/hypnogram.png" alt="Expert and automatic hypnograms with hypnodensity, SC4001">

</td></tr></table>

- **N1 is the weakest stage**, as it is for human scorers.
- **REM is often called wake:** 40 of 125 expert-REM epochs. With one EOG channel and no usable chin EMG, REM loses its atonia cue.

> [!WARNING]
> **Confidence is not accuracy:** 94 % median confidence, but only 78.5 % agreement. **Fpz-Cz is outside the classifier's main training data**, and the pipeline warns about this. Without expert scoring, everything below rests on automatic stages; see §9.

### 7.3 Sleep architecture · `sleep_architecture.json`

| Measure | SC4001 | Definition |
|---|---:|---|
| Time in bed (TIB) | 420.5 min | Analysis window (30 min of wake kept either side of sleep) |
| Total sleep time (TST) | 326.5 min | N1 + N2 + N3 + REM |
| Sleep efficiency (SE) | not estimable (null) | TST / TIB; needs lights-off and lights-on |
| Sleep onset latency (SOL) | not estimable (null) | Lights-off → first sleep epoch |
| WASO | 34.0 min | Wake between the first and last sleep epochs (excludes wake after the final awakening) |
| Sleep maintenance efficiency | 90.6 % | TST / sleep period time |
| N1 / N2 / N3 / REM | 8.9 / 38.3 / 33.7 / 19.1 % TST | |
| REM latency | 89.0 min | **From sleep onset** (119.0 min from window start) |
| Awakenings | 10 | Runs of wake within the sleep period |

- **SOL and SE are not reported here.** With `--trim-wake-min 30`, SOL would simply equal the 30 min of kept wake and SE would be set by the trim, so both are null and are left out of `group_features.csv`. Report them only from lights-off/on times.
- **State the REM-latency reference point.** The AASM convention measures from sleep onset (89.0 min). YASA's `sleep_statistics()` measures from the hypnogram start (119.0 min).
- **N3 comes from R&K scoring** (S3 + S4), so it is not directly comparable with AASM-scored N3.
- **No normal/abnormal labels.** Compare with age-matched norms (e.g. Ohayon et al., 2004). One night is descriptive, and first-night effects apply.

### 7.4 Stage-specific spectral power · `stage_spectra.json`

<table><tr><td width="55%">

Absolute power, mean of Fpz-Cz and Pz-Oz, with the 95 % bootstrap CI over epochs:

| Stage (epochs) | SO 0.5–1 Hz | δ 1–4 Hz | σ 12–16 Hz | Rel. σ |
|---|---|---|---|---|
| N2 (249) | 43.7 [40.5, 47.1] | 100.4 [95.2, 105.9] | 3.1 [2.9, 3.3] | 2.0 % |
| N3 (220) | 212.6 [198.9, 227.4] | 365.6 [344.5, 389.2] | 2.5 [2.3, 2.6] | 0.5 % |
| REM (123) | 15.6 [14.4, 16.9] | 26.0 [24.5, 27.5] | 1.0 [0.9, 1.0] | 1.6 % |

Units: µV². **NREM SWA** (N2+N3, 0.5–4.5 Hz): **353.1 µV²** [327.4, 379.4], 469 epochs.

</td><td>

<img src="../examples/sleep_SC4001/figures/stage_psd.png" alt="Power spectra by sleep stage, SC4001">

</td></tr></table>

- ✅ **The physiology is as expected, which is a sanity check on the whole chain:** slow-wave power peaks in N3, there is a sigma peak near 13 Hz in N2/N3, and slow-wave power is lowest in REM.
- **The CIs measure precision within one night**, not how typical the values are for a population.
- **Absolute power depends on derivation and hardware.** Compare it only within one montage and system; relative power is more robust.

### 7.5 Sleep events · `sleep_events.json`

<table><tr><td width="55%">

| Event | Channel | n | Density | Property |
|---|---|---:|---:|---|
| Spindles (N2+N3, 234.5 min) | Fpz-Cz | 103 | 0.44 /min | 12.91 Hz |
| | Pz-Oz | 36 | 0.15 /min | 12.85 Hz |
| Slow waves (N3, 110.0 min) | Fpz-Cz | 1302 | 11.84 /min | 110.2 µV p-p |
| | Pz-Oz | 327 | 2.97 /min | 98.7 µV p-p |
| Rapid eye movements | — | — | — | Not analysed: needs LOC + ROC |

</td><td>

<img src="../examples/sleep_SC4001/figures/event_waveforms.png" alt="Average spindle and slow-wave waveforms, SC4001">

</td></tr></table>

- **Density depends on derivation and detector:** here it differs about 3-fold for spindles and 4-fold for slow waves between the two channels.
- **Compare like with like** (same derivation, detector and parameters). Do not compare these bipolar values with published values from mastoid-referenced central channels.
- **Report the denominator:** density is per minute of artifact-free epochs of the stages searched.

### 7.6 Warnings · `provenance.json → warnings`

| Warning | Goes in |
|---|---|
| R&K stages 3 + 4 merged into N3 (220 epochs) | Methods |
| EMG `submental` is a slow envelope and was not used for staging | Limitations |
| YASA classifier was saved with scikit-learn 0.24.2 | Methods (version note; accuracy comes from §9) |
| Automatic staging used Fpz-Cz, a non-central derivation | Limitations |
| Window trimmed; lights times unknown | Limitations (SOL, SE) |
| REM detection skipped: only one EOG channel | Limitations |

---

## 8. Group comparisons

1. **Same configuration for every night.** Only `--input`, `--hypnogram`, `--out` and the lights times change.
2. **Write a manifest.** For paired designs, add a `condition` column with one row per subject × condition.
   ```csv
   subject,group,result_dir
   s01,control,results/s01
   s02,patient,results/s02
   ```
3. **Pre-specify the features.** They form the multiple-comparison family. Names are listed in any `tables/group_features.csv`, e.g. `pct_tst_R`, `latency_from_onset_R`, `SE_pct` (only with lights times), `log10_abs_sigma_N2`, `log10_abs_swa_NREM(N2+N3)`, `spindles_density_per_min`. `--features` is required.
4. **Run:**
   ```bash
   python scripts/group_statistics.py manifest.csv --out results/group --source sleep \
          --features pct_tst_R 'log10_abs_swa_NREM(N2+N3)' spindles_density_per_min \
          --test welch --correction fdr_bh
   ```
   Use `paired_t` or `wilcoxon` for paired designs, and `mannwhitney` for skewed measures such as SOL or WASO.
5. **Report, for each feature:** n per group, mean ± SD, the test, the effect size (Hedges' g or d_z) with its 95 % CI, the FDR-adjusted p, and the family size. Report **all** pre-specified tests. With fewer than 10 subjects per group, state that the study is underpowered.

---

## 9. How good is the automatic staging? (benchmark)

> [!NOTE]
> **Bottom line:** median κ **0.73** (substantial), accuracy **80.9 %** over 10 nights. All four expectations set before the run were met when evaluated on medians; two of them miss on one night (SC4051). The weak spots are **N1** and the **N2/N3 boundary**.

### 9.1 Design

```bash
python validation/sleep_edf_benchmark.py --n-subjects 10 --out <folder outside the repo>
```

| | |
|---|---|
| **Data** | Sleep-EDF SC, night 1 of SC4001–SC4091: 10 healthy adults, 25–34 y, not selected for quality |
| **Reference** | Expert R&K hypnograms (S3 + S4 → N3; `?` and movement time → unscored) |
| **Classifier** | YASA 0.8.1, Fpz-Cz + horizontal EOG; no EMG, no age or sex |
| **Window** | 30 min of wake either side of sleep; only epochs scored by both are compared |
| **Expectations** | [`validation/sleep_expectations.md`](../validation/sleep_expectations.md), written before any run (committed together with the results, so not independently time-stamped) |
| **Tuning** | None on these nights |
| **Raw outputs** | [`benchmark_per_night.csv`](../validation/results/benchmark_per_night.csv), [`benchmark_summary.json`](../validation/results/benchmark_summary.json) |

### 9.2 Summary across nights

All 10 runs exited with code 0; 9,913 epochs were compared. Pooled: accuracy 80.5 %, κ 0.733.

| Metric | Median | IQR | Range |
|---|---:|---|---|
| Accuracy | **80.9 %** | 77.6 – 84.2 % | 68.5 – 87.8 % |
| Cohen's κ | **0.729** | 0.687 – 0.782 | 0.577 – 0.825 |
| F1 W | 0.814 | 0.795 – 0.830 | 0.778 – 0.914 |
| F1 N1 | ⚠️ 0.432 | 0.381 – 0.521 | 0.160 – 0.580 |
| F1 N2 | 0.839 | 0.804 – 0.888 | 0.744 – 0.935 |
| F1 N3 | 0.844 | 0.598 – 0.874 | 0.398 – 0.917 |
| F1 REM | 0.845 | 0.744 – 0.897 | 0.618 – 0.953 |

<details>
<summary><b>Per-night results (10 nights)</b></summary>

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

</details>

**Pooled confusion matrix.** Rows are the expert stage, columns the automatic stage; "Agreement" is the share of each expert stage labelled the same.

| Expert ↓ / Auto → | W | N1 | N2 | N3 | REM | Total | Agreement |
|---|---:|---:|---:|---:|---:|---:|---:|
| **W** | **1548** | 80 | 18 | 14 | 100 | 1760 | 88.0 % |
| **N1** | 284 | **288** | 90 | 6 | 96 | 764 | ⚠️ 37.7 % |
| **N2** | 59 | 148 | **3537** | 426 | 142 | 4312 | 82.0 % |
| **N3** | 9 | 0 | 230 | **1244** | 0 | 1483 | 83.9 % |
| **REM** | 62 | 39 | 132 | 1 | **1360** | 1594 | 85.3 % |

### 9.3 Expectations set before the run

| # | Expectation (written before running) | Observed | Verdict |
|---|---|---|---|
| 1 | Median κ ≥ 0.60 | 0.729 | ✅ Met |
| 2 | N1 has the lowest per-stage F1 | Medians: N1 0.432; next lowest W 0.814 | ✅ Met on medians (SC4051: N3 0.398 < N1 0.477) |
| 3 | N2 and W F1 ≥ 0.75 | Medians N2 0.839, W 0.814 | ✅ Met on medians (SC4051: N2 0.744) |
| 4 | No night crashes | 10/10 exit code 0 | ✅ Met |

Expectations 2 and 3 do not say whether they apply per night or to the median; the median reading was chosen after the run. Per night, each is met on 9 of 10 nights. Not covered by any expectation, but reported: SC4051 had κ 0.577 (< 0.60), and N3 F1 ranged from 0.398 to 0.917.

### 9.4 How to read it

| Finding | Evidence | Implication |
|---|---|---|
| **Substantial, not expert-level** | κ 0.73 falls in the 0.61–0.80 band (Landis & Koch, 1977). Accuracy 80.9 % is below the ~83 % human inter-scorer agreement (Rosenberg & Van Hout, 2013; a reference point, not a head-to-head comparison) and below the ~87 % that Vallat & Walker (2021) report on central EEG | Expected for a frontal derivation without EMG |
| **N1 is unreliable** | Only 37.7 % of expert N1 was labelled N1; 37.2 % (284/764) was labelled W | **Never draw conclusions from automatic N1** |
| **The N2/N3 boundary is the second error source** | 426 N2 → N3 and 230 N3 → N2; N3 F1 IQR 0.60–0.87. Possibly the 75 µV criterion is derivation-sensitive; this benchmark cannot establish the cause | Treat automatic N3 minutes and N3-only SWA as approximate; use **NREM (N2+N3) SWA**, the default |
| **W and REM are usually good** | REM F1 0.62–0.95; the lowest is SC4001, where REM was mistaken for wake (§7.2) | Without chin EMG, REM and quiet wake look alike |
| **Nights differ** | The worst night (SC4051: κ 0.58, accuracy 68.5 %) is also the shortest (672 epochs) | One night predicts little about the next, hence per-night confidence and `--staging both` |

**What this means for your study**

| Your situation | Do this |
|---|---|
| Expert hypnogram available | Use `--staging expert` or `both`; agreement is reported in every run |
| Automatic staging only | Label it as automatic, cite this benchmark (or better, an expert-scored subset of your own nights), base conclusions on W, N2, REM and NREM-level measures, avoid N1, and present N3-specific values as approximate |

<details>
<summary><b>Example: the validation paragraph for a paper</b></summary>

> **Validation of automatic staging.** Before analysis, we evaluated the automatic sleep stager (YASA 0.8.1; Vallat & Walker, 2021) against expert scoring on an independent public dataset: the first night of 10 healthy adults (aged 25–34 years) from the Sleep Cassette subset of Sleep-EDF Expanded (Kemp et al., 2000), using the configuration of this study (Fpz-Cz EEG, horizontal EOG, no EMG, no tuning on these data). Expert R&K hypnograms were mapped to AASM stages (S3 + S4 → N3), and agreement was computed on the 9,913 epochs scored by both methods. Expectations were written before the evaluation (internal analysis plan, not externally registered).
>
> Median epoch-by-epoch accuracy was 80.9 % (IQR 77.6–84.2 %; range 68.5–87.8 %), and median Cohen's κ was 0.73 (IQR 0.69–0.78; range 0.58–0.83). Median per-stage F1 scores were: wake 0.81, N1 0.43, N2 0.84, N3 0.84, REM 0.84. N1 was the least reliable stage: 37 % of expert N1 epochs were classified as wake. N3 disagreements occurred mostly at the N2/N3 boundary. All expectations were met when evaluated on medians (median κ ≥ 0.60; lowest median F1 for N1; median F1 ≥ 0.75 for N2 and wake; no failed runs); on one night (SC4051) N3 F1 was below N1 F1 and N2 F1 was 0.744. We therefore report N1 only descriptively, and we base slow-wave measures on NREM (N2 + N3) rather than on N3 alone.

Adapt the last sentence to the decisions you actually made, and cite the repository version or commit so that readers can re-run exactly this evaluation.

</details>

---

## 10. Write the report (worked example)

Copy the structure and replace the numbers with yours. *[Italics]* mark what only you can supply. Most of the Methods text is generated in `findings.json → methods`: edit it for style, never for numbers.

<details>
<summary><b>Methods</b></summary>

> **Participants and recording.** *[Participants, consent, ethics approval.]* We analysed night 1 of subject SC4001 from the Sleep Cassette subset of the Sleep-EDF Expanded database (Kemp et al., 2000; Goldberger et al., 2000). The ambulatory recording (22.08 h) included Fpz-Cz and Pz-Oz EEG and horizontal EOG, sampled at 100 Hz. Sleep had been scored visually in 30-s epochs according to Rechtschaffen and Kales (1968). Stages 3 and 4 were merged into AASM stage N3 (Iber et al., 2007); unscored and movement-time epochs were excluded from all stage totals.
>
> **Analysis window.** Lights-off and lights-on times were not available, so the window comprised the sleep period plus 30 min of wake before the first and after the last sleep epoch (TIB = 420.5 min).
>
> **Signal processing.** Analyses used sleep_analysis 0.1.0 with MNE-Python 1.13.2 (Gramfort et al., 2013) and YASA 0.8.1 (Vallat & Walker, 2021). EEG was band-pass filtered at 0.3–35 Hz (zero-phase, Hamming-windowed FIR), without re-referencing or ICA. A 30-s epoch was excluded as artifact when the absolute robust z-score of its log standard deviation, relative to epochs of the same stage (median and MAD, MAD floored at 0.1), exceeded 4 on either channel, or when it was flat (SD < 0.5 µV). Power spectral density was estimated per epoch with Welch's method (4-s Hamming windows, 50 % overlap) and averaged within each stage over artifact-free epochs. Band power was obtained by trapezoidal integration, and relative power as a fraction of 0.5–30 Hz power, with 95 % CIs from bootstrapping epochs (2000 resamples; epochs treated as independent, so the CIs describe within-night precision and are likely too narrow). Spindles were detected in N2+N3 (12–15 Hz, 0.5–2 s; Lacourse et al., 2019), and slow waves in N3 (0.3–1.5 Hz, 75–350 µV peak-to-peak; Massimini et al., 2004; Carrier et al., 2011). Event density was expressed per minute of artifact-free epochs of the searched stages.
>
> **Sleep architecture.** TST was the sum of N1, N2, N3 and REM epochs. SOL and SE were not estimated, because without lights times they would be set by the window definition; WASO was wake between the first and last sleep epochs (excluding wake after the final awakening); REM latency was measured from sleep onset (Berry et al., 2020).
>
> **Automatic staging (comparison only).** The pretrained YASA classifier was applied to Fpz-Cz and the horizontal EOG. The chin EMG is stored as a slow envelope in this dataset and was not used. Agreement with expert scoring was assessed with accuracy, Cohen's κ and per-stage F1 over epochs scored in both hypnograms within the window.
>
> **Reproducibility.** All parameters, input-file hashes and software versions are given in the supplementary `config_used.json` and `provenance.json`.

</details>

<details>
<summary><b>Results</b></summary>

> **Data quality.** 52 of 841 epochs (6.2 %) were excluded as artifact (wake 45, N1 4, N2 1, N3 0, REM 2).
>
> **Sleep architecture (Table 1, Figure 1).** TST was 326.5 min (WASO 34.0 min; 10 awakenings; SOL and SE not estimable without lights times). N1, N2, N3 and REM made up 8.9 %, 38.3 %, 33.7 % and 19.1 % of TST. The first REM epoch occurred 89.0 min after sleep onset.
>
> **Stage-specific spectra (Table 2, Figure 2).** NREM (N2+N3) slow-wave activity (0.5–4.5 Hz) was 353.1 µV² (95 % CI 327.4–379.4; 469 epochs). Delta power (1–4 Hz) was 365.6 µV² [344.5, 389.2] in N3, 100.4 µV² [95.2, 105.9] in N2 and 26.0 µV² [24.5, 27.5] in REM. The N2 spectrum showed a sigma-band peak near 13 Hz (relative sigma power 2.0 %, 95 % CI 1.9–2.1 %).
>
> **Sleep events (Table 3).** In 234.5 min of artifact-free N2+N3, 103 spindles were detected at Fpz-Cz (0.44/min; mean frequency 12.91 Hz) and 36 at Pz-Oz (0.15/min). In 110.0 min of N3, 1302 slow waves were detected at Fpz-Cz (11.84/min; mean peak-to-peak 110.2 µV) and 327 at Pz-Oz (2.97/min; 98.7 µV). Rapid eye movements were not analysed because only one EOG channel was available.
>
> **Automatic vs expert staging.** Over 841 epochs, automatic staging agreed with expert scoring on 78.5 % of epochs (κ = 0.72). Per-stage F1 was 0.80 (W), 0.40 (N1), 0.83 (N2), 0.87 (N3) and 0.62 (REM). The most frequent error was REM scored as wake (40 of 125 REM epochs).

Write results **descriptively**: words such as "elevated" or "reduced" need a reference group and a test.

</details>

<details>
<summary><b>Limitations</b> (built from the warnings)</summary>

> Lights-off/on times were unavailable, so sleep onset latency and sleep efficiency could not be estimated, and time in bed reflects the analysis-window definition. Sleep was scored with Rechtschaffen & Kales rules and converted to AASM N3, which may not be directly comparable with AASM-scored data. Spectral and event measures come from bipolar frontal-central and parietal-occipital derivations and are not directly comparable with mastoid-referenced central derivations. Automatic staging was evaluated on a frontal derivation without chin EMG, outside the conditions the classifier was mainly trained on. A single night is subject to night-to-night variability.

</details>

**Figures and tables.** Submit the vector PDFs; use the 300-dpi PNGs for slides.

| Item | File | Caption |
|---|---|---|
| Figure 1 | `figures/hypnogram.pdf` | Expert (top) and automatic (middle) hypnograms, and automatic stage probabilities (bottom). Grey: outside the analysis window |
| Figure 2 | `figures/stage_psd.pdf` | Welch spectra by stage (artifact-free epochs; mean of Fpz-Cz and Pz-Oz). Note the 13-Hz sigma peak in N2/N3 |
| Figure 3 | `figures/spectrogram.pdf` | Whole-night spectrogram of Fpz-Cz with the expert hypnogram |
| Figure 4 | `figures/event_waveforms.pdf` | Peak-locked spindle and negative-peak-locked slow-wave averages per channel |
| Figure S1 | `figures/confusion_matrix.pdf` | Expert vs automatic staging, row-normalised, with counts |
| Tables 1–3 | `sleep_architecture.json`, `tables/stage_band_power.csv`, `sleep_events.json` | Architecture; band power with 95 % CIs; event counts, densities and properties |
| Supplement | `config_used.json`, `provenance.json` | Parameters, software versions and input hashes |

---

## 11. Checklist and common mistakes

**Before submission, confirm that you have reported:**
- [ ] Hypnogram source and scoring rules (AASM version, or R&K plus the conversion)
- [ ] How the analysis window was defined
- [ ] Every derivation used, for staging and for analysis
- [ ] The artifact rule and the number of excluded epochs per stage
- [ ] Filter, PSD method, band edges, absolute/relative definitions and CI method
- [ ] Detectors, stages searched, parameters and the density denominator
- [ ] For automatic staging: the classifier, its version, and agreement or benchmark evidence
- [ ] Software versions, with `config_used.json` and `provenance.json` as supplement
- [ ] For groups: pre-specified features, tests, effect sizes with CIs, correction family and n per group

| ❌ Mistake | Why it is wrong | ✅ Instead |
|---|---|---|
| Running sleep data through `run_pipeline.py` | Its 1 Hz high-pass and 150 µV rejection remove slow waves | `run_sleep.py` |
| Quoting YASA's `Lat_REM` as REM latency | It is measured from the start of the hypnogram it is given, not from sleep onset | `latency_from_onset_min.R` |
| Treating confidence as accuracy | Median confidence 0.94 vs 78.5 % agreement here | Report agreement or the benchmark |
| Comparing spindle densities across montages or detectors | Density depends on derivation and thresholds | Compare like with like |
| Calling one night "abnormal" or "reduced" | No norm and no test | Descriptive wording; age-matched norms or a control group |
| Testing every feature in `group_features.csv` | Large families dilute power and invite fishing | Pre-specify a few features |
| Inferring apnoea, insomnia or narcolepsy | Respiration and SpO₂ are not analysed; diagnosis needs clinical review | Don't |

---

## References

<details>
<summary>13 references</summary>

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

</details>
