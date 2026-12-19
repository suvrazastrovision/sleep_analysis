<h1 align="center">
  <img src="docs/assets/logo.svg" alt="sleep_analysis" width="420">
</h1>

<p align="center">
  <a href="https://github.com/suvrazastrovision/sleep_analysis/actions/workflows/tests.yml"><img src="https://github.com/suvrazastrovision/sleep_analysis/actions/workflows/tests.yml/badge.svg?branch=main" alt="tests"></a>
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/python-3.11%20%7C%203.12-3776AB?logo=python&logoColor=white" alt="Python 3.11 | 3.12"></a>
  <a href="validation/results/"><img src="https://img.shields.io/badge/staging%20%CE%BA-0.73%20vs%20experts-4b1fa8" alt="Staging kappa 0.73 vs expert scoring"></a>
  <a href="https://mne.tools/stable/index.html"><img src="https://img.shields.io/badge/built%20on-MNE--Python-1fa9c9" alt="Built on MNE-Python"></a>
  <a href="https://yasa-sleep.org/"><img src="https://img.shields.io/badge/staging-YASA-1fa9c9" alt="Sleep staging with YASA"></a>
  <a href="SKILL.md"><img src="https://img.shields.io/badge/Claude-agent%20skill-D97757?logo=claude&logoColor=white" alt="Claude agent skill"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-BSD--3--Clause-0f1b3d" alt="License BSD-3-Clause"></a>
  <a href="https://doi.org/10.5281/zenodo.25384275"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25384275.svg" alt="DOI 10.5281/zenodo.25384275"></a>
</p>

<p align="center">
  <a href="docs/sleep_tutorial.md"><b>📖 Tutorial</b></a> &nbsp;·&nbsp;
  <a href="https://suvrazastrovision.github.io/sleep_analysis/examples/sleep_SC4001/report.html"><b>🌙 Live example report</b></a> &nbsp;·&nbsp;
  <a href="#validation"><b>📊 Validation</b></a> &nbsp;·&nbsp;
  <a href="docs/decisions/"><b>🧭 Design decisions</b></a> &nbsp;·&nbsp;
  <a href="docs/paper/sleep_analysis_IEEE_paper_v3.pdf"><b>📄 Paper</b></a>
</p>

**sleep_analysis** takes a raw overnight polysomnography (PSG) recording and produces sleep
architecture following the [AASM scoring manual](https://aasm.org/clinical-resources/scoring-manual/)
(total sleep time, sleep efficiency, sleep onset latency, WASO and stage percentages), stage-specific spectra and sleep events in one reproducible run. It is built on
MNE-Python and YASA, and its automatic staging is benchmarked against expert scoring.

Two ways to use it:

- **Command line:** `run_sleep.py` runs the whole pipeline and writes a self-contained HTML report.
- **Agent skill:** ask Claude in plain language. The scripts do every calculation, and the agent only
  runs them and quotes their output files.

<table>
<tr>
<td width="50%"><img src="examples/sleep_SC4001/figures/hypnogram.png" alt="Expert vs automatic hypnogram and hypnodensity"><br><sub><b>Staging.</b> Expert vs automatic hypnogram, plus per-epoch stage probabilities.</sub></td>
<td width="50%"><img src="examples/sleep_SC4001/figures/spectrogram.png" alt="Spectrogram with hypnogram"><br><sub><b>Spectrogram.</b> Fpz-Cz, aligned to the hypnogram; sigma bursts visible in NREM.</sub></td>
</tr>
<tr>
<td><img src="examples/sleep_SC4001/figures/stage_psd.png" alt="Power spectrum per sleep stage"><br><sub><b>Stage spectra.</b> PSD per stage, with a sigma peak in N2.</sub></td>
<td><img src="examples/sleep_SC4001/figures/event_waveforms.png" alt="Average spindle and slow-wave waveforms"><br><sub><b>Events.</b> Average spindle and slow-wave waveforms.</sub></td>
</tr>
</table>

<sub>Sleep-EDF SC4001, night 1. Full report: <a href="https://suvrazastrovision.github.io/sleep_analysis/examples/sleep_SC4001/report.html"><b>view in browser</b></a> · <a href="examples/sleep_SC4001/">all output files</a></sub>

## What it computes

| | Method | Key defaults |
|---|---|---|
| **Hypnogram** | Expert scoring (EDF+ or CSV; R&K → AASM, S3+S4 → N3), or YASA automatic staging with hypnodensity; agreement (accuracy, κ, F1) when both exist | 30-s epochs; `?` and movement time → unscored |
| **Architecture** | TIB, TST, SPT, SE, SME, SOL, WASO, awakenings, stage min and % of TST, latencies, transition matrix | AASM definitions; REM latency from sleep onset |
| **QC** | Flat, clipped and line-noise channels; stage-relative epoch artifacts (robust z within each stage, so N3 slow waves are kept) | \|z\| > 4 (two-sided); fail if > 20 % of epochs are bad |
| **Spectra** | Welch PSD per stage; absolute and relative band power with bootstrap 95 % CIs; NREM (N2+N3) SWA | 0.3–35 Hz; 4-s Hamming windows; SWA 0.5–4.5 Hz; ≥ 10 clean epochs per stage |
| **Events** | Spindles, slow waves and (experimental, needs LOC + ROC) rapid eye movements (YASA): density, frequency, amplitude, duration, average waveforms | Spindles 12–15 Hz, 0.5–2 s, N2+N3; slow waves 0.3–1.5 Hz, 75–350 µV p-p, N3 |
| **Groups** | Welch/Mann-Whitney/paired tests, Hedges g, FDR, on any sleep feature | `group_statistics.py --source sleep` |

Each output is written to JSON or CSV, along with a self-contained HTML report, figures (PNG + vector PDF, 300 dpi), a
methods paragraph, `config_used.json` and `provenance.json` (versions plus the input-file hash). Every default, its
rationale and its citation are listed in [`references/sleep_protocols.md`](references/sleep_protocols.md).

## Validation

Automatic staging vs expert scoring, Sleep-EDF Expanded SC4001–SC4091, night 1
(10 nights, 9,913 epochs, Fpz-Cz + horizontal EOG, no tuning). Expectations were
[written before the run](validation/sleep_expectations.md); all four were met on medians (two miss on one night, which is disclosed).

| Median (IQR) | Accuracy | κ | F1 W | F1 N1 | F1 N2 | F1 N3 | F1 REM |
|---|---|---|---|---|---|---|---|
| 10 nights | 80.9 % (77.6–84.2) | 0.73 (0.69–0.78) | 0.81 | 0.43 | 0.84 | 0.84 | 0.84 |

N1 is unreliable, and N3 is sensitive to the N2/N3 boundary. Use expert hypnograms when you have
them. Per-night results, the confusion matrix and how to interpret them are in
[tutorial §9](docs/sleep_tutorial.md#9-how-good-is-the-automatic-staging-benchmark).

## Quick start

```bash
pip install -e ".[sleep]"          # Python ≥ 3.11; YASA pinned to 0.8.1

python scripts/run_sleep.py \
  --input night.edf --hypnogram scoring.edf \
  --staging both --eeg C4-M1 C3-M2 --staging-eeg C4-M1 --eog LOC \
  --lights-off 1800 --lights-on 30600 \
  --out results/night1
```

Open `results/night1/report.html`. The [**step-by-step tutorial**](docs/sleep_tutorial.md) covers
data, parameters, how to interpret each section, group comparisons, and a worked Methods/Results
write-up for a manuscript.

> Research use only. Not a medical device. It describes; it does not diagnose.

<details>
<summary><b>Limitations</b></summary>

- Automatic staging is benchmarked on Fpz-Cz only (Sleep-EDF, 10 healthy adults aged 25–34); a central-derivation benchmark is pending.
- Rapid-eye-movement detection is tested on synthetic saccades only, and the example night has no LOC/ROC pair.
- Spindle and slow-wave detection are validated on synthetic signals with planted events,
  not yet against expert event labels.
- Not validated for paediatric recordings or wearables.
- With a single night, the first-night effect applies.

</details>

<details>
<summary><b>Resting-state EEG pipeline</b> (also included)</summary>

`scripts/run_pipeline.py` covers QC, ICA artifact removal, PSD and band power, alpha peak,
aperiodic exponent, wPLI connectivity, group statistics and an HTML report, for EDF, BDF, FIF,
BrainVision and EEG-BIDS. Its defaults (1 Hz high-pass, 150 µV rejection, ICA) are wrong for
sleep, so sleep recordings always go through `run_sleep.py`. See [`SKILL.md`](SKILL.md) and
[`references/scientific_protocols.md`](references/scientific_protocols.md).

</details>

<details>
<summary><b>Design and repository layout</b></summary>

- **The agent never calculates.** Scripts compute; the agent runs them and quotes their output files.
- **Fail loudly.** Unknown parameters, out-of-range values and failed QC stop the run with a readable error.
- **Reproducible.** Fixed seeds, saved configuration and input hashes; a test checks that re-running gives byte-identical result tables.
- **Tested against ground truth.** Hand-computed hypnograms and planted spindles, slow waves and eye movements run in CI on every push.
- **Private by default.** Derivatives carry no acquisition date or subject block; outputs refuse to land in, or around, the data folder.

The reasoning is in [`docs/decisions/`](docs/decisions/).

```
scripts/       run_sleep.py + sleep_* modules; resting pipeline; shared loader and config
references/    protocols, defaults, citations, interpretation rules
docs/          tutorial and decision records
examples/      complete output of one public night
validation/    Sleep-EDF benchmark, expectations set before the run, results
tests/         synthetic ground truth, format, reproducibility and security tests
evals/         agent-behaviour cases for the skill (claude plugin eval layout)
```

</details>

## Citation

Cite via [`CITATION.cff`](CITATION.cff) (GitHub's "Cite this repository" button), together with YASA
(Vallat & Walker, 2021, *eLife*) and MNE-Python (Gramfort et al., 2013). Code: BSD 3-Clause.
Example outputs are derived from Sleep-EDF Expanded (Kemp et al., 2000; PhysioNet, [doi:10.13026/C2X676](https://doi.org/10.13026/C2X676)), ODC-By 1.0.
