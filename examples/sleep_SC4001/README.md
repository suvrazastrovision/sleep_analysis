# Example output: Sleep-EDF night SC4001

This is the complete, unedited output of one run of the sleep pipeline. It is the worked example
in [`docs/sleep_tutorial.md`](../../docs/sleep_tutorial.md).

**Start here:** [`report.html`](report.html). It is self-contained, with the figures embedded,
and opens offline. On GitHub, view it through the repository's GitHub Pages site, or download
the file and open it in a browser.

## How it was produced
```bash
python scripts/run_sleep.py \
  --input     ~/mne_data/physionet-sleep-data/SC4001E0-PSG.edf \
  --hypnogram ~/mne_data/physionet-sleep-data/SC4001EC-Hypnogram.edf \
  --staging both --eeg Fpz-Cz Pz-Oz --staging-eeg Fpz-Cz --eog horizontal \
  --trim-wake-min 30 \
  --out results/SC4001
```
Exit code 0. Each parameter actually used is listed in [`config_used.json`](config_used.json),
and every software version and input-file hash is in [`provenance.json`](provenance.json).

**Single edit after the run.** Absolute paths on the machine that ran the analysis were
replaced with the neutral paths shown above (`~/mne_data/...`, `results/SC4001`). Numbers,
hashes, figures and tables are unchanged.

## Key results (from `findings.json` and `sleep_architecture.json`)
| | |
|---|---|
| Hypnogram source | expert scoring (R&K mapped to AASM); automatic staging used as a cross-check |
| Total sleep time | 326.5 min (sleep efficiency 77.6 %) |
| REM latency from sleep onset | 89.0 min |
| Automatic vs expert staging | 78.5 % agreement, κ 0.72, over 841 epochs |

See §7 of the tutorial for how to interpret every section of the report.

## What is in the folder
| Path | Content |
|---|---|
| `report.html` | Human-readable report |
| `findings.json` | Key results, warnings and the methods paragraph |
| `sleep_qc.json`, `recording.json` | Quality control and recording metadata |
| `sleep_staging.json`, `agreement.json` | Hypnogram source; automatic vs expert agreement |
| `sleep_architecture.json` | TIB, TST, SE, SOL, WASO, latencies, transitions |
| `stage_spectra.json`, `tables/stage_band_power.csv` | Band power per stage with 95 % CIs |
| `sleep_events.json`, `tables/spindles.csv`, `tables/slow_waves.csv` | Detected events |
| `tables/hypnogram.csv`, `tables/hypnodensity.csv` | Per-epoch stages and probabilities |
| `tables/group_features.csv` | Long-format features for group statistics |
| `figures/` | Publication figures (PNG, 300 dpi, and vector PDF) |

## Data attribution
Derived from the Sleep-EDF Expanded database, Sleep Cassette subset, record SC4001:
- Kemp B, Zwinderman AH, Tuk B, Kamphuisen HAC, Oberyé JJL (2000). Analysis of a sleep-dependent
  neuronal feedback loop: the slow-wave microcontinuity of the EEG. *IEEE Trans Biomed Eng*
  47:1185–1194.
- Goldberger AL et al. (2000). PhysioBank, PhysioToolkit, and PhysioNet. *Circulation*
  101:e215–e220.

The database is distributed by PhysioNet under the Open Data Commons Attribution License v1.0.
No raw signals are included here.
