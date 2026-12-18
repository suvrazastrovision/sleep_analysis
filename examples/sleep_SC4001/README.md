# Example output: Sleep-EDF night SC4001

This is the complete output of one run of the sleep pipeline. It is the worked example in [`docs/sleep_tutorial.md`](../../docs/sleep_tutorial.md) (§7 explains every section).

> [!TIP]
> **Start with [`report.html`](report.html).** It is self-contained, with the figures embedded, and opens offline. GitHub shows HTML as source code, so download the file (**Download raw file**) and open it in a browser.

<table>
<tr>
<td width="50%"><img src="figures/hypnogram.png" alt="Expert and automatic hypnograms with hypnodensity"><br><sub><b>Hypnogram:</b> expert, automatic and stage probabilities</sub></td>
<td width="50%"><img src="figures/spectrogram.png" alt="Whole-night spectrogram"><br><sub><b>Spectrogram</b> of Fpz-Cz with the expert hypnogram</sub></td>
</tr>
<tr>
<td><img src="figures/stage_psd.png" alt="Power spectra by stage"><br><sub><b>Spectra by stage:</b> note the 13-Hz sigma peak in N2/N3</sub></td>
<td><img src="figures/event_waveforms.png" alt="Average spindle and slow-wave waveforms"><br><sub><b>Event averages:</b> spindles and slow waves</sub></td>
</tr>
</table>

## Key results

From `findings.json`, `sleep_architecture.json` and `agreement.json`:

| | SC4001 |
|---|---|
| Hypnogram source | Expert scoring (R&K mapped to AASM); automatic staging as a cross-check |
| QC status | warn (line noise not assessable at 100 Hz; 6.2 % of epochs flagged as artifact) |
| Total sleep time | 326.5 min (sleep onset latency and efficiency not estimable: no lights-off/on times, window trimmed) |
| REM latency from sleep onset | 89.0 min |
| Automatic vs expert staging | 78.5 % agreement, κ 0.72, over 841 epochs |

## How it was produced

```bash
python scripts/run_sleep.py \
  --input     ~/mne_data/physionet-sleep-data/SC4001E0-PSG.edf \
  --hypnogram ~/mne_data/physionet-sleep-data/SC4001EC-Hypnogram.edf \
  --staging both --eeg Fpz-Cz Pz-Oz --staging-eeg Fpz-Cz --eog horizontal \
  --trim-wake-min 30 \
  --out results/SC4001
```

| | |
|---|---|
| Exit code | 0 |
| Parameters | [`config_used.json`](config_used.json): every parameter actually used |
| Provenance | [`provenance.json`](provenance.json): software versions, input-file hashes and warnings |
| Edits after the run | **One:** absolute paths on the machine that ran the analysis were replaced with the neutral paths shown above (`~/mne_data/...`, `results/SC4001`). Numbers, hashes, figures and tables are unchanged. Regenerated on 2026-12-18 after the audit fixes; only SOL/SE (now null), field names and QC metadata changed |

## Folder contents

| Path | Contents |
|---|---|
| `report.html` | Human-readable report |
| `findings.json` | Key results, warnings and the methods paragraph |
| `sleep_qc.json`, `recording.json` | Quality control and recording metadata |
| `sleep_staging.json`, `agreement.json` | Hypnogram source; automatic vs expert agreement |
| `sleep_architecture.json` | TIB, TST, SE, SOL, WASO, latencies, transitions |
| `stage_spectra.json`, `tables/stage_band_power.csv` | Band power per stage, with 95 % CIs |
| `sleep_events.json`, `tables/spindles.csv`, `tables/slow_waves.csv` | Detected spindles and slow waves. There is no `rems.csv`: rapid-eye-movement detection needs two EOG channels (LOC and ROC), and Sleep-EDF has one horizontal EOG, so it was skipped (recorded in `sleep_events.json`) |
| `tables/hypnogram.csv`, `tables/hypnodensity.csv` | Per-epoch stages and probabilities |
| `tables/group_features.csv` | Long-format features for group statistics |
| `figures/` | Hypnogram, spectrogram, stage PSD, event waveforms, confusion and transition matrices (PNG at 300 dpi, and vector PDF) |

## Data attribution

Derived from the Sleep-EDF Expanded database, Sleep Cassette subset, record SC4001. Distributed by PhysioNet under the Open Data Commons Attribution License v1.0. **No raw signals are included here.**

- Kemp B, Zwinderman AH, Tuk B, Kamphuisen HAC, Oberyé JJL (2000). Analysis of a sleep-dependent neuronal feedback loop: the slow-wave microcontinuity of the EEG. *IEEE Trans Biomed Eng* 47:1185–1194.
- Goldberger AL et al. (2000). PhysioBank, PhysioToolkit, and PhysioNet. *Circulation* 101:e215–e220.
