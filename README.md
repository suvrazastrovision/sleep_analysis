# sleep_analysis: an EEG and REM/NREM sleep analysis skill

[![tests](https://github.com/suvrazastrovision/sleep_analysis/actions/workflows/tests.yml/badge.svg)](https://github.com/suvrazastrovision/sleep_analysis/actions/workflows/tests.yml)
[![License: BSD-3-Clause](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](LICENSE)

**Turn a raw overnight EEG/PSG recording into a validated, publication-ready REM/NREM sleep
analysis by asking for it in plain language.**

An agent skill for reproducible, research-grade EEG analysis. The agent decides what to run.
Every number comes from validated scripts built on MNE-Python and YASA, and can be traced to the
code, the parameters, the package versions and a hash of the input file. The agent itself never
calculates.

![Expert vs automatic hypnogram and hypnodensity for Sleep-EDF night SC4001](examples/sleep_SC4001/figures/hypnogram.png)
<sub>Sleep-EDF SC4001, night 1: expert hypnogram (top), automatic staging (middle) and
per-epoch stage probabilities (bottom). Shaded: outside the analysis window.</sub>

**▶ [View the full example report in your browser](https://suvrazastrovision.github.io/sleep_analysis/examples/sleep_SC4001/report.html)**:
QC, staging, architecture, stage spectra, spindles and slow waves for one public night
([files](examples/sleep_SC4001/)).

## Validated, with expectations set before the test

Automatic sleep staging was checked against expert scoring on 10 public nights
(Sleep-EDF Expanded, SC4001–SC4091, night 1; 9,913 epochs). The expectations were written
down **before** the run ([`validation/sleep_expectations.md`](validation/sleep_expectations.md)),
and nothing was tuned on these nights.

| Metric (median over 10 nights) | Value | IQR |
|---|---:|---|
| Epoch-by-epoch accuracy | 80.9 % | 77.6 – 84.2 % |
| Cohen's κ | 0.73 | 0.69 – 0.78 |
| F1: wake / N1 / N2 / N3 / REM | 0.81 / 0.43 / 0.84 / 0.84 / 0.84 | per-stage IQRs in §9 |

All 4 pre-registered expectations were met. Known weak spots are reported, not hidden: N1 is
unreliable (as it is between human scorers), and N3 depends on the N2/N3 boundary. Full results
and interpretation: [`docs/sleep_tutorial.md` §9](docs/sleep_tutorial.md#9-how-good-is-the-automatic-staging-benchmark).
Synthetic ground-truth tests (planted spindles, slow waves and exact hypnograms) run in CI on
every push.

## What this is not

- **Not a medical device.** For research use only; it never gives a diagnosis (no OSA, insomnia
  or narcolepsy calls).
- **Not a replacement for a certified scorer.** Use expert hypnograms when they exist. The
  automatic stager is then a cross-check.
- **Not validated** for paediatric recordings, wearables, or detecting spindles against expert
  labels on real data (spindle detection is validated on synthetic signals only so far).

## Quick start
```bash
pip install -e ".[sleep,test]"   # Python ≥ 3.10; [sleep] adds the pinned YASA version
pytest                           # validation tests, resting + sleep

# resting-state / task EEG
python scripts/run_pipeline.py --input /data/sub-01.edf --out /results/sub-01 --connectivity

# overnight sleep EEG / PSG (REM and NREM)
python scripts/run_sleep.py --input /data/night.edf --hypnogram /data/scoring.edf --out /results/night1
```
Every run writes a self-contained `report.html`, `findings.json` (with a methods paragraph),
publication figures (PNG + PDF), tables, `config_used.json` and `provenance.json`.

**Sleep tutorial**, step by step, with a worked example on a public Sleep-EDF night and a
manuscript-style write-up: [`docs/sleep_tutorial.md`](docs/sleep_tutorial.md).

## Layout
```
eeg-analysis-skill/
├── SKILL.md                     agent instructions (workflow, reporting and safety rules)
├── scripts/
│   ├── _common.py               Pydantic parameter models, path guards, provenance
│   ├── load_data.py             EDF / BDF / FIF / BrainVision / EEG-BIDS
│   ├── quality_control.py       flat, noisy, uncorrelated, HF-noise, clipping, line noise
│   ├── preprocess.py            notch, FIR band-pass, resample, ICA (ocular/cardiac/muscle),
│   │                            interpolation, re-reference, epoching and rejection
│   ├── spectral_analysis.py     Welch PSD, band power with bootstrap CIs, alpha peak,
│   │                            aperiodic exponent, spectrogram
│   ├── connectivity.py          wPLI / imaginary coherency (+ optional surrogate null)
│   ├── group_statistics.py      Welch t / Mann-Whitney / paired tests, Hedges g, FDR
│   │                            (resting band power or sleep features: --source sleep)
│   ├── generate_report.py       self-contained HTML report + findings.json + methods text
│   ├── run_pipeline.py          end-to-end orchestration, config in and out
│   ├── run_sleep.py             sleep pipeline orchestration (REM/NREM)
│   ├── sleep_staging.py         expert hypnogram import (EDF+/CSV, R&K -> AASM), YASA auto-staging, agreement
│   ├── sleep_architecture.py    TIB, TST, SE, SOL, WASO, latencies, transitions (explicit definitions)
│   ├── sleep_qc.py              PSG-aware QC; stage-relative epoch artifact rule
│   ├── sleep_spectral.py        band power per stage with bootstrap CIs, NREM SWA
│   ├── sleep_events.py          spindles, slow waves, rapid eye movements (YASA detectors)
│   ├── sleep_figures.py         hypnogram/hypnodensity, spectrogram, stage PSD, waveforms, matrices
│   └── sleep_report.py          sleep HTML report + findings + methods text
├── references/
│   ├── scientific_protocols.md  every default, its rationale and citations
│   ├── sleep_protocols.md       sleep defaults, AASM definitions, validation, citations
│   └── interpretation_guidelines.md
├── docs/
│   ├── sleep_tutorial.md        step-by-step tutorial with a worked example and report write-up
│   └── decisions/               architecture decision records (why it is built this way)
├── examples/sleep_SC4001/       complete output of one real night (report, figures, tables)
├── validation/                  Sleep-EDF benchmark, pre-registered expectations, results
├── assets/                      HTML report templates
├── tests/                       synthetic ground-truth, format, reproducibility and security tests
└── pyproject.toml
```

## Roadmap status
| Phase | Scope | Status |
|---|---|---|
| 1 | Ingestion, quality assessment | ✅ done |
| 2 | Preprocessing, ICA artifact removal | ✅ done |
| 3 | PSD, band power, alpha peak, aperiodic exponent, time-frequency, figures | ✅ done |
| 4 | Connectivity, sleep | ✅ sensor-space wPLI/imcoh · ✅ sleep: expert/automatic staging, AASM architecture, stage spectra, spindles, slow waves, REMs, Sleep-EDF benchmark · ⏳ K-complexes, NREM–REM cycles, entropy (NeuroKit2), ERP |
| 5 | Statistics and reporting | ✅ two-group/paired tests, effect sizes, FDR, HTML report · ⏳ cluster permutation, mixed models |
| 6 | Security and agent integration | ✅ read-only inputs with hash verification, strict validation, no shell or dynamic code, local only · ✅ Sleep-EDF staging benchmark · ⏳ external audit, central-channel and spindle validation on real data |

## Design principles
1. **The LLM never calculates.** The scripts write JSON and CSV files. The
   agent reads them and quotes them.
2. **Fail loudly.** Unknown parameters, out-of-range values, unsafe paths and
   failed QC all stop the run with a readable error.
3. **Reproducible by construction.** ICA and bootstrap use fixed seeds, every
   parameter is saved in `config_used.json`, and a test checks that a re-run
   gives byte-identical results.
4. **Validated against ground truth.** Synthetic signals with analytically
   known band power, alpha peak, artifacts and coupling are run through the
   real pipeline in `tests/`. Real-data claims are tested against expectations written
   before the test ([`validation/`](validation/)).

The reasoning behind these choices is recorded in [`docs/decisions/`](docs/decisions/).

## Citation and licence
If you use this software, please cite it using [`CITATION.cff`](CITATION.cff); GitHub shows a
"Cite this repository" button. Code: BSD 3-Clause ([`LICENSE`](LICENSE)). The example outputs
in `examples/` are derived from Sleep-EDF Expanded (Kemp et al., 2000; PhysioNet,
Goldberger et al., 2000), which is licensed under ODC-By 1.0.
