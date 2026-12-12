# eeg-analysis-skill

An agent skill for **reproducible, research-grade EEG analysis** from
natural-language requests. The agent orchestrates and the computations are
done by validated scripts on MNE-Python. Every number in the outputs is
traceable to code, parameters, package versions and a hash of the input file.

> Research use only. This skill is not a medical device and does not give
> clinical interpretations.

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
├── docs/sleep_tutorial.md       step-by-step tutorial with a worked example and report write-up
├── validation/                  Sleep-EDF benchmark + pre-registered expectations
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
| 6 | Security and agent integration | ✅ read-only inputs with hash verification, strict validation, no shell or dynamic code, local only · ⏳ external audit, benchmark-dataset validation |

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
   real pipeline in `tests/`.
