# eeg-analysis-skill

An agent skill for **reproducible, research-grade EEG analysis** from
natural-language requests. The agent orchestrates and the computations are
done by validated scripts on MNE-Python. Every number in the outputs is
traceable to code, parameters, package versions and a hash of the input file.

> Research use only. This skill is not a medical device and does not give
> clinical interpretations.

## Quick start
```bash
pip install -e .            # Python ≥ 3.10
pytest                      # 40 validation tests (~5 min)
cd scripts
python run_pipeline.py --input /data/sub-01.edf --out /results/sub-01 --connectivity
open /results/sub-01/report.html
```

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
│   ├── generate_report.py       self-contained HTML report + findings.json + methods text
│   └── run_pipeline.py          end-to-end orchestration, config in and out
├── references/
│   ├── scientific_protocols.md  every default, its rationale and citations
│   └── interpretation_guidelines.md
├── assets/report_template.html
├── tests/                       synthetic ground-truth, format, reproducibility and security tests
└── pyproject.toml
```

## Roadmap status
| Phase | Scope | Status |
|---|---|---|
| 1 | Ingestion, quality assessment | ✅ done |
| 2 | Preprocessing, ICA artifact removal | ✅ done |
| 3 | PSD, band power, alpha peak, aperiodic exponent, time-frequency, figures | ✅ done |
| 4 | Connectivity | ✅ sensor-space wPLI/imcoh · ⏳ sleep staging, spindles and slow waves (YASA), entropy (NeuroKit2), ERP |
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
