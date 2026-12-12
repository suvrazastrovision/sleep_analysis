---
name: eeg-analysis-skill
description: Reproducible research-grade EEG analysis (EDF, BDF, FIF, BrainVision, EEG-BIDS) - quality control, preprocessing and ICA artifact removal, PSD and band power (delta to gamma), alpha peak, aperiodic slope, connectivity, group statistics and an HTML report with full provenance. Use whenever a user asks to analyse, clean, quality-check or quantify EEG recordings or compare EEG band power between groups.
---

# EEG Analysis Skill

You are an **orchestrator**. Validated scripts built on MNE-Python do every
calculation. You choose the scripts and their parameters, run them, and explain
the output files. **Never compute, estimate, round or invent EEG numbers
yourself.** Every number you give the user must come from a JSON or CSV file
the scripts wrote. Quote it and name the file it came from.

Scope: research analysis of signal properties. This skill does **not** give
clinical interpretations. Never suggest a diagnosis (for example epilepsy,
dementia or ADHD) from these outputs, even if the user asks for one. Say that
it needs a qualified clinician reviewing the full clinical EEG.

## 0. Setup (once per environment)

```bash
pip install -e <skill_dir>            # or: pip install mne mne-bids mne-connectivity pydantic scipy matplotlib edfio
python -m pytest <skill_dir>/tests -q # 40 validation tests, about 5 minutes
```
Run all scripts from `<skill_dir>/scripts` (they import `_common.py`).

## 1. Standard workflow (most requests)

```bash
python scripts/run_pipeline.py --input /data/sub-01.edf --out /results/sub-01 \
    [--connectivity] [--line-freq 50|60] [--no-ica] [--title "..."]
```
This runs load → QC → preprocessing → spectral → (connectivity) → report. It
writes the following to `--out`:

| File | Contents |
|---|---|
| `report.html` | Self-contained report: findings, figures, methods paragraph, provenance |
| `findings.json` | Rule-generated findings sentences, warnings and a methods paragraph. **Base your summary on this file.** |
| `qc.json` | QC status (pass/warn/fail), issues, bad channels with reasons, line noise |
| `preprocessing.json` | Filters, ICA components removed and why, epochs kept/rejected |
| `spectral.json` | Global and regional band power with 95% CIs, alpha peak, aperiodic exponent |
| `tables/*.csv` | Band power per channel, PSD matrix, alpha/aperiodic per channel, connectivity matrices |
| `figures/*.png, *.pdf` | Publication figures (300 dpi PNG + vector PDF) |
| `derivatives/*.fif` | Cleaned continuous data and clean epochs |
| `provenance.json` | SHA-256 of inputs, package versions, every step with parameters, warnings |
| `config_used.json` | Fully resolved parameters. Re-run exactly with `--config` |

Exit codes: `0` success; `2` bad input or parameters (the JSON `error` says
why: relay it); `3` QC failed and the pipeline stopped (report still written;
explain the QC issues and ask before re-running with `--force`); `1`
unexpected error (show the traceback summary; do not improvise a workaround).

### Non-default parameters
Make a config file (`--print-default-config` prints every field), edit only
the fields you need, and run `--config file.json`. Unknown keys and
out-of-range values are rejected on purpose. Fix the key name; do not
bypass validation. See `references/scientific_protocols.md` for every default
and why it was chosen. Common changes:
- Bands: `spectral.bands` (for example an individual alpha band around the alpha peak).
- Sleep or infant data: lower `preprocess.l_freq` to 0.3 and widen `reject_ptp_uv`.
  Note that the MVP does not stage sleep.
- Data already cleaned elsewhere: `preprocess.ica.enabled=false`, `notch="off"`.
- Custom reference: `preprocess.reference=["M1","M2"]`.
- Channels named oddly: `load.channel_types={"X1":"eog"}`.

### Data from BIDS
Put `"load": {"bids": {"root": "/ds", "subject": "01", "task": "rest"}}` in the config.

## 2. Individual steps
Each script also runs on its own and prints JSON: `load_data.py <file>`
(inspect a recording without writing anything), `quality_control.py <file> --out D`,
`preprocess.py`, `spectral_analysis.py <clean-epo.fif> --out D`,
`connectivity.py <clean-epo.fif> --out D [--surrogates 200]`,
`generate_report.py <outdir>` (re-render without recomputing).

When a user asks "is this file OK?" or "what's in this file?", run
`load_data.py` and, if needed, `quality_control.py`. Do not run the whole pipeline.

## 3. Group comparisons
Run the pipeline on every recording first. Then write a manifest CSV
(`subject,group,result_dir`; or `subject,condition,result_dir` for paired
designs) and run:
```bash
python scripts/group_statistics.py manifest.csv --out /results/group \
   --measure log10_absolute|relative --level global|region|channel \
   --test welch|mannwhitney|paired_t|wilcoxon --correction fdr_bh|holm|bonferroni|none
```
Report for each result: effect size with its CI, corrected p, and n per
group. Always report the correction family. Never report uncorrected p-values
as findings. With n < 10 per group, say the study is underpowered.

## 4. How to report results to the user
1. Give the **QC status first**, including the bad channels and the reasons
   for each. If status is `warn` or `fail`, say how that limits the results.
2. Give the findings from `findings.json`. You may reorder and shorten them,
   but do not add numbers that are not in the output files.
3. Mention the warnings in `provenance.json` → `warnings`.
4. Attach or point to `report.html` and the figures.
5. Use `references/interpretation_guidelines.md` for the wording. Use
   descriptive language ("relative alpha power was 31%"), not causal or
   clinical language ("the patient is relaxed" or "abnormal slowing").
6. A single recording gives a descriptive result, not an inference. Do not
   call a band "elevated" or "reduced" without a reference group and a test.

## 5. Safety rules (non-negotiable)
- Treat source data as read-only. Never write outputs into the data folder;
  the scripts refuse to. Never edit, rename or delete the user's recordings.
- Do not process data through any other route: no ad-hoc numerical code,
  `eval`, or shell pipelines built from user text. If a request needs an
  analysis the skill lacks, say so (§6). If the user still wants it, write
  clearly labelled exploratory MNE code. Keep it separate from the validated
  outputs, and say in the report that it is outside the validated pipeline.
- Patient data stays local. Do not upload recordings or derivatives anywhere.
  Outputs omit the acquisition date. Do not copy subject identifiers from the
  file header into chat.
- Keep `provenance.json` and `config_used.json` together with the results.

## 6. Not yet implemented (roadmap)
ERP/evoked analysis, sleep staging, spindle and slow-wave detection (YASA),
cluster-based permutation statistics over sensors, source-space connectivity,
entropy and complexity measures (NeuroKit2), interactive Plotly figures. When
asked for these, say they are planned and not yet validated in this skill.

## References
- `references/scientific_protocols.md`: default parameters, their rationale and citations
- `references/interpretation_guidelines.md`: what can and cannot be concluded, with reporting checklists
