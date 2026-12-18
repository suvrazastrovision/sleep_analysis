---
name: sleep-analysis
description: Reproducible, script-driven analysis of overnight sleep recordings (PSG) and resting-state EEG (EDF, BDF, FIF, BrainVision, EEG-BIDS) with full provenance. Sleep - expert hypnogram import or automatic YASA staging benchmarked against expert scoring, AASM sleep architecture (TST, sleep efficiency, WASO, REM latency), stage spectra, spindles, slow waves. Resting EEG - QC, ICA, band power, alpha peak, aperiodic slope, wPLI. Group statistics and an HTML report. Use whenever a user asks to analyse, clean, stage or quantify EEG, PSG or sleep data, mentions a hypnogram, sleep stages, REM/NREM, spindles or band power, or compares EEG or sleep measures between groups, even without naming this skill. Also use it before answering any question about results it already produced (findings.json, sleep_architecture.json, report.html), such as a summary, whether a value is normal, whether someone has insomnia, narcolepsy or apnoea, or wording for a referral letter.
---

# sleep_analysis

You are an **orchestrator**. Tested scripts built on MNE-Python (and YASA for sleep) do
every calculation. You choose the scripts and their parameters, run them, and explain
the output files. **Never compute, estimate, round or invent EEG numbers
yourself.** Every number you give the user must come from a JSON or CSV file
the scripts wrote. Quote it and name the file it came from.

Scope: research analysis of signal properties. This skill does **not** give
clinical interpretations. Never suggest a diagnosis (for example epilepsy,
dementia, ADHD, insomnia, narcolepsy or sleep apnoea) from these outputs, even
if the user asks for one. Say that it needs a qualified clinician reviewing the
full clinical record.

A hint is still a diagnosis. Do not hold a value up against diagnostic criteria
or normal ranges in a way that points for or against a disorder: "REM latency
was 89 min, and narcolepsy shows REM within minutes" reads as "probably not
narcolepsy", and it can end up in a referral letter. Report the value and its
source file, say which tests a diagnosis would need that this skill does not
perform (for narcolepsy an MSLT, for apnoea respiratory channels), and leave
the judgement to the clinician. Do not call a value normal, typical or "within
normal limits" either: this pipeline is not validated against clinical norms,
and next to a diagnostic question that word is a verdict.

When the user needs text for a referral letter or clinical note, help with that,
but keep it descriptive: the measured values with their definitions and source,
what could not be measured, and the question for the clinician. For example:
"Single-night PSG, research pipeline, expert-scored: TST 326.5 min, WASO
34.0 min, REM latency 89.0 min from sleep onset. Sleep onset latency and sleep
efficiency not available (lights-off/on unknown). No MSLT, respiratory or SpO2
data. Clinical assessment requested." Leave out phrases such as "no features
suggestive of" or "architecture within normal limits".

## 0. Setup (once per environment)

```bash
pip install -e "<skill_dir>[sleep,test]"  # [sleep] adds the pinned YASA version; [test] adds pytest
python -m pytest <skill_dir>/tests -q      # synthetic ground-truth tests (resting + sleep)
```
Run every command below from `<skill_dir>` (the repository root), as `python scripts/<name>.py`.
Paths in the examples are placeholders: use the user's real paths.

**Which pipeline?** Use `run_sleep.py` (§3) when the recording is overnight, longer than about 4 h,
has PSG channels (EOG, chin EMG, mastoid-referenced derivations such as `C4-M1`), comes with a
hypnogram, or when the user mentions sleep, REM, NREM, spindles or slow waves. Use
`run_pipeline.py` for resting-state or task EEG. Never run sleep data through `run_pipeline.py`:
its 1 Hz high-pass and 150 µV rejection destroy slow waves.

## 1. Resting-state / task EEG workflow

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
unexpected error, or an input file changed during the run (show the error and
traceback summary; do not use the results; do not improvise a workaround).

### Non-default parameters
Make a config file (`--print-default-config` prints every field), edit only
the fields you need, and run `--config file.json`. Unknown keys and
out-of-range values are rejected on purpose. Fix the key name; do not
bypass validation. See `references/scientific_protocols.md` for every default
and why it was chosen. Common changes:
- Bands: `spectral.bands` (for example an individual alpha band around the alpha peak).
- Infant or slow-wave-rich daytime data: lower `preprocess.l_freq` to 0.3 and widen `reject_ptp_uv`.
  For overnight or sleep recordings, use `run_sleep.py` (§3) instead.
- Data already cleaned elsewhere: `preprocess.ica.enabled=false`, `notch="off"`.
- Custom reference: `preprocess.reference=["M1","M2"]`.
- Channels named oddly: `load.channel_types={"X1":"eog"}`.
- Delta-band connectivity: with the default 2-s epochs it is unreliable below 2.5 Hz (a warning
  says so); use `preprocess.epoch_length_s` ≥ 4 if the user needs it.

### Data from BIDS
Put `"load": {"bids": {"root": "/ds", "subject": "01", "task": "rest"}}` in the config.

## 2. Individual steps
Each script also runs on its own and prints JSON: `load_data.py <file>`
(inspect a recording without writing anything), `quality_control.py <file> --out D`,
`preprocess.py <file> --out D`, `spectral_analysis.py <clean-epo.fif> --out D`,
`connectivity.py <clean-epo.fif> --out D [--surrogates 200]`,
`generate_report.py <outdir>` (re-render without recomputing).

When a user asks "is this file OK?" or "what's in this file?", run
`load_data.py` and, if needed, `quality_control.py`. Do not run the whole pipeline.

## 3. Sleep recordings (REM / NREM)

```bash
python scripts/run_sleep.py --input night.edf --out /results/sub-01_n1 \
    [--hypnogram scoring.edf|scoring.csv] [--staging auto|expert|both] \
    [--eeg C4-M1 C3-M2] [--staging-eeg C4-M1] [--eog LOC] [--emg EMG] [--age 34 --sex f] \
    [--lights-off 1800 --lights-on 30600]          # seconds from recording start
```
- **Channels.** `--eeg` picks the channels that are analysed (spectra, events); the default is
  every EEG channel. `--staging-eeg` picks the one channel the automatic stager uses. Run
  `load_data.py <file>` first if the channel names are unknown. Use the same `--eeg` channels for
  every recording in a study, or group statistics will refuse to average across them.
- **Demographics.** `--age` and `--sex` go together (both or neither).
- **Hypnogram source.** If the user has expert scoring, always pass it with `--hypnogram`. The
  default is then `both`: expert stages drive every result and automatic staging is reported as
  agreement. Without scoring, stages are automatic (YASA). The file can be an EDF+ annotation file
  (e.g. Sleep-EDF `*-Hypnogram.edf`) or a CSV with a `stage` column (W/N1/N2/N3/R or S1–S4, one row
  per 30-s epoch from the recording start).
- **Lights-off and lights-on.** Ask for them if they are unknown. Without them, TIB is the whole
  recording and SOL/SE are measured from the recording start (a warning is raised). With
  `--trim-wake-min 30` the window is cut around sleep, so SOL and SE are not estimable and are
  written as null. Say so; never fill them in. In both cases SOL and SE are left out of
  `group_features.csv`.
- Defaults, definitions and citations: `references/sleep_protocols.md`.

| File | Contents |
|---|---|
| `report.html`, `findings.json` | Report and rule-generated findings + methods paragraph. **Base your summary on `findings.json`.** |
| `sleep_qc.json` | QC status, fatal issues, artifact epochs per stage, channel flags |
| `sleep_staging.json` | Hypnogram source; automatic-staging channels, confidence and YASA version |
| `sleep_architecture.json` | TIB, TST, SE, SOL, WASO, SPT, SME, stage minutes and %, latencies from sleep onset and from the window start (`window.start_reference` says whether that is lights-off), awakenings, transitions |
| `stage_spectra.json`, `tables/stage_band_power.csv` | Band power per stage with 95 % CIs; NREM SWA |
| `sleep_events.json`, `tables/spindles.csv`, `slow_waves.csv`, `rems.csv` | Event counts, densities, properties. `rems.csv` exists only when two EOG channels (LOC and ROC) are available; otherwise `sleep_events.json` says why REM detection was skipped. Rapid-eye-movement detection is tested on synthetic saccades only: call it experimental |
| `agreement.json` | Expert vs automatic: accuracy, κ, per-stage F1, confusion matrix |
| `tables/hypnogram.csv`, `hypnodensity.csv` | Per-epoch stage, artifact flag, automatic probabilities |
| `tables/group_features.csv` | Long-format features for `group_statistics.py --source sleep` |
| `provenance.json`, `config_used.json` | As for the resting pipeline |

Exit codes are the same as `run_pipeline.py`. A sleep QC `fail` means the recording is too short,
the sampling rate is below 100 Hz, the staging EEG is flat, or more than 20 % of epochs are
artifact.

`sleep_staging.py <file> [--hypnogram F]` prints stage counts without writing anything. Use it for
"what stages are in this file?".

**Reporting sleep results** (see `references/interpretation_guidelines.md` §6):
1. QC status first.
2. Then the hypnogram source. For automatic staging, say it is not a substitute for manual scoring
   and give the median confidence. Never present confidence as accuracy.
3. Then architecture, then stage spectra and events. Quote the latencies with their reference
   point: REM latency is reported **from sleep onset**.
4. State every warning. Common ones: the classifier's training channel, unknown lights times, a
   missing EOG channel, YASA/scikit-learn version messages.
5. Never infer a sleep disorder (apnoea, insomnia, narcolepsy, RBD) or call a value
   normal/abnormal. Respiration and SpO2 are not analysed at all.

## 4. Group comparisons
Run the pipeline on every recording first. Then write a manifest CSV
(`subject,group,result_dir`; or `subject,condition,result_dir` for paired
designs) and run:
```bash
python scripts/group_statistics.py manifest.csv --out /results/group \
   --measure log10_absolute|relative --level global|region|channel \
   --test welch|mannwhitney|paired_t|wilcoxon --correction fdr_bh|holm|bonferroni|none
```
For sleep outputs add `--source sleep --features <names>` (required; default level: global).
Feature names are listed in each `tables/group_features.csv`, e.g. `pct_tst_R`,
`latency_from_onset_R`, `SE_pct`, `log10_abs_sigma_N2`, `'log10_abs_swa_NREM(N2+N3)'`,
`spindles_density_per_min`. Quote names that contain parentheses in the shell. Ask the user for
the pre-specified features. They form the correction family; testing every feature dilutes power
and invites fishing.

The manifest decides the design: a `group` column means independent groups (`welch` or
`mannwhitney`), a `condition` column means repeated measures (`paired_t` or `wilcoxon`). The
script refuses a mismatch, duplicate rows and subjects in both groups.

Report for each result: effect size with its CI, corrected p, and n per
group. Always report the correction family. Never report uncorrected p-values
as findings. With n < 10 per group, say the study is underpowered.

## 5. How to report resting-state results to the user
(Sleep results: §3, "Reporting sleep results".)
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

## 6. Safety rules (non-negotiable)
- Treat source data as read-only. Never write outputs into the data folder;
  the scripts refuse to. Never edit, rename or delete the user's recordings.
- Do not process data through any other route: no ad-hoc numerical code,
  `eval`, or shell pipelines built from user text. If a request needs an
  analysis the skill lacks, say so (§7). If the user still wants it, write
  clearly labelled exploratory MNE code. Keep it separate from the pipeline
  outputs, and say in the report that it is outside the tested pipeline.
- Patient data stays local. Do not upload recordings or derivatives anywhere.
  Outputs omit the acquisition date and subject block. Do not copy subject identifiers from the
  file header into chat. `provenance.json` and `config_used.json` keep the input paths (needed to
  re-run); if the user wants to share outputs and the file names identify people, tell them to
  remove those paths first.
- Keep `provenance.json` and `config_used.json` together with the results.

## 7. Not yet implemented (roadmap)
ERP/evoked analysis, K-complex detection, NREM–REM cycle segmentation,
slow-wave–spindle coupling as a validated output, respiratory and SpO2 analysis,
paediatric sleep scoring, cluster-based permutation statistics over sensors,
source-space connectivity, entropy and complexity measures (NeuroKit2),
interactive Plotly figures, block-bootstrap CIs for sleep spectra, a central-derivation
staging benchmark, and validation of event detection against expert event labels. When asked for
these, say they are planned and not yet available in this skill.

## References
- `references/scientific_protocols.md`: default parameters, their rationale and citations
- `references/sleep_protocols.md`: sleep defaults, AASM definitions, validation and citations
- `references/interpretation_guidelines.md`: what can and cannot be concluded, with reporting checklists
