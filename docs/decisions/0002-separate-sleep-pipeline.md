# 0002: Sleep gets its own pipeline

**Status:** accepted

## Context
The resting-state pipeline's defaults are scientifically wrong for overnight sleep EEG:
- A 1 Hz high-pass removes slow oscillations (< 1 Hz).
- A 150 µV peak-to-peak rejection deletes genuine N3 slow waves, which often exceed 75 µV and
  can exceed 150 µV.
- ICA and an average reference assume dense montages. PSG has 1–6 EEG derivations.
- Channel-level QC criteria such as robust z across channels and neighbour correlation are
  meaningless with 1–3 channels.

Making all of these conditional inside one pipeline would put branches everywhere and make it
easy to apply a wrong default silently.

## Decision
Use a separate orchestrator, `run_sleep.py`, with its own validated configuration
(`SleepPipelineConfig`). It reuses only the infrastructure: loader, path guards, provenance,
report helpers and group statistics. Sleep-specific choices:
- Preprocessing: 0.3–35 Hz, no ICA, no re-reference.
- Artifact rejection: 30-s AASM epochs, with a robust-z threshold computed **within each
  stage**.
- Hypnogram: expert or automatic, always labelled.

`SKILL.md` tells the agent which pipeline to use: overnight or > 4 h recordings, PSG channel
names, or a user who mentions sleep, REM or NREM.

## Consequences
- A regression test makes sure genuine N3 slow waves are never rejected as artifacts.
- Two pipelines to maintain. Shared code stays in `_common.py` and `load_data.py`.
