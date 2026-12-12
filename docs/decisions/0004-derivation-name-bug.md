# 0004: Channel types come from the original names; derivations are kept

**Status:** accepted (bug fix found while adding sleep support)

## Context
The loader cleaned channel names (removed prefixes and reference suffixes) *before* it inferred
channel types. On real Sleep-EDF files, this caused three bugs:
- `EOG horizontal` became `horizontal`. The EOG pattern no longer matched, so it was typed EEG.
- `EMG submental` became `submental`, which was also typed EEG.
- `Fpz-Cz` became `Fpz`: a **bipolar derivation silently renamed** as a referential electrode,
  then given a montage position it does not have.

Respiration and temperature channels were also typed EEG. None of this raised an error, and the
resting-state tests did not catch it, because they used clean names.

## Decision
- Types are inferred from the **original** names. Respiration, temperature, oximetry and
  similar channels are typed `misc`.
- `LoadConfig.keep_derivation_names` keeps names like `Fpz-Cz` and `C4-M1`. The sleep pipeline
  always sets it to true, with no montage.
- When a reference suffix is removed, a warning is written to provenance.
- Regression tests use the exact Sleep-EDF channel names.

## Consequences
- Lesson: synthetic tests need the messy names that real recordings use. Validating on a real
  public dataset found what the synthetic tests had missed.
