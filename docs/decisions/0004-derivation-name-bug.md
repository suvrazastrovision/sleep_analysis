# ADR-0004: Channel types come from the original names; derivations are kept

| | |
|---|---|
| **Status** | Accepted (bug fix found while adding sleep support) |
| **Date** | 2026-12-12 |
| **Area** | Data loading |
| **Related** | [ADR-0002](0002-separate-sleep-pipeline.md) |

> **TL;DR:** The loader cleaned channel names *before* inferring their types, so on real Sleep-EDF files EOG and EMG channels were typed as EEG, and `Fpz-Cz` was renamed `Fpz`. Types are now inferred from the original names, and derivation names are kept.

## Problem
On real Sleep-EDF files, cleaning names first (removing prefixes and reference suffixes) caused silent errors:

| Original name | After cleaning | Result |
|---|---|---|
| `EOG horizontal` | `horizontal` | The EOG pattern no longer matched, so the channel was typed **EEG** |
| `EMG submental` | `submental` | Typed **EEG** |
| `Fpz-Cz` | `Fpz` | A bipolar derivation was **renamed as a referential electrode** and given a montage position it does not have |
| `Resp oro-nasal`, `Temp rectal` | — | Typed **EEG** |

None of these raised an error. The resting-state tests did not catch them because they used clean synthetic names.

## Options considered

| Option | Pros | Cons |
|---|---|---|
| A. Keep cleaning first; patch the type patterns | Small change | Fragile; every new naming style is a new bug |
| **B. Infer types from the original names; keep derivations (chosen)** | Correct by construction | The cleaned name and the type now come from different inputs |

## Decision
- Channel types are inferred from the **original** names.
- Respiration, temperature, oximetry and similar channels are typed `misc`.
- `LoadConfig.keep_derivation_names` keeps names such as `Fpz-Cz` and `C4-M1`. The sleep pipeline always sets it to true and applies no montage.
- When a reference suffix is removed, a warning is written to provenance.

## Consequences
**✅ Benefits**
- Real PSG files load with the correct channel types and honest channel names.

**⚠️ Costs and trade-offs**
- Two loader modes (derivations kept or cleaned) must both stay tested.

**🔁 Lesson**
- Synthetic tests need the messy names that real recordings use. Validating on a real public dataset found what the synthetic tests had missed.

## Enforced by
- `scripts/load_data.py`: `_infer_type(original, cleaned)` and the `misc` patterns.
- `scripts/_common.py`: `LoadConfig.keep_derivation_names`.
- `tests/test_io_pipeline.py::test_sleep_edf_channel_types_survive_name_cleaning`
- `tests/test_io_pipeline.py::test_derivation_names_kept_for_sleep_montages`
