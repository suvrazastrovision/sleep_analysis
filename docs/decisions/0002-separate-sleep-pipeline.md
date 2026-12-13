# ADR-0002: Sleep gets its own pipeline

| | |
|---|---|
| **Status** | Accepted |
| **Date** | 2026-12-12 |
| **Area** | Sleep pipeline |
| **Related** | [ADR-0003](0003-expert-hypnogram-preferred.md), [ADR-0004](0004-derivation-name-bug.md) |

> **TL;DR:** The resting-state defaults remove or reject the very signals sleep research measures. Sleep therefore runs through a separate orchestrator (`run_sleep.py`) with its own validated configuration, and shares only the infrastructure.

## Problem
The resting-state defaults are scientifically wrong for overnight sleep EEG:

| Resting-state default | Why it fails for sleep |
|---|---|
| 1 Hz high-pass | Removes slow oscillations (< 1 Hz) |
| 150 µV peak-to-peak rejection | Deletes genuine N3 slow waves, which often exceed 75 µV and can exceed 150 µV |
| ICA and average reference | Need dense montages; a PSG has only 1–6 EEG derivations |
| Channel-level QC (robust z across channels, neighbour correlation) | Meaningless with 1–3 channels |

## Options considered

| Option | Pros | Cons |
|---|---|---|
| A. One pipeline with sleep branches | Single entry point | Branches everywhere; easy to apply a wrong default without noticing |
| B. One pipeline with a sleep config profile | Less code | The steps themselves differ (no ICA; QC within each stage), so a profile alone is not enough |
| **C. Separate orchestrator reusing shared infrastructure (chosen)** | Correct defaults by construction; clear for users and the agent | Two pipelines to maintain |

## Decision
- A separate orchestrator, `scripts/run_sleep.py`, with its own validated configuration, `SleepPipelineConfig`.
- It reuses only the shared infrastructure: the loader, path guards, provenance, report helpers and group statistics.
- **Preprocessing:** 0.3–35 Hz band-pass, no ICA, no re-reference.
- **Artifact rejection:** 30-s AASM epochs, with a robust-z threshold computed **within each sleep stage**.
- **Hypnogram:** expert or automatic, and always labelled as such (see ADR-0003).
- **Routing:** `SKILL.md` sends a recording to the sleep pipeline when it is overnight or longer than about 4 h, has PSG channel names, or when the user mentions sleep, REM or NREM.

## Consequences
**✅ Benefits**
- Genuine slow waves survive artifact rejection, and the sleep configuration refuses settings that would destroy the signal.

**⚠️ Costs and trade-offs**
- There are two pipelines to maintain. Shared code stays in `_common.py` and `load_data.py` to limit duplication.

**🔁 Follow-ups**
- Validate on central-channel data (e.g. ISRUC, C4-M1), since the current benchmark uses Fpz-Cz.

## Enforced by
- `scripts/run_sleep.py`, `scripts/_common.py` (`SleepPipelineConfig`)
- `SKILL.md`, the "Which pipeline?" rule
- `tests/test_sleep.py::test_genuine_slow_waves_are_not_rejected_but_bursts_are`
- `tests/test_sleep.py::test_sleep_config_rejects_settings_that_destroy_the_signal`
