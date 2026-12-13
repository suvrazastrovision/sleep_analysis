# ADR-0003: Expert hypnograms drive results; automatic staging is a labelled cross-check

| | |
|---|---|
| **Status** | Accepted |
| **Date** | 2026-12-12 |
| **Area** | Sleep staging |
| **Related** | [ADR-0002](0002-separate-sleep-pipeline.md) |

> **TL;DR:** When expert scoring exists, it drives every result. Automatic (YASA) staging runs alongside it and is reported as agreement. Every output states which hypnogram was used.

## Problem
- Every sleep measure depends on the stage assigned to each 30-s epoch.
- Automatic stagers are good but not expert-level. They are weakest exactly where many studies look: N1 and the N2/N3 boundary.
- On our Sleep-EDF benchmark (10 nights, Fpz-Cz), median κ against expert scoring was **0.73**, and median N1 F1 was **0.43**.
- Stage codes are ambiguous across software. For example, `4` means S4 in R&K scoring but REM in YASA.

## Options considered

| Option | Pros | Cons |
|---|---|---|
| A. Automatic staging only | Works on any recording | Errors at N1 and N2/N3 pass silently into the results |
| B. Expert only | Gold standard | Gives no quality signal; impossible when no scoring exists |
| **C. Expert drives results; automatic staging is a labelled cross-check (chosen)** | Best stages plus a measurable agreement check | Two hypnograms to report |

## Decision
- `--staging both` is recommended whenever expert scoring exists: the expert hypnogram drives every result, and the automatic hypnogram is reported as agreement (κ, accuracy, per-stage F1, confusion matrix).
- The hypnogram source appears in every output, figure title and methods paragraph.
- Automatic staging always saves the per-epoch probabilities (hypnodensity) and reports the share of low-confidence epochs.
- R&K scoring is mapped to AASM explicitly (S3 + S4 → N3).
- Unscored epochs and movement time are excluded from stage totals.
- Numeric stage codes are refused as ambiguous.

## Consequences
**✅ Benefits**
- Users can see how trustworthy the stages are, night by night.

**⚠️ Costs and trade-offs**
- Without expert scoring, results rest on automatic staging. The documentation warns against drawing conclusions from automatic N1, and recommends NREM (N2 + N3) slow-wave activity over N3-only measures.

**🔁 Follow-ups**
- Benchmark on more nights and on central channels.

## Enforced by
- `scripts/sleep_staging.py`: stage mapping, refusal of numeric codes, hypnodensity, low-confidence fraction.
- `tests/test_sleep.py::test_rk_annotations_map_to_aasm`
- `tests/test_sleep.py::test_misaligned_or_ambiguous_scoring_is_refused`
- `tests/test_sleep.py::test_unscored_epochs_stay_in_tib_but_out_of_stage_totals`
- `tests/test_sleep.py::test_agreement_metrics`
- `validation/results/`: the 10-night benchmark results.
