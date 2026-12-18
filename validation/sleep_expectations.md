# Expectations set before the run: Sleep-EDF benchmark

| | |
|---|---|
| **Status** | ✅ Completed. All 4 expectations met as evaluated (on medians); 2 and 3 each miss on one night (SC4051), see the note below |
| **Benchmark** | Automatic sleep staging (YASA 0.8.1) vs expert scoring |
| **Data** | Sleep-EDF Expanded, Sleep Cassette subset, night 1 of SC4001–SC4091 |
| **Script** | [`sleep_edf_benchmark.py`](sleep_edf_benchmark.py) |
| **Results** | [`results/benchmark_per_night.csv`](results/benchmark_per_night.csv) · [`results/benchmark_summary.json`](results/benchmark_summary.json) |
| **Interpretation** | [`docs/sleep_tutorial.md` §9](../docs/sleep_tutorial.md#9-how-good-is-the-automatic-staging-benchmark) |

> [!IMPORTANT]
> Part A was written **before** the benchmark was run on any Sleep-EDF night. Do not edit it after results exist; add a dated amendment instead.
>
> **Limit on this claim.** Part A was committed in the same commit as the results (`afd6b92`), so the order cannot be verified independently from the repository history. It is an internal analysis plan, not a time-stamped registration (for example on OSF). Future benchmarks will commit or tag the expectations before the run.

**Contents:** [Scorecard](#scorecard) · [Part A: expectations](#part-a-expectations-written-before-the-run) · [Part B: outcome](#part-b-outcome-added-after-the-run) · [Revision history](#revision-history)

---

## Scorecard

| # | Expectation | Threshold | Observed (10 nights) | Verdict |
|---|---|---|---|---|
| 1 | **Primary:** agreement with experts | Median κ ≥ 0.60 | **0.729** (IQR 0.687–0.782) | ✅ Met |
| 2 | N1 is the hardest stage | Lowest per-stage F1 | Median **0.432** (next lowest median: W 0.814). Per night: 9/10 (SC4051: N3 0.398 < N1 0.477) | ✅ Met on medians |
| 3 | N2 and wake are reliable | F1 ≥ 0.75 | Median N2 **0.839** · W **0.814**. Per night: 9/10 (SC4051: N2 0.744) | ✅ Met on medians |
| 4 | Robustness | No crash (exit code 1) | **10/10** exit code 0 | ✅ Met |

> [!NOTE]
> **How expectations 2 and 3 were evaluated.** Expectation 1 is defined on the median. Expectations 2 and 3 (Part A) do not say whether they apply per night or to the median. They were evaluated on medians, and **that reading was chosen after the run**. Read per night, each is met on 9 of 10 nights. The exception both times is SC4051 (κ 0.577, N2 F1 0.744, N3 F1 0.398 < N1 F1 0.477), the weakest night on every metric.

---

## Part A: Expectations (written before the run)

> The wording below is the original text. Only its layout has changed (see [Revision history](#revision-history)).

### A1. Question

How closely does the skill's automatic staging (YASA 0.8.1, pinned) agree with expert scoring on an independent public dataset, under the exact configuration a user gets by default?

### A2. Data

- 📁 Sleep-EDF Expanded, Sleep Cassette (SC) subset (Kemp et al., 2000; PhysioNet; ODC-By 1.0), fetched with `mne.datasets.sleep_physionet.age.fetch_data`.
- 🌙 First night (`recording=1`) of the first N subjects (N is given on the command line and reported). Nights are not selected by quality.
- 🧑‍⚕️ **Reference:** the dataset's expert hypnograms, scored by Rechtschaffen & Kales. S3 + S4 → N3; `?` and movement time → unscored.

### A3. Configuration (fixed in advance)

- 🔌 **Staging EEG:** `Fpz-Cz`, **EOG:** `horizontal`. EMG is not used: in the SC files it is a slow envelope, and the pipeline drops it automatically if it carries < 1 % of its power above 10 Hz. No age or sex metadata is used.
- ⏱️ **Analysis window:** `trim_wake_min = 30` (30 min of wake kept before the first and after the last sleep epoch of the expert hypnogram). Lights-off times are not used.
- 📐 **Agreement:** epochs scored in both hypnograms inside the analysis window.
- 🔒 Nothing is tuned on these nights.

### A4. Expectations

| # | Expectation |
|---|---|
| 1 | **Primary:** median Cohen's κ across nights ≥ 0.60 ("substantial"). *Rationale:* human inter-scorer agreement is about 83 % (Rosenberg & Van Hout, 2013); the classifier was trained mainly on central derivations, so Fpz-Cz is out-of-distribution and performance below YASA's published central-channel results is expected. |
| 2 | N1 has the lowest per-stage F1 of the five stages. |
| 3 | N2 and wake have F1 ≥ 0.75. |
| 4 | Every night completes with exit code 0 or 3 (QC stop). No night crashes (exit code 1). |

### A5. Reporting

- All nights are reported, including failures, with median, IQR and range of accuracy, κ and per-stage F1, plus the pooled confusion matrix.
- If an expectation is not met, the result is reported as such and the skill's documentation is updated.
- Thresholds are not changed after the fact.

---

## Part B: Outcome (added after the run)

> Added 2026-12-12, after the run. Part A is unchanged.

10 nights (SC4001–SC4091, night 1), 10/10 exit code 0, 9,913 epochs compared.

| # | Result | Verdict |
|---|---|---|
| 1 | Median κ 0.729 (IQR 0.687–0.782). One night (SC4051) had κ 0.577. | ✅ **Met** |
| 2 | N1 has the lowest median F1 (0.432). On SC4051, N3 (0.398) was below N1 (0.477). | ✅ **Met** on medians |
| 3 | Median F1 N2 0.839 and W 0.814. One night (SC4051) had N2 F1 0.744. | ✅ **Met** on medians |
| 4 | No crashes. | ✅ **Met** |

Full numbers: `validation/results/`. Interpretation: `docs/sleep_tutorial.md` §9.

---

## Revision history

| Date | Change | Content changed? |
|---|---|---|
| 2026-12-12 | Expectations (Part A) written; benchmark run; outcome (Part B) added | — |
| 2026-12-13 | Layout only: scorecard, tables and headings added. Every pre-registered sentence, threshold and number is kept word for word | **No.** The original text is in git commit `afd6b92` |
| 2026-12-18 | Audit amendment: the title no longer says "pre-registered", because the expectations were committed with the results. The scorecard now states that 2 and 3 were evaluated on medians by a choice made after the run, and discloses the per-night miss on SC4051 for both. Part A text, thresholds and numbers are unchanged. The benchmark was re-run with the audited code (QC can no longer exclude a night): all 10 per-night results were identical, and QC was `warn` on every night | Verdict wording only |

## References

- Kemp B, Zwinderman AH, Tuk B, Kamphuisen HAC, Oberyé JJL (2000). Analysis of a sleep-dependent neuronal feedback loop: the slow-wave microcontinuity of the EEG. *IEEE Trans Biomed Eng* 47:1185–1194.
- Rosenberg RS, Van Hout S (2013). The American Academy of Sleep Medicine inter-scorer reliability program: sleep stage scoring. *J Clin Sleep Med* 9:81–87.
