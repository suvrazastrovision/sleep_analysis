# Pre-registered expectations: Sleep-EDF benchmark

Written **before** the benchmark was run on any Sleep-EDF night. Do not edit
after results exist; add a dated amendment section instead.

## Question
How closely does the skill's automatic staging (YASA 0.8.1, pinned) agree
with expert scoring on an independent public dataset, under the exact
configuration a user gets by default?

## Data
- Sleep-EDF Expanded, Sleep Cassette (SC) subset (Kemp et al., 2000; PhysioNet;
  ODC-By 1.0), fetched with `mne.datasets.sleep_physionet.age.fetch_data`.
- First night (`recording=1`) of the first N subjects (N is given on the
  command line and reported). Nights are not selected by quality.
- Reference: the dataset's expert hypnograms, scored by Rechtschaffen & Kales.
  S3 + S4 → N3; `?` and movement time → unscored.

## Configuration (fixed in advance)
- Staging EEG: `Fpz-Cz`, EOG: `horizontal`. EMG is not used: in the SC files it
  is a slow envelope, and the pipeline drops it automatically if it carries < 1 % of
  its power above 10 Hz. No age or sex metadata is used.
- Analysis window: `trim_wake_min = 30` (30 min of wake kept before the first
  and after the last sleep epoch of the expert hypnogram). Lights-off times are
  not used.
- Agreement: epochs scored in both hypnograms inside the analysis window.
- Nothing is tuned on these nights.

## Expectations
1. **Primary:** median Cohen's κ across nights ≥ 0.60 ("substantial").
   Rationale: human inter-scorer agreement is about 83 % (Rosenberg & Van Hout, 2013);
   the classifier was trained mainly on central derivations, so Fpz-Cz is
   out-of-distribution and performance below YASA's published central-channel
   results is expected.
2. N1 has the lowest per-stage F1 of the five stages.
3. N2 and wake have F1 ≥ 0.75.
4. Every night completes with exit code 0 or 3 (QC stop). No night crashes
   (exit code 1).

## Reporting
All nights are reported, including failures, with median, IQR and range of accuracy, κ and
per-stage F1, plus the pooled confusion matrix. If an expectation is not met, the
result is reported as such and the skill's documentation is updated. Thresholds are
not changed after the fact.

## Outcome (added 2026-12-12, after the run; the sections above are unchanged)
10 nights (SC4001–SC4091, night 1), 10/10 exit code 0, 9,913 epochs compared.
1. Median κ 0.729 (IQR 0.687–0.782): **met**. One night (SC4051) had κ 0.577.
2. N1 has the lowest median F1 (0.432): **met**.
3. Median F1 N2 0.839 and W 0.814: **met** on medians. One night (SC4051) had N2 F1 0.744.
4. No crashes: **met**.

Full numbers: `validation/results/`. Interpretation: `docs/sleep_tutorial.md` §9.
