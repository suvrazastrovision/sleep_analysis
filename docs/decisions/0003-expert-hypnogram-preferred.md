# 0003: Expert hypnograms are preferred; automatic staging is a labelled cross-check

**Status:** accepted

## Context
Every sleep result depends on which stage each 30-s epoch belongs to. Automatic stagers are good
but not expert-level, and they are least reliable exactly where many sleep studies look: N1, and
the N2/N3 boundary. On our Sleep-EDF benchmark (10 nights, Fpz-Cz), the median κ against expert
scoring was 0.73, and the median N1 F1 was 0.43.

## Decision
- `--staging both` (expert drives every result, automatic is reported as agreement) is the
  recommended setting whenever expert scoring exists.
- The hypnogram source is written into every output, figure title and methods paragraph.
- Automatic staging always saves the per-epoch probabilities (hypnodensity) and reports the
  share of low-confidence epochs.
- R&K scoring is mapped to AASM explicitly (S3 + S4 → N3). Unscored epochs and movement time
  are excluded from the denominators. Numeric stage codes are refused, because their meaning
  varies between software packages.

## Consequences
- Users can see how trustworthy the stages are, night by night.
- The documentation tells users not to draw conclusions from automatic N1, and recommends NREM
  (N2 + N3) slow-wave activity over N3-only measures.
