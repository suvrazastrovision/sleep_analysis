# Interpretation guidelines

Use these rules when you turn pipeline outputs into words. The aim is
statements that are reproducible, appropriately uncertain and descriptive.

## 1. Order of reporting
1. **Data quality**: QC status, the bad channels and why, the fraction of epochs rejected, and the ICA components removed with their labels.
2. **Descriptive results**: band power with units and CIs, alpha peak, aperiodic exponent.
3. **Inferential results**, only when there is a comparison: test, n per group, effect size with CI, corrected p, and the correction family.
4. **Limitations and warnings**: everything in `provenance.json → warnings`.

## 2. Quality gates: when to qualify or withhold results
| Condition | What to say |
|---|---|
| QC `fail` | Do not report spectral results. Explain the issues and suggest fixes, such as re-referencing, marking channels or checking the recording |
| > 10 % of channels interpolated | Topographic results near those channels are unreliable; say so |
| > 30 % of epochs rejected, or < 20 clean epochs | Estimates are imprecise; give the CIs prominently |
| ICA removed > 25 % of variance, or the 30 % cap was hit | Possible over-cleaning; brain signal may have been removed |
| Ocular proxy used (no EOG channel) | Ocular removal is less certain; frontal delta and theta may contain residual eye activity |
| Recording < 60 s | Treat band power as provisional |
| Gamma band | Always add: "scalp gamma is highly susceptible to muscle artifact" |
| Line noise detected | Mention the notch; do not interpret narrow peaks at 50/60 Hz or their harmonics |

## 3. Allowed and forbidden phrasing
| Prefer (descriptive) | Avoid (causal, clinical or overreaching) |
|---|---|
| "Relative alpha power was 31.3 % (95 % CI 29.4–33.3 %)" | "Alpha was high, indicating relaxation" |
| "Alpha was 3.6× higher over posterior than frontal sites" | "Normal posterior dominant rhythm" (a clinical EEG term) |
| "No distinct alpha peak rose above the 1/f background" | "Alpha is absent/abnormal" |
| "Group A showed lower occipital alpha than group B (g = −1.2 [−2.0, −0.4], p_FDR = 0.01)" | "Condition X reduces alpha" (unless the design was experimental) |
| "Theta/beta differences were not statistically significant after FDR correction" | "There is no difference" (absence of evidence) |
| "The aperiodic exponent was 0.97 (simplified fit)" | "Excitation/inhibition balance was altered" (a model-dependent inference) |

Never use EEG features from this skill to suggest a diagnosis, prognosis,
medication effect in an individual, brain age, cognitive ability or
"brain health". If asked, explain that these outputs are research
measurements that need validated norms and clinical review.

## 4. Single-recording versus group inference
- One recording: results are **descriptive**. Bootstrap CIs show measurement
  precision within this recording only. They say nothing about whether the
  values are typical.
- Comparisons between people need a group design, an a-priori measure and
  correction for every band and region tested. Report all tests, not only the
  significant ones.
- Do not compare absolute power across different amplifiers, references or
  montages. Relative power is more robust but not immune.

## 5. Connectivity
- Sensor-space values reflect volume conduction and the reference. With the
  defaults (wPLI, imaginary coherency), values near 0 are expected even for
  well-connected regions that interact at zero lag.
- Without surrogates (`--surrogates 0`), connectivity values are
  descriptive. With surrogates, report the fraction of edges above the null
  and do not single out individual edges unless they were hypothesised
  beforehand.
- Do not describe sensor-space networks as "brain networks between regions"
  without source modelling.

## 6. Sleep recordings (run_sleep.py)
Order: QC status, then **where the stages came from** (expert or automatic, with confidence), then
architecture, then stage spectra and events, then agreement (if computed), then warnings.

| Condition | What to say |
|---|---|
| Automatic staging | "Stages were scored automatically (YASA); this is not a substitute for manual scoring." Give the median confidence and the low-confidence fraction, and add that confidence is not accuracy |
| Staging EEG not central (e.g. Fpz-Cz) | Accuracy on this derivation is not established by the classifier's training data |
| Lights-off/on unknown | TIB, SOL and SE depend on the chosen window; say which window was used |
| Stage "not estimable" | Fewer than 10 clean epochs; give no number for that stage |
| N1 results | N1 is the least reliable stage, for human scorers as well as algorithms; treat N1 % and N1 spectra with caution |
| Single night | First-night effect (Agnew et al., 1966): a first laboratory night may differ from habitual sleep |
| REMs skipped | Say why (fewer than two EOG channels) |
| Agreement computed | Report κ and the per-stage F1 alongside accuracy; human inter-scorer agreement is about 83 % (Rosenberg & Van Hout, 2013) |

| Prefer (descriptive) | Avoid |
|---|---|
| "REM latency from sleep onset was 21.0 min" | "Short REM latency, suggestive of narcolepsy / depression" |
| "Sleep efficiency was 78.4 % (TIB = whole recording)" | "Poor sleep", "insomnia" |
| "N3 was 8.2 % of TST" | "Reduced deep sleep", "abnormal slow-wave sleep" (no norm, no test) |
| "Spindle density 2.1/min at C4-M1 (N2+N3)" | "Spindle deficit" |
| "Group A had lower N2 sigma power than group B (g = −0.9 [−1.6, −0.2], p_FDR = 0.03)" | "Condition X disrupts spindles" (unless the design was experimental) |

Never infer sleep apnoea or other breathing disorders (this skill does not analyse respiration or
SpO2), narcolepsy, REM sleep behaviour disorder, insomnia or any other diagnosis. Do not interpret
sleep-onset REM periods. The skill is validated for adult EEG only. AASM paediatric rules differ, and
consumer wearables are not supported.

## 7. Reporting checklist (for methods sections; based on COBIDAS-MEEG and Keil et al., 2014)
- [ ] Amplifier, sampling rate, number and placement of electrodes, recording reference
- [ ] Recording duration and condition (eyes open or closed, task)
- [ ] Software and versions (in `provenance.json`)
- [ ] Filter type, order or length, cut-offs and phase (in `methods`)
- [ ] Bad-channel criteria and the channels interpolated
- [ ] ICA algorithm, component count, seed, classification criteria and components removed
- [ ] Re-reference scheme
- [ ] Epoch length and rejection criteria, with the number retained
- [ ] PSD method, window, overlap and frequency resolution
- [ ] Band definitions; absolute or relative power; integration method
- [ ] Statistical tests, effect sizes, correction family and method
- [ ] Data and code availability (`config_used.json` lets others re-run exactly)

`findings.json → methods` contains an auto-generated methods paragraph that
covers most of these items. Add the hardware details, which the file cannot know.

For sleep, also report the scoring source and rules (AASM version; any R&K conversion), the
lights-off/on definition, the staging channel, the artifact rule, the detector parameters and the
per-stage epoch counts. All of these are written to `findings.json → methods` and to
`config_used.json`.

Agnew HW, Webb WB, Williams RL (1966) The first night effect: an EEG study of sleep.
*Psychophysiology* 2:263–266.

Rosenberg RS, Van Hout S (2013) The American Academy of Sleep Medicine inter-scorer reliability
program: sleep stage scoring. *J Clin Sleep Med* 9:81–87.

Keil A. et al. (2014) Committee report: publication guidelines and
recommendations for studies using electroencephalography and
magnetoencephalography. *Psychophysiology* 51:1–21.
