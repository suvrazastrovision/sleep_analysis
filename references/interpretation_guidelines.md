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

## 6. Reporting checklist (for methods sections; based on COBIDAS-MEEG and Keil et al., 2014)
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

Keil A. et al. (2014) Committee report: publication guidelines and
recommendations for studies using electroencephalography and
magnetoencephalography. *Psychophysiology* 51:1–21.
