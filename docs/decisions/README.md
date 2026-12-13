# Architecture decision records

Each file in this folder records **one design decision**: the problem behind it, the options weighed, what was chosen, and what that costs. The aim is that a reviewer can see *why* the code looks the way it does without reading the code. Records are short and do not change after acceptance. If a decision is reversed, a new record supersedes the old one.

## Index

| # | Decision | Status | Area | In one line |
|---|---|---|---|---|
| [0001](0001-llm-never-computes.md) | The language model never computes a number | Accepted | Architecture | Scripts compute every number; the agent only runs them and quotes their output. |
| [0002](0002-separate-sleep-pipeline.md) | Sleep gets its own pipeline | Accepted | Sleep pipeline | The resting-state defaults destroy sleep signals, so sleep has a separate orchestrator that reuses the shared infrastructure. |
| [0003](0003-expert-hypnogram-preferred.md) | Expert hypnograms drive results; automatic staging is a labelled cross-check | Accepted | Sleep staging | Automatic staging is weakest at N1 and the N2/N3 boundary, so expert scoring is preferred whenever it exists. |
| [0004](0004-derivation-name-bug.md) | Channel types come from the original names; derivations are kept | Accepted (bug fix) | Data loading | Cleaning names before typing them mis-typed EOG and EMG channels and renamed `Fpz-Cz` to `Fpz`. |

## Format

Every record has the same sections:

1. **Metadata:** status, date, area and related records.
2. **TL;DR:** the decision and its reason in one or two sentences.
3. **Problem:** what goes wrong without the decision.
4. **Options considered:** the alternatives, with their pros and cons.
5. **Decision:** the rules adopted.
6. **Consequences:** the benefits, the costs, and any follow-ups.
7. **Enforced by:** the code and tests that implement or guard the decision.

## Adding a record

Copy [`0000-template.md`](0000-template.md) to the next free number, with a short kebab-case title (`0005-short-title.md`). Fill in every section, then add a row to the index above.
