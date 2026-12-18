# Benchmark results

Output of [`../sleep_edf_benchmark.py`](../sleep_edf_benchmark.py) on night 1 of Sleep-EDF Expanded SC4001–SC4091. The expectations and their outcome are in [`../sleep_expectations.md`](../sleep_expectations.md).

| File | Contents |
|---|---|
| `benchmark_per_night.csv` | Exit code, QC status, epochs compared, accuracy, Cohen's κ and per-stage F1 for each night |
| `benchmark_summary.json` | Median, IQR and range per metric; pooled confusion matrix, accuracy and κ; expectations evaluated on medians and per night |

## Data licence

These files contain only agreement statistics derived from the Sleep-EDF Expanded database (Kemp et al., 2000; PhysioNet, [doi:10.13026/C2X676](https://doi.org/10.13026/C2X676)). The database is distributed under the Open Data Commons Attribution License v1.0, and these derived results are shared under the same licence with that attribution. No signals or hypnograms are included. The code is BSD 3-Clause (see [`LICENSE`](../../LICENSE)).
