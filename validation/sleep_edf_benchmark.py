"""Sleep-EDF benchmark: automatic staging vs expert scoring, per night and pooled.

Runs the real pipeline (run_sleep.py, staging 'both') on the first night of
the first N Sleep-EDF Expanded SC subjects, then summarises agreement. The
configuration is fixed in advance in validation/sleep_expectations.md.

    python validation/sleep_edf_benchmark.py --n-subjects 10 --out <folder outside the repo>

Data are downloaded by MNE into its data folder (default ~/mne_data), never
into the repository.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

from _common import SLEEP_STAGES, SkillError  # noqa: E402

CONFIG = {  # fixed in validation/sleep_expectations.md
    "load": {"eeg": ["Fpz-Cz", "Pz-Oz"]},
    "staging": {"source": "both", "eeg_channel": "Fpz-Cz", "eog_channel": "horizontal"},
    "tib": {"trim_wake_min": 30.0},
    "report": {"figure_formats": ["png"], "figure_dpi": 150},
}


def kappa_from_confusion(c: np.ndarray) -> float:
    n = c.sum()
    po = np.trace(c) / n
    pe = (c.sum(0) * c.sum(1)).sum() / n**2
    return float((po - pe) / (1 - pe))


def main(argv=None):
    import mne

    from run_sleep import main as run_sleep

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-subjects", type=int, default=10)
    ap.add_argument("--out", required=True)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args(argv)
    out = Path(a.out).expanduser().resolve()
    if ROOT in out.parents or out == ROOT:
        raise SkillError("write benchmark outputs outside the repository")
    out.mkdir(parents=True, exist_ok=True)

    files = mne.datasets.sleep_physionet.age.fetch_data(subjects=list(range(a.n_subjects)), recording=[1],
                                                        on_missing="warn")
    rows, pooled = [], np.zeros((5, 5), int)
    for psg, hyp in files:
        night = Path(psg).name.split("-")[0]
        cfg = {**CONFIG, "output_dir": str(out / night), "overwrite": a.overwrite,
               "load": {**CONFIG["load"], "input_path": str(psg)},
               "staging": {**CONFIG["staging"], "hypnogram_path": str(hyp)}}
        cpath = out / f"{night}_config.json"
        cpath.write_text(json.dumps(cfg, indent=2))
        # --force: staging agreement must not depend on EEG QC ("nights are not
        # selected by quality"); the QC status is recorded instead
        code = run_sleep(["--config", str(cpath), "--force"])
        row = {"night": night, "exit_code": code}
        qc = out / night / "sleep_qc.json"
        if qc.is_file():
            row["qc_status"] = json.loads(qc.read_text())["status"]
        ag = out / night / "agreement.json"
        if code == 0 and ag.is_file():
            g = json.loads(ag.read_text())
            pooled += np.array(g["confusion_matrix"]["counts"])
            row.update(n_epochs=g["n_epochs_compared"], accuracy=g["accuracy"], kappa=g["cohen_kappa"],
                       **{f"f1_{s}": g["f1_per_stage"][s] for s in SLEEP_STAGES})
        rows.append(row)

    fields = ["night", "exit_code", "qc_status", "n_epochs", "accuracy", "kappa", *[f"f1_{s}" for s in SLEEP_STAGES]]
    with open(out / "benchmark_per_night.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    ok = [r for r in rows if "kappa" in r]

    def stat(key):
        v = np.array([r[key] for r in ok if r.get(key) is not None], float)
        if not v.size:
            return None
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        return {"median": float(med), "iqr": [float(q1), float(q3)], "min": float(v.min()),
                "max": float(v.max()), "n": int(v.size)}

    summary = {
        "dataset": "Sleep-EDF Expanded SC, night 1", "n_nights_requested": len(files),
        "n_nights_analysed": len(ok), "exit_codes": {str(c): sum(r["exit_code"] == c for r in rows)
                                                     for c in sorted({r["exit_code"] for r in rows})},
        "accuracy": stat("accuracy"), "kappa": stat("kappa"),
        "f1_per_stage": {s: stat(f"f1_{s}") for s in SLEEP_STAGES},
        "pooled": {"stages": list(SLEEP_STAGES), "confusion_counts": pooled.tolist(),
                   "accuracy": float(np.trace(pooled) / pooled.sum()) if pooled.sum() else None,
                   "kappa": kappa_from_confusion(pooled) if pooled.sum() else None},
        "config": CONFIG,
    }
    k = summary["kappa"]
    f1 = summary["f1_per_stage"]
    meds = {s: (f1[s] or {}).get("median") for s in SLEEP_STAGES}
    summary["expectations"] = {
        "median_kappa_ge_0.60": None if k is None else k["median"] >= 0.60,
        "n1_lowest_f1": None if None in meds.values() else min(meds, key=meds.get) == "N1",
        "n2_and_w_f1_ge_0.75": None if meds["N2"] is None or meds["W"] is None
        else (meds["N2"] >= 0.75 and meds["W"] >= 0.75),
        "no_crash": all(r["exit_code"] != 1 for r in rows),
    }
    # expectations 2 and 3 do not say "median"; report the per-night reading too
    f1_ok = [r for r in ok if all(r.get(f"f1_{s}") is not None for s in SLEEP_STAGES)]
    summary["expectations_per_night"] = {
        "n_nights": len(f1_ok),
        "n1_lowest_f1": sum(min(SLEEP_STAGES, key=lambda s: r[f"f1_{s}"]) == "N1" for r in f1_ok),
        "n2_and_w_f1_ge_0.75": sum(r["f1_N2"] >= 0.75 and r["f1_W"] >= 0.75 for r in f1_ok),
        "kappa_ge_0.60": sum(r["kappa"] >= 0.60 for r in ok),
    }
    (out / "benchmark_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
