"""Sleep staging: expert hypnogram import, automatic staging (YASA) and agreement.

Stage labels used everywhere in this skill (AASM): W, N1, N2, N3, R; epochs that
were not scored (R&K '?', movement time, artifact) are 'UNS' and are excluded
from every stage denominator. One label per 30-s epoch, epoch k covering
[k*30, (k+1)*30) s from the start of the recording.

Expert hypnograms
  * EDF+ annotation file (e.g. Sleep-EDF '*-Hypnogram.edf') or annotations
    embedded in the recording.
  * CSV/TXT with a 'stage' column, one row per 30-s epoch from the recording
    start. Integer codes are refused on purpose: '4' means S4 in R&K but REM
    in YASA, so a number cannot be mapped unambiguously.
  R&K -> AASM: stages 3 and 4 -> N3 (AASM Manual, Iber et al. 2007).

CLI:  python sleep_staging.py <recording> [--hypnogram FILE] [--eeg C4-M1 ...]
Prints a JSON summary (stage counts) without writing anything.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

from _common import (
    EPOCH_S,
    SLEEP_STAGES,
    STAGING_EEG_PREFERENCE,
    Provenance,
    SkillError,
    StagingConfig,
    quiet_mne,
    validate_hypnogram_path,
)

UNS = "UNS"
_LABELS = {
    "W": "W", "WAKE": "W", "SLEEP STAGE W": "W", "STAGE W": "W",
    "N1": "N1", "S1": "N1", "SLEEP STAGE 1": "N1", "SLEEP STAGE N1": "N1", "STAGE 1": "N1",
    "N2": "N2", "S2": "N2", "SLEEP STAGE 2": "N2", "SLEEP STAGE N2": "N2", "STAGE 2": "N2",
    "N3": "N3", "S3": "N3", "S4": "N3", "SLEEP STAGE 3": "N3", "SLEEP STAGE 4": "N3",
    "SLEEP STAGE N3": "N3", "STAGE 3": "N3", "STAGE 4": "N3",
    "R": "R", "REM": "R", "SLEEP STAGE R": "R", "STAGE R": "R", "SLEEP STAGE REM": "R",
    "?": UNS, "SLEEP STAGE ?": UNS, "MOVEMENT TIME": UNS, "MT": UNS, "UNS": UNS,
    "UNSCORED": UNS, "ART": UNS, "ARTIFACT": UNS,
}
_RK_DEEP = {"S3", "S4", "SLEEP STAGE 3", "SLEEP STAGE 4", "STAGE 3", "STAGE 4"}


def normalise_label(label: str) -> str:
    key = re.sub(r"\s+", " ", str(label).strip().upper())
    if key.isdigit():
        raise SkillError(f"numeric stage code {label!r} is ambiguous (R&K '4' = S4, YASA '4' = REM); "
                         "use labels W, N1, N2, N3, R (or R&K S1-S4)")
    if key not in _LABELS:
        raise SkillError(f"unknown sleep-stage label {label!r}; accepted: W, N1, N2, N3, R, S1-S4, "
                         "'Sleep stage X', '?', 'Movement time'")
    return _LABELS[key]


def _is_stage_annotation(desc: str) -> bool:
    key = re.sub(r"\s+", " ", desc.strip().upper())
    return key in _LABELS and not key.isdigit()


def hypnogram_from_annotations(onsets, durations, descriptions, n_epochs: int,
                               prov: Provenance | None = None) -> tuple[np.ndarray, dict]:
    """Expand stage annotations onto the 30-s epoch grid of the recording."""
    prov = prov or Provenance()
    labels = np.full(n_epochs, UNS, dtype=object)
    covered = np.zeros(n_epochs, dtype=bool)
    n_rk_deep, n_used, ignored = 0, 0, set()
    n_before, n_after = 0, 0
    for on, dur, desc in zip(onsets, durations, descriptions):
        if not _is_stage_annotation(desc):
            ignored.add(desc)
            continue
        k0 = on / EPOCH_S
        if abs(k0 - round(k0)) > 1e-3:
            raise SkillError(f"stage annotation {desc!r} at {on:.3f} s is not aligned to the 30-s "
                             "epoch grid of the recording; re-export the scoring aligned to the start")
        n = int(round(dur / EPOCH_S))
        if n < 1 or abs(dur / EPOCH_S - n) > 1e-3:
            raise SkillError(f"stage annotation {desc!r} at {on:.1f} s lasts {dur} s, not a multiple of 30 s")
        lab = normalise_label(desc)
        if re.sub(r"\s+", " ", desc.strip().upper()) in _RK_DEEP:
            n_rk_deep += n
        k0 = int(round(k0))
        lo, hi = max(k0, 0), min(k0 + n, n_epochs)
        if lab != UNS:  # unscored padding (e.g. Sleep-EDF's trailing '?') is not lost scoring
            n_before += max(0, min(k0 + n, 0) - k0)          # staged epochs before the recording starts
            n_after += max(0, (k0 + n) - max(k0, n_epochs))  # staged epochs after the recording ends
        if hi > lo:
            if covered[lo:hi].any():
                raise SkillError(f"stage annotation {desc!r} at {on:.1f} s overlaps another stage "
                                 "annotation; each 30-s epoch must have exactly one stage")
            labels[lo:hi] = lab
            covered[lo:hi] = True
        n_used += 1
    if n_used == 0:
        raise SkillError("no sleep-stage annotations found (expected labels such as 'Sleep stage W')")
    info = {"n_stage_annotations": n_used, "rk_s3_s4_epochs_mapped_to_n3": n_rk_deep,
            "ignored_annotation_labels": sorted(ignored),
            "scored_epochs_before_recording": n_before, "scored_epochs_after_recording": n_after}
    if n_before:
        prov.warn(f"{n_before} staged epochs lie before the start of the recording and were dropped")
    if n_after:
        prov.warn(f"{n_after} staged epochs lie after the end of the recording and were dropped")
    if n_rk_deep:
        prov.warn(f"R&K stages 3 and 4 merged into AASM N3 ({n_rk_deep} epochs)")
    return labels, info


def hypnogram_from_csv(path: Path, n_epochs: int,
                       prov: Provenance | None = None) -> tuple[np.ndarray, dict]:
    prov = prov or Provenance()
    with open(path, newline="", encoding="utf-8-sig") as fh:  # read-only; tolerates an Excel BOM
        reader = csv.DictReader(fh)
        if reader.fieldnames is None or "stage" not in [f.strip().lower() for f in reader.fieldnames]:
            raise SkillError(f"{path.name}: a 'stage' column is required (one row per 30-s epoch)")
        col = next(f for f in reader.fieldnames if f.strip().lower() == "stage")
        raw_labels = [row[col] for row in reader]
    labs = [normalise_label(x) for x in raw_labels]
    if len(labs) > n_epochs:
        raise SkillError(f"hypnogram has {len(labs)} epochs but the recording holds only {n_epochs}")
    labels = np.full(n_epochs, UNS, dtype=object)
    labels[: len(labs)] = labs
    if len(labs) < n_epochs:
        prov.warn(f"hypnogram has {len(labs)} epochs but the recording holds {n_epochs}; the last "
                  f"{n_epochs - len(labs)} epochs are unscored (they count in TIB unless lights times are given)")
    return labels, {"n_rows": len(labs)}


def read_expert_hypnogram(raw, cfg: StagingConfig, prov: Provenance) -> tuple[np.ndarray, dict]:
    import mne

    n_epochs = int(raw.n_times / raw.info["sfreq"] // EPOCH_S)
    if cfg.hypnogram_path is None:
        a = raw.annotations
        # onsets relative to the first sample of the recording
        onsets = a.onset - (raw.first_time if a.orig_time is not None else 0.0)
        labels, info = hypnogram_from_annotations(onsets, a.duration, a.description, n_epochs, prov)
        info["source_file"] = "annotations embedded in the recording"
    else:
        p = validate_hypnogram_path(cfg.hypnogram_path)
        prov.add_input(p)
        if p.suffix.lower() == ".edf":
            ann = mne.read_annotations(p)
            offset = 0.0
            meas = raw.info.get("meas_date")
            if ann.orig_time is not None and meas is not None:
                # both files carry a start time: align the scoring to the recording
                offset = (ann.orig_time - meas).total_seconds()
            labels, info = hypnogram_from_annotations(ann.onset + offset, ann.duration, ann.description,
                                                      n_epochs, prov)
            info["start_offset_s"] = offset
        else:
            labels, info = hypnogram_from_csv(p, n_epochs, prov)
        info["source_file"] = p.name
    info["n_epochs"] = n_epochs
    prov.step("read_expert_hypnogram", {"path": cfg.hypnogram_path}, **info)
    return labels, info


def pick_staging_channels(raw, cfg: StagingConfig) -> dict:
    """Choose EEG/EOG/EMG for automatic staging; explicit names are checked."""
    names = raw.ch_names
    types = dict(zip(names, raw.get_channel_types()))

    def _check(ch, kind):
        if ch is not None and ch not in names:
            raise SkillError(f"{kind} channel {ch!r} not in recording; available: {names}")
        return ch

    eeg = _check(cfg.eeg_channel, "staging EEG")
    if eeg is None:
        eeg_chs = [c for c in names if types[c] == "eeg"]
        lut = {c.lower(): c for c in eeg_chs}
        eeg = next((lut[p.lower()] for p in STAGING_EEG_PREFERENCE if p.lower() in lut), None)
        eeg = eeg or (eeg_chs[0] if eeg_chs else None)
    if eeg is None:
        raise SkillError("no EEG channel available for sleep staging")
    eog = _check(cfg.eog_channel, "EOG") or next((c for c in names if types[c] == "eog"), None)
    emg = _check(cfg.emg_channel, "EMG") or next((c for c in names if types[c] == "emg"), None)
    return {"eeg": eeg, "eog": eog, "emg": emg}


def emg_is_envelope(raw, ch: str) -> bool:
    """True when an 'EMG' channel carries < 1 % of its power above 10 Hz, i.e.
    it is a slow envelope (e.g. a 1 Hz RMS trace upsampled on reading), not a
    chin EMG signal. Feeding it to the classifier as EMG would be wrong."""
    from scipy.signal import welch

    sf = raw.info["sfreq"]
    if sf < 25:
        return True
    x = raw.get_data(picks=[ch])[0]
    f, p = welch(x, fs=sf, nperseg=int(min(len(x), 4 * sf)))
    total = np.trapezoid(p, f)
    return bool(total <= 0 or np.trapezoid(p[f > 10], f[f > 10]) / total < 0.01)


def auto_stage(raw, cfg: StagingConfig, prov: Provenance) -> tuple[np.ndarray, np.ndarray, dict]:
    """YASA automatic staging (Vallat & Walker 2021). Returns labels, proba (n_ep x 5), info."""
    import yasa

    ch = pick_staging_channels(raw, cfg)
    emg = ch["emg"]
    if emg is not None and emg_is_envelope(raw, emg):
        prov.warn(f"EMG channel {emg!r} is a slow envelope (no power above 10 Hz); not used for staging")
        emg = None
    meta = {}
    if cfg.age is not None:
        meta["age"] = cfg.age
    if cfg.sex is not None:
        meta["male"] = cfg.sex == "m"
    import warnings

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sls = yasa.SleepStaging(raw, eeg_name=ch["eeg"], eog_name=ch["eog"], emg_name=emg,
                                metadata=meta or None)
        hyp = sls.predict()
    for msg in dict.fromkeys(str(w.message).split(". ")[0] for w in caught):
        # e.g. the bundled classifier was saved with an older scikit-learn; the
        # Sleep-EDF benchmark (validation/) is what establishes accuracy
        prov.warn(f"YASA staging: {msg}")
    yasa_to_aasm = {"WAKE": "W", "N1": "N1", "N2": "N2", "N3": "N3", "REM": "R"}
    labels = np.array([yasa_to_aasm.get(str(s), UNS) for s in hyp.hypno.to_numpy()], dtype=object)
    proba = hyp.proba[["WAKE", "N1", "N2", "N3", "REM"]].to_numpy(dtype=float)
    n_epochs = int(raw.n_times / raw.info["sfreq"] // EPOCH_S)
    if len(labels) != n_epochs:  # YASA drops a trailing partial epoch the same way
        labels, proba = labels[:n_epochs], proba[:n_epochs]
    conf = proba.max(axis=1)
    info = {"engine": "YASA SleepStaging", "yasa_version": yasa.__version__,
            "eeg_channel": ch["eeg"], "eog_channel": ch["eog"], "emg_channel": emg,
            "metadata": meta, "n_epochs": int(len(labels)),
            "median_confidence": float(np.median(conf)),
            "low_confidence_threshold": cfg.low_confidence,
            "low_confidence_fraction": float(np.mean(conf < cfg.low_confidence))}
    if ch["eeg"] not in ("C4-M1", "C3-M2", "C4-A1", "C3-A2", "C4", "C3"):
        prov.warn(f"automatic staging used {ch['eeg']}; the YASA classifier was trained mainly on "
                  "central derivations (C3/C4-M), so accuracy on this channel is not established")
    if ch["eog"] is None:
        prov.warn("automatic staging without an EOG channel: REM/N1 discrimination is less reliable")
    prov.step("auto_stage", cfg.model_dump(), **info)
    return labels, proba, info


def agreement(reference: np.ndarray, predicted: np.ndarray) -> dict:
    """Epoch-by-epoch agreement over epochs scored (not UNS) in BOTH hypnograms."""
    from sklearn.metrics import accuracy_score, cohen_kappa_score, confusion_matrix, f1_score

    ref, pred = np.asarray(reference, dtype=object), np.asarray(predicted, dtype=object)
    if ref.shape != pred.shape:
        raise SkillError("hypnograms to compare must have the same number of epochs")
    m = (ref != UNS) & (pred != UNS)
    if m.sum() < 10:
        raise SkillError("fewer than 10 epochs scored in both hypnograms; agreement not computed")
    r, p = ref[m].astype(str), pred[m].astype(str)
    labels = list(SLEEP_STAGES)
    f1 = f1_score(r, p, labels=labels, average=None, zero_division=0)
    present = [s for s in labels if (r == s).any()]
    return {
        "n_epochs_compared": int(m.sum()),
        "accuracy": float(accuracy_score(r, p)),
        "cohen_kappa": float(cohen_kappa_score(r, p, labels=labels)),
        "macro_f1_present_stages": float(np.mean([f1[labels.index(s)] for s in present])),
        "f1_per_stage": {s: (float(f1[i]) if s in present else None) for i, s in enumerate(labels)},
        "confusion_matrix": {"rows_reference": labels, "cols_predicted": labels,
                             "counts": confusion_matrix(r, p, labels=labels).tolist()},
    }


def main(argv=None):
    from pydantic import ValidationError

    from _common import LoadConfig
    from load_data import load_recording

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("recording")
    ap.add_argument("--hypnogram", help="expert hypnogram (.edf annotations or .csv)")
    ap.add_argument("--from-annotations", action="store_true", help="use stage annotations in the recording")
    ap.add_argument("--eeg")
    ap.add_argument("--eog")
    ap.add_argument("--emg")
    a = ap.parse_args(argv)
    quiet_mne()
    try:
        raw, _, _ = load_recording(LoadConfig(input_path=a.recording, montage=None, keep_derivation_names=True))
        expert = a.hypnogram or a.from_annotations
        cfg = StagingConfig(source="expert" if expert else "auto", hypnogram_path=a.hypnogram,
                            eeg_channel=a.eeg, eog_channel=a.eog, emg_channel=a.emg)
        prov = Provenance()
        if expert:
            labels, info = read_expert_hypnogram(raw, cfg, prov)
        else:
            labels, _, info = auto_stage(raw, cfg, prov)
    except (SkillError, ValidationError) as exc:  # bad input or parameters
        print(json.dumps({"error": str(exc)}))
        return 2
    except Exception as exc:  # unexpected: report, never hide
        import traceback
        print(json.dumps({"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}))
        return 1
    counts = {s: int((labels == s).sum()) for s in (*SLEEP_STAGES, UNS)}
    print(json.dumps({"epoch_s": EPOCH_S, "stage_epoch_counts": counts, **info,
                      "warnings": prov.warnings}, indent=2, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
