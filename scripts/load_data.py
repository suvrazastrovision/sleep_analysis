"""Phase 1a: read an EEG recording (EDF, BDF, FIF, BrainVision or EEG-BIDS).

The source is always opened read-only and recorded (path, size, SHA-256) in
provenance. Nothing is ever written next to the source data.

CLI:  python load_data.py <recording> [--montage standard_1020]
      python load_data.py --bids-root DIR --subject 01 [--session X --task rest --run 1]
Prints a JSON summary of the recording.
"""
from __future__ import annotations

import argparse
import json
import traceback
import re
import sys
from pathlib import Path

import numpy as np

from pydantic import ValidationError

from _common import (
    LoadConfig,
    Provenance,
    SkillError,
    get_montage,
    quiet_mne,
    source_files,
    validate_bids_root,
    validate_input_path,
)

_EOG_PAT = re.compile(r"EOG|^(LOC|ROC|E1|E2)$", re.I)
_ECG_PAT = re.compile(r"^(ECG|EKG)", re.I)
_EMG_PAT = re.compile(r"^EMG", re.I)
_STIM_PAT = re.compile(r"^(STI|STATUS|TRIGGER|EVENT)", re.I)
# Non-EEG polysomnography channels that EDF readers type as 'eeg'
# (e.g. Sleep-EDF: 'Resp oro-nasal', 'Temp rectal')
_MISC_PAT = re.compile(r"^(RESP|TEMP|MARKER|SPO2|SAO2|PULSE|PLETH|POSITION|SNORE|FLOW|THOR|ABD|"
                       r"NASAL|ORAL|LIGHT|HR\b|PTAF|CANNULA|CHEST|BELT)", re.I)


def _read(path: Path):
    import mne

    suf = path.suffix.lower()
    if suf == ".edf":
        return mne.io.read_raw_edf(path, preload=True, verbose="ERROR")
    if suf == ".bdf":
        return mne.io.read_raw_bdf(path, preload=True, verbose="ERROR")
    if suf == ".fif":
        return mne.io.read_raw_fif(path, preload=True, verbose="ERROR", allow_maxshield=False)
    if suf == ".vhdr":
        return mne.io.read_raw_brainvision(path, preload=True, verbose="ERROR")
    raise SkillError(f"unsupported suffix {suf}")


_PREFIX = re.compile(r"^(EEG|EOG|ECG|EMG)[\s_:-]+", re.I)
_REF_SUFFIX = re.compile(r"[-_ ](REF|LE|AR|AVG)$", re.I)  # pure reference labels
_DERIV_SUFFIX = re.compile(r"[-_ ](M1|M2|A1|A2|CZ)$", re.I)  # a second electrode


def _clean_names(raw, keep_derivations: bool = False) -> tuple[dict[str, str], list[str]]:
    """Strip common EDF prefixes/suffixes ('EEG Fp1-REF' -> 'Fp1').

    Returns (mapping, stripped_derivations). With keep_derivations=True the
    second electrode of a derivation ('C4-M1', 'Fpz-Cz') is never removed,
    because it defines what the signal is.
    """
    mapping, stripped = {}, []
    for ch in raw.ch_names:
        new = _PREFIX.sub("", ch)
        new = _REF_SUFFIX.sub("", new)
        if not keep_derivations and _DERIV_SUFFIX.search(new):
            new = _DERIV_SUFFIX.sub("", new)
            stripped.append(ch)
        new = new.strip()
        if new and new != ch and new not in raw.ch_names and new not in mapping.values():
            mapping[ch] = new
    if mapping:
        raw.rename_channels(mapping)
    return mapping, [c for c in stripped if c in mapping]


def _infer_type(original: str, cleaned: str) -> str | None:
    """Channel type from the ORIGINAL name ('EOG horizontal'), falling back to
    the cleaned one, so that prefix stripping cannot hide the modality."""
    for name in (original, cleaned):
        if _EOG_PAT.search(name):
            return "eog"
        if _ECG_PAT.search(name):
            return "ecg"
        if _EMG_PAT.search(name):
            return "emg"
        if _STIM_PAT.search(name):
            return "stim"
        if _MISC_PAT.search(name):
            return "misc"
    return None


def _match_montage_case(raw, montage) -> dict[str, str]:
    """Rename e.g. 'FP1' -> 'Fp1' so channels match the montage."""
    lut = {n.lower(): n for n in montage.ch_names}
    mapping = {
        ch: lut[ch.lower()]
        for ch in raw.ch_names
        if ch.lower() in lut and lut[ch.lower()] != ch and lut[ch.lower()] not in raw.ch_names
    }
    if mapping:
        raw.rename_channels(mapping)
    return mapping


def load_recording(cfg: LoadConfig, prov: Provenance | None = None):
    """Return (raw, info_dict, protected_paths)."""
    import mne

    quiet_mne()
    prov = prov or Provenance()
    if cfg.bids is not None:
        from mne_bids import BIDSPath, read_raw_bids

        root = validate_bids_root(cfg.bids.root)
        bp = BIDSPath(root=root, subject=cfg.bids.subject, session=cfg.bids.session,
                      task=cfg.bids.task, run=cfg.bids.run, datatype="eeg")
        matches = bp.match()
        data_files = [m for m in matches if m.suffix == "eeg" and m.extension in
                      (".edf", ".bdf", ".vhdr", ".fif", ".set")]
        if len(data_files) != 1:
            raise SkillError(f"BIDS query matched {len(data_files)} EEG recordings; narrow it down")
        bp = data_files[0]
        for f in source_files(Path(bp.fpath)):
            prov.add_input(f)
        raw = read_raw_bids(bp, verbose="ERROR")
        raw.load_data()
        protected = [root]
        source = str(bp.fpath)
    else:
        path = validate_input_path(cfg.input_path)
        for f in source_files(path):
            prov.add_input(f)
        raw = _read(path)
        protected = [path]
        source = str(path)

    renamed, stripped = _clean_names(raw, cfg.keep_derivation_names)
    if stripped:
        prov.warn(f"reference electrode removed from {len(stripped)} channel names "
                  f"(e.g. {stripped[0]!r} -> {renamed[stripped[0]]!r}); set "
                  "load.keep_derivation_names=true for bipolar or mastoid-referenced montages")
    original = {new: old for old, new in renamed.items()}

    # channel typing (inferred from the original name, so 'EOG horizontal'
    # stays an EOG channel after its prefix is stripped)
    types = {}
    for ch in raw.ch_names:
        if ch in cfg.channel_types:
            types[ch] = cfg.channel_types[ch]
        elif cfg.infer_eog_from_names and raw.get_channel_types([ch])[0] == "eeg":
            inferred = _infer_type(original.get(ch, ch), ch)
            if inferred:
                types[ch] = inferred
    if types:
        raw.set_channel_types(types, on_unit_change="ignore")

    montage_info = {"name": cfg.montage, "matched": [], "unmatched": []}
    if cfg.montage:
        montage = get_montage(cfg.montage)
        renamed.update(_match_montage_case(raw, montage))
        eeg = [raw.ch_names[i] for i in mne.pick_types(raw.info, eeg=True)]
        matched = [c for c in eeg if c in montage.ch_names]
        unmatched = [c for c in eeg if c not in montage.ch_names]
        if matched:
            raw.set_montage(montage, on_missing="ignore", match_case=False)
        montage_info.update(matched=matched, unmatched=unmatched)
        if unmatched:
            prov.warn(f"{len(unmatched)} EEG channels have no position in {cfg.montage}: {unmatched}")

    info = summarise(raw)
    info.update(source=source, renamed_channels=renamed, retyped_channels=types, montage=montage_info)
    prov.step("load", cfg.model_dump(), n_channels=info["n_channels"], sfreq=info["sfreq"],
              duration_s=info["duration_s"], retyped=types, renamed=renamed)
    return raw, info, protected


def summarise(raw) -> dict:
    types = raw.get_channel_types()
    counts = {t: types.count(t) for t in sorted(set(types))}
    meas = raw.info.get("meas_date")
    return {
        "n_channels": len(raw.ch_names),
        "channel_types": counts,
        "eeg_channels": [c for c, t in zip(raw.ch_names, types) if t == "eeg"],
        "sfreq": float(raw.info["sfreq"]),
        "duration_s": float(raw.n_times / raw.info["sfreq"]),
        "highpass_hz": float(raw.info["highpass"]),
        "lowpass_hz": float(raw.info["lowpass"]),
        "n_annotations": len(raw.annotations),
        "annotation_labels": sorted(set(raw.annotations.description)) if len(raw.annotations) else [],
        "meas_date_present": meas is not None,  # date itself withheld (privacy)
        "bads_in_file": list(raw.info["bads"]),
        "contains_nan": bool(np.isnan(raw.get_data()).any()),
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("recording", nargs="?")
    ap.add_argument("--montage", default="standard_1020")
    ap.add_argument("--bids-root")
    ap.add_argument("--subject")
    ap.add_argument("--session")
    ap.add_argument("--task")
    ap.add_argument("--run")
    ap.add_argument("--keep-derivation-names", action="store_true",
                    help="keep names like C4-M1 / Fpz-Cz intact (sleep/PSG montages)")
    a = ap.parse_args(argv)
    montage = None if a.montage.lower() == "none" else a.montage
    try:
        if a.bids_root:
            cfg = LoadConfig(bids={"root": a.bids_root, "subject": a.subject, "session": a.session,
                                   "task": a.task, "run": a.run}, montage=montage,
                             keep_derivation_names=a.keep_derivation_names)
        else:
            cfg = LoadConfig(input_path=a.recording, montage=montage,
                             keep_derivation_names=a.keep_derivation_names)
        _, info, _ = load_recording(cfg)
    except (SkillError, ValidationError) as exc:  # bad input or parameters
        print(json.dumps({"error": str(exc)}))
        return 2
    except Exception as exc:  # unexpected, including a changed input: report, never hide
        print(json.dumps({"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}))
        return 1
    print(json.dumps(info, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
