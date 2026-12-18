"""Phase 2: preprocessing and artifact handling.

Order of operations (each recorded with its parameters in provenance):
  1. keep EEG (+ EOG/ECG reference channels), mark QC-flagged bad channels
  2. notch filter at detected line frequency and harmonics       (optional)
  3. zero-phase FIR band-pass (l_freq-h_freq)
  4. resample                                                     (optional)
  5. ICA on good channels; automatic labelling of ocular (correlation with
     EOG, or with Fp1/Fp2 as proxies when no EOG was recorded), cardiac (ECG)
     and muscle (spectral slope) components
     components; capped at max_excluded_fraction of components
  6. spherical-spline interpolation of bad channels               (needs positions)
  7. re-reference (average by default, applied after interpolation)
  8. fixed-length epochs, peak-to-peak / flat rejection

CLI: python preprocess.py <recording> --out OUTDIR
"""
from __future__ import annotations

import argparse
import json
import traceback
import sys
from pathlib import Path

import numpy as np

from pydantic import ValidationError

from _common import (
    LoadConfig,
    PreprocessConfig,
    Provenance,
    QCConfig,
    ReportConfig,
    SkillError,
    prepare_output_dir,
    quiet_mne,
    safe_output_path,
    save_figure,
    write_json,
)


def _has_positions(raw, names) -> bool:
    ok = 0
    for n in names:
        loc = raw.info["chs"][raw.ch_names.index(n)]["loc"][:3]
        ok += bool(np.isfinite(loc).all() and not np.allclose(loc, 0))
    return ok == len(names) and ok > 0


def run_ica(raw, cfg, prov: Provenance) -> tuple[dict, object]:
    import mne
    from mne.preprocessing import ICA

    eeg_good = [raw.ch_names[i] for i in mne.pick_types(raw.info, eeg=True, exclude="bads")]
    if len(eeg_good) < 8:
        prov.warn(f"ICA skipped: only {len(eeg_good)} good EEG channels (need >= 8)")
        return {"applied": False, "reason": "too few channels"}, None

    rank = mne.compute_rank(raw, rank="info", verbose="ERROR").get("eeg", len(eeg_good))
    n_comp = cfg.n_components
    if isinstance(n_comp, int):
        n_comp = min(n_comp, rank)
    fit_params = {"extended": True} if cfg.method == "infomax" else None
    ica = ICA(n_components=n_comp, method=cfg.method, random_state=cfg.random_state,
              max_iter=cfg.max_iter, fit_params=fit_params, verbose="ERROR")
    decim = max(1, int(raw.info["sfreq"] // 100))
    ica.fit(raw, picks="eeg", decim=decim, reject_by_annotation=True, verbose="ERROR")

    labels: dict[int, list[str]] = {}
    scores_out: dict[str, list[float]] = {}

    eog_chs = [raw.ch_names[i] for i in mne.pick_types(raw.info, eog=True)]
    eog_source = "EOG channels" if eog_chs else None
    if not eog_chs:
        eog_chs = [c for c in cfg.frontal_proxy_channels if c in eeg_good]
        eog_source = f"frontal proxies {eog_chs}" if eog_chs else None
    if eog_chs:
        # Two criteria, union: (a) MNE's adaptive z-score of the correlations
        # (needs many components to work), (b) an absolute |r| floor, which is
        # what catches blinks when the decomposition has few components.
        idx_z, sc = ica.find_bads_eog(raw, ch_name=eog_chs, threshold=cfg.eog_threshold,
                                      measure="zscore", verbose="ERROR")
        r = np.abs(np.atleast_2d(sc)).max(axis=0)
        floor = cfg.eog_corr_threshold if eog_source == "EOG channels" else cfg.eog_proxy_corr_threshold
        idx = sorted(set(int(i) for i in idx_z) | set(int(i) for i in np.where(r >= floor)[0]))
        if eog_source != "EOG channels" and idx:
            from scipy.stats import kurtosis

            src = ica.get_sources(raw).get_data()
            kurt = kurtosis(src, axis=1, fisher=True)
            scores_out["ocular_proxy_excess_kurtosis"] = kurt.tolist()
            rejected = [i for i in idx if kurt[i] < cfg.eog_proxy_min_kurtosis]
            if rejected:
                prov.warn(f"ICA components {rejected} correlate with the frontal proxies but are not "
                          f"blink-like (excess kurtosis < {cfg.eog_proxy_min_kurtosis}); kept")
            idx = [i for i in idx if kurt[i] >= cfg.eog_proxy_min_kurtosis]
        for i in idx:
            labels.setdefault(int(i), []).append("ocular")
        scores_out["ocular_abs_r"] = r.tolist()
        scores_out["ocular_abs_r_floor"] = floor

    if mne.pick_types(raw.info, ecg=True).size:
        idx, sc = ica.find_bads_ecg(raw, method="correlation", threshold="auto", verbose="ERROR")
        for i in idx:
            labels.setdefault(int(i), []).append("cardiac")
        scores_out["cardiac"] = np.abs(np.atleast_1d(sc)).tolist()

    if raw.info["sfreq"] >= 90:
        try:
            idx, sc = ica.find_bads_muscle(raw, threshold=cfg.muscle_threshold, verbose="ERROR")
            for i in idx:
                labels.setdefault(int(i), []).append("muscle")
            scores_out["muscle"] = np.atleast_1d(sc).tolist()
        except Exception as exc:  # needs positions/frequency range; non-fatal
            prov.warn(f"ICA muscle detection skipped: {exc}")

    # cap the number of removed components, keeping the strongest
    cap = max(1, int(np.floor(cfg.max_excluded_fraction * ica.n_components_)))
    ranked = sorted(labels, key=lambda i: -max(
        scores_out.get("ocular_abs_r", [0] * ica.n_components_)[i] / scores_out.get("ocular_abs_r_floor", 1),
        (scores_out.get("muscle", [0] * ica.n_components_)[i] / cfg.muscle_threshold),
        1.0 if "cardiac" in labels[i] else 0.0,
    ))
    exclude = sorted(ranked[:cap])
    if len(ranked) > cap:
        prov.warn(f"ICA flagged {len(ranked)} components; only the {cap} strongest were removed")
    ica.exclude = exclude
    # variance explained must be measured on the data *before* removal
    expl = ica.get_explained_variance_ratio(raw, components=exclude, ch_type="eeg") if exclude else {"eeg": 0.0}
    ica.apply(raw, verbose="ERROR")
    summary = {
        "applied": True, "method": cfg.method, "n_components": int(ica.n_components_),
        "random_state": cfg.random_state, "eog_reference": eog_source,
        "excluded": exclude, "labels": {str(k): v for k, v in labels.items()},
        "variance_removed_fraction": float(expl["eeg"]), "scores": scores_out,
    }
    prov.step("ica", cfg.model_dump(), **{k: v for k, v in summary.items() if k != "scores"})
    return summary, ica


def preprocess(raw, cfg: PreprocessConfig, qc: dict | None, prov: Provenance | None = None):
    """Return (clean_raw, epochs, summary). The input object is not modified."""
    import mne

    quiet_mne()
    prov = prov or Provenance()
    raw = raw.copy()
    keep = mne.pick_types(raw.info, eeg=True, eog=True, ecg=True, exclude=[])
    raw.pick([raw.ch_names[i] for i in keep])
    sf0 = float(raw.info["sfreq"])
    nyq = sf0 / 2
    summary: dict = {"input_sfreq": sf0}

    bads = sorted(set(raw.info["bads"]) | set((qc or {}).get("bad_channels", [])))
    raw.info["bads"] = [b for b in bads if b in raw.ch_names]
    summary["bad_channels"] = list(raw.info["bads"])

    # 2. notch
    notch_f = None
    if cfg.notch == "auto":
        notch_f = (qc or {}).get("line_freq_detected")
    elif cfg.notch != "off":
        notch_f = float(cfg.notch)
    if notch_f:
        freqs = np.arange(notch_f, nyq - 1, notch_f)
        if freqs.size:
            raw.notch_filter(freqs, picks=["eeg", "eog", "ecg"], verbose="ERROR")
            prov.step("notch_filter", {"freqs": freqs.tolist(), "method": "fir (MNE default)"})
    summary["notch_hz"] = notch_f

    # 3. band-pass
    h = cfg.h_freq
    if h is not None and h >= nyq:
        h = round(nyq * 0.9, 1)
        prov.warn(f"h_freq lowered to {h} Hz (Nyquist {nyq} Hz)")
    raw.filter(cfg.l_freq, h, picks=["eeg", "eog", "ecg"], method="fir", phase="zero",
               fir_window="hamming", fir_design="firwin", verbose="ERROR")
    prov.step("bandpass_filter", {"l_freq": cfg.l_freq, "h_freq": h, "method": "fir",
                                  "phase": "zero", "window": "hamming", "design": "firwin"})
    summary.update(l_freq=cfg.l_freq, h_freq=h)

    # 4. resample
    if cfg.resample_sfreq and cfg.resample_sfreq < sf0:
        target = cfg.resample_sfreq
        if h is not None and target < 2.5 * h:
            target = float(np.ceil(2.5 * h))
            prov.warn(f"resample target raised to {target} Hz to stay above 2.5 x h_freq")
        if target < sf0:
            raw.resample(target, npad="auto", verbose="ERROR")
            prov.step("resample", {"from": sf0, "to": target})
    summary["sfreq"] = float(raw.info["sfreq"])

    # 5. ICA
    if cfg.ica.enabled:
        summary["ica"], ica = run_ica(raw, cfg.ica, prov)
    else:
        summary["ica"], ica = {"applied": False, "reason": "disabled"}, None

    # 6. interpolate
    eeg_names = [raw.ch_names[i] for i in mne.pick_types(raw.info, eeg=True, exclude=[])]
    summary["interpolated"] = []
    if raw.info["bads"] and cfg.interpolate_bads:
        bads_eeg = [b for b in raw.info["bads"] if b in eeg_names]
        if _has_positions(raw, eeg_names):
            raw.interpolate_bads(reset_bads=True, method={"eeg": "spline"}, verbose="ERROR")
            summary["interpolated"] = bads_eeg
            prov.step("interpolate_bads", {"method": "spherical spline"}, channels=bads_eeg)
        else:
            prov.warn("bad channels not interpolated (electrode positions missing); they are dropped")
            raw.drop_channels(bads_eeg)
            summary["dropped"] = bads_eeg
    elif raw.info["bads"]:
        bads_eeg = [b for b in raw.info["bads"] if b in eeg_names]
        raw.drop_channels(bads_eeg)
        summary["dropped"] = bads_eeg  # read before the drop, which empties info["bads"]

    # 7. reference
    if cfg.reference == "average":
        raw.set_eeg_reference("average", projection=False, verbose="ERROR")
    elif isinstance(cfg.reference, list):
        missing = [c for c in cfg.reference if c not in raw.ch_names]
        if missing:
            raise SkillError(f"reference channels not found: {missing}")
        raw.set_eeg_reference(cfg.reference, projection=False, verbose="ERROR")
    summary["reference"] = cfg.reference
    prov.step("rereference", {"reference": cfg.reference})

    # 8. epochs
    epochs = mne.make_fixed_length_epochs(raw, duration=cfg.epoch_length_s, overlap=cfg.epoch_overlap_s,
                                          reject_by_annotation=True, preload=True, verbose="ERROR")
    n_total = len(epochs)
    reject = {"eeg": cfg.reject_ptp_uv * 1e-6} if cfg.reject_ptp_uv else None
    flat = {"eeg": cfg.flat_ptp_uv * 1e-6} if cfg.flat_ptp_uv else None
    epochs.drop_bad(reject=reject, flat=flat, verbose="ERROR")
    n_kept = len(epochs)
    from collections import Counter

    culprits = Counter(ch for log in epochs.drop_log for ch in log if ch in raw.ch_names)
    if n_kept == 0:
        raise SkillError("all epochs were rejected; channels most often responsible: "
                         f"{culprits.most_common(5)}. Mark them bad, relax reject_ptp_uv, or inspect the data")
    epochs.pick("eeg")
    summary["epochs"] = {"length_s": cfg.epoch_length_s, "overlap_s": cfg.epoch_overlap_s,
                         "total": n_total, "kept": n_kept,
                         "rejected_fraction": float(1 - n_kept / n_total) if n_total else None,
                         "reject_ptp_uv": cfg.reject_ptp_uv, "flat_ptp_uv": cfg.flat_ptp_uv,
                         "rejections_by_channel": dict(culprits.most_common(10))}
    prov.step("epoch_and_reject", {"length_s": cfg.epoch_length_s, "reject_ptp_uv": cfg.reject_ptp_uv,
                                   "flat_ptp_uv": cfg.flat_ptp_uv}, total=n_total, kept=n_kept)
    if n_kept < cfg.min_clean_epochs:
        prov.warn(f"only {n_kept} clean epochs (< {cfg.min_clean_epochs}); spectral estimates will be noisy")
    summary["_ica_obj"] = ica
    return raw, epochs, summary


def plot_ica(raw_clean, summary: dict, out_dir: Path, rcfg: ReportConfig) -> dict[str, str] | None:
    ica = summary.get("_ica_obj")
    if ica is None or not ica.exclude:
        return None
    import matplotlib.pyplot as plt

    try:
        figs = ica.plot_components(picks=ica.exclude, show=False, inst=None)
    except Exception:
        return None
    fig = figs[0] if isinstance(figs, list) else figs
    labels = summary["ica"]["labels"]
    for ax, comp in zip(fig.axes, ica.exclude):
        ax.set_title(f"IC{comp:03d}: {', '.join(labels.get(str(comp), []))}", fontsize=8)
    paths = save_figure(fig, out_dir, "ica_excluded_components", rcfg)
    plt.close("all")
    return paths


def _deidentify(inst):
    """Copy without acquisition date, subject, experimenter or device identifiers.
    FIF headers otherwise carry the EDF patient field (often a name or hospital
    ID) into every derivative."""
    inst = inst.copy()
    inst.anonymize(verbose="ERROR")
    inst.set_meas_date(None)
    with inst.info._unlock():
        inst.info["subject_info"] = None
    return inst


def save_derivatives(raw_clean, epochs, out_dir: Path) -> dict[str, str]:
    p_raw = safe_output_path(out_dir, "cleaned_eeg.fif", "derivatives")
    p_epo = safe_output_path(out_dir, "clean-epo.fif", "derivatives")
    p_raw.parent.mkdir(exist_ok=True)
    _deidentify(raw_clean).save(p_raw, overwrite=True, verbose="ERROR")
    _deidentify(epochs).save(p_epo, overwrite=True, verbose="ERROR")
    return {"cleaned_raw": str(p_raw), "epochs": str(p_epo)}


def public(summary: dict) -> dict:
    return {k: v for k, v in summary.items() if not k.startswith("_")}


def main(argv=None):
    from load_data import load_recording
    from quality_control import assess_quality

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("recording")
    ap.add_argument("--out", required=True)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args(argv)
    try:
        prov = Provenance()
        raw, _, protected = load_recording(LoadConfig(input_path=a.recording), prov)
        out = prepare_output_dir(a.out, protected, a.overwrite)
        qc = assess_quality(raw, QCConfig(), prov)
        clean, epochs, summ = preprocess(raw, PreprocessConfig(), qc, prov)
        plot_ica(clean, summ, out, ReportConfig())
        save_derivatives(clean, epochs, out)
        write_json(out, "preprocessing.json", public(summ))
        prov.write_verified(out)
    except (SkillError, ValidationError) as exc:  # bad input or parameters
        print(json.dumps({"error": str(exc)}))
        return 2
    except Exception as exc:  # unexpected, including a changed input: report, never hide
        print(json.dumps({"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}))
        return 1
    print(json.dumps(public(summ), indent=2, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
