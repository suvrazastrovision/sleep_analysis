"""Phase 1b: recording-level and channel-level quality control.

Checks (all thresholds come from QCConfig and are written to qc.json):
  * sampling rate / duration adequacy, NaN samples, BAD_ annotations
  * flat channels             - robust SD (1.4826 x MAD) of 1-40 Hz signal
                                below flat_std_uv
  * high-amplitude channels   - robust (median/MAD) z of log robust-SD above
                                robust_z (transients such as blinks are left
                                to ICA rather than condemning the channel)
  * low-correlation channels  - max |r| with any other channel below
                                min_correlation in > corr_bad_fraction windows
                                (after the RANSAC-free "correlation" criterion
                                of the PREP pipeline, Bigdely-Shamlo 2015)
  * high-frequency noise      - robust z of HF/LF power ratio above robust_z
  * clipping                  - fraction of samples at the rail
  * line noise                - 50 / 60 Hz peak SNR in the channel-mean PSD
  * missing 10-20 channels and channels without electrode positions

CLI: python quality_control.py <recording> --out OUTDIR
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
    Provenance,
    QCConfig,
    ReportConfig,
    SkillError,
    prepare_output_dir,
    quiet_mne,
    save_figure,
    write_json,
)

CORE_1020 = ["Fp1", "Fp2", "F7", "F3", "Fz", "F4", "F8", "T7", "C3", "Cz", "C4", "T8",
             "P7", "P3", "Pz", "P4", "P8", "O1", "O2"]
ALIASES = {"T7": "T3", "T8": "T4", "P7": "T5", "P8": "T6"}


def _robust_z(x: np.ndarray) -> np.ndarray:
    med = np.median(x)
    mad = np.median(np.abs(x - med)) * 1.4826
    if mad == 0:
        mad = np.std(x) or 1.0
    return (x - med) / mad


def _line_noise(freqs, psd_mean, nyq) -> dict:
    out = {}
    for f0 in (50.0, 60.0):
        if f0 + 7 >= nyq:
            continue
        peak = psd_mean[(freqs >= f0 - 1) & (freqs <= f0 + 1)].max()
        flank = psd_mean[((freqs >= f0 - 6) & (freqs <= f0 - 2)) | ((freqs >= f0 + 2) & (freqs <= f0 + 6))]
        out[f0] = float(10 * np.log10(peak / np.median(flank)))
    return out


def assess_quality(raw, cfg: QCConfig, prov: Provenance | None = None) -> dict:
    import mne
    from mne.time_frequency import psd_array_welch

    quiet_mne()
    prov = prov or Provenance()
    sf = float(raw.info["sfreq"])
    nyq = sf / 2
    picks = mne.pick_types(raw.info, eeg=True, exclude=[])
    if len(picks) < 2:
        raise SkillError("fewer than two EEG channels: nothing to quality-check")
    names = [raw.ch_names[i] for i in picks]
    data = raw.get_data(picks=picks)
    n_ch, n_t = data.shape
    reasons: dict[str, list[str]] = {n: [] for n in names}
    issues: list[str] = []

    # NaN / inf
    nonfinite = ~np.isfinite(data).all(axis=1)
    for i in np.where(nonfinite)[0]:
        reasons[names[i]].append("non_finite_samples")
    data = np.nan_to_num(data)

    # band-limited copy for amplitude/correlation metrics
    hf = min(40.0, nyq * 0.9)
    filt = mne.filter.filter_data(data, sf, 1.0, hf, verbose="ERROR")
    # robust amplitude (1.4826 x MAD): sparse transients such as blinks do not
    # inflate it, so ICA-correctable channels are not discarded as "bad"
    sd = 1.4826 * np.median(np.abs(filt - np.median(filt, axis=1, keepdims=True)), axis=1)
    sd_uv = sd * 1e6

    flat = sd_uv < cfg.flat_std_uv
    for i in np.where(flat)[0]:
        reasons[names[i]].append("flat")

    live = ~flat & ~nonfinite
    z_amp = np.full(n_ch, np.nan)
    if live.sum() >= 3:
        z_amp[live] = _robust_z(np.log(sd[live]))
        for i in np.where(live & (z_amp > cfg.robust_z))[0]:
            reasons[names[i]].append("high_amplitude")

    # windowed correlation criterion
    win = int(round(cfg.corr_window_s * sf))
    n_win = n_t // win
    low_corr_frac = np.full(n_ch, np.nan)
    if live.sum() >= 3 and n_win >= 1:
        idx = np.where(live)[0]
        below = np.zeros(len(idx))
        for w in range(n_win):
            seg = filt[idx, w * win:(w + 1) * win]
            with np.errstate(invalid="ignore", divide="ignore"):
                r = np.corrcoef(seg)
            r = np.nan_to_num(np.abs(r))
            np.fill_diagonal(r, 0)
            below += r.max(axis=1) < cfg.min_correlation
        low_corr_frac[idx] = below / n_win
        for i in idx[(below / n_win) > cfg.corr_bad_fraction]:
            reasons[names[i]].append("low_correlation")

    # spectra (raw, unfiltered) for HF noise and line noise
    n_fft = int(min(n_t, 2 ** int(np.ceil(np.log2(4 * sf)))))
    psd, freqs = psd_array_welch(data, sf, fmin=0.5, fmax=nyq, n_fft=n_fft,
                                 n_overlap=n_fft // 2, verbose="ERROR")
    hf_ratio = np.full(n_ch, np.nan)
    if nyq > 70:
        lo = (freqs >= 1) & (freqs <= 40)
        hi = (freqs >= 55) & (freqs <= min(nyq * 0.9, 100))
        for f0 in (60.0, 100.0):  # skip line harmonics inside the HF band
            hi &= ~((freqs >= f0 - 2) & (freqs <= f0 + 2))
        hf_ratio = psd[:, hi].mean(axis=1) / np.maximum(psd[:, lo].mean(axis=1), 1e-30)
        if live.sum() >= 3:
            z_hf = _robust_z(np.log(hf_ratio[live]))
            for i, z in zip(np.where(live)[0], z_hf):
                if z > cfg.robust_z:
                    reasons[names[i]].append("high_frequency_noise")

    # clipping: many samples sitting exactly at the channel extreme
    clip_frac = np.zeros(n_ch)
    for i in range(n_ch):
        x = data[i]
        rng = np.ptp(x)
        if rng == 0:
            continue
        tol = rng * 1e-6
        clip_frac[i] = (np.mean(x >= x.max() - tol) + np.mean(x <= x.min() + tol))
        if clip_frac[i] > cfg.clip_fraction and np.sum(x >= x.max() - tol) > 3:
            reasons[names[i]].append("clipping")

    bads = [n for n, r in reasons.items() if r]
    good = [i for i, n in enumerate(names) if n not in bads]
    mean_psd = psd[good].mean(axis=0) if good else psd.mean(axis=0)
    ln = _line_noise(freqs, mean_psd, nyq)
    line_freq = None
    if ln:
        f_best, snr = max(ln.items(), key=lambda kv: kv[1])
        if snr >= cfg.line_noise_snr_db:
            line_freq = f_best
            issues.append(f"line noise at {f_best:.0f} Hz ({snr:.1f} dB above flanks)")

    # montage / coverage
    present = set(names)
    missing = [c for c in CORE_1020 if c not in present and ALIASES.get(c) not in present]
    no_pos = []
    for i in picks:
        loc = raw.info["chs"][i]["loc"][:3]
        if not np.isfinite(loc).all() or np.allclose(loc, 0):
            no_pos.append(raw.ch_names[i])

    duration = n_t / sf
    bad_annot = sum(d for d, desc in zip(raw.annotations.duration, raw.annotations.description)
                    if desc.upper().startswith("BAD"))
    if duration < cfg.min_duration_s:
        issues.append(f"recording is short ({duration:.0f} s < {cfg.min_duration_s:.0f} s)")
    if sf < 128:
        issues.append(f"low sampling rate ({sf:.0f} Hz): gamma band cannot be estimated")
    if missing:
        issues.append(f"{len(missing)} core 10-20 channels absent: {', '.join(missing)}")
    if no_pos:
        issues.append(f"{len(no_pos)} channels lack electrode positions (no topomaps/interpolation)")

    bad_frac = len(bads) / n_ch
    if bad_frac > cfg.max_bad_fraction or len(good) < 4 or nonfinite.all():
        status = "fail"
        issues.insert(0, f"{len(bads)}/{n_ch} channels flagged bad (limit {cfg.max_bad_fraction:.0%})")
    elif bads or issues:
        status = "warn"
    else:
        status = "pass"

    channels = [
        {"name": n, "sd_uv": float(sd_uv[i]), "amp_robust_z": _f(z_amp[i]),
         "low_corr_fraction": _f(low_corr_frac[i]), "hf_lf_ratio": _f(hf_ratio[i]),
         "clip_fraction": float(clip_frac[i]), "bad": bool(reasons[n]), "reasons": reasons[n]}
        for i, n in enumerate(names)
    ]
    result = {
        "status": status,
        "issues": issues,
        "sfreq": sf,
        "duration_s": duration,
        "n_eeg_channels": n_ch,
        "bad_channels": bads,
        "bad_reasons": {n: r for n, r in reasons.items() if r},
        "line_noise_snr_db": {str(int(k)): v for k, v in ln.items()},
        "line_freq_detected": line_freq,
        "missing_core_1020": missing,
        "channels_without_positions": no_pos,
        "bad_annotated_s": float(bad_annot),
        "thresholds": cfg.model_dump(),
        "channels": channels,
        "_psd": {"freqs": freqs, "psd": psd, "names": names},
    }
    prov.step("quality_control", cfg.model_dump(), status=status, bad_channels=bads,
              line_freq=line_freq, issues=issues)
    return result


def _f(x) -> float | None:
    return None if x is None or not np.isfinite(x) else float(x)


def plot_qc(qc: dict, out_dir: Path, rcfg: ReportConfig) -> dict[str, str]:
    import matplotlib.pyplot as plt

    ch = qc["channels"]
    names = [c["name"] for c in ch]
    sd = np.array([c["sd_uv"] for c in ch])
    bad = np.array([c["bad"] for c in ch])
    fig, ax = plt.subplots(2, 1, figsize=(10, 7), constrained_layout=True)
    ax[0].bar(range(len(names)), np.maximum(sd, 1e-3), color=np.where(bad, "#c0392b", "#5b7fa6"))
    ax[0].set_yscale("log")
    ax[0].set_xticks(range(len(names)), names, rotation=90, fontsize=7)
    ax[0].set_ylabel("Robust SD, 1-40 Hz (µV)")
    ax[0].set_title("Channel amplitude (red = flagged)")

    p = qc["_psd"]
    f, psd = p["freqs"], p["psd"]
    for i in range(psd.shape[0]):
        ax[1].semilogy(f, psd[i] * 1e12, color="#c0392b" if bad[i] else "#9aa9b8",
                       lw=0.8 if bad[i] else 0.5, alpha=0.9 if bad[i] else 0.6)
    good = ~bad
    if good.any():
        ax[1].semilogy(f, psd[good].mean(0) * 1e12, color="k", lw=1.6, label="mean of good channels")
    if qc["line_freq_detected"]:
        ax[1].axvline(qc["line_freq_detected"], ls="--", color="#e67e22", label="line noise")
    ax[1].set_xlabel("Frequency (Hz)")
    ax[1].set_ylabel("PSD (µV²/Hz)")
    ax[1].set_title("Raw power spectra")
    ax[1].legend(frameon=False, fontsize=8)
    return save_figure(fig, out_dir, "qc_overview", rcfg)


def public(qc: dict) -> dict:
    return {k: v for k, v in qc.items() if not k.startswith("_")}


def main(argv=None):
    from load_data import load_recording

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
        plot_qc(qc, out, ReportConfig())
        write_json(out, "qc.json", public(qc))
        prov.write_verified(out)
    except (SkillError, ValidationError) as exc:  # bad input or parameters
        print(json.dumps({"error": str(exc)}))
        return 2
    except Exception as exc:  # unexpected, including a changed input: report, never hide
        print(json.dumps({"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}))
        return 1
    print(json.dumps({k: qc[k] for k in ("status", "issues", "bad_channels", "line_freq_detected")}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
