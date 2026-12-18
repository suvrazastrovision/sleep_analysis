"""Quality control for overnight / PSG recordings.

Why not the resting-state QC: robust-z and correlation criteria across
channels are meaningless with 1-3 EEG channels, and an absolute amplitude
threshold (e.g. 150 uV peak-to-peak) would reject genuine N3 slow waves
(often > 75 uV). Here:

  recording level   duration >= min_duration_h, sfreq >= min_sfreq
  channel level     non-finite samples, flat (robust SD < flat_std_uv in
                    0.3-35 Hz), clipping, line noise (50/60 Hz SNR)
  epoch level       30-s epoch is an artifact when, on any analysed EEG
                    channel, |robust z| of log(epoch SD) exceeds artifact_z
                    (two-sided: unusually large OR unusually small epochs)
                    RELATIVE TO EPOCHS OF THE SAME STAGE (median/MAD within
                    stage), or the epoch is flat / non-finite. Stage-wise
                    reference means N3 is compared with N3, so large slow waves
                    are not flagged. A stage with fewer than
                    MIN_STAGE_EPOCHS_FOR_OWN_REFERENCE epochs gets only the
                    flat / non-finite checks: comparing it with other stages
                    (or the whole night) would flag a short N3 entirely.
  status            fail: too short, sfreq too low, staging EEG flat, or
                    artifact epochs > max_artifact_fraction of scored epochs
                    in the analysis window; warn: any other issue.
"""
from __future__ import annotations

import numpy as np

from _common import EPOCH_S, SLEEP_STAGES, Provenance, SkillError, SleepQCConfig
from quality_control import _line_noise, _robust_z

# Median and MAD are robust with a handful of epochs: with 5 epochs, two
# artifacts can be present and the reference is still set by the other three.
# Below that, a stage is not z-scored at all. Any other reference (neighbouring
# stages or the whole night) was tried and rejected: N2 dominates an N2+N3
# pool, so every epoch of a short N3 with large slow waves was flagged.
MIN_STAGE_EPOCHS_FOR_OWN_REFERENCE = 5
# Floor on the robust spread of log(epoch SD). Without it, a very homogeneous
# stage (MAD ~ 0.01) turns a 5 % amplitude change into |z| > 4. With the floor,
# an epoch must differ from its stage median by at least exp(4 x 0.1) ~ 1.5x in
# amplitude (default artifact_z = 4) before it can be flagged.
MIN_LOG_SD_MAD = 0.1


def channel_qc(raw, picks: list[str], cfg: SleepQCConfig, prov: Provenance) -> dict:
    import mne
    from mne.time_frequency import psd_array_welch

    sf = float(raw.info["sfreq"])
    dur_h = raw.n_times / sf / 3600
    issues, fatal = [], []
    if dur_h < cfg.min_duration_h:
        fatal.append(f"recording is {dur_h:.2f} h, shorter than min_duration_h={cfg.min_duration_h}")
    if sf < cfg.min_sfreq:
        fatal.append(f"sampling rate {sf} Hz is below min_sfreq={cfg.min_sfreq}")
    data = raw.get_data(picks=picks)
    reasons = {c: [] for c in picks}
    nonfinite = ~np.isfinite(data).all(axis=1)
    data = np.nan_to_num(data)
    filt = mne.filter.filter_data(data, sf, 0.3, min(35.0, sf / 2 * 0.9), verbose="ERROR")
    sd_uv = 1e6 * 1.4826 * np.median(np.abs(filt - np.median(filt, axis=1, keepdims=True)), axis=1)
    clip = np.zeros(len(picks))
    for i, c in enumerate(picks):
        if nonfinite[i]:
            reasons[c].append("non_finite_samples")
        if sd_uv[i] < cfg.flat_std_uv:
            reasons[c].append("flat")
        x = data[i]
        rng = np.ptp(x)
        if rng > 0:
            tol = rng * 1e-6
            clip[i] = np.mean(x >= x.max() - tol) + np.mean(x <= x.min() + tol)
            if clip[i] > cfg.clip_fraction and np.sum(x >= x.max() - tol) > 3:
                reasons[c].append("clipping")
    n_fft = int(min(data.shape[1], 2 ** int(np.ceil(np.log2(4 * sf)))))
    psd, freqs = psd_array_welch(data, sf, fmin=0.5, fmax=sf / 2, n_fft=n_fft, n_overlap=n_fft // 2,
                                 verbose="ERROR")
    ln = _line_noise(freqs, psd.mean(axis=0), sf / 2)
    line_freq = None
    if ln:
        f0, snr = max(ln.items(), key=lambda kv: kv[1])
        if snr >= cfg.line_noise_snr_db:
            line_freq = f0
            issues.append(f"line noise at {f0:.0f} Hz ({snr:.1f} dB above flanks)")
    elif sf / 2 <= 57:
        issues.append(f"line noise not assessable (Nyquist {sf / 2:.0f} Hz)")
    bads = [c for c, r in reasons.items() if r]
    if bads:
        issues.append(f"bad channels: {', '.join(bads)}")
    res = {"duration_h": dur_h, "sfreq": sf, "channels": picks,
           "per_channel": [{"channel": c, "robust_sd_uv": float(sd_uv[i]), "clip_fraction": float(clip[i]),
                            "reasons": reasons[c]} for i, c in enumerate(picks)],
           "bad_channels": {c: r for c, r in reasons.items() if r},
           "line_noise_snr_db": {str(int(k)): v for k, v in ln.items()}, "line_freq": line_freq,
           "issues": issues, "fatal": fatal}
    prov.step("sleep_channel_qc", cfg.model_dump(), bad_channels=res["bad_channels"], fatal=fatal)
    return res


def epoch_artifacts(filt_uv: np.ndarray, sf: float, labels: np.ndarray, cfg: SleepQCConfig) -> dict:
    """filt_uv: (n_ch, n_samples) band-passed EEG in uV. Returns a boolean per epoch."""
    n_ep = len(labels)
    spe = int(round(EPOCH_S * sf))
    if filt_uv.shape[1] < n_ep * spe:
        raise SkillError("hypnogram is longer than the signal")
    ep = filt_uv[:, : n_ep * spe].reshape(filt_uv.shape[0], n_ep, spe)
    sd = ep.std(axis=2)  # (ch, ep)
    finite = np.isfinite(ep).all(axis=2).all(axis=0)
    flat = (sd < cfg.flat_std_uv).any(axis=0)
    logsd = np.log(np.maximum(sd, 1e-12))
    z = np.zeros_like(logsd)
    labels = np.asarray(labels, dtype=object)
    reference_used = {}
    for s in (*SLEEP_STAGES, "UNS"):
        m = labels == s
        if not m.any():
            continue
        if m.sum() < MIN_STAGE_EPOCHS_FOR_OWN_REFERENCE:
            reference_used[s] = "none (too few epochs; flat/non-finite checks only)"
            continue
        ref, reference_used[s] = m, s
        for c in range(logsd.shape[0]):
            med = np.median(logsd[c, ref])
            mad = max(1.4826 * np.median(np.abs(logsd[c, ref] - med)), MIN_LOG_SD_MAD)
            z[c, m] = (logsd[c, m] - med) / mad
    high = (np.abs(z) > cfg.artifact_z).any(axis=0)
    art = high | flat | ~finite
    return {"artifact": art, "max_abs_z": np.abs(z).max(axis=0), "reference_per_stage": reference_used,
            "n_flat": int(flat.sum()), "n_high_z": int(high.sum()), "n_nonfinite": int((~finite).sum())}


def summarise(channel: dict, art: dict, labels: np.ndarray, window: tuple[int, int], staging_eeg: str,
              cfg: SleepQCConfig) -> dict:
    i0, i1 = window
    lab = np.asarray(labels[i0:i1], dtype=object)
    a = art["artifact"][i0:i1]
    scored = lab != "UNS"
    frac = float(a[scored].mean()) if scored.any() else 1.0
    per_stage = {s: {"n_epochs": int((lab == s).sum()), "n_artifact": int((a & (lab == s)).sum())}
                 for s in SLEEP_STAGES}
    fatal = list(channel["fatal"])
    if staging_eeg in channel["bad_channels"] and "flat" in channel["bad_channels"][staging_eeg]:
        fatal.append(f"staging EEG {staging_eeg} is flat")
    if frac > cfg.max_artifact_fraction:
        fatal.append(f"{100 * frac:.1f} % of scored epochs are artifacts (> {100 * cfg.max_artifact_fraction:.0f} %)")
    issues = list(channel["issues"])
    if a.any():
        issues.append(f"{int(a.sum())} of {len(a)} epochs in the analysis window flagged as artifact")
    status = "fail" if fatal else ("warn" if issues else "pass")
    return {"status": status, "fatal": fatal, "issues": issues,
            "artifact_fraction_scored": frac, "artifact_epochs_per_stage": per_stage,
            "artifact_rule": {"method": "two-sided robust z of log epoch SD within stage", "z": cfg.artifact_z,
                              "flat_std_uv": cfg.flat_std_uv, "min_log_sd_mad": MIN_LOG_SD_MAD,
                              "min_epochs_for_stage_reference": MIN_STAGE_EPOCHS_FOR_OWN_REFERENCE,
                              "reference_per_stage": art.get("reference_per_stage", {})},
            "channel_qc": {k: v for k, v in channel.items() if k != "fatal"}}
