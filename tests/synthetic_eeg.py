"""Synthetic EEG with known ground truth, used to validate every analysis step.

Signal model (all in volts):
  * spatially correlated 1/f background: 6 latent pink-noise sources mixed
    into sensors with Gaussian spatial weights (shared variance across
    neighbouring electrodes, as volume conduction produces)
  * amplitude-modulated posterior alpha at `alpha_hz`, weighted by electrode
    position (strongest over O1/O2/Pz)
  * small independent sensor noise
Optional, individually switchable artifacts:
  * line noise at `line_hz`
  * a flat channel, a high-amplitude noisy channel
  * eye blinks (frontal, decaying posteriorly) with a matching EOG channel
"""
from __future__ import annotations

import numpy as np

CH = ["Fp1", "Fp2", "F7", "F3", "Fz", "F4", "F8", "T7", "C3", "Cz", "C4", "T8",
      "P7", "P3", "Pz", "P4", "P8", "O1", "O2"]


def pink(rng, n, n_sig):
    f = np.fft.rfftfreq(n)
    f[0] = f[1]
    spec = (rng.standard_normal((n_sig, f.size)) + 1j * rng.standard_normal((n_sig, f.size))) / np.sqrt(f)
    x = np.fft.irfft(spec, n=n, axis=-1)
    return x / x.std(axis=-1, keepdims=True)


def make_raw(duration=180.0, sfreq=500.0, seed=0, alpha_hz=10.0, alpha_uv=8.0, background_uv=12.0,
             line_hz=None, line_uv=20.0, flat=None, noisy=None, blinks=False, eog_channel=False,
             channels=CH):
    import mne

    from _common import get_montage

    rng = np.random.default_rng(seed)
    n = int(duration * sfreq)
    t = np.arange(n) / sfreq
    mont = get_montage("standard_1020")
    pos = mont.get_positions()["ch_pos"]
    xyz = np.array([pos[c] for c in channels])
    n_ch = len(channels)

    # correlated background
    centers = xyz[rng.choice(n_ch, 6, replace=False)]
    d = np.linalg.norm(xyz[:, None, :] - centers[None], axis=-1)
    mix = np.exp(-(d / 0.06) ** 2) + 0.15
    bg = mix @ pink(rng, n, 6)
    bg = bg / bg.std(axis=1, keepdims=True) * background_uv
    # posterior alpha (y < 0 is posterior in MNE head coords)
    w = np.clip(-xyz[:, 1] / np.abs(xyz[:, 1]).max(), 0, None) ** 1.5 + 0.05
    env = 0.6 + 0.4 * np.sin(2 * np.pi * 0.1 * t + rng.uniform(0, 2 * np.pi))
    alpha = np.outer(w, env * np.sin(2 * np.pi * alpha_hz * t)) * alpha_uv * np.sqrt(2)
    data = bg + alpha + rng.standard_normal((n_ch, n)) * 1.0

    if line_hz:
        data += line_uv * np.sin(2 * np.pi * line_hz * t + 0.3)
    blink_sig = np.zeros(n)
    if blinks:
        centers_t = np.arange(2.0, duration - 1, 4.0)
        for c in centers_t + rng.uniform(-0.5, 0.5, centers_t.size):
            blink_sig += 150 * np.exp(-0.5 * ((t - c) / 0.08) ** 2)
        front = np.clip(xyz[:, 1] / np.abs(xyz[:, 1]).max(), 0, None) ** 2 + 0.02
        data += np.outer(front, blink_sig)
    if flat:
        data[channels.index(flat)] = rng.standard_normal(n) * 0.05
    if noisy:
        data[channels.index(noisy)] += rng.standard_normal(n) * 80

    names, types = list(channels), ["eeg"] * n_ch
    if eog_channel:
        data = np.vstack([data, blink_sig + rng.standard_normal(n) * 5])
        names.append("VEOG")
        types.append("eog")
    info = mne.create_info(names, sfreq, types)
    raw = mne.io.RawArray(data * 1e-6, info, verbose="ERROR")
    raw.set_montage(mont, on_missing="ignore")
    return raw
