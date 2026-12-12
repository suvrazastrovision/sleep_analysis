"""Publication figures for the sleep pipeline (PNG at report dpi + vector PDF).

Stage colours are fixed per stage (never re-ordered) and were checked with a
colour-vision-deficiency validator; because some fall below 3:1 contrast on
white, stage identity is always also given by a legend or axis label and every
figure has a matching table in the outputs.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from _common import EPOCH_S, SLEEP_STAGES, ReportConfig, save_figure

STAGE_COLOR = {"W": "#257de0", "N1": "#f47230", "N2": "#00b894", "N3": "#f2a600", "R": "#ee7fac"}
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
ORDER = ["N3", "N2", "N1", "R", "W"]  # bottom -> top, conventional hypnogram layout


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#c2c2c2")
    ax.tick_params(colors=INK2, labelsize=8)
    ax.yaxis.label.set_color(INK2)
    ax.xaxis.label.set_color(INK2)


def _hypno_axis(ax, labels, title, window):
    import matplotlib.pyplot as plt  # noqa: F401

    t = np.arange(len(labels) + 1) * EPOCH_S / 3600
    y = np.array([ORDER.index(s) if s in ORDER else np.nan for s in labels], float)
    ax.stairs(y, t, color=INK, linewidth=1.0, baseline=None)
    for k, s in enumerate(labels):
        if s == "R":
            ax.plot([t[k], t[k + 1]], [y[k], y[k]], color=STAGE_COLOR["R"], linewidth=4, solid_capstyle="butt")
    uns = np.flatnonzero(np.isnan(y))
    for k in uns:
        ax.axvspan(t[k], t[k + 1], color=GRID, linewidth=0)
    if window is not None:
        i0, i1 = window
        for a, b in ((0, i0), (i1, len(labels))):
            if b > a:
                ax.axvspan(t[a], t[b], color="#f3f3f3", linewidth=0, zorder=0)
    ax.set_yticks(range(len(ORDER)), ORDER)
    ax.set_ylim(-0.5, len(ORDER) - 0.5)
    ax.set_xlim(0, t[-1])
    ax.set_title(title, loc="left", fontsize=9, color=INK)
    _style(ax)


def plot_hypnogram(out: Path, rcfg: ReportConfig, primary: np.ndarray, primary_src: str,
                   window: tuple[int, int], proba: np.ndarray | None = None, other: np.ndarray | None = None,
                   other_src: str | None = None) -> dict:
    import matplotlib.pyplot as plt

    rows = 1 + (other is not None) + (proba is not None)
    fig, axes = plt.subplots(rows, 1, figsize=(7.2, 1.7 * rows + 0.4), sharex=True, squeeze=False)
    axes = axes[:, 0]
    _hypno_axis(axes[0], primary, f"Hypnogram ({primary_src})", window)
    i = 1
    if other is not None:
        _hypno_axis(axes[i], other, f"Hypnogram ({other_src})", window)
        i += 1
    if proba is not None:
        ax = axes[i]
        t = (np.arange(len(proba)) + 0.5) * EPOCH_S / 3600
        stack = ["N3", "N2", "N1", "R", "W"]
        cols = {"W": 0, "N1": 1, "N2": 2, "N3": 3, "R": 4}
        ax.stackplot(t, *[proba[:, cols[s]] for s in stack], colors=[STAGE_COLOR[s] for s in stack],
                     labels=stack, edgecolor="#ffffff", linewidth=0.3)
        ax.set_ylim(0, 1)
        ax.set_ylabel("Probability", fontsize=8)
        ax.set_title("Hypnodensity (automatic staging, per-epoch stage probabilities)", loc="left",
                     fontsize=9, color=INK)
        ax.legend(ncol=5, fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.35))
        _style(ax)
    axes[-1].set_xlabel("Time from recording start (h)", fontsize=8)
    fig.tight_layout()
    return save_figure(fig, out, "hypnogram", rcfg)


def plot_spectrogram(out: Path, rcfg: ReportConfig, x_uv: np.ndarray, sf: float, ch: str,
                     labels: np.ndarray, window: tuple[int, int]) -> dict:
    import matplotlib.pyplot as plt
    from scipy.signal import welch

    # one column per 30-s epoch: Welch average of 4-s Hamming windows (50 %
    # overlap), i.e. the same estimator as the stage spectra, not a single
    # high-variance 30-s periodogram
    spe = int(round(EPOCH_S * sf))
    n_ep = len(labels)
    ep = x_uv[: n_ep * spe].reshape(n_ep, spe)
    nper = int(round(4 * sf))
    f, s = welch(ep, fs=sf, window="hamming", nperseg=nper, noverlap=nper // 2, axis=-1)
    t = (np.arange(n_ep) + 0.5) * EPOCH_S
    keep = (f >= 0.5) & (f <= 30)
    db = 10 * np.log10(np.maximum(s[:, keep].T, 1e-12))
    vmin, vmax = np.percentile(db, [5, 95])
    fig, (a0, a1) = plt.subplots(2, 1, figsize=(7.2, 3.8), sharex=True, gridspec_kw={"height_ratios": [1, 2.2]})
    _hypno_axis(a0, labels, "Hypnogram", window)
    m = a1.pcolormesh(t / 3600, f[keep], db, shading="nearest", cmap="Blues", vmin=vmin, vmax=vmax,
                      rasterized=True)
    a1.set_ylabel("Frequency (Hz)", fontsize=8)
    a1.set_xlabel("Time from recording start (h)", fontsize=8)
    a1.set_title(f"Spectrogram, {ch} (per 30-s epoch: Welch, 4-s Hamming windows)", loc="left",
                 fontsize=9, color=INK)
    _style(a1)
    cb = fig.colorbar(m, ax=[a0, a1], fraction=0.025, pad=0.01)
    cb.set_label("Power (dB re 1 µV²/Hz)", fontsize=8, color=INK2)
    cb.ax.tick_params(labelsize=7, colors=INK2)
    return save_figure(fig, out, "spectrogram", rcfg)


def plot_stage_psd(out: Path, rcfg: ReportConfig, freqs: np.ndarray, psd_by_stage: dict, bands) -> dict:
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    m = (freqs >= 0.5) & (freqs <= 30)
    for b in bands:
        ax.axvline(b.fmin, color=GRID, linewidth=0.8, zorder=0)
    for s in SLEEP_STAGES:
        if s not in psd_by_stage:
            continue
        y = np.log10(psd_by_stage[s].mean(axis=0)[m])
        ax.plot(freqs[m], y, color=STAGE_COLOR[s], linewidth=2, label=s)
    ax.set_xscale("log")
    ax.set_xticks([0.5, 1, 2, 4, 8, 12, 16, 30], ["0.5", "1", "2", "4", "8", "12", "16", "30"])
    ax.set_xlabel("Frequency (Hz)", fontsize=8)
    ax.set_ylabel("log10 power (µV²/Hz)", fontsize=8)
    ax.set_title("Power spectra by sleep stage (artifact-free epochs, channel mean)", loc="left",
                 fontsize=9, color=INK)
    ax.legend(fontsize=7, frameon=False)
    ax.grid(axis="y", color=GRID, linewidth=0.5)
    _style(ax)
    fig.tight_layout()
    return save_figure(fig, out, "stage_psd", rcfg)


def plot_event_waveforms(out: Path, rcfg: ReportConfig, events: dict) -> dict:
    import matplotlib.pyplot as plt

    panels = [(k, t) for k, t in (("spindles", "Spindles, peak-locked average"),
                                   ("slow_waves", "Slow waves, negative-peak-locked average"))
              if events.get(k, {}).get("_waveform")]
    if not panels:
        return {}
    fig, axes = plt.subplots(1, len(panels), figsize=(3.6 * len(panels), 2.8), squeeze=False)
    greys = ["#191919", "#666666", "#9c9c9c", "#c2c2c2"]
    for ax, (k, title) in zip(axes[0], panels):
        wf = events[k]["_waveform"]
        for j, (ch, d) in enumerate(wf.items()):
            ax.plot(d["time_s"], d["mean_uv"], color=greys[j % len(greys)], linewidth=1.5, label=ch)
        ax.axvline(0, color=GRID, linewidth=0.8)
        ax.set_xlabel("Time (s)", fontsize=8)
        ax.set_ylabel("Amplitude (µV)", fontsize=8)
        ax.set_title(title, loc="left", fontsize=9, color=INK)
        if len(wf) > 1:
            ax.legend(fontsize=7, frameon=False)
        _style(ax)
    fig.tight_layout()
    return save_figure(fig, out, "event_waveforms", rcfg)


def plot_matrix(out: Path, rcfg: ReportConfig, counts, stem: str, title: str, ylab: str, xlab: str,
                normalise_rows: bool = True) -> dict:
    import matplotlib.pyplot as plt

    c = np.asarray(counts, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        v = c / c.sum(axis=1, keepdims=True) if normalise_rows else c
    fig, ax = plt.subplots(figsize=(3.8, 3.4))
    ax.imshow(np.nan_to_num(v), cmap="Blues", vmin=0, vmax=1 if normalise_rows else None)
    n = len(SLEEP_STAGES)
    for i in range(n):
        for j in range(n):
            val = v[i, j]
            txt = "–" if np.isnan(val) else (f"{val:.2f}" if normalise_rows else f"{int(c[i, j])}")
            ax.text(j, i, f"{txt}\n({int(c[i, j])})" if normalise_rows else txt, ha="center", va="center",
                    fontsize=6.5, color="#ffffff" if (not np.isnan(val) and val > 0.6) else INK)
    ax.set_xticks(range(n), SLEEP_STAGES)
    ax.set_yticks(range(n), SLEEP_STAGES)
    ax.set_xlabel(xlab, fontsize=8)
    ax.set_ylabel(ylab, fontsize=8)
    ax.set_title(title, loc="left", fontsize=9, color=INK)
    ax.tick_params(labelsize=8, colors=INK2)
    fig.tight_layout()
    return save_figure(fig, out, stem, rcfg)
