"""Phase 3: power spectral density, band power and time-frequency analysis.

Method (see references/scientific_protocols.md for the rationale):
  * Welch PSD per epoch (Hamming window, welch_window_s segments,
    welch_overlap overlap), then averaged across clean epochs. With the
    defaults (2-s epochs, 2-s window) each epoch holds ONE window, so the
    estimate is a Hamming periodogram per epoch averaged over epochs (Welch's
    method with the epochs as segments); welch_overlap then has no effect and
    spectral.json / the methods text say so.
  * Relative power = band power / total power in relative_to, computed per
    channel on the epoch-averaged PSD (ratio of means). Global and regional
    values are channel means of that ratio, and the bootstrap resamples
    epochs and recomputes the same quantity.
  * Band power = integral of the PSD over [fmin, fmax] using the trapezoid
    rule on a grid that includes the exact band edges, so adjacent bands add
    up exactly to the power of their union.
  * Relative power = band power / power over `relative_to`.
  * 95 % bootstrap CIs (2000 resamples of epochs, fixed seed) for the
    channel-averaged band powers.
  * Peak alpha frequency (local maximum of the PSD in alpha_search after
    removing the aperiodic fit) and alpha centre of gravity.
  * Aperiodic 1/f exponent from a log-log linear fit over aperiodic_fit_range
    excluding aperiodic_exclude. This is a simplified estimate; use specparam
    (FOOOF) when the aperiodic component is itself a hypothesis.
  * Spectrogram of the channel-mean signal for a time-resolved overview.

CLI: python spectral_analysis.py <clean-epo.fif> --out OUTDIR
"""
from __future__ import annotations

import argparse
import csv
import json
import traceback
import sys
from pathlib import Path

import numpy as np

from pydantic import ValidationError

from _common import (
    Provenance,
    ReportConfig,
    SkillError,
    SpectralConfig,
    quiet_mne,
    safe_output_path,
    save_figure,
    write_json,
)

REGIONS = {
    "frontal": ("Fp", "AF", "F"),
    "central": ("FC", "C"),
    "temporal": ("FT", "T", "TP"),
    "parietal": ("CP", "P"),
    "occipital": ("PO", "O", "I"),
}
N_BOOT = 2000
BOOT_SEED = 20240611


def region_of(ch: str) -> str | None:
    letters = "".join(c for c in ch if c.isalpha())
    # longest prefix wins (e.g. 'FC' before 'F', 'PO' before 'P')
    best, best_len = None, 0
    for reg, prefixes in REGIONS.items():
        for p in prefixes:
            if letters.upper().startswith(p.upper()) and len(p) > best_len:
                best, best_len = reg, len(p)
    if letters.upper().startswith("FP"):
        return "frontal"
    return best


def integrate_band(freqs: np.ndarray, psd: np.ndarray, lo: float, hi: float) -> np.ndarray:
    """Trapezoid integral of psd (..., n_freqs) over [lo, hi] with exact edges."""
    if lo < freqs[0] - 1e-9 or hi > freqs[-1] + 1e-9:
        raise SkillError(f"band {lo}-{hi} Hz lies outside the PSD range {freqs[0]}-{freqs[-1]} Hz")
    inner = freqs[(freqs > lo) & (freqs < hi)]
    grid = np.concatenate([[lo], inner, [hi]])
    flat = psd.reshape(-1, psd.shape[-1])
    vals = np.vstack([np.interp(grid, freqs, row) for row in flat])
    return np.trapezoid(vals, grid, axis=-1).reshape(psd.shape[:-1])


def aperiodic_fit(freqs, psd, fit_range, exclude):
    m = (freqs >= fit_range[0]) & (freqs <= fit_range[1]) & ~((freqs >= exclude[0]) & (freqs <= exclude[1]))
    x = np.log10(freqs[m])
    out = []
    for row in psd:
        slope, offset = np.polyfit(x, np.log10(row[m]), 1)
        out.append((-slope, offset))
    return np.array(out)  # columns: exponent, offset


def alpha_peak(freqs, psd_row, ap_row, search):
    m = (freqs >= search[0]) & (freqs <= search[1])
    resid = np.log10(psd_row[m]) - (ap_row[1] - ap_row[0] * np.log10(freqs[m]))
    f = freqs[m]
    k = int(np.argmax(resid))
    peak = None
    if 0 < k < len(f) - 1 and resid[k] > 0.05:  # local max, >~12 % above 1/f
        peak = float(f[k])
    w = np.clip(resid, 0, None)
    cog = float((f * w).sum() / w.sum()) if w.sum() > 0 else None
    return peak, cog, float(resid[k])


def spectral_analysis(epochs, cfg: SpectralConfig, prov: Provenance | None = None) -> dict:
    quiet_mne()
    prov = prov or Provenance()
    sf = epochs.info["sfreq"]
    nyq = sf / 2
    fmax = min(cfg.fmax, nyq - 1)
    for b in cfg.bands:
        if b.fmax > fmax:
            raise SkillError(f"band {b.name} ({b.fmin}-{b.fmax} Hz) exceeds analysable range (<= {fmax} Hz)")
        if b.fmin < cfg.fmin:
            raise SkillError(f"band {b.name} starts below spectral fmin {cfg.fmin} Hz")
    n_per_seg = int(round(cfg.welch_window_s * sf))
    if n_per_seg > epochs.get_data().shape[-1]:
        n_per_seg = epochs.get_data().shape[-1]
        prov.warn(f"Welch window shortened to epoch length ({n_per_seg / sf:.2f} s)")
    n_overlap = int(round(n_per_seg * cfg.welch_overlap))
    n_times = epochs.get_data().shape[-1]
    segs_per_epoch = 1 + (n_times - n_per_seg) // max(n_per_seg - n_overlap, 1)
    spec = epochs.compute_psd(method="welch", fmin=cfg.fmin, fmax=fmax, n_fft=n_per_seg,
                              n_per_seg=n_per_seg, n_overlap=n_overlap, window="hamming",
                              average="mean", verbose="ERROR")
    psd_ep, freqs = spec.get_data(return_freqs=True)  # (epochs, ch, f) in V^2/Hz
    psd_ep = psd_ep * 1e12  # -> uV^2/Hz
    psd = psd_ep.mean(axis=0)
    names = list(spec.ch_names)

    rel_lo, rel_hi = max(cfg.relative_to[0], freqs[0]), min(cfg.relative_to[1], freqs[-1])
    total_ep = integrate_band(freqs, psd_ep, rel_lo, rel_hi)  # (ep, ch)
    rng = np.random.default_rng(BOOT_SEED)
    n_ep = psd_ep.shape[0]
    boot_idx = rng.integers(0, n_ep, size=(N_BOOT, n_ep))

    rows, global_bp = [], {}
    abs_ch = {}
    rel_ch = {}
    for b in cfg.bands:
        bp_ep = integrate_band(freqs, psd_ep, b.fmin, b.fmax)  # (ep, ch)
        abs_c = bp_ep.mean(0)
        rel_c = abs_c / total_ep.mean(0)
        abs_ch[b.name], rel_ch[b.name] = abs_c, rel_c
        g_abs_ep = bp_ep.mean(1)
        boots_abs = g_abs_ep[boot_idx].mean(1)
        # same estimator as rel_c (ratio of epoch means per channel, then channel mean)
        boots_rel = (bp_ep[boot_idx].mean(1) / total_ep[boot_idx].mean(1)).mean(1)
        global_bp[b.name] = {
            "fmin": b.fmin, "fmax": b.fmax,
            "absolute_uv2": float(g_abs_ep.mean()),
            "absolute_ci95": [float(np.percentile(boots_abs, 2.5)), float(np.percentile(boots_abs, 97.5))],
            "relative": float(rel_c.mean()),
            "relative_ci95": [float(np.percentile(boots_rel, 2.5)), float(np.percentile(boots_rel, 97.5))],
        }
        for i, ch in enumerate(names):
            rows.append({"channel": ch, "region": region_of(ch) or "", "band": b.name,
                         "fmin_hz": b.fmin, "fmax_hz": b.fmax, "absolute_uv2": float(abs_c[i]),
                         "log10_absolute": float(np.log10(abs_c[i])), "relative": float(rel_c[i])})

    regional = {}
    for reg in REGIONS:
        idx = [i for i, c in enumerate(names) if region_of(c) == reg]
        if idx:
            regional[reg] = {"channels": [names[i] for i in idx],
                             **{b.name: {"absolute_uv2": float(abs_ch[b.name][idx].mean()),
                                         "relative": float(rel_ch[b.name][idx].mean())} for b in cfg.bands}}

    ap = aperiodic_fit(freqs, psd, cfg.aperiodic_fit_range, cfg.aperiodic_exclude)
    per_ch_alpha = []
    for i, ch in enumerate(names):
        pk, cog, amp = alpha_peak(freqs, psd[i], ap[i], cfg.alpha_search)
        per_ch_alpha.append({"channel": ch, "peak_hz": pk, "cog_hz": cog, "peak_log10_above_1f": amp,
                             "aperiodic_exponent": float(ap[i, 0]), "aperiodic_offset": float(ap[i, 1])})
    post = [i for i, c in enumerate(names) if region_of(c) in ("parietal", "occipital")] or list(range(len(names)))
    post_psd = psd[post].mean(0, keepdims=True)
    ap_post = aperiodic_fit(freqs, post_psd, cfg.aperiodic_fit_range, cfg.aperiodic_exclude)[0]
    pk, cog, amp = alpha_peak(freqs, post_psd[0], ap_post, cfg.alpha_search)

    result = {
        "method": {"estimator": "Welch", "window": "hamming", "window_s": n_per_seg / sf,
                   "overlap": cfg.welch_overlap if segs_per_epoch > 1 else None,
                   "segments_per_epoch": int(segs_per_epoch),
                   "freq_resolution_hz": float(freqs[1] - freqs[0]),
                   "relative_power": "per channel: band / total of epoch-averaged PSD; global = channel mean",
                   "fmin": float(freqs[0]), "fmax": float(freqs[-1]), "n_epochs": int(n_ep),
                   "relative_to_hz": [rel_lo, rel_hi], "units": "uV^2 (absolute), fraction (relative)",
                   "integration": "trapezoid with exact band edges",
                   "bootstrap": {"n": N_BOOT, "seed": BOOT_SEED, "unit": "epochs"}},
        "bands": [b.model_dump() for b in cfg.bands],
        "global_band_power": global_bp,
        "regional_band_power": regional,
        "alpha": {"posterior_peak_hz": pk, "posterior_cog_hz": cog, "posterior_peak_log10_above_1f": amp,
                  "posterior_channels": [names[i] for i in post],
                  "aperiodic_exponent_posterior": float(ap_post[0]),
                  "aperiodic_exponent_mean": float(ap[:, 0].mean())},
        "per_channel_alpha_aperiodic": per_ch_alpha,
        "_rows": rows, "_freqs": freqs, "_psd": psd, "_names": names,
        "_abs": abs_ch, "_rel": rel_ch, "_info": epochs.info,
    }
    prov.step("spectral_analysis", cfg.model_dump(), n_epochs=int(n_ep),
              posterior_alpha_peak_hz=pk, freq_resolution_hz=float(freqs[1] - freqs[0]))
    return result


def write_tables(res: dict, out_dir: Path) -> dict[str, str]:
    p_bp = safe_output_path(out_dir, "band_power.csv", "tables")
    with open(p_bp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res["_rows"][0]))
        w.writeheader()
        w.writerows(res["_rows"])
    p_psd = safe_output_path(out_dir, "psd_uv2_per_hz.csv", "tables")
    with open(p_psd, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["freq_hz", *res["_names"]])
        for k, f in enumerate(res["_freqs"]):
            w.writerow([f"{f:.4f}", *[f"{v:.6g}" for v in res["_psd"][:, k]]])
    p_a = safe_output_path(out_dir, "alpha_aperiodic.csv", "tables")
    with open(p_a, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res["per_channel_alpha_aperiodic"][0]))
        w.writeheader()
        w.writerows(res["per_channel_alpha_aperiodic"])
    return {"band_power": str(p_bp), "psd": str(p_psd), "alpha_aperiodic": str(p_a)}


BAND_COLORS = ["#4c72b0", "#55a868", "#c44e52", "#8172b2", "#ccb974", "#64b5cd", "#937860"]


def plot_spectra(res: dict, out_dir: Path, rcfg: ReportConfig) -> dict[str, dict[str, str]]:
    import matplotlib.pyplot as plt

    figs = {}
    f, psd = res["_freqs"], res["_psd"]
    fig, ax = plt.subplots(figsize=(7.5, 4.5), constrained_layout=True)
    for k, b in enumerate(res["bands"]):
        ax.axvspan(b["fmin"], b["fmax"], color=BAND_COLORS[k % 7], alpha=0.10, lw=0)
        ax.text((b["fmin"] + b["fmax"]) / 2, 1.0, b["name"], transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=8)
    for row in psd:
        ax.semilogy(f, row, color="#9aa9b8", lw=0.5, alpha=0.6)
    mean = psd.mean(0)
    sem = psd.std(0, ddof=1) / np.sqrt(psd.shape[0]) if psd.shape[0] > 1 else 0 * mean
    ax.fill_between(f, mean - sem, mean + sem, color="k", alpha=0.2, lw=0)
    ax.semilogy(f, mean, color="k", lw=1.8, label="channel mean ± SEM")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("PSD (µV²/Hz)")
    ax.set_xlim(f[0], f[-1])
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    figs["psd"] = save_figure(fig, out_dir, "psd", rcfg)

    g = res["global_band_power"]
    names = list(g)
    rel = np.array([g[n]["relative"] for n in names])
    ci = np.array([g[n]["relative_ci95"] for n in names])
    fig, ax = plt.subplots(figsize=(5.5, 3.8), constrained_layout=True)
    ax.bar(names, rel * 100, color=[BAND_COLORS[k % 7] for k in range(len(names))],
           yerr=[(rel - ci[:, 0]) * 100, (ci[:, 1] - rel) * 100], capsize=3)
    ax.set_ylabel("Relative power (%)")
    ax.set_title("Channel-averaged relative band power (95% bootstrap CI)", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    figs["relative_power"] = save_figure(fig, out_dir, "relative_band_power", rcfg)

    info = res["_info"]
    try:
        import mne

        pos_ok = all(np.isfinite(ch["loc"][:3]).all() and not np.allclose(ch["loc"][:3], 0)
                     for ch in info["chs"])
        if pos_ok and len(info["ch_names"]) >= 4:
            n = len(names)
            fig, axes = plt.subplots(1, n, figsize=(2.3 * n, 2.6), constrained_layout=True)
            for ax, name in zip(np.atleast_1d(axes), names):
                vals = res["_rel"][name] * 100
                im, _ = mne.viz.plot_topomap(vals, info, axes=ax, show=False, cmap="viridis",
                                             contours=4, sensors=True)
                ax.set_title(f"{name}\n{g[name]['fmin']:g}-{g[name]['fmax']:g} Hz", fontsize=9)
                cb = fig.colorbar(im, ax=ax, shrink=0.7, orientation="horizontal", pad=0.05)
                cb.set_label("% power", fontsize=7)
                cb.ax.tick_params(labelsize=6)
            figs["topomaps"] = save_figure(fig, out_dir, "band_topomaps_relative", rcfg)
    except Exception as exc:  # topomaps are optional
        plt.close("all")
        figs["topomaps_error"] = {"error": str(exc)}
    return figs


def plot_time_frequency(raw_clean, out_dir: Path, rcfg: ReportConfig, fmax: float = 45.0):
    """Spectrogram of channel-averaged power (average of per-channel spectrograms)."""
    import matplotlib.pyplot as plt
    from scipy.signal import spectrogram

    data = raw_clean.copy().pick("eeg").get_data() * 1e6
    sf = raw_clean.info["sfreq"]
    nper = int(2 * sf)
    f, t, S = spectrogram(data, fs=sf, window="hamming", nperseg=nper, noverlap=nper // 2, axis=-1)
    S = S.mean(0)
    m = f <= min(fmax, sf / 2)
    fig, ax = plt.subplots(figsize=(8, 3.4), constrained_layout=True)
    pc = ax.pcolormesh(t, f[m], 10 * np.log10(S[m] + 1e-12), shading="auto", cmap="magma")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Frequency (Hz)")
    fig.colorbar(pc, ax=ax, label="Power (dB re 1 µV²/Hz)")
    ax.set_title("Time-frequency overview (channel mean, 2 s Hamming, 50% overlap)", fontsize=9)
    return save_figure(fig, out_dir, "time_frequency", rcfg)


def public(res: dict) -> dict:
    return {k: v for k, v in res.items() if not k.startswith("_")}


def main(argv=None):
    import mne

    from _common import prepare_output_dir, validate_input_path

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("epochs_fif")
    ap.add_argument("--out", required=True)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args(argv)
    try:
        src = validate_input_path(a.epochs_fif)
        prov = Provenance()
        prov.add_input(src)
        out = prepare_output_dir(a.out, [src], a.overwrite)
        epochs = mne.read_epochs(src, preload=True, verbose="ERROR")
        res = spectral_analysis(epochs, SpectralConfig(), prov)
        write_tables(res, out)
        plot_spectra(res, out, ReportConfig())
        write_json(out, "spectral.json", public(res))
        prov.write_verified(out)
    except (SkillError, ValidationError) as exc:  # bad input or parameters
        print(json.dumps({"error": str(exc)}))
        return 2
    except Exception as exc:  # unexpected, including a changed input: report, never hide
        print(json.dumps({"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}))
        return 1
    print(json.dumps(public(res)["global_band_power"], indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
