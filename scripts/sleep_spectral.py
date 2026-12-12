"""Stage-specific spectral power for sleep EEG.

Per 30-s epoch: Welch PSD (Hamming, window `welch_window_s`, `welch_overlap`)
of the band-passed signal (no ICA, no re-reference). Only artifact-free epochs
inside the analysis window are used; epochs are averaged within each stage.
Band power = trapezoid integral with exact band edges (same routine as the
resting pipeline, `spectral_analysis.integrate_band`). Relative power = band /
power over `relative_to`. 95 % CIs: percentile bootstrap over epochs (2000
resamples, fixed seed). A stage with fewer than `min_epochs_per_stage` clean
epochs is reported as not estimable instead of with an unstable number.
NREM slow-wave activity (SWA) = absolute power in `swa_band` over N2+N3.
"""
from __future__ import annotations

import numpy as np

from _common import EPOCH_S, SLEEP_STAGES, Provenance, SleepSpectralConfig
from spectral_analysis import BOOT_SEED, N_BOOT, integrate_band


def epoch_psd(x_uv: np.ndarray, sf: float, cfg: SleepSpectralConfig) -> tuple[np.ndarray, np.ndarray]:
    """x_uv: (n_ch, n_ep, n_samp) -> psd (n_ep, n_ch, n_f) in uV^2/Hz, freqs."""
    from scipy.signal import welch

    nper = int(round(cfg.welch_window_s * sf))
    freqs, p = welch(x_uv, fs=sf, window="hamming", nperseg=nper, noverlap=int(round(nper * cfg.welch_overlap)),
                     axis=-1, average="mean", detrend="constant")
    keep = freqs <= cfg.h_freq
    return np.moveaxis(p[..., keep], 0, 1), freqs[keep]


def _ci(x: np.ndarray, idx: np.ndarray) -> list[float]:
    b = x[idx].mean(axis=1)
    return [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]


def stage_spectra(filt_uv: np.ndarray, ch_names: list[str], sf: float, labels: np.ndarray,
                  usable: np.ndarray, cfg: SleepSpectralConfig, prov: Provenance | None = None) -> dict:
    """usable: bool per epoch (inside window, scored, not artifact)."""
    prov = prov or Provenance()
    n_ep = len(labels)
    spe = int(round(EPOCH_S * sf))
    ep = filt_uv[:, : n_ep * spe].reshape(filt_uv.shape[0], n_ep, spe)
    labels = np.asarray(labels, dtype=object)
    rng = np.random.default_rng(BOOT_SEED)
    rows, summary, psd_by_stage = [], {}, {}
    freqs = None
    groups = {s: (labels == s) & usable for s in SLEEP_STAGES}
    groups["NREM(N2+N3)"] = np.isin(labels, ["N2", "N3"]) & usable
    for stage, m in groups.items():
        n = int(m.sum())
        if n < cfg.min_epochs_per_stage:
            summary[stage] = {"n_epochs": n, "estimable": False}
            continue
        psd, freqs = epoch_psd(ep[:, m, :], sf, cfg)  # (n, ch, f)
        psd_by_stage[stage] = psd.mean(axis=0)
        total = integrate_band(freqs, psd, *cfg.relative_to)  # (n, ch)
        idx = rng.integers(0, n, size=(N_BOOT, n))
        bands = {}
        band_list = [(b.name, b.fmin, b.fmax) for b in cfg.bands]
        if stage == "NREM(N2+N3)":
            band_list = [("swa", *cfg.swa_band)]
        for name, lo, hi in band_list:
            bp = integrate_band(freqs, psd, lo, hi)  # (n, ch)
            g_abs, g_rel = bp.mean(axis=1), (bp / total).mean(axis=1)
            bands[name] = {"fmin": lo, "fmax": hi, "absolute_uv2": float(g_abs.mean()),
                           "absolute_ci95": _ci(g_abs, idx), "relative": float(g_rel.mean()),
                           "relative_ci95": _ci(g_rel, idx)}
            for i, ch in enumerate(ch_names):
                a = float(bp[:, i].mean())
                rows.append({"stage": stage, "channel": ch, "band": name, "fmin_hz": lo, "fmax_hz": hi,
                             "n_epochs": n, "absolute_uv2": a, "log10_absolute": float(np.log10(a)) if a > 0 else None,
                             "relative": float((bp[:, i] / total[:, i]).mean())})
        summary[stage] = {"n_epochs": n, "estimable": True, "bands": bands}
    res = {"method": {"estimator": "Welch", "window": "hamming", "window_s": cfg.welch_window_s,
                      "overlap": cfg.welch_overlap, "epoch_s": EPOCH_S,
                      "freq_resolution_hz": None if freqs is None else float(freqs[1] - freqs[0]),
                      "filter_hz": [cfg.l_freq, cfg.h_freq], "relative_to_hz": list(cfg.relative_to),
                      "swa_band_hz": list(cfg.swa_band), "channels": ch_names,
                      "bootstrap": {"n": N_BOOT, "seed": BOOT_SEED, "unit": "epochs"},
                      "min_epochs_per_stage": cfg.min_epochs_per_stage},
           "stages": summary, "_rows": rows, "_freqs": freqs, "_psd_by_stage": psd_by_stage}
    prov.step("stage_spectra", cfg.model_dump(), n_epochs={k: v["n_epochs"] for k, v in summary.items()})
    return res
