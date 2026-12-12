"""Sleep micro-events with YASA detectors (Vallat & Walker 2021).

  spindles     yasa.spindles_detect in `spindles.stages` (default N2+N3),
               12-15 Hz, 0.5-2 s (YASA's adaptation of the A7 algorithm,
               Lacourse et al. 2019; YASA default thresholds)
  slow waves   yasa.sw_detect in `slow_waves.stages` (default N3), 0.3-1.5 Hz,
               peak-to-peak 75-350 uV (Massimini et al. 2004; Carrier et al. 2011)
  REMs         yasa.rem_detect on LOC + ROC in REM (Agarwal et al. 2005);
               needs two EOG channels, otherwise skipped with the reason

Only artifact-free, scored epochs inside the analysis window are searched
(the others are passed to YASA as artifact, -1). Density = events per minute
of searched epochs of the included stages. Data are passed in uV.
"""
from __future__ import annotations

import numpy as np

from _common import EPOCH_S, Provenance, REMConfig, SlowWaveConfig, SpindleConfig

YASA_CODE = {"W": 0, "N1": 1, "N2": 2, "N3": 3, "R": 4}


def upsampled_hypno(labels: np.ndarray, usable: np.ndarray, n_samples: int, sf: float) -> np.ndarray:
    """Integer YASA hypnogram at the data rate; unusable epochs -> -1 (artifact)."""
    spe = int(round(EPOCH_S * sf))
    codes = np.array([YASA_CODE.get(str(s), -2) if u else -1 for s, u in zip(labels, usable)], dtype=int)
    h = np.repeat(codes, spe)
    out = np.full(n_samples, -2, dtype=int)  # trailing partial epoch: unscored
    out[: min(n_samples, h.size)] = h[:n_samples]
    return out


def _searched_minutes(labels, usable, stages) -> float:
    return float((np.isin(labels, stages) & usable).sum() * EPOCH_S / 60.0)


def _per_channel(df, ch_names, minutes, cols) -> list[dict]:
    out = []
    for ch in ch_names:
        d = df[df["Channel"] == ch] if df is not None else None
        n = 0 if d is None else len(d)
        row = {"channel": ch, "n": n, "searched_min": minutes,
               "density_per_min": (n / minutes) if minutes > 0 else None}
        for c in cols:
            row[f"mean_{c.lower()}"] = float(d[c].mean()) if n else None
        out.append(row)
    return out


def _avg_waveform(res, ch_names, center: str, before: float, after: float) -> dict:
    if res is None:
        return {}
    sync = res.get_sync_events(center=center, time_before=before, time_after=after)
    out = {}
    for ch in ch_names:
        s = sync[sync["Channel"] == ch]
        if len(s):
            m = s.groupby("Time")["Amplitude"].mean()
            out[ch] = {"time_s": m.index.to_numpy().tolist(), "mean_uv": m.to_numpy().tolist()}
    return out


def detect_events(eeg_uv: np.ndarray, ch_names: list[str], sf: float, labels: np.ndarray, usable: np.ndarray,
                  sp_cfg: SpindleConfig, sw_cfg: SlowWaveConfig, rem_cfg: REMConfig,
                  eog: dict[str, np.ndarray], prov: Provenance | None = None) -> dict:
    """eog: {'LOC': uV array, 'ROC': uV array} or {} when unavailable."""
    import yasa

    prov = prov or Provenance()
    labels = np.asarray(labels, dtype=object)
    hyp = upsampled_hypno(labels, usable, eeg_uv.shape[1], sf)
    out: dict = {"engine": f"YASA {yasa.__version__}"}

    if sp_cfg.enabled:
        include = tuple(YASA_CODE[s] for s in sp_cfg.stages)
        sp = yasa.spindles_detect(eeg_uv, sf=sf, ch_names=ch_names, hypno=hyp, include=include,
                                  freq_sp=sp_cfg.freq_hz, duration=sp_cfg.duration_s, verbose="ERROR")
        df = sp.summary() if sp is not None else None
        mins = _searched_minutes(labels, usable, sp_cfg.stages)
        out["spindles"] = {"params": sp_cfg.model_dump(), "searched_min": mins,
                           "per_channel": _per_channel(df, ch_names, mins,
                                                       ["Frequency", "Amplitude", "Duration"]),
                           "_events": df, "_waveform": _avg_waveform(sp, ch_names, "Peak", 1.0, 1.0)}
    if sw_cfg.enabled:
        include = tuple(YASA_CODE[s] for s in sw_cfg.stages)
        sw = yasa.sw_detect(eeg_uv, sf=sf, ch_names=ch_names, hypno=hyp, include=include,
                            freq_sw=sw_cfg.freq_hz, amp_ptp=sw_cfg.amp_ptp_uv, verbose="ERROR")
        df = sw.summary() if sw is not None else None
        mins = _searched_minutes(labels, usable, sw_cfg.stages)
        out["slow_waves"] = {"params": sw_cfg.model_dump(), "searched_min": mins,
                             "per_channel": _per_channel(df, ch_names, mins, ["PTP", "Slope", "Frequency"]),
                             "_events": df, "_waveform": _avg_waveform(sw, ch_names, "NegPeak", 2.0, 2.0)}
    if rem_cfg.enabled:
        if "LOC" in eog and "ROC" in eog:
            rem = yasa.rem_detect(eog["LOC"], eog["ROC"], sf, hypno=hyp, include=YASA_CODE["R"], verbose="ERROR")
            df = rem.summary() if rem is not None else None
            mins = _searched_minutes(labels, usable, ["R"])
            n = 0 if df is None else len(df)
            out["rems"] = {"params": rem_cfg.model_dump(), "searched_min": mins, "n": n,
                           "density_per_min": (n / mins) if mins > 0 else None, "_events": df}
        else:
            out["rems"] = {"skipped": "REM detection needs two EOG channels (LOC and ROC); "
                                      f"available: {sorted(eog) or 'none'}"}
            prov.warn(out["rems"]["skipped"])
    prov.step("sleep_events", {"spindles": sp_cfg.model_dump(), "slow_waves": sw_cfg.model_dump(),
                               "rems": rem_cfg.model_dump()},
              n_spindles=sum(r["n"] for r in out.get("spindles", {}).get("per_channel", [])),
              n_slow_waves=sum(r["n"] for r in out.get("slow_waves", {}).get("per_channel", [])))
    return out
