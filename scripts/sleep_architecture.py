"""Sleep architecture from a 30-s hypnogram, with every definition explicit.

Definitions (all times in minutes; one epoch = 0.5 min). They follow the AASM
Manual (v2.6) summary statistics; see references/sleep_protocols.md.

  analysis window   lights-off -> lights-on (whole 30-s epochs inside it). If
                    lights times are unknown: the whole recording, or the
                    recording trimmed to `trim_wake_min` of wake around sleep.
  TIB               duration of the analysis window (includes unscored epochs)
  sleep onset       first epoch of any sleep stage (N1, N2, N3 or R)
  SOL               lights-off -> sleep onset
  SPT               sleep onset -> end of the last sleep epoch
  TST               number of sleep epochs x 0.5
  WASO              wake within SPT
  SE   (%)          TST / TIB x 100
  SME  (%)          TST / SPT x 100 (sleep maintenance efficiency)
  stage %           stage minutes / TST x 100 (N1, N2, N3, R)
  latency_<stage>   first epoch of that stage, measured BOTH from sleep onset
                    (AASM convention for REM latency) and from lights-off
  awakenings        number of runs of >= 1 wake epoch inside SPT
  stage shifts      consecutive scored epoch pairs whose stage differs
  transitions       counts and row-normalised probabilities of stage(t) ->
                    stage(t+1) over consecutive pairs that are both scored

Note: YASA's `sleep_statistics()['Lat_REM']` is measured from the start of the
hypnogram (lights-off), NOT from sleep onset; this module reports both,
explicitly named, so the two can never be confused.
"""
from __future__ import annotations

import math

import numpy as np

from _common import EPOCH_S, SLEEP_STAGES, Provenance, SkillError, TIBConfig

SLEEP = ("N1", "N2", "N3", "R")
UNS = "UNS"
EP_MIN = EPOCH_S / 60.0


def analysis_window(labels: np.ndarray, cfg: TIBConfig, prov: Provenance) -> tuple[int, int, str]:
    """Return [i0, i1) epoch indices of the analysis window and how it was set."""
    n = len(labels)
    if cfg.lights_off_s is not None or cfg.lights_on_s is not None:
        i0 = 0 if cfg.lights_off_s is None else math.ceil(cfg.lights_off_s / EPOCH_S - 1e-9)
        i1 = n if cfg.lights_on_s is None else min(n, math.floor(cfg.lights_on_s / EPOCH_S + 1e-9))
        how = "lights-off/lights-on (whole epochs inside the interval)"
    elif cfg.trim_wake_min is not None:
        sleep_idx = np.flatnonzero(np.isin(labels, SLEEP))
        if sleep_idx.size == 0:
            raise SkillError("no sleep epochs in the hypnogram; cannot trim around sleep")
        k = int(round(cfg.trim_wake_min / EP_MIN))
        i0, i1 = max(0, sleep_idx[0] - k), min(n, sleep_idx[-1] + 1 + k)
        how = f"trimmed to {cfg.trim_wake_min} min of wake before the first and after the last sleep epoch"
        prov.warn(f"lights-off/on unknown: analysis window {how}; TIB, SOL and SE depend on this choice")
    else:
        i0, i1 = 0, n
        how = "whole recording (lights-off/on unknown)"
        prov.warn("lights-off/on unknown: TIB is the whole recording, so SOL and SE may be "
                  "biased; give tib.lights_off_s / tib.lights_on_s")
    if i1 - i0 < 1:
        raise SkillError("the analysis window contains no complete 30-s epoch")
    return i0, i1, how


def _runs(mask: np.ndarray) -> int:
    """Number of runs of True."""
    m = mask.astype(int)
    return int(((np.diff(np.concatenate([[0], m])) == 1)).sum())


def sleep_architecture(labels: np.ndarray, cfg: TIBConfig, prov: Provenance | None = None) -> dict:
    prov = prov or Provenance()
    labels = np.asarray(labels, dtype=object)
    bad = set(labels) - set(SLEEP_STAGES) - {UNS}
    if bad:
        raise SkillError(f"unexpected hypnogram labels {sorted(map(str, bad))}")
    i0, i1, how = analysis_window(labels, cfg, prov)
    h = labels[i0:i1]
    n = len(h)
    is_sleep = np.isin(h, SLEEP)
    tib = n * EP_MIN
    res: dict = {
        "epoch_s": EPOCH_S, "window": {"first_epoch": i0, "end_epoch": i1, "start_s": i0 * EPOCH_S,
                                       "end_s": i1 * EPOCH_S, "how": how},
        "TIB_min": tib, "unscored_min": float((h == UNS).sum() * EP_MIN),
        "stage_min": {s: float((h == s).sum() * EP_MIN) for s in SLEEP_STAGES},
    }
    if not is_sleep.any():
        prov.warn("no sleep epochs in the analysis window")
        res.update(TST_min=0.0, SE_pct=0.0, SOL_min=None, SPT_min=None, WASO_min=None, SME_pct=None,
                   stage_pct_tst={s: None for s in SLEEP}, latency_from_onset_min={s: None for s in SLEEP},
                   latency_from_lights_off_min={s: None for s in SLEEP}, n_awakenings=None)
    else:
        idx = np.flatnonzero(is_sleep)
        onset, last = int(idx[0]), int(idx[-1])
        spt = h[onset:last + 1]
        tst = float(is_sleep.sum() * EP_MIN)
        spt_min = (last - onset + 1) * EP_MIN
        lat_on, lat_lo = {}, {}
        for s in SLEEP:
            k = np.flatnonzero(h == s)
            lat_on[s] = float((k[0] - onset) * EP_MIN) if k.size else None
            lat_lo[s] = float(k[0] * EP_MIN) if k.size else None
        res.update(
            TST_min=tst,
            SOL_min=float(onset * EP_MIN),
            SPT_min=float(spt_min),
            WASO_min=float((spt == "W").sum() * EP_MIN),
            SE_pct=100.0 * tst / tib,
            SME_pct=100.0 * tst / spt_min,
            stage_pct_tst={s: 100.0 * float((h == s).sum()) * EP_MIN / tst for s in SLEEP},
            latency_from_onset_min=lat_on,
            latency_from_lights_off_min=lat_lo,
            n_awakenings=_runs(spt == "W"),
        )
    pairs = [(a, b) for a, b in zip(h[:-1], h[1:]) if a != UNS and b != UNS]
    counts = np.zeros((5, 5), dtype=int)
    for a, b in pairs:
        counts[SLEEP_STAGES.index(a), SLEEP_STAGES.index(b)] += 1
    with np.errstate(invalid="ignore", divide="ignore"):
        probs = counts / counts.sum(axis=1, keepdims=True)
    res["n_stage_shifts"] = int(sum(a != b for a, b in pairs))
    res["transitions"] = {"stages": list(SLEEP_STAGES), "counts": counts.tolist(),
                          "probabilities": [[None if np.isnan(v) else float(v) for v in row] for row in probs]}
    prov.step("sleep_architecture", cfg.model_dump(), TST_min=res["TST_min"], TIB_min=tib,
              window=res["window"])
    return res
