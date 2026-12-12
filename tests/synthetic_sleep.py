"""Synthetic overnight-style EEG with known ground truth (all returned in volts).

Per 30-s epoch, depending on the stage label:
  background   1/f noise, SD by stage (uV): W 10, N1 12, N2 15, N3 15, R 12
  W            + 10 Hz alpha, 8 uV amplitude
  N2           + spindles: 13 Hz, 1.0 s, Hann envelope, 35 uV peak, one every
                 10 s at t = 3, 13, 23 s within the epoch (times returned)
  N3           + slow waves: continuous 0.8 Hz sine, 75 uV amplitude
                 (150 uV peak-to-peak); number of full cycles returned
  R            + 6 Hz theta, 5 uV amplitude (low-amplitude mixed frequency)
Two EEG channels share the planted events with independent backgrounds.
"""
from __future__ import annotations

import numpy as np

from synthetic_eeg import pink

BG_UV = {"W": 10.0, "N1": 12.0, "N2": 15.0, "N3": 15.0, "R": 12.0}
SPINDLE_T = (3.0, 13.0, 23.0)
SPINDLE_HZ, SPINDLE_DUR, SPINDLE_UV = 13.0, 1.0, 35.0
SW_HZ, SW_UV = 0.8, 75.0


def make_sleep(labels, sf=100.0, ch=("C4-M1", "C3-M2"), seed=0, spindles=True, slow_waves=True):
    rng = np.random.default_rng(seed)
    spe = int(30 * sf)
    n = spe * len(labels)
    t_ep = np.arange(spe) / sf
    x = np.zeros((len(ch), n))
    spindle_onsets, n_sw_cycles = [], 0
    for k, s in enumerate(labels):
        sl = slice(k * spe, (k + 1) * spe)
        x[:, sl] = BG_UV[s] * pink(rng, spe, len(ch))
        if s == "W":
            x[:, sl] += 8.0 * np.sin(2 * np.pi * 10.0 * t_ep + rng.uniform(0, 2 * np.pi))
        elif s == "R":
            x[:, sl] += 5.0 * np.sin(2 * np.pi * 6.0 * t_ep + rng.uniform(0, 2 * np.pi))
        elif s == "N2" and spindles:
            m = int(SPINDLE_DUR * sf)
            env = np.hanning(m)
            for t0 in SPINDLE_T:
                i = int(t0 * sf)
                x[:, sl][:, i:i + m] += SPINDLE_UV * env * np.sin(2 * np.pi * SPINDLE_HZ * np.arange(m) / sf)
                spindle_onsets.append(k * 30 + t0)
        elif s == "N3" and slow_waves:
            x[:, sl] += SW_UV * np.sin(2 * np.pi * SW_HZ * t_ep)
            n_sw_cycles += int(30 * SW_HZ)
    return x * 1e-6, {"spindle_onsets_s": spindle_onsets, "n_sw_cycles": n_sw_cycles,
                      "ch_names": list(ch), "sfreq": sf}
