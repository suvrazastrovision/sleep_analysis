"""Phase 4: sensor-space functional connectivity (MNE-Connectivity).

Defaults use metrics that are insensitive to zero-lag volume conduction and to
the common reference: debiased squared weighted phase-lag index
(wpli2_debiased, Vinck et al. 2011) and imaginary coherency (imcoh, Nolte et
al. 2004). Ordinary coherence/PLV are available but are inflated by volume
conduction at sensor level; report them only with that caveat.

Optional null distribution: epoch-shuffling surrogates (each channel's epoch
order permuted independently, which keeps each channel's spectrum but breaks
within-epoch coupling). Edges above the surrogate 95th percentile are marked.

CLI: python connectivity.py <clean-epo.fif> --out OUTDIR [--surrogates 200]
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
    DEFAULT_BANDS,
    ConnectivityConfig,
    Provenance,
    ReportConfig,
    SkillError,
    quiet_mne,
    safe_output_path,
    save_figure,
    write_json,
)

SURR_SEED = 7


def _con(data, sfreq, methods, fmin, fmax):
    from mne_connectivity import spectral_connectivity_epochs

    cons = spectral_connectivity_epochs(
        data, method=methods, mode="multitaper", sfreq=sfreq, fmin=fmin, fmax=fmax,
        faverage=True, mt_adaptive=False, verbose="ERROR",
    )
    cons = cons if isinstance(cons, list) else [cons]
    n = data.shape[1]
    out = {}
    for m, c in zip(methods, cons):
        dense = c.get_data(output="dense")  # (n, n, n_bands), lower triangle
        dense = np.abs(dense) if m == "imcoh" else dense
        dense = dense + np.transpose(dense, (1, 0, 2))
        idx = np.arange(n)
        dense[idx, idx, :] = np.nan
        out[m] = dense
    return out


def connectivity_analysis(epochs, cfg: ConnectivityConfig, bands=None, prov: Provenance | None = None) -> dict:
    quiet_mne()
    prov = prov or Provenance()
    bands = cfg.bands or bands or DEFAULT_BANDS
    epochs = epochs.copy().pick("eeg")
    if len(epochs) < 10:
        raise SkillError(f"connectivity needs >= 10 clean epochs (have {len(epochs)})")
    sf = epochs.info["sfreq"]
    # multitaper spectra need >= 5 cycles per epoch (MNE-Connectivity warns, but
    # quietly); record it so the report cannot present those values as reliable
    f_reliable = 5.0 / (epochs.times[-1] - epochs.times[0] + 1.0 / sf)
    low = [b.name for b in bands if b.fmin < f_reliable]
    if low:
        prov.warn(f"connectivity below {f_reliable:.2f} Hz is unreliable with "
                  f"{epochs.times[-1] - epochs.times[0] + 1.0 / sf:g}-s epochs (< 5 cycles): bands {low}; "
                  "use longer epochs for low-frequency connectivity")
    bands = [b for b in bands if b.fmax < sf / 2]
    data = epochs.get_data()
    names = epochs.ch_names
    fmin = tuple(b.fmin for b in bands)
    fmax = tuple(b.fmax for b in bands)
    mats = _con(data, sf, list(cfg.methods), fmin, fmax)

    sig = {}
    if cfg.n_surrogates:
        rng = np.random.default_rng(SURR_SEED)
        null = {m: [] for m in cfg.methods}
        for _ in range(cfg.n_surrogates):
            perm = np.stack([data[rng.permutation(len(data)), c] for c in range(data.shape[1])], axis=1)
            s = _con(perm, sf, list(cfg.methods), fmin, fmax)
            for m in cfg.methods:
                null[m].append(s[m])
        for m in cfg.methods:
            thr = np.nanpercentile(np.stack(null[m]), 95, axis=0)
            sig[m] = mats[m] > thr

    summary = {}
    for m in cfg.methods:
        summary[m] = {}
        for k, b in enumerate(bands):
            M = mats[m][:, :, k]
            entry = {"mean": float(np.nanmean(M)), "median": float(np.nanmedian(M)),
                     "node_strength": dict(zip(names, np.nanmean(M, axis=1).round(5).tolist()))}
            if m in sig:
                iu = np.triu_indices(len(names), 1)
                entry["fraction_edges_above_null95"] = float(sig[m][:, :, k][iu].mean())
            summary[m][b.name] = entry
    result = {
        "method": {"estimator": "multitaper, band-averaged", "metrics": list(cfg.methods),
                   "n_epochs": len(epochs), "n_surrogates": cfg.n_surrogates,
                   "surrogate": "independent epoch shuffling per channel" if cfg.n_surrogates else None,
                   "surrogate_seed": SURR_SEED if cfg.n_surrogates else None},
        "bands": [b.model_dump() for b in bands],
        "summary": summary,
        "_mats": mats, "_names": names, "_bands": bands, "_sig": sig,
    }
    prov.step("connectivity", cfg.model_dump(), metrics=list(cfg.methods), n_epochs=len(epochs))
    return result


def write_tables(res: dict, out_dir: Path) -> list[str]:
    paths = []
    names = res["_names"]
    for m, M in res["_mats"].items():
        for k, b in enumerate(res["_bands"]):
            p = safe_output_path(out_dir, f"connectivity_{m}_{b.name}.csv", "tables")
            with open(p, "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["", *names])
                for i, n in enumerate(names):
                    w.writerow([n, *["" if np.isnan(v) else f"{v:.5f}" for v in M[i, :, k]]])
            paths.append(str(p))
    return paths


def plot_connectivity(res: dict, out_dir: Path, rcfg: ReportConfig) -> dict:
    import matplotlib.pyplot as plt

    figs = {}
    names = res["_names"]
    for m, M in res["_mats"].items():
        nb = len(res["_bands"])
        fig, axes = plt.subplots(1, nb, figsize=(3.2 * nb, 3.4), constrained_layout=True)
        vmax = np.nanpercentile(M, 99)
        for k, (ax, b) in enumerate(zip(np.atleast_1d(axes), res["_bands"])):
            im = ax.imshow(M[:, :, k], vmin=0, vmax=vmax, cmap="viridis")
            ax.set_title(f"{b.name} ({b.fmin:g}-{b.fmax:g} Hz)", fontsize=9)
            step = max(1, len(names) // 12)
            ax.set_xticks(range(0, len(names), step), names[::step], rotation=90, fontsize=6)
            ax.set_yticks(range(0, len(names), step), names[::step], fontsize=6)
        fig.colorbar(im, ax=axes, shrink=0.8, label=m)
        figs[m] = save_figure(fig, out_dir, f"connectivity_{m}", rcfg)
    return figs


def public(res: dict) -> dict:
    return {k: v for k, v in res.items() if not k.startswith("_")}


def main(argv=None):
    import mne

    from _common import prepare_output_dir, validate_input_path

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("epochs_fif")
    ap.add_argument("--out", required=True)
    ap.add_argument("--surrogates", type=int, default=0)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args(argv)
    try:
        src = validate_input_path(a.epochs_fif)
        prov = Provenance()
        prov.add_input(src)
        out = prepare_output_dir(a.out, [src], a.overwrite)
        epochs = mne.read_epochs(src, preload=True, verbose="ERROR")
        res = connectivity_analysis(epochs, ConnectivityConfig(enabled=True, n_surrogates=a.surrogates), prov=prov)
        write_tables(res, out)
        plot_connectivity(res, out, ReportConfig())
        write_json(out, "connectivity.json", public(res))
        prov.write_verified(out)
    except (SkillError, ValidationError) as exc:  # bad input or parameters
        print(json.dumps({"error": str(exc)}))
        return 2
    except Exception as exc:  # unexpected, including a changed input: report, never hide
        print(json.dumps({"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}))
        return 1
    print(json.dumps({m: {b: v["mean"] for b, v in d.items()} for m, d in res["summary"].items()}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
