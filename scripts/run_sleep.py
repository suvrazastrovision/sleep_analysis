"""Sleep pipeline: load -> channel QC -> staging -> architecture -> epoch QC ->
stage spectra -> spindles / slow waves / REMs -> [agreement] -> report.

Use this (not run_pipeline.py) for overnight / PSG recordings. The resting-state
pipeline's 1 Hz high-pass, 150 uV epoch rejection, ICA and average reference
would remove or distort slow waves and are not applied here.

Quick start
    python run_sleep.py --input night.edf --out results/sub-01_n1
Expert scoring (preferred when available)
    python run_sleep.py --input SC4001E0-PSG.edf --hypnogram SC4001EC-Hypnogram.edf \
        --staging both --out results/SC4001
Full control
    python run_sleep.py --config sleep.json      (--print-default-config to start one)

Exit codes: 0 ok, 1 unexpected error, 2 input/config error, 3 stopped by failed QC.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
import traceback

import numpy as np
from pydantic import ValidationError

from _common import (
    EPOCH_S,
    SLEEP_STAGES,
    LoadConfig,
    Provenance,
    SkillError,
    SleepPipelineConfig,
    load_sleep_config,
    prepare_output_dir,
    quiet_mne,
    safe_output_path,
    write_json,
)

UNS = "UNS"


def _write_csv(out, name, rows, fields=None):
    p = safe_output_path(out, name, "tables")
    rows = list(rows)
    fields = fields or (list(rows[0]) if rows else ["empty"])
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    return p


def _df_rows(df):
    return [] if df is None else df.to_dict(orient="records")


def _eog_pair(raw) -> dict[str, str]:
    """LOC/ROC channel names when two EOG channels are identifiable."""
    eog = [c for c, t in zip(raw.ch_names, raw.get_channel_types()) if t == "eog"]
    find = lambda keys: next((c for c in eog if any(k in c.upper() for k in keys)), None)  # noqa: E731
    loc, roc = find(("LOC", "E1", "EOG L", "EOGL", "LEFT")), find(("ROC", "E2", "EOG R", "EOGR", "RIGHT"))
    return {"LOC": loc, "ROC": roc} if loc and roc and loc != roc else {}


def group_features(arch: dict, spec: dict, events: dict) -> list[dict]:
    """Long table for group_statistics.py --source sleep."""
    rows = []
    add = lambda f, v, unit, level="global": rows.append(  # noqa: E731
        {"feature": f, "level": level, "unit": unit, "value": v})
    ref = arch.get("window", {}).get("start_reference", "lights-off")
    for k in ("TST_min", "SOL_min", "WASO_min", "SE_pct", "SME_pct", "SPT_min"):
        # SOL and SE are comparable between people only when the window is set by
        # lights-off; with an unknown lights-off they measure the recording set-up
        if k in ("SOL_min", "SE_pct") and ref != "lights-off":
            continue
        if arch.get(k) is not None:
            add(k, arch[k], "min" if k.endswith("_min") else "%")
    for s, v in (arch.get("stage_pct_tst") or {}).items():
        if v is not None:
            add(f"pct_tst_{s}", v, "%")
    for s, v in (arch.get("latency_from_onset_min") or {}).items():
        if v is not None:
            add(f"latency_from_onset_{s}", v, "min")
    if arch.get("n_awakenings") is not None:
        add("n_awakenings", arch["n_awakenings"], "count")
    for stage, d in spec["stages"].items():
        for b, v in (d.get("bands") or {}).items():
            add(f"abs_{b}_{stage}", v["absolute_uv2"], "uV^2")
            if v["absolute_uv2"] > 0:
                add(f"log10_abs_{b}_{stage}", float(np.log10(v["absolute_uv2"])), "log10 uV^2")
            add(f"rel_{b}_{stage}", v["relative"], "fraction")
    for kind, cols in (("spindles", ("density_per_min", "mean_frequency", "mean_amplitude", "mean_duration")),
                       ("slow_waves", ("density_per_min", "mean_ptp", "mean_slope"))):
        for r in events.get(kind, {}).get("per_channel", []):
            for c in cols:
                if r.get(c) is not None:
                    add(f"{kind}_{c}", r[c], "", r["channel"])
    if events.get("rems", {}).get("density_per_min") is not None:
        add("rems_density_per_min", events["rems"]["density_per_min"], "per min")
    return rows


def run(cfg: SleepPipelineConfig, force: bool = False) -> dict:
    import mne

    import sleep_figures as figs
    from load_data import load_recording
    from sleep_architecture import sleep_architecture
    from sleep_events import detect_events
    from sleep_qc import channel_qc, epoch_artifacts, summarise
    from sleep_report import render_sleep
    from sleep_spectral import stage_spectra
    from sleep_staging import agreement, auto_stage, pick_staging_channels, read_expert_hypnogram

    quiet_mne()
    t0 = time.time()
    prov = Provenance(cfg.model_dump())
    lc = LoadConfig(input_path=cfg.load.input_path, montage=None, keep_derivation_names=True,
                    channel_types=cfg.load.channel_types)
    raw, rec, protected = load_recording(lc, prov)
    if cfg.staging.hypnogram_path:
        from pathlib import Path
        protected.append(Path(cfg.staging.hypnogram_path).expanduser().resolve())
    out = prepare_output_dir(cfg.output_dir, protected, cfg.overwrite)
    write_json(out, "config_used.json", cfg.model_dump())
    write_json(out, "recording.json", rec)
    sf = float(raw.info["sfreq"])

    eeg = cfg.load.eeg or [c for c, t in zip(raw.ch_names, raw.get_channel_types()) if t == "eeg"]
    missing = [c for c in eeg if c not in raw.ch_names]
    if missing or not eeg:
        raise SkillError(f"EEG channels not found: {missing or 'none typed as EEG'}; available: {raw.ch_names}")
    staging_eeg = pick_staging_channels(raw, cfg.staging)["eeg"]

    # 1. channel QC -------------------------------------------------------
    chq = channel_qc(raw, eeg, cfg.qc, prov)

    # 2. staging ------------------------------------------------------------
    expert = auto = proba = None
    stage_info = {"source": cfg.staging.source}
    if cfg.staging.source in ("expert", "both"):
        expert, stage_info["expert"] = read_expert_hypnogram(raw, cfg.staging, prov)
    if cfg.staging.source in ("auto", "both"):
        auto, proba, stage_info["auto"] = auto_stage(raw, cfg.staging, prov)
    if expert is not None and auto is not None and len(expert) != len(auto):
        n = min(len(expert), len(auto))
        expert, auto, proba = expert[:n], auto[:n], proba[:n]
    labels = expert if expert is not None else auto
    stage_info["primary"] = "expert scoring" if expert is not None else "automatic, YASA"

    # 3. architecture -------------------------------------------------------
    arch = sleep_architecture(labels, cfg.tib, prov)
    window = (arch["window"]["first_epoch"], arch["window"]["end_epoch"])

    # 4. signal for spectra/events: notch + 0.3-35 Hz, no ICA, no re-reference
    sig = raw.copy().pick(eeg)
    notch = None
    if cfg.spectral.notch == "auto":
        notch = chq["line_freq"]
    elif cfg.spectral.notch != "off":
        notch = float(cfg.spectral.notch)
    if notch and notch < sf / 2:
        sig.notch_filter(np.arange(notch, sf / 2, notch), verbose="ERROR")
    h_freq = cfg.spectral.h_freq
    if h_freq >= sf / 2:
        raise SkillError(f"spectral.h_freq {h_freq} Hz must be below Nyquist ({sf / 2} Hz)")
    sig.filter(cfg.spectral.l_freq or None, h_freq, method="fir", phase="zero", fir_window="hamming",
               verbose="ERROR")
    prov.step("sleep_filter", {"l_freq": cfg.spectral.l_freq, "h_freq": h_freq, "notch_hz": notch})
    good = [c for c in eeg if c not in chq["bad_channels"]]
    if not good:
        raise SkillError("all EEG channels failed channel QC; nothing to analyse")
    x_uv = sig.get_data(picks=good) * 1e6

    # 5. epoch QC -----------------------------------------------------------
    art = epoch_artifacts(x_uv, sf, labels, cfg.qc)
    qc = summarise(chq, art, labels, window, staging_eeg, cfg.qc)
    qc["analysed_channels"] = good
    write_json(out, "sleep_qc.json", qc)

    n_ep = len(labels)
    in_win = np.zeros(n_ep, bool)
    in_win[window[0]:window[1]] = True
    usable = in_win & (labels != UNS) & ~art["artifact"]

    hyp_rows = []
    for k in range(n_ep):
        r = {"epoch": k, "onset_s": k * EPOCH_S, "stage": labels[k], "source": stage_info["primary"],
             "in_analysis_window": bool(in_win[k]), "artifact": bool(art["artifact"][k])}
        if expert is not None and auto is not None:
            r["stage_expert"], r["stage_auto"] = expert[k], auto[k]
        if proba is not None:
            r["auto_confidence"] = float(proba[k].max())
        hyp_rows.append(r)
    _write_csv(out, "hypnogram.csv", hyp_rows)
    if proba is not None:
        _write_csv(out, "hypnodensity.csv",
                   [{"epoch": k, **{f"p_{s}": float(proba[k, i]) for i, s in enumerate(SLEEP_STAGES)}}
                    for k in range(len(proba))])
    write_json(out, "sleep_staging.json", stage_info)
    write_json(out, "sleep_architecture.json", arch)
    figs.plot_hypnogram(out, cfg.report, labels, stage_info["primary"], window, proba,
                        auto if expert is not None and auto is not None else None,
                        "automatic, YASA" if expert is not None and auto is not None else None)
    summary = {"output_dir": str(out), "qc_status": qc["status"], "qc_fatal": qc["fatal"],
               "hypnogram_source": stage_info["primary"]}

    if qc["status"] == "fail" and not force:
        prov.warn("pipeline stopped after sleep QC failure (use --force to continue)")
        summary["inputs_unchanged"] = prov.verify_inputs_unchanged()
        prov.write(out)
        summary["report"] = str(render_sleep(out))
        summary["stopped_after_qc"] = True
        return summary

    # 6. stage spectra ------------------------------------------------------
    spec = stage_spectra(x_uv, good, sf, labels, usable, cfg.spectral, prov)
    _write_csv(out, "stage_band_power.csv", spec["_rows"])
    write_json(out, "stage_spectra.json", {k: v for k, v in spec.items() if not k.startswith("_")})
    if spec["_psd_by_stage"]:
        figs.plot_stage_psd(out, cfg.report, spec["_freqs"], spec["_psd_by_stage"], cfg.spectral.bands)
    i_st = good.index(staging_eeg) if staging_eeg in good else 0
    figs.plot_spectrogram(out, cfg.report, x_uv[i_st], sf, good[i_st], labels, window)

    # 7. events --------------------------------------------------------------
    eog_names = _eog_pair(raw) if cfg.rems.enabled else {}
    if cfg.rems.loc and cfg.rems.roc:
        eog_names = {"LOC": cfg.rems.loc, "ROC": cfg.rems.roc}
    eog = {}
    if eog_names:
        e = raw.copy().pick(list(eog_names.values()))
        e.filter(0.3, min(15.0, sf / 2 * 0.9), verbose="ERROR")
        for k, c in eog_names.items():
            eog[k] = e.get_data(picks=[c])[0] * 1e6
    ev = detect_events(x_uv, good, sf, labels, usable, cfg.spindles, cfg.slow_waves, cfg.rems, eog, prov)
    if "spindles" in ev:
        _write_csv(out, "spindles.csv", _df_rows(ev["spindles"]["_events"]))
    if "slow_waves" in ev:
        _write_csv(out, "slow_waves.csv", _df_rows(ev["slow_waves"]["_events"]))
    if ev.get("rems", {}).get("_events") is not None:
        _write_csv(out, "rems.csv", _df_rows(ev["rems"]["_events"]))
    write_json(out, "sleep_events.json",
               {k: ({kk: vv for kk, vv in v.items() if not kk.startswith("_")} if isinstance(v, dict) else v)
                for k, v in ev.items()})
    figs.plot_event_waveforms(out, cfg.report, ev)
    figs.plot_matrix(out, cfg.report, arch["transitions"]["counts"], "transition_matrix",
                     "Stage transitions, P(next | current) (n)", "Current stage", "Next stage")

    # 8. agreement -----------------------------------------------------------
    if expert is not None and auto is not None:
        i0, i1 = window
        agr = agreement(expert[i0:i1], auto[i0:i1])
        agr["scope"] = "analysis window, epochs scored in both hypnograms"
        write_json(out, "agreement.json", agr)
        figs.plot_matrix(out, cfg.report, agr["confusion_matrix"]["counts"], "confusion_matrix",
                         "Expert vs automatic staging, row-normalised (n)", "Expert", "Automatic")
        summary["agreement"] = {k: agr[k] for k in ("accuracy", "cohen_kappa", "n_epochs_compared")}

    _write_csv(out, "group_features.csv", group_features(arch, spec, ev), ["feature", "level", "unit", "value"])
    prov.step("runtime", seconds=round(time.time() - t0, 1))
    summary["inputs_unchanged"] = prov.verify_inputs_unchanged()
    prov.write(out)
    summary["report"] = str(render_sleep(out))
    summary["architecture"] = {k: arch.get(k) for k in ("TST_min", "SE_pct", "SOL_min", "WASO_min")}
    summary["warnings"] = prov.warnings
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", help="JSON configuration file (validated)")
    ap.add_argument("--input", help="overnight recording (EDF/BDF/FIF/BrainVision)")
    ap.add_argument("--out", help="output folder (must not be inside the data folder)")
    ap.add_argument("--hypnogram", help="expert scoring: EDF+ annotation file or CSV ('stage' column)")
    ap.add_argument("--staging", choices=["auto", "expert", "both"],
                    help="default: 'both' with --hypnogram, otherwise 'auto'")
    ap.add_argument("--eeg", nargs="+", help="EEG channels to analyse (default: all EEG)")
    ap.add_argument("--staging-eeg", help="EEG channel for automatic staging (default: C4-M1 > C3-M2 > ...)")
    ap.add_argument("--eog")
    ap.add_argument("--emg")
    ap.add_argument("--age", type=float)
    ap.add_argument("--sex", choices=["m", "f"])
    ap.add_argument("--lights-off", type=float, help="seconds from recording start")
    ap.add_argument("--lights-on", type=float, help="seconds from recording start")
    ap.add_argument("--trim-wake-min", type=float, help="without lights times: keep this much wake around sleep")
    ap.add_argument("--title")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--force", action="store_true", help="continue even if QC fails")
    ap.add_argument("--print-default-config", action="store_true")
    a = ap.parse_args(argv)
    try:
        if a.config:
            cfg = load_sleep_config(a.config)
            if a.overwrite:
                cfg.overwrite = True
        else:
            if a.print_default_config and not (a.input or a.out):
                # show every default without needing real paths
                a.input, a.out = "<recording>", "<output folder>"
            if not (a.input and a.out):
                raise SkillError("give --config, or both --input and --out")
            source = a.staging or ("both" if a.hypnogram else "auto")
            d = {"output_dir": a.out, "overwrite": a.overwrite,
                 "load": {"input_path": a.input, **({"eeg": a.eeg} if a.eeg else {})},
                 "staging": {"source": source, "hypnogram_path": a.hypnogram, "eeg_channel": a.staging_eeg,
                             "eog_channel": a.eog, "emg_channel": a.emg, "age": a.age, "sex": a.sex},
                 "tib": {"lights_off_s": a.lights_off, "lights_on_s": a.lights_on, "trim_wake_min": a.trim_wake_min}}
            if a.title:
                d["report"] = {"title": a.title}
            cfg = SleepPipelineConfig.model_validate(d)
        if a.print_default_config:
            print(json.dumps(cfg.model_dump(), indent=2))
            return 0
        summary = run(cfg, force=a.force)
    except SkillError as exc:
        print(json.dumps({"error": str(exc)}))
        return 2
    except ValidationError as exc:  # pydantic: parameter out of range, unknown key
        print(json.dumps({"error": f"invalid parameters: {exc}"}))
        return 2
    except Exception as exc:  # unexpected: report, never hide
        print(json.dumps({"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}))
        return 1
    if summary.get("inputs_unchanged") is False:
        summary["error"] = ("an input file changed during the run (see provenance.json warnings); "
                            "the results are not reproducible and must not be used")
        print(json.dumps(summary, indent=2, default=str))
        return 1
    print(json.dumps(summary, indent=2, default=str))
    return 3 if summary.get("stopped_after_qc") else 0


if __name__ == "__main__":
    sys.exit(main())
