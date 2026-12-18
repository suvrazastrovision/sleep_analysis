"""Sleep extension: hypnogram import, architecture definitions, agreement.

Every expected value below is computed by hand from the hypnogram, not taken
from the code under test.
"""
import numpy as np
import pytest

from _common import SkillError, SleepPipelineConfig, TIBConfig

# 34 epochs = 17 min. Epoch index: W 0-3 | N1 4-5 | N2 6-15 | N3 16-21 | R 22-25 | W 26-27 | N2 28-31 | W 32-33
HYP = ["W"] * 4 + ["N1"] * 2 + ["N2"] * 10 + ["N3"] * 6 + ["R"] * 4 + ["W"] * 2 + ["N2"] * 4 + ["W"] * 2


def _arch(labels, **tib):
    from sleep_architecture import sleep_architecture

    return sleep_architecture(np.array(labels, dtype=object), TIBConfig(**tib))


def test_architecture_exact_values():
    a = _arch(HYP)
    assert a["TIB_min"] == 17.0
    assert a["SOL_min"] == 2.0  # 4 wake epochs before sleep onset
    assert a["SPT_min"] == 14.0  # epochs 4..31
    assert a["TST_min"] == 13.0  # 26 sleep epochs
    assert a["WASO_min"] == 1.0  # epochs 26-27
    assert a["SE_pct"] == pytest.approx(100 * 13 / 17)
    assert a["SME_pct"] == pytest.approx(100 * 13 / 14)
    assert a["stage_min"] == {"W": 4.0, "N1": 1.0, "N2": 7.0, "N3": 3.0, "R": 2.0}
    assert a["stage_pct_tst"] == pytest.approx({"N1": 100 / 13, "N2": 700 / 13, "N3": 300 / 13, "R": 200 / 13})
    # REM: epoch 22 -> 9 min after sleep onset (epoch 4), 11 min after lights-off
    assert a["latency_from_onset_min"] == {"N1": 0.0, "N2": 1.0, "N3": 6.0, "R": 9.0}
    assert a["latency_from_window_start_min"]["R"] == 11.0
    assert a["n_awakenings"] == 1
    assert a["n_stage_shifts"] == 7
    c = np.array(a["transitions"]["counts"])
    assert c.sum() == 33 and c[3, 4] == 1 and c[2, 2] == 9 + 3  # N3->R once; N2->N2 9+3 times


def test_architecture_agrees_with_yasa_where_definitions_coincide():
    yasa = pytest.importorskip("yasa")
    a = _arch(HYP)
    y = yasa.Hypnogram([{"W": "WAKE", "R": "REM"}.get(s, s) for s in HYP], n_stages=5, freq="30s").sleep_statistics()
    for ours, theirs in [("TIB_min", "TIB"), ("SPT_min", "SPT"), ("WASO_min", "WASO"), ("TST_min", "TST"),
                         ("SOL_min", "SOL")]:
        assert a[ours] == pytest.approx(float(y[theirs]))
    assert a["SE_pct"] == pytest.approx(float(y["SE"]), abs=1e-3)
    assert a["SME_pct"] == pytest.approx(float(y["SME"]), abs=1e-3)
    # YASA's Lat_REM is from lights-off, not from sleep onset
    assert a["latency_from_window_start_min"]["R"] == pytest.approx(float(y["Lat_REM"]))
    assert a["latency_from_onset_min"]["R"] != pytest.approx(float(y["Lat_REM"]))


def test_unscored_epochs_stay_in_tib_but_out_of_stage_totals():
    h = list(HYP)
    h[10] = h[11] = "UNS"  # two N2 epochs become unscored
    a = _arch(h)
    assert a["TIB_min"] == 17.0 and a["unscored_min"] == 1.0
    assert a["TST_min"] == 12.0 and a["stage_min"]["N2"] == 6.0
    assert sum(a["stage_pct_tst"].values()) == pytest.approx(100.0)
    assert np.array(a["transitions"]["counts"]).sum() == 33 - 3  # pairs touching UNS dropped


def test_lights_window_and_trimming():
    a = _arch(HYP, lights_off_s=60.0, lights_on_s=960.0)  # epochs 2..31
    assert a["TIB_min"] == 15.0 and a["SOL_min"] == 1.0 and a["TST_min"] == 13.0
    a = _arch(["W"] * 100 + HYP + ["W"] * 100, trim_wake_min=1.0)  # keep 2 wake epochs either side
    # with a trimmed window SOL and SE would only echo the trim, so they are null
    assert a["TIB_min"] == 16.0 and a["TST_min"] == 13.0  # SPT 14 min + 2 x 1 min of wake
    assert a["SOL_min"] is None and a["SE_pct"] is None
    assert a["latency_from_window_start_min"]["R"] is None and a["latency_from_onset_min"]["R"] == 9.0
    assert a["window"]["start_reference"].startswith("trimmed")
    a = _arch(HYP, lights_off_s=45.0)  # partial epoch excluded: starts at epoch 2
    assert a["window"]["first_epoch"] == 2


def test_no_sleep_is_reported_not_crashed():
    a = _arch(["W"] * 20)
    assert a["TST_min"] == 0.0 and a["SOL_min"] is None and a["latency_from_onset_min"]["R"] is None


# ----------------------------------------------------------- hypnogram import
def test_rk_annotations_map_to_aasm():
    from sleep_staging import UNS, hypnogram_from_annotations

    on = [0, 60, 90, 120, 150, 180]
    du = [60, 30, 30, 30, 30, 30]
    de = ["Sleep stage W", "Sleep stage 1", "Sleep stage 3", "Sleep stage 4", "Sleep stage ?", "Sleep stage R"]
    labels, info = hypnogram_from_annotations(on, du, de, n_epochs=8)
    assert list(labels) == ["W", "W", "N1", "N3", "N3", UNS, "R", UNS]  # last epoch not scored
    assert info["rk_s3_s4_epochs_mapped_to_n3"] == 2


def test_misaligned_or_ambiguous_scoring_is_refused(tmp_path):
    from sleep_staging import hypnogram_from_annotations, hypnogram_from_csv

    with pytest.raises(SkillError, match="not aligned"):
        hypnogram_from_annotations([15], [30], ["Sleep stage W"], n_epochs=4)
    p = tmp_path / "h.csv"
    p.write_text("stage\nW\n2\n")
    with pytest.raises(SkillError, match="ambiguous"):
        hypnogram_from_csv(p, n_epochs=4)
    p.write_text("stage\nW\nN2\nREM\nS4\n")
    labels, _ = hypnogram_from_csv(p, n_epochs=6)
    assert list(labels[:4]) == ["W", "N2", "R", "N3"]


def test_agreement_metrics():
    from sleep_staging import agreement

    ref = np.array(HYP, dtype=object)
    assert agreement(ref, ref)["cohen_kappa"] == pytest.approx(1.0)
    pred = ref.copy()
    pred[6:16] = "N3"  # 10 N2 epochs mis-scored as N3
    a = agreement(ref, pred)
    assert a["n_epochs_compared"] == 34
    assert a["accuracy"] == pytest.approx(24 / 34)
    assert a["confusion_matrix"]["counts"][2][3] == 10


# ------------------------------------------------- signals with ground truth
NIGHT = np.array(["W"] * 4 + ["N1"] * 2 + ["N2"] * 20 + ["N3"] * 20 + ["R"] * 10 + ["W"] * 2, dtype=object)


@pytest.fixture(scope="module")
def night():
    import mne

    from synthetic_sleep import make_sleep

    cfg = SleepPipelineConfig.model_validate({"output_dir": "x", "load": {"input_path": "y.edf"}})
    x, gt = make_sleep(NIGHT, seed=5)
    filt = mne.filter.filter_data(x, gt["sfreq"], cfg.spectral.l_freq, cfg.spectral.h_freq, verbose="ERROR") * 1e6
    return cfg, filt, gt


def test_genuine_slow_waves_are_not_rejected_but_bursts_are(night):
    from sleep_qc import epoch_artifacts

    cfg, filt, gt = night
    art = epoch_artifacts(filt, gt["sfreq"], NIGHT, cfg.qc)["artifact"]
    assert not art[NIGHT == "N3"].any()  # 150 uV p-p slow waves are physiology, not artifact
    assert not art.any()
    burst = filt.copy()
    k = 10  # an N2 epoch
    burst[0, int(k * 30 * gt["sfreq"]): int((k + 1) * 30 * gt["sfreq"])] *= 20
    art = epoch_artifacts(burst, gt["sfreq"], NIGHT, cfg.qc)["artifact"]
    assert art[k] and art.sum() == 1


def test_stage_spectra_recover_planted_power(night):
    from sleep_spectral import stage_spectra

    cfg, filt, gt = night
    s = stage_spectra(filt, gt["ch_names"], gt["sfreq"], NIGHT, np.ones(len(NIGHT), bool), cfg.spectral)["stages"]
    assert s["N2"]["bands"]["sigma"]["absolute_uv2"] > 3 * s["R"]["bands"]["sigma"]["absolute_uv2"]
    # 0.8 Hz sine of amplitude A carries A^2/2 = 2812.5 uV^2; N3 and N2 share the same background
    sw = lambda st: st["bands"]["so"]["absolute_uv2"] + st["bands"]["delta"]["absolute_uv2"]  # noqa: E731
    assert sw(s["N3"]) - sw(s["N2"]) == pytest.approx(75.0 ** 2 / 2, rel=0.10)
    lo, hi = s["N3"]["bands"]["so"]["absolute_ci95"]
    assert lo <= s["N3"]["bands"]["so"]["absolute_uv2"] <= hi
    assert not s["N1"]["estimable"]  # 2 epochs < min_epochs_per_stage


def test_spindles_and_slow_waves_detected(night):
    from sleep_events import detect_events

    cfg, filt, gt = night
    ev = detect_events(filt, gt["ch_names"], gt["sfreq"], NIGHT, np.ones(len(NIGHT), bool),
                       cfg.spindles, cfg.slow_waves, cfg.rems, {})
    sp = ev["spindles"]["_events"]
    centres = np.array(gt["spindle_onsets_s"]) + 0.5
    for ch in gt["ch_names"]:
        peaks = sp[sp.Channel == ch].Peak.to_numpy()
        hit = [np.min(np.abs(peaks - c)) < 0.2 for c in centres]
        recall = np.mean(hit)
        precision = np.mean([np.min(np.abs(centres - p)) < 0.2 for p in peaks])
        assert recall >= 0.9 and precision >= 0.9, (ch, recall, precision)
    row = ev["spindles"]["per_channel"][0]
    assert row["mean_frequency"] == pytest.approx(13.0, abs=0.3)
    assert row["searched_min"] == 20.0  # N2 (10 min) + N3 (10 min)
    for r in ev["slow_waves"]["per_channel"]:
        assert r["n"] == pytest.approx(gt["n_sw_cycles"], rel=0.10)
        assert r["mean_ptp"] == pytest.approx(150.0, rel=0.10)
    assert "skipped" in ev["rems"]  # no LOC/ROC given


def test_artifact_epochs_are_excluded_from_event_search(night):
    from sleep_events import detect_events

    cfg, filt, gt = night
    usable = np.ones(len(NIGHT), bool)
    usable[NIGHT == "N2"] = False
    ev = detect_events(filt, gt["ch_names"], gt["sfreq"], NIGHT, usable, cfg.spindles, cfg.slow_waves, cfg.rems, {})
    sp = ev["spindles"]["_events"]
    assert ev["spindles"]["searched_min"] == 10.0
    assert sp is None or not ((sp.Start > 6 * 30) & (sp.Start < 26 * 30)).any()


# --------------------------------------------------------------- end to end
def _night_edf(tmp_path, seed=5):
    import mne

    from synthetic_sleep import make_sleep

    x, gt = make_sleep(NIGHT, ch=("EEG Fpz-Cz", "EEG Pz-Oz"), seed=seed)
    rng = np.random.default_rng(seed)
    eog = 20e-6 * rng.standard_normal(x.shape[1])
    raw = mne.io.RawArray(np.vstack([x, eog]), mne.create_info([*gt["ch_names"], "EOG horizontal"],
                                                               gt["sfreq"], "eeg"), verbose="ERROR")
    d = tmp_path / "data"
    d.mkdir()
    p = d / "night-PSG.edf"
    mne.export.export_raw(p, raw, verbose="ERROR")
    h = d / "night-scoring.csv"
    h.write_text("stage\n" + "\n".join(NIGHT) + "\n")
    return p, h


def _run(tmp_path, p, h, out_name="out", **over):
    import json

    from run_sleep import main

    cfg = {"output_dir": str(tmp_path / out_name), "load": {"input_path": str(p)},
           "staging": {"source": "both", "hypnogram_path": str(h)},
           "qc": {"min_duration_h": 0.25}, "report": {"figure_formats": ["png"], "figure_dpi": 72}, **over}
    c = tmp_path / f"{out_name}.json"
    c.write_text(json.dumps(cfg))
    return main(["--config", str(c)]), tmp_path / out_name


def test_sleep_pipeline_end_to_end(tmp_path):
    import json

    p, h = _night_edf(tmp_path)
    code, out = _run(tmp_path, p, h)
    assert code == 0
    for f in ["report.html", "findings.json", "sleep_qc.json", "sleep_architecture.json", "stage_spectra.json",
              "sleep_events.json", "agreement.json", "provenance.json", "config_used.json",
              "tables/hypnogram.csv", "tables/hypnodensity.csv", "tables/stage_band_power.csv",
              "tables/spindles.csv", "tables/slow_waves.csv", "tables/group_features.csv",
              "figures/hypnogram.png", "figures/spectrogram.png", "figures/stage_psd.png",
              "figures/event_waveforms.png", "figures/confusion_matrix.png"]:
        assert (out / f).is_file(), f
    arch = json.loads((out / "sleep_architecture.json").read_text())
    # expert scoring used: onset epoch 4, first REM epoch 4+2+20+20 = 46 -> 21 min
    assert arch["TST_min"] == 26.0 and arch["latency_from_onset_min"]["R"] == 21.0
    prov = json.loads((out / "provenance.json").read_text())
    assert any(s["step"] == "verify_inputs_unchanged" and s["outcome"]["inputs_unchanged"] for s in prov["steps"])
    assert len(prov["inputs"]) == 2  # recording + hypnogram hashed
    rec = json.loads((out / "recording.json").read_text())
    assert rec["eeg_channels"] == ["Fpz-Cz", "Pz-Oz"] and rec["channel_types"]["eog"] == 1
    text = (out / "findings.json").read_text().lower()
    for word in ("diagnos", "abnormal", "apnea", "apnoea", "narcolepsy", "insomnia"):
        assert word not in json.loads(text)["findings"].__str__(), word


def test_sleep_pipeline_is_reproducible(tmp_path):
    p, h = _night_edf(tmp_path)
    assert _run(tmp_path, p, h, "a")[0] == 0
    assert _run(tmp_path, p, h, "b")[0] == 0
    for f in ("stage_band_power.csv", "spindles.csv", "slow_waves.csv", "hypnogram.csv", "group_features.csv"):
        assert (tmp_path / "a" / "tables" / f).read_bytes() == (tmp_path / "b" / "tables" / f).read_bytes(), f


def test_sleep_pipeline_stops_on_failed_qc(tmp_path):
    p, h = _night_edf(tmp_path)
    code, out = _run(tmp_path, p, h, qc={"min_duration_h": 6.0})
    assert code == 3
    assert (out / "report.html").is_file() and not (out / "stage_spectra.json").exists()


# ------------------------------------------------------------- group stats
def test_group_statistics_on_sleep_features(tmp_path):
    import csv
    import json

    from group_statistics import main

    rng = np.random.default_rng(1)
    man = [["subject", "group", "result_dir"]]
    for g, shift in (("A", 0.0), ("B", 1.5)):
        for i in range(12):
            d = tmp_path / "res" / f"{g}{i}"
            (d / "tables").mkdir(parents=True)
            rows = [("spindles_density_per_min", "C4-M1", 3.0 + shift + 0.5 * rng.standard_normal()),
                    ("spindles_density_per_min", "C3-M2", 3.0 + shift + 0.5 * rng.standard_normal()),
                    ("pct_tst_R", "global", 20.0 + 3.0 * rng.standard_normal()),
                    ("SE_pct", "global", 85.0 + 3.0 * rng.standard_normal())]
            with open(d / "tables" / "group_features.csv", "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["feature", "level", "unit", "value"])
                w.writerows([(f, lv, "", v) for f, lv, v in rows])
            man.append([f"{g}{i}", g, str(d)])
    m = tmp_path / "manifest.csv"
    with open(m, "w", newline="") as fh:
        csv.writer(fh).writerows(man)
    out = tmp_path / "stats"
    assert main([str(m), "--out", str(out), "--source", "sleep",
                 "--features", "spindles_density_per_min", "pct_tst_R"]) == 0
    res = json.loads((out / "group_statistics.json").read_text())
    assert res["design"]["n_tests"] == 2  # family = the two pre-specified features only
    by = {r["feature"]: r for r in res["results"]}
    assert by["spindles_density_per_min"]["significant"] and by["spindles_density_per_min"]["effect_size"] < 0
    assert by["spindles_density_per_min"]["n_A"] == 12
    assert main([str(m), "--out", str(tmp_path / "s2"), "--source", "sleep", "--features", "pct_tst_REM"]) == 2


# --------------------------------------------------------------- config rules
def test_sleep_config_rejects_settings_that_destroy_the_signal():
    base = {"output_dir": "x", "load": {"input_path": "y.edf"}}
    with pytest.raises(ValueError, match="remove slow waves"):  # SO band ok, SW band (0.3 Hz) not
        SleepPipelineConfig.model_validate({**base, "spectral": {"l_freq": 0.5}})
    with pytest.raises(ValueError, match="pass-band"):  # a 1 Hz high-pass would cut the SO band
        SleepPipelineConfig.model_validate({**base, "spectral": {"l_freq": 1.0}})
    with pytest.raises(ValueError):
        SleepPipelineConfig.model_validate({**base, "spindles": {"freq_hz": [11, 20]}})
    with pytest.raises(ValueError):
        SleepPipelineConfig.model_validate({**base, "unknown_key": 1})
    assert SleepPipelineConfig.model_validate(base).spectral.l_freq == 0.3


# ------------------------------------------------- regressions from the audit
def test_short_n3_is_not_flagged_against_the_whole_night():
    """A stage with < 10 epochs used to be compared with the whole night, so every
    epoch of a short N3 (large slow waves) was flagged as artifact."""
    import mne

    from sleep_qc import epoch_artifacts
    from synthetic_sleep import make_sleep

    labels = np.array(["W"] * 20 + ["N2"] * 120 + ["N3"] * 8 + ["R"] * 40, dtype=object)
    cfg = SleepPipelineConfig.model_validate({"output_dir": "x", "load": {"input_path": "y.edf"}})
    x, gt = make_sleep(labels, seed=3)
    filt = mne.filter.filter_data(x, gt["sfreq"], 0.3, 35.0, verbose="ERROR") * 1e6
    res = epoch_artifacts(filt, gt["sfreq"], labels, cfg.qc)
    assert not res["artifact"][labels == "N3"].any()
    assert res["reference_per_stage"] == {"W": "W", "N2": "N2", "N3": "N3", "R": "R"}
    few = labels.copy()
    few[140:144] = "N1"  # 4 epochs: too few for a reference of their own
    res = epoch_artifacts(filt, gt["sfreq"], few, cfg.qc)
    assert res["reference_per_stage"]["N1"].startswith("none")
    assert not res["artifact"][140:144].any()


def test_scoring_outside_the_recording_is_clipped_and_overlaps_refused():
    from _common import Provenance
    from sleep_staging import hypnogram_from_annotations

    prov = Provenance()
    # 2 epochs of wake scored BEFORE the recording starts, then N2 from t = 0
    labels, info = hypnogram_from_annotations([-60.0, 0.0], [60.0, 120.0], ["Sleep stage W", "Sleep stage 2"],
                                              6, prov)
    assert list(labels) == ["N2", "N2", "N2", "N2", "UNS", "UNS"]  # nothing wrapped to the end
    assert info["scored_epochs_before_recording"] == 2
    assert any("before the start" in w for w in prov.warnings)
    labels, info = hypnogram_from_annotations([0.0], [240.0], ["Sleep stage W"], 4)
    assert info["scored_epochs_after_recording"] == 4
    with pytest.raises(SkillError, match="overlaps"):
        hypnogram_from_annotations([0.0, 30.0], [90.0, 30.0], ["Sleep stage W", "Sleep stage 2"], 4)


def test_csv_hypnogram_with_excel_bom_and_short_length(tmp_path):
    from _common import Provenance
    from sleep_staging import hypnogram_from_csv

    p = tmp_path / "h.csv"
    p.write_bytes("\ufeffstage\nW\nN2\n".encode("utf-8"))
    prov = Provenance()
    labels, _ = hypnogram_from_csv(p, n_epochs=4, prov=prov)
    assert list(labels) == ["W", "N2", "UNS", "UNS"]
    assert any("unscored" in w for w in prov.warnings)


def test_awakenings_are_not_split_by_unscored_epochs():
    a = _arch(["W", "N2", "N2", "W", "UNS", "W", "N2", "N2", "W"])
    assert a["n_awakenings"] == 1


def test_lights_on_after_the_recording_is_reported():
    from _common import Provenance
    from sleep_architecture import sleep_architecture

    prov = Provenance()
    a = sleep_architecture(np.array(HYP, dtype=object), TIBConfig(lights_off_s=0.0, lights_on_s=10_000.0), prov)
    assert a["TIB_min"] == 17.0
    assert any("after the end" in w for w in prov.warnings)


def test_partial_demographics_and_impossible_bands_are_refused():
    base = {"output_dir": "x", "load": {"input_path": "y.edf"}}
    with pytest.raises(ValueError, match="age and sex"):
        SleepPipelineConfig.model_validate({**base, "staging": {"age": 30}})
    with pytest.raises(ValueError, match="swa_band"):
        SleepPipelineConfig.model_validate({**base, "spectral": {"swa_band": [0.1, 4.5]}})


def test_rapid_eye_movements_detected_on_planted_saccades():
    """Two EOG channels with anti-phase 0.5-s deflections (120 uV), 3 per REM epoch."""
    from _common import REMConfig, SlowWaveConfig, SpindleConfig
    from sleep_events import detect_events

    sf = 100.0
    labels = np.array(["W"] * 4 + ["N2"] * 10 + ["R"] * 20 + ["W"] * 2, dtype=object)
    n = int(30 * sf) * len(labels)
    rng = np.random.default_rng(1)
    loc, roc = 5 * rng.standard_normal(n), 5 * rng.standard_normal(n)
    m = int(0.5 * sf)
    bump = np.sin(np.pi * np.arange(m) / m)
    centres = []
    for k in np.flatnonzero(labels == "R"):
        for t0 in (5.0, 15.0, 25.0):
            i = int((k * 30 + t0) * sf)
            loc[i:i + m] += 120 * bump
            roc[i:i + m] -= 120 * bump
            centres.append(k * 30 + t0 + 0.25)
    # one planted deflection in N2 must NOT be counted (REM detection is restricted to R)
    i = int((6 * 30 + 10) * sf)
    loc[i:i + m] += 120 * bump
    roc[i:i + m] -= 120 * bump
    ev = detect_events(rng.standard_normal((1, n)), ["C4-M1"], sf, labels, np.ones(len(labels), bool),
                       SpindleConfig(enabled=False), SlowWaveConfig(enabled=False), REMConfig(),
                       {"LOC": loc, "ROC": roc})
    r = ev["rems"]
    assert r["searched_min"] == 10.0
    peaks = r["_events"].Peak.to_numpy()
    centres = np.array(centres)
    assert np.mean([np.min(np.abs(peaks - c)) < 0.3 for c in centres]) >= 0.9  # recall
    assert np.mean([np.min(np.abs(centres - p)) < 0.3 for p in peaks]) >= 0.9  # precision
    assert r["density_per_min"] == pytest.approx(6.0, rel=0.1)


def test_confidence_is_high_on_pure_noise():
    """Backs the documented warning 'confidence is not accuracy': on 6 h of
    white noise (no sleep at all) the classifier is still confident."""
    import mne

    from _common import Provenance, StagingConfig
    from sleep_staging import auto_stage

    rng = np.random.default_rng(0)
    sf, n = 100.0, int(6 * 3600 * 100)
    raw = mne.io.RawArray(20e-6 * rng.standard_normal((2, n)),
                          mne.create_info(["C4-M1", "EOG"], sf, ["eeg", "eog"]), verbose="ERROR")
    _, _, info = auto_stage(raw, StagingConfig(), Provenance())
    assert info["median_confidence"] > 0.7  # 0.80 with this seed
