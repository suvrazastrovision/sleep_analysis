"""Format support, end-to-end runs, reproducibility and group statistics."""
import csv
import json
from pathlib import Path

import numpy as np
import pytest

from _common import LoadConfig, PipelineConfig, SkillError, load_config


# ------------------------------------------------------------------- formats
@pytest.mark.parametrize("fmt", ["edf", "fif", "vhdr"])
def test_formats_roundtrip(tmp_path, artifact_raw, fmt):
    import mne

    from load_data import load_recording

    p = tmp_path / f"rec_eeg.{fmt}" if fmt == "fif" else tmp_path / f"rec.{fmt}"
    if fmt == "fif":
        artifact_raw.save(p, verbose="ERROR")
    else:
        mne.export.export_raw(p, artifact_raw, verbose="ERROR")
    raw, info, _ = load_recording(LoadConfig(input_path=str(p)))
    assert info["channel_types"]["eeg"] == 19
    assert info["channel_types"].get("eog") == 1
    assert info["sfreq"] == 500
    assert len(info["montage"]["matched"]) == 19
    a = artifact_raw.copy().pick(["Cz"]).get_data()[0]
    b = raw.copy().pick(["Cz"]).get_data()[0]
    assert np.corrcoef(a, b)[0, 1] > 0.999


def test_edf_prefixed_names_are_cleaned(tmp_path, clean_raw):
    import mne

    from load_data import load_recording

    r = clean_raw.copy().rename_channels({c: f"EEG {c.upper()}-REF" for c in clean_raw.ch_names})
    p = tmp_path / "prefixed.edf"
    mne.export.export_raw(p, r, verbose="ERROR")
    _, info, _ = load_recording(LoadConfig(input_path=str(p)))
    assert "Fp1" in info["eeg_channels"] and len(info["montage"]["matched"]) == 19


def _sleep_edf_like(tmp_path):
    """EDF with the exact channel names of a Sleep-EDF Expanded SC recording."""
    import mne

    names = ["EEG Fpz-Cz", "EEG Pz-Oz", "EOG horizontal", "Resp oro-nasal", "EMG submental", "Temp rectal",
             "Event marker"]
    sf = 100.0
    rng = np.random.default_rng(0)
    data = rng.normal(0, 20e-6, (len(names), int(sf * 120)))
    raw = mne.io.RawArray(data, mne.create_info(names, sf, "eeg"), verbose="ERROR")
    p = tmp_path / "SC4001E0-PSG.edf"
    mne.export.export_raw(p, raw, verbose="ERROR")
    return p


def test_sleep_edf_channel_types_survive_name_cleaning(tmp_path):
    from load_data import load_recording

    p = _sleep_edf_like(tmp_path)
    raw, info, _ = load_recording(LoadConfig(input_path=str(p), montage=None))
    types = dict(zip(raw.ch_names, raw.get_channel_types()))
    assert types["horizontal"] == "eog"  # was 'eeg' before the fix
    assert types["submental"] == "emg"
    assert types["Resp oro-nasal"] == "misc" and types["Temp rectal"] == "misc"
    assert types["Event marker"] == "stim"
    assert info["channel_types"] == {"eeg": 2, "emg": 1, "eog": 1, "misc": 2, "stim": 1}


def test_derivation_names_kept_for_sleep_montages(tmp_path):
    from _common import Provenance
    from load_data import load_recording

    p = _sleep_edf_like(tmp_path)
    raw, _, _ = load_recording(LoadConfig(input_path=str(p), montage=None, keep_derivation_names=True))
    assert "Fpz-Cz" in raw.ch_names and "Pz-Oz" in raw.ch_names  # was 'Fpz' before the fix
    # default mode still strips the reference, but never silently
    prov = Provenance()
    raw, _, _ = load_recording(LoadConfig(input_path=str(p), montage=None), prov)
    assert "Fpz" in raw.ch_names
    assert any("reference electrode removed" in w for w in prov.warnings)


def test_bids_loading(tmp_path, clean_raw):
    from mne_bids import BIDSPath, write_raw_bids

    from load_data import load_recording

    raw = clean_raw.copy()
    raw.info["line_freq"] = 50
    root = tmp_path / "bids"
    bp = BIDSPath(subject="01", task="rest", root=root, datatype="eeg")
    write_raw_bids(raw, bp, format="EDF", allow_preload=True, verbose="ERROR")
    _, info, protected = load_recording(LoadConfig(bids={"root": str(root), "subject": "01", "task": "rest"}))
    assert info["channel_types"]["eeg"] == 19
    assert protected == [root.resolve()]
    with pytest.raises(SkillError):
        load_recording(LoadConfig(bids={"root": str(tmp_path), "subject": "01"}))


# ---------------------------------------------------------------- end to end
def test_pipeline_end_to_end(tmp_path, edf_file):
    from run_pipeline import main

    out = tmp_path / "res"
    code = main(["--input", str(edf_file), "--out", str(out), "--connectivity", "--title", "Test"])
    assert code == 0
    for f in ["report.html", "provenance.json", "config_used.json", "qc.json", "spectral.json",
              "connectivity.json", "findings.json", "tables/band_power.csv", "figures/psd.png",
              "figures/psd.pdf", "figures/band_topomaps_relative.png", "derivatives/clean-epo.fif"]:
        assert (out / f).is_file(), f
    html = (out / "report.html").read_text()
    assert "Key findings" in html and "data:image/png;base64" in html and "$" not in html.split("<style>")[0]
    fnd = json.loads((out / "findings.json").read_text())
    assert any("alpha" in f for f in fnd["findings"])
    # config_used.json is valid input for an exact re-run
    cfg = json.loads((out / "config_used.json").read_text())
    cfg["output_dir"] = str(tmp_path / "rerun")
    (tmp_path / "rerun.json").write_text(json.dumps(cfg))
    assert main(["--config", str(tmp_path / "rerun.json")]) == 0
    a = (out / "tables" / "band_power.csv").read_text()
    b = (tmp_path / "rerun" / "tables" / "band_power.csv").read_text()
    assert a == b, "re-running with config_used.json must reproduce results exactly"


def test_pipeline_stops_on_failed_qc(tmp_path):
    import mne

    from run_pipeline import main
    from synthetic_eeg import make_raw

    raw = make_raw(seed=5, duration=90)
    raw._data[:8] = 1e-10
    p = tmp_path / "data" / "bad.fif"
    p.parent.mkdir()
    raw.save(p.with_name("bad_eeg.fif"), verbose="ERROR")
    out = tmp_path / "o"
    assert main(["--input", str(p.with_name("bad_eeg.fif")), "--out", str(out)]) == 3
    assert (out / "report.html").is_file() and not (out / "spectral.json").exists()


def test_cli_reports_errors_as_json(tmp_path, capsys):
    from run_pipeline import main

    assert main(["--input", str(tmp_path / "nope.edf"), "--out", str(tmp_path / "o")]) == 2
    assert "error" in json.loads(capsys.readouterr().out)


# ---------------------------------------------------------------- statistics
def _fake_result(d: Path, alpha_shift: float, rng):
    (d / "tables").mkdir(parents=True)
    with open(d / "tables" / "band_power.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["channel", "region", "band", "fmin_hz", "fmax_hz", "absolute_uv2", "log10_absolute", "relative"])
        for ch, reg in [("O1", "occipital"), ("O2", "occipital"), ("Fz", "frontal"), ("F3", "frontal")]:
            for band in ["theta", "alpha", "beta"]:
                v = 1.0 + rng.normal(0, 0.15) + (alpha_shift if band == "alpha" and reg == "occipital" else 0)
                w.writerow([ch, reg, band, 0, 0, 10 ** v, v, 0.2])


def _study(tmp_path, seed, shift):
    from group_statistics import StatsConfig, read_manifest, run_stats

    rng = np.random.default_rng(seed)
    rows = [["subject", "group", "result_dir"]]
    for g, sh in [("control", 0.0), ("patient", shift)]:
        for s in range(12):
            d = tmp_path / f"s{seed}" / f"{g}{s}"
            _fake_result(d, sh, rng)
            rows.append([f"{g}{s}", g, str(d)])
    man = tmp_path / f"manifest{seed}.csv"
    with open(man, "w", newline="") as fh:
        csv.writer(fh).writerows(rows)
    return run_stats(read_manifest(man), StatsConfig())


def test_group_statistics_power_and_calibration(tmp_path):
    from group_statistics import correct

    res = _study(tmp_path, 1, -0.5)
    sig = {(r["band"], r["unit"]) for r in res["results"] if r["significant"]}
    assert ("alpha", "occipital") in sig
    # calibration: under the null, per-test false-positive rate stays <= alpha
    fp = [r["significant"] for k in range(30) for r in _study(tmp_path, 100 + k, 0.0)["results"]]
    assert np.mean(fp) <= 0.05
    r = next(r for r in res["results"] if (r["band"], r["unit"]) == ("alpha", "occipital"))
    assert r["effect_size"] > 1.5 and r["effect_size_ci95"][0] > 0

    p = np.array([0.01, 0.04, 0.03, 0.2])
    assert np.all(correct(p, "fdr_bh") >= p) and np.all(correct(p, "holm") >= correct(p, "fdr_bh") - 1e-12)
    assert np.allclose(correct(p, "bonferroni"), np.minimum(p * 4, 1))
