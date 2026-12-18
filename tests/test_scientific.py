"""Scientific validation against signals with analytically known answers."""
import numpy as np
import pytest

from _common import PreprocessConfig, QCConfig, SpectralConfig
from spectral_analysis import integrate_band, region_of, spectral_analysis
from synthetic_eeg import CH


def _epochs_from(data_uv, sfreq, names=CH, length=2.0):
    import mne

    from _common import get_montage

    info = mne.create_info(list(names), sfreq, "eeg")
    raw = mne.io.RawArray(data_uv * 1e-6, info, verbose="ERROR")
    raw.set_montage(get_montage("standard_1020"))
    return mne.make_fixed_length_epochs(raw, duration=length, preload=True, verbose="ERROR")


# ---------------------------------------------------------------- integration
def test_integration_exact_for_constant_psd():
    f = np.arange(1, 45.5, 0.5)
    p = np.full((3, f.size), 2.0)
    assert np.allclose(integrate_band(f, p, 4.0, 8.0), 8.0)
    assert np.allclose(integrate_band(f, p, 4.25, 7.75), 7.0)  # edges between bins


def test_adjacent_bands_are_additive():
    rng = np.random.default_rng(0)
    f = np.arange(1, 45.5, 0.5)
    p = rng.random((5, f.size))
    parts = sum(integrate_band(f, p, lo, hi) for lo, hi in [(1, 4), (4, 8), (8, 13), (13, 30), (30, 45)])
    assert np.allclose(parts, integrate_band(f, p, 1, 45))


# ------------------------------------------------------------- known signals
def test_pure_sine_power_is_recovered():
    """A 10 µV-amplitude sine has power A^2/2 = 50 µV^2, all in alpha."""
    sf, dur = 250.0, 120
    t = np.arange(int(sf * dur)) / sf
    rng = np.random.default_rng(1)
    data = 10 * np.sin(2 * np.pi * 10 * t) + rng.standard_normal((len(CH), t.size)) * 0.05
    res = spectral_analysis(_epochs_from(data, sf), SpectralConfig())
    a = res["global_band_power"]["alpha"]
    assert a["absolute_uv2"] == pytest.approx(50.0, rel=0.03)
    assert a["relative"] > 0.99
    assert res["alpha"]["posterior_peak_hz"] == pytest.approx(10.0, abs=0.5)


def test_white_noise_relative_power_proportional_to_bandwidth():
    sf, dur = 250.0, 300
    rng = np.random.default_rng(2)
    data = rng.standard_normal((len(CH), int(sf * dur))) * 5
    res = spectral_analysis(_epochs_from(data, sf), SpectralConfig())
    for b in res["bands"]:
        expected = (b["fmax"] - b["fmin"]) / 44.0
        assert res["global_band_power"][b["name"]]["relative"] == pytest.approx(expected, rel=0.05)
    # absolute: sigma^2 * width / (fs/2)
    assert res["global_band_power"]["beta"]["absolute_uv2"] == pytest.approx(25 * 17 / 125, rel=0.05)
    # white noise: aperiodic exponent ~ 0, and no alpha peak
    assert abs(res["alpha"]["aperiodic_exponent_posterior"]) < 0.1
    assert res["alpha"]["posterior_peak_hz"] is None


def test_alpha_peak_and_topography(clean_raw):
    import preprocess

    _, ep, _ = preprocess.preprocess(clean_raw, PreprocessConfig(ica={"enabled": False}), None)
    res = spectral_analysis(ep, SpectralConfig())
    assert res["alpha"]["posterior_peak_hz"] == pytest.approx(10.5, abs=0.5)
    reg = res["regional_band_power"]
    assert reg["occipital"]["alpha"]["relative"] > 2 * reg["frontal"]["alpha"]["relative"]
    # pink background -> aperiodic exponent near 1
    assert res["alpha"]["aperiodic_exponent_mean"] == pytest.approx(1.0, abs=0.25)


def test_bootstrap_ci_contains_estimate_and_is_deterministic(clean_raw):
    import preprocess

    _, ep, _ = preprocess.preprocess(clean_raw, PreprocessConfig(ica={"enabled": False}), None)
    r1 = spectral_analysis(ep, SpectralConfig())
    r2 = spectral_analysis(ep, SpectralConfig())
    for b, v in r1["global_band_power"].items():
        lo, hi = v["relative_ci95"]
        assert lo <= v["relative"] <= hi
        assert v == r2["global_band_power"][b]


def test_region_assignment():
    assert region_of("Fp1") == "frontal" and region_of("FC3") == "central"
    assert region_of("POz") == "occipital" and region_of("CP4") == "parietal"
    assert region_of("T7") == "temporal" and region_of("FT8") == "temporal"


# ------------------------------------------------------------------------ QC
def test_qc_detects_planted_artifacts(artifact_raw):
    from quality_control import assess_quality

    qc = assess_quality(artifact_raw, QCConfig())
    assert set(qc["bad_channels"]) == {"F7", "T8"}
    assert "flat" in qc["bad_reasons"]["F7"]
    assert "high_amplitude" in qc["bad_reasons"]["T8"]
    assert qc["line_freq_detected"] == 50.0
    # blink-contaminated frontal channels must NOT be condemned (ICA handles them)
    assert "Fp1" not in qc["bad_channels"] and "Fp2" not in qc["bad_channels"]
    assert qc["status"] == "warn"


def test_qc_clean_recording_passes(clean_raw):
    from quality_control import assess_quality

    qc = assess_quality(clean_raw, QCConfig())
    assert qc["bad_channels"] == []
    assert qc["line_freq_detected"] is None
    assert qc["status"] == "pass"


def test_qc_fails_when_too_many_bad_channels():
    from quality_control import assess_quality
    from synthetic_eeg import make_raw

    raw = make_raw(seed=5, duration=90)
    d = raw.get_data()
    d[:6] = 1e-9 * np.random.default_rng(0).standard_normal(d[:6].shape)
    raw._data[:] = d
    assert assess_quality(raw, QCConfig())["status"] == "fail"


# --------------------------------------------------------------- preprocessing
def test_ica_removes_blinks(artifact_raw):
    import preprocess
    from quality_control import assess_quality

    qc = assess_quality(artifact_raw, QCConfig())
    clean, ep, summ = preprocess.preprocess(artifact_raw, PreprocessConfig(), qc)
    assert summ["ica"]["applied"] and summ["ica"]["excluded"]
    assert any("ocular" in v for v in summ["ica"]["labels"].values())
    assert summ["ica"]["eog_reference"] == "EOG channels"
    assert set(summ["interpolated"]) == {"F7", "T8"}
    # blink amplitude at Fp1 must drop markedly
    before = artifact_raw.copy().pick(["Fp1"]).filter(1, 10, verbose="ERROR").get_data()
    after = clean.copy().pick(["Fp1"]).filter(1, 10, verbose="ERROR").get_data()
    assert np.ptp(after) < 0.5 * np.ptp(before)
    # line noise removed
    assert summ["notch_hz"] == 50.0


def test_preprocess_does_not_modify_input(artifact_raw):
    import preprocess
    from quality_control import assess_quality

    snapshot = artifact_raw.get_data().copy()
    qc = assess_quality(artifact_raw, QCConfig())
    preprocess.preprocess(artifact_raw, PreprocessConfig(), qc)
    assert np.array_equal(snapshot, artifact_raw.get_data())


def test_all_epochs_rejected_names_culprit(artifact_raw):
    import preprocess

    from _common import SkillError

    # without QC the noisy T8 stays in and breaks every epoch: the error must say so
    with pytest.raises(SkillError, match="T8"):
        preprocess.preprocess(artifact_raw, PreprocessConfig(ica={"enabled": False}), None)


def test_peak_to_peak_rejection():
    import preprocess
    from synthetic_eeg import make_raw

    raw = make_raw(seed=8, duration=120)
    sf = raw.info["sfreq"]
    for s in (10, 50, 90):  # three 500 µV jumps lasting 0.5 s
        raw._data[:, int(s * sf): int((s + 0.5) * sf)] += 500e-6 * np.linspace(0, 1, 19)[:, None]
    _, ep, summ = preprocess.preprocess(raw, PreprocessConfig(ica={"enabled": False}), None)
    assert 3 <= summ["epochs"]["total"] - summ["epochs"]["kept"] <= 6


# --------------------------------------------------------------- connectivity
def test_connectivity_detects_lagged_coupling():
    from _common import Band, ConnectivityConfig
    from connectivity import connectivity_analysis

    sf, dur = 250.0, 120
    rng = np.random.default_rng(4)
    n = int(sf * dur)
    data = rng.standard_normal((len(CH), n)) * 5
    import scipy.signal as ss

    b, a = ss.butter(4, [8, 12], btype="band", fs=sf)
    src = ss.filtfilt(b, a, rng.standard_normal(n)) * 20
    lag = int(0.02 * sf)  # 20 ms
    i, j = CH.index("O1"), CH.index("F4")
    data[i] += src
    data[j] += np.roll(src, lag)
    ep = _epochs_from(data, sf)
    res = connectivity_analysis(ep, ConnectivityConfig(enabled=True, methods=["wpli2_debiased"]),
                                [Band(name="alpha", fmin=8, fmax=12), Band(name="beta", fmin=15, fmax=30)])
    M = res["_mats"]["wpli2_debiased"]
    assert M[i, j, 0] > 0.5            # coupled pair, alpha
    assert np.nanmedian(M[:, :, 0]) < 0.1  # everything else ~0
    assert M[i, j, 1] < 0.2            # no coupling in beta


def test_wpli_insensitive_to_zero_lag_mixing(clean_raw):
    """Volume-conduction-like instantaneous mixing must not create wPLI."""
    import preprocess
    from _common import ConnectivityConfig
    from connectivity import connectivity_analysis

    _, ep, _ = preprocess.preprocess(clean_raw, PreprocessConfig(ica={"enabled": False},
                                                                  reference="keep"), None)
    res = connectivity_analysis(ep, ConnectivityConfig(enabled=True, methods=["wpli2_debiased", "coh"]),
                                SpectralConfig().bands)
    alpha = [b.name for b in res["_bands"]].index("alpha")
    assert np.nanmean(res["_mats"]["wpli2_debiased"][:, :, alpha]) < 0.05
    assert np.nanmean(res["_mats"]["coh"][:, :, alpha]) > 0.3  # coherence is inflated


# ------------------------------------------------- regressions from the audit
def test_spectral_ranges_are_validated():
    from _common import PipelineConfig, SpectralConfig

    with pytest.raises(ValueError, match="relative_to"):
        SpectralConfig(relative_to=(45.0, 1.0))  # gave relative alpha = -0.40 before
    with pytest.raises(ValueError, match="outside relative_to"):
        SpectralConfig(relative_to=(1.0, 30.0))  # gamma 30-45 Hz would not be a fraction of the total
    with pytest.raises(ValueError, match="alpha_search"):
        SpectralConfig(alpha_search=(14.0, 7.0))
    with pytest.raises(ValueError, match="stop-band"):
        PipelineConfig.model_validate({"output_dir": "x", "load": {"input_path": "a.edf"},
                                       "preprocess": {"h_freq": 30.0}})


def test_relative_power_has_one_definition(clean_raw):
    """Global relative power = channel mean of per-channel relative power, and
    its bootstrap CI brackets that same quantity."""
    import mne

    from spectral_analysis import spectral_analysis
    from _common import SpectralConfig

    ep = mne.make_fixed_length_epochs(clean_raw.copy().pick("eeg"), duration=2.0, preload=True, verbose="ERROR")
    res = spectral_analysis(ep, SpectralConfig())
    for band, g in res["global_band_power"].items():
        per_ch = [r["relative"] for r in res["_rows"] if r["band"] == band] if "_rows" in res else None
        if per_ch:
            assert g["relative"] == pytest.approx(np.mean(per_ch), rel=1e-9)
        lo, hi = g["relative_ci95"]
        assert lo <= g["relative"] <= hi
    assert res["method"]["segments_per_epoch"] == 1 and res["method"]["overlap"] is None


def test_wilcoxon_effect_size_is_rank_biserial():
    from group_statistics import StatsConfig, run_stats

    rows = [{"subject": f"s{i}", "_factor": c, "_design": "paired"} for i in range(8) for c in ("a", "b")]
    # every subject higher in 'a' -> matched-pairs rank-biserial r = +1
    data = {("x", "all"): {"a": {f"s{i}": 10.0 + i for i in range(8)}, "b": {f"s{i}": float(i) for i in range(8)}}}
    import group_statistics as gs

    orig = gs.collect
    gs.collect = lambda rows, measure, level: data
    try:
        res = run_stats(rows, StatsConfig(test="wilcoxon", level="global"))
    finally:
        gs.collect = orig
    assert res["results"][0]["effect_size"] == pytest.approx(1.0)


def test_group_design_must_match_the_test(tmp_path):
    import csv

    from group_statistics import main

    d = tmp_path / "r"
    (d / "tables").mkdir(parents=True)
    (d / "tables" / "band_power.csv").write_text("channel,region,band,absolute_uv2,log10_absolute,relative\n")
    m = tmp_path / "m.csv"
    with open(m, "w", newline="") as fh:
        csv.writer(fh).writerows([["subject", "condition", "result_dir"], ["s1", "pre", str(d)], ["s1", "post", str(d)]])
    assert main([str(m), "--out", str(tmp_path / "o1"), "--test", "welch"]) == 2  # repeated measures, independent test
    with open(m, "w", newline="") as fh:
        csv.writer(fh).writerows([["subject", "group", "result_dir"], ["s1", "A", str(d)], ["s1", "B", str(d)]])
    assert main([str(m), "--out", str(tmp_path / "o2")]) == 2  # the same subject in both groups


@pytest.mark.parametrize("seed", [13])
def test_frontal_proxy_ica_needs_blinks(seed):
    """Without an EOG channel, Fp1/Fp2 serve as proxies. A component correlated
    with them but not blink-like (seed 13 of blink-free data) used to be removed
    as 'ocular'; real blinks must still be found."""
    from _common import Provenance
    from preprocess import preprocess
    from synthetic_eeg import make_raw

    qc = {"bad_channels": {}, "line_freq_detected": None}
    _, _, s = preprocess(make_raw(seed=seed, blinks=False), PreprocessConfig(), qc, Provenance())
    assert not any("ocular" in v for v in s["ica"]["labels"].values())
    _, _, s = preprocess(make_raw(seed=3, blinks=True), PreprocessConfig(), qc, Provenance())
    assert any("ocular" in v for v in s["ica"]["labels"].values())
