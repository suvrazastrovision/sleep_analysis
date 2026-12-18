"""Shared infrastructure for the EEG analysis skill.

Everything that touches the filesystem, validates parameters or records
provenance lives here, so the analysis scripts stay small and auditable.

Design rules enforced in this module:
  * Input recordings are opened read-only and hashed before and after a run.
  * Outputs are written only inside an explicit output directory, never next
    to (or inside) the source data, and file names cannot escape that folder.
  * Every parameter is validated by a Pydantic model with physical bounds;
    unknown keys are rejected, so typos never silently fall back to defaults.
  * No shell commands, no dynamic code execution, no pickled objects.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import importlib.metadata as _md
import json
import platform
import re
import sys
from pathlib import Path
from typing import Any, Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

SKILL_NAME = "sleep_analysis"
SKILL_VERSION = "0.1.0"

# --------------------------------------------------------------------------
# File-type allowlist
# --------------------------------------------------------------------------
ALLOWED_SUFFIXES = {
    ".edf": "EDF/EDF+",
    ".bdf": "BDF (BioSemi)",
    ".fif": "MNE FIF",
    ".vhdr": "BrainVision header",
}
MAX_INPUT_BYTES = 8 * 1024**3  # 8 GiB hard ceiling
_SAFE_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,120}$")


class SkillError(RuntimeError):
    """An error the agent should report to the user verbatim."""


class InputChangedError(RuntimeError):
    """A source file changed while it was being analysed: the results are not
    reproducible from the hashed input and must not be used (exit code 1)."""


# --------------------------------------------------------------------------
# Parameter models
# --------------------------------------------------------------------------
class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=False)


class Band(_Strict):
    name: str = Field(pattern=r"^[A-Za-z][A-Za-z0-9_]{0,30}$")
    fmin: float = Field(ge=0.0, le=500.0)
    fmax: float = Field(gt=0.0, le=500.0)

    @model_validator(mode="after")
    def _order(self) -> "Band":
        if self.fmax <= self.fmin:
            raise ValueError(f"band {self.name}: fmax must exceed fmin")
        return self


DEFAULT_BANDS = [
    Band(name="delta", fmin=1.0, fmax=4.0),
    Band(name="theta", fmin=4.0, fmax=8.0),
    Band(name="alpha", fmin=8.0, fmax=13.0),
    Band(name="beta", fmin=13.0, fmax=30.0),
    Band(name="gamma", fmin=30.0, fmax=45.0),
]


class BIDSSpec(_Strict):
    root: str
    subject: str = Field(pattern=r"^[A-Za-z0-9]+$")
    session: str | None = Field(default=None, pattern=r"^[A-Za-z0-9]+$")
    task: str | None = Field(default=None, pattern=r"^[A-Za-z0-9]+$")
    run: str | None = Field(default=None, pattern=r"^[0-9]+$")
    datatype: Literal["eeg"] = "eeg"


class LoadConfig(_Strict):
    input_path: str | None = None
    bids: BIDSSpec | None = None
    montage: str | None = "standard_1020"
    # Channel-name -> type remapping, e.g. {"HEOG": "eog", "ECG": "ecg"}
    channel_types: dict[str, Literal["eeg", "eog", "ecg", "emg", "misc", "stim"]] = {}
    infer_eog_from_names: bool = True
    # Keep derivation names such as "C4-M1" or "Fpz-Cz" intact (sleep/PSG
    # montages). When false, reference suffixes are stripped ("Fp1-A1" -> "Fp1")
    # and a provenance warning records every stripped derivation.
    keep_derivation_names: bool = False

    @model_validator(mode="after")
    def _one_source(self) -> "LoadConfig":
        if (self.input_path is None) == (self.bids is None):
            raise ValueError("give exactly one of input_path or bids")
        return self


class QCConfig(_Strict):
    flat_std_uv: float = Field(default=0.5, gt=0, le=50)
    robust_z: float = Field(default=4.0, ge=2.0, le=10.0)
    min_correlation: float = Field(default=0.4, ge=0.0, le=1.0)
    corr_window_s: float = Field(default=1.0, gt=0.1, le=10.0)
    corr_bad_fraction: float = Field(default=0.25, gt=0.0, le=1.0)
    line_noise_snr_db: float = Field(default=10.0, ge=0.0, le=60.0)
    clip_fraction: float = Field(default=0.001, gt=0.0, le=0.5)
    min_duration_s: float = Field(default=60.0, ge=0.0)
    max_bad_fraction: float = Field(default=0.2, gt=0.0, le=1.0)


class ICAConfig(_Strict):
    enabled: bool = True
    method: Literal["infomax", "fastica", "picard"] = "infomax"
    n_components: float | int = Field(default=0.99)
    random_state: int = Field(default=97, ge=0)
    max_iter: int | Literal["auto"] = "auto"
    eog_threshold: float = Field(default=3.0, ge=1.0, le=10.0)  # adaptive z
    eog_corr_threshold: float = Field(default=0.6, ge=0.2, le=0.99)  # |r| with EOG
    eog_proxy_corr_threshold: float = Field(default=0.7, ge=0.2, le=0.99)  # |r| with Fp1/Fp2
    # With proxies only, a component correlated with Fp1/Fp2 may just be frontal
    # brain activity (the proxy is part of the mixture). It must also look like
    # blinks: spiky, i.e. excess kurtosis of its time course above this value.
    eog_proxy_min_kurtosis: float = Field(default=3.0, ge=0.0, le=50.0)
    muscle_threshold: float = Field(default=0.9, ge=0.1, le=5.0)
    frontal_proxy_channels: list[str] = ["Fp1", "Fp2", "AF7", "AF8", "Fpz"]
    max_excluded_fraction: float = Field(default=0.3, gt=0.0, le=0.8)

    @field_validator("n_components")
    @classmethod
    def _nc(cls, v):
        if isinstance(v, float) and not (0.5 <= v < 1.0) and not float(v).is_integer():
            raise ValueError("n_components as a fraction must be in [0.5, 1)")
        if isinstance(v, int) and v < 2:
            raise ValueError("n_components must be >= 2")
        return v


class PreprocessConfig(_Strict):
    l_freq: float | None = Field(default=1.0, ge=0.0, le=30.0)
    h_freq: float | None = Field(default=45.0, gt=1.0, le=500.0)
    notch: Literal["auto", "off"] | float = "auto"
    resample_sfreq: float | None = Field(default=250.0, ge=64.0, le=5000.0)
    reference: Literal["average", "keep"] | list[str] = "average"
    interpolate_bads: bool = True
    ica: ICAConfig = ICAConfig()
    epoch_length_s: float = Field(default=2.0, ge=0.5, le=30.0)
    epoch_overlap_s: float = Field(default=0.0, ge=0.0)
    reject_ptp_uv: float | None = Field(default=150.0, gt=0, le=5000)
    flat_ptp_uv: float | None = Field(default=1.0, gt=0, le=100)
    min_clean_epochs: int = Field(default=20, ge=1)

    @model_validator(mode="after")
    def _filters(self) -> "PreprocessConfig":
        if self.l_freq is not None and self.h_freq is not None and self.h_freq <= self.l_freq:
            raise ValueError("h_freq must exceed l_freq")
        if self.epoch_overlap_s >= self.epoch_length_s:
            raise ValueError("epoch_overlap_s must be smaller than epoch_length_s")
        return self


class SpectralConfig(_Strict):
    fmin: float = Field(default=1.0, ge=0.0)
    fmax: float = Field(default=45.0, gt=0.0, le=500.0)
    welch_window_s: float = Field(default=2.0, ge=0.25, le=30.0)
    welch_overlap: float = Field(default=0.5, ge=0.0, lt=1.0)
    bands: list[Band] = DEFAULT_BANDS
    relative_to: tuple[float, float] = (1.0, 45.0)
    alpha_search: tuple[float, float] = (7.0, 14.0)
    aperiodic_fit_range: tuple[float, float] = (2.0, 40.0)
    aperiodic_exclude: tuple[float, float] = (7.0, 14.0)

    @model_validator(mode="after")
    def _check(self) -> "SpectralConfig":
        if self.fmax <= self.fmin:
            raise ValueError("fmax must exceed fmin")
        for name in ("relative_to", "alpha_search", "aperiodic_fit_range", "aperiodic_exclude"):
            lo, hi = getattr(self, name)
            if not (self.fmin <= lo < hi <= self.fmax):
                raise ValueError(f"{name} ({lo}-{hi} Hz) must satisfy fmin <= low < high <= fmax "
                                 f"({self.fmin}-{self.fmax} Hz)")
        for b in self.bands:
            if b.fmin < self.relative_to[0] or b.fmax > self.relative_to[1]:
                raise ValueError(f"band {b.name} ({b.fmin}-{b.fmax} Hz) lies outside relative_to "
                                 f"{self.relative_to}; relative powers would not be fractions of one total")
        names = [b.name for b in self.bands]
        if len(set(names)) != len(names):
            raise ValueError("band names must be unique")
        return self


class ConnectivityConfig(_Strict):
    enabled: bool = False
    methods: list[Literal["wpli", "wpli2_debiased", "coh", "imcoh", "plv", "pli"]] = [
        "wpli2_debiased",
        "imcoh",
    ]
    bands: list[Band] | None = None  # defaults to spectral bands
    n_surrogates: int = Field(default=0, ge=0, le=1000)


class ReportConfig(_Strict):
    title: str = Field(default="EEG analysis report", max_length=200)
    figure_dpi: int = Field(default=300, ge=72, le=1200)
    figure_formats: list[Literal["png", "pdf", "svg"]] = ["png", "pdf"]


class PipelineConfig(_Strict):
    output_dir: str
    load: LoadConfig
    qc: QCConfig = QCConfig()
    preprocess: PreprocessConfig = PreprocessConfig()
    spectral: SpectralConfig = SpectralConfig()
    connectivity: ConnectivityConfig = ConnectivityConfig()
    report: ReportConfig = ReportConfig()
    overwrite: bool = False

    @model_validator(mode="after")
    def _bands_inside_passband(self) -> "PipelineConfig":
        lo, hi = self.preprocess.l_freq, self.preprocess.h_freq
        for b in self.spectral.bands:
            if (hi is not None and b.fmax > hi) or (lo is not None and b.fmin < lo):
                raise ValueError(f"band {b.name} ({b.fmin}-{b.fmax} Hz) lies outside the preprocessing "
                                 f"pass-band ({lo}-{hi} Hz); it would be measured in the filter's stop-band")
        return self


# --------------------------------------------------------------------------
# Sleep pipeline parameter models (see references/sleep_protocols.md)
# --------------------------------------------------------------------------
SLEEP_STAGES = ("W", "N1", "N2", "N3", "R")
SleepStage = Literal["W", "N1", "N2", "N3", "R"]
EPOCH_S = 30.0  # AASM scoring epoch; fixed, not configurable

DEFAULT_SLEEP_BANDS = [
    Band(name="so", fmin=0.5, fmax=1.0),
    Band(name="delta", fmin=1.0, fmax=4.0),
    Band(name="theta", fmin=4.0, fmax=8.0),
    Band(name="alpha", fmin=8.0, fmax=12.0),
    Band(name="sigma", fmin=12.0, fmax=16.0),
    Band(name="beta", fmin=16.0, fmax=30.0),
]
# Preference order when the user does not name the staging EEG channel
STAGING_EEG_PREFERENCE = ["C4-M1", "C3-M2", "C4-A1", "C3-A2", "C4", "C3", "Fpz-Cz", "Cz", "Fz"]


class SleepLoadConfig(_Strict):
    input_path: str
    eeg: list[str] | None = None  # None -> every EEG channel
    channel_types: dict[str, Literal["eeg", "eog", "ecg", "emg", "misc", "stim"]] = {}


class StagingConfig(_Strict):
    source: Literal["auto", "expert", "both"] = "auto"
    # EDF+ annotation file or CSV (column 'stage', one row per 30-s epoch from
    # the recording start). None with source expert/both -> annotations
    # embedded in the recording itself.
    hypnogram_path: str | None = None
    eeg_channel: str | None = None  # staging channel; None -> STAGING_EEG_PREFERENCE
    eog_channel: str | None = None
    emg_channel: str | None = None
    age: float | None = Field(default=None, ge=0, le=120)
    sex: Literal["m", "f"] | None = None
    low_confidence: float = Field(default=0.5, ge=0.2, le=1.0)

    @model_validator(mode="after")
    def _demographics(self) -> "StagingConfig":
        # YASA switches to its classifier with demographics only when both are
        # given; one alone fails deep inside scikit-learn with an obscure error
        if (self.age is None) != (self.sex is None):
            raise ValueError("give both age and sex, or neither")
        return self


class TIBConfig(_Strict):
    lights_off_s: float | None = Field(default=None, ge=0)
    lights_on_s: float | None = Field(default=None, gt=0)
    # When no lights times are given: keep at most this much wake before the
    # first and after the last sleep epoch (None = analyse the whole recording)
    trim_wake_min: float | None = Field(default=None, ge=0, le=600)

    @model_validator(mode="after")
    def _order(self) -> "TIBConfig":
        if self.lights_off_s is not None and self.lights_on_s is not None \
                and self.lights_on_s <= self.lights_off_s:
            raise ValueError("lights_on_s must be after lights_off_s")
        return self


class SleepQCConfig(_Strict):
    min_duration_h: float = Field(default=4.0, ge=0.25, le=48.0)
    min_sfreq: float = Field(default=100.0, ge=50.0, le=5000.0)
    flat_std_uv: float = Field(default=0.5, gt=0, le=50)
    clip_fraction: float = Field(default=0.001, gt=0.0, le=0.5)
    line_noise_snr_db: float = Field(default=10.0, ge=0.0, le=60.0)
    # Epoch artifact: robust z of log epoch-SD, computed WITHIN each stage so
    # that large but genuine N3 slow waves are not flagged
    artifact_z: float = Field(default=4.0, ge=2.0, le=10.0)
    max_artifact_fraction: float = Field(default=0.2, gt=0.0, le=1.0)


class SleepSpectralConfig(_Strict):
    l_freq: float = Field(default=0.3, ge=0.0, le=1.0)
    h_freq: float = Field(default=35.0, ge=16.0, le=100.0)
    notch: Literal["auto", "off"] | float = "auto"
    welch_window_s: float = Field(default=4.0, ge=1.0, le=30.0)
    welch_overlap: float = Field(default=0.5, ge=0.0, lt=1.0)
    bands: list[Band] = DEFAULT_SLEEP_BANDS
    relative_to: tuple[float, float] = (0.5, 30.0)
    swa_band: tuple[float, float] = (0.5, 4.5)
    min_epochs_per_stage: int = Field(default=10, ge=1)

    @model_validator(mode="after")
    def _check(self) -> "SleepSpectralConfig":
        if self.h_freq <= self.l_freq:
            raise ValueError("h_freq must exceed l_freq")
        names = [b.name for b in self.bands]
        if len(set(names)) != len(names):
            raise ValueError("band names must be unique")
        for b in self.bands:
            if b.fmin < self.l_freq or b.fmax > self.h_freq:
                raise ValueError(f"band {b.name} lies outside the {self.l_freq}-{self.h_freq} Hz pass-band")
        for name, (lo, hi) in (("relative_to", self.relative_to), ("swa_band", self.swa_band)):
            if not (self.l_freq <= lo < hi <= self.h_freq):
                raise ValueError(f"{name} ({lo}-{hi} Hz) must lie inside the "
                                 f"{self.l_freq}-{self.h_freq} Hz pass-band with low < high")
        return self


class SpindleConfig(_Strict):
    enabled: bool = True
    stages: list[Literal["N1", "N2", "N3"]] = ["N2", "N3"]
    freq_hz: tuple[float, float] = (12.0, 15.0)
    duration_s: tuple[float, float] = (0.5, 2.0)

    @model_validator(mode="after")
    def _check(self) -> "SpindleConfig":
        lo, hi = self.freq_hz
        if not (9.0 <= lo < hi <= 16.0):
            raise ValueError("spindle freq_hz must satisfy 9 <= low < high <= 16")
        if not (0.2 <= self.duration_s[0] < self.duration_s[1] <= 5.0):
            raise ValueError("spindle duration_s must satisfy 0.2 <= min < max <= 5")
        return self


class SlowWaveConfig(_Strict):
    enabled: bool = True
    stages: list[Literal["N2", "N3"]] = ["N3"]
    freq_hz: tuple[float, float] = (0.3, 1.5)
    amp_ptp_uv: tuple[float, float] = (75.0, 350.0)

    @model_validator(mode="after")
    def _check(self) -> "SlowWaveConfig":
        if not (0.1 <= self.freq_hz[0] < self.freq_hz[1] <= 4.0):
            raise ValueError("slow-wave freq_hz must satisfy 0.1 <= low < high <= 4")
        if not (10.0 <= self.amp_ptp_uv[0] < self.amp_ptp_uv[1] <= 1000.0):
            raise ValueError("slow-wave amp_ptp_uv must satisfy 10 <= min < max <= 1000")
        return self


class REMConfig(_Strict):
    enabled: bool = True
    loc: str | None = None  # left outer canthus EOG; None -> auto (LOC/E1)
    roc: str | None = None  # right outer canthus EOG; None -> auto (ROC/E2)


class SleepPipelineConfig(_Strict):
    output_dir: str
    load: SleepLoadConfig
    staging: StagingConfig = StagingConfig()
    tib: TIBConfig = TIBConfig()
    qc: SleepQCConfig = SleepQCConfig()
    spectral: SleepSpectralConfig = SleepSpectralConfig()
    spindles: SpindleConfig = SpindleConfig()
    slow_waves: SlowWaveConfig = SlowWaveConfig()
    rems: REMConfig = REMConfig()
    report: ReportConfig = ReportConfig(title="Sleep EEG analysis report")
    overwrite: bool = False

    @model_validator(mode="after")
    def _consistency(self) -> "SleepPipelineConfig":
        if self.slow_waves.enabled and self.spectral.l_freq > self.slow_waves.freq_hz[0]:
            raise ValueError(
                f"spectral.l_freq ({self.spectral.l_freq} Hz) would remove slow waves "
                f"(detection band starts at {self.slow_waves.freq_hz[0]} Hz)")
        if self.spindles.enabled and self.spectral.h_freq <= self.spindles.freq_hz[1]:
            raise ValueError("spectral.h_freq must exceed the spindle band")
        return self


def load_sleep_config(path: str | Path) -> SleepPipelineConfig:
    p = Path(path)
    if p.suffix.lower() != ".json" or not p.is_file():
        raise SkillError(f"config must be an existing .json file: {p}")
    try:
        return SleepPipelineConfig.model_validate(json.loads(p.read_text()))
    except Exception as exc:
        raise SkillError(f"invalid configuration: {exc}") from exc


def validate_hypnogram_path(path: str | Path) -> Path:
    """An expert hypnogram: EDF+ annotation file or CSV (read-only)."""
    p = Path(path).expanduser()
    if not p.is_file():
        raise SkillError(f"hypnogram not found: {p}")
    p = p.resolve(strict=True)
    if p.suffix.lower() not in (".edf", ".csv", ".txt"):
        raise SkillError(f"hypnogram must be .edf (EDF+ annotations), .csv or .txt, got {p.suffix!r}")
    if not 0 < p.stat().st_size <= 64 * 1024**2:
        raise SkillError(f"hypnogram size is outside the accepted range: {p}")
    return p


def load_config(path: str | Path) -> PipelineConfig:
    p = Path(path)
    if p.suffix.lower() != ".json" or not p.is_file():
        raise SkillError(f"config must be an existing .json file: {p}")
    try:
        return PipelineConfig.model_validate(json.loads(p.read_text()))
    except Exception as exc:  # pydantic.ValidationError or JSON errors
        raise SkillError(f"invalid configuration: {exc}") from exc


# --------------------------------------------------------------------------
# Filesystem guards
# --------------------------------------------------------------------------
def validate_input_path(path: str | Path) -> Path:
    p = Path(path).expanduser()
    if not p.exists():
        raise SkillError(f"input not found: {p}")
    p = p.resolve(strict=True)
    if not p.is_file():
        raise SkillError(f"input must be a file (use the bids option for BIDS datasets): {p}")
    if p.suffix.lower() not in ALLOWED_SUFFIXES:
        raise SkillError(
            f"unsupported file type {p.suffix!r}; allowed: {', '.join(sorted(ALLOWED_SUFFIXES))}"
        )
    size = p.stat().st_size
    if size == 0 or size > MAX_INPUT_BYTES:
        raise SkillError(f"input size {size} bytes is outside the accepted range")
    return p


def validate_bids_root(root: str | Path) -> Path:
    r = Path(root).expanduser()
    if not r.is_dir():
        raise SkillError(f"BIDS root is not a directory: {r}")
    r = r.resolve(strict=True)
    if not (r / "dataset_description.json").is_file():
        raise SkillError(f"not a BIDS dataset (dataset_description.json missing): {r}")
    return r


def prepare_output_dir(out: str | Path, protected: list[Path], overwrite: bool = False) -> Path:
    """Create the output folder, refusing any location that overlaps source data."""
    o = Path(out).expanduser().resolve()
    for src in protected:
        src_dir = src if src.is_dir() else src.parent
        if o == src_dir or src_dir in o.parents:
            raise SkillError(
                f"output_dir {o} is inside the source-data folder {src_dir}; "
                "choose a separate folder so original data stay untouched"
            )
        if o in src_dir.parents:
            # e.g. re-analysing out/derivatives/cleaned_eeg.fif into out/ with
            # overwrite would replace the very file being read
            raise SkillError(f"output_dir {o} contains the source data {src}; "
                             "choose a folder outside it")
    if o.exists() and any(o.iterdir()) and not overwrite:
        raise SkillError(f"output_dir {o} is not empty; set overwrite=true or pick a new folder")
    o.mkdir(parents=True, exist_ok=True)
    (o / "figures").mkdir(exist_ok=True)
    (o / "tables").mkdir(exist_ok=True)
    return o


def safe_output_path(out_dir: Path, name: str, sub: str | None = None) -> Path:
    if not _SAFE_NAME.match(name) or ".." in name:
        raise SkillError(f"unsafe output file name: {name!r}")
    base = out_dir / sub if sub else out_dir
    target = (base / name).resolve()
    if out_dir.resolve() not in target.parents:
        raise SkillError(f"refusing to write outside output_dir: {target}")
    return target


# --------------------------------------------------------------------------
# Provenance
# --------------------------------------------------------------------------
def sha256_file(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:  # read-only
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def source_files(path: Path) -> list[Path]:
    """All files that make up one recording (BrainVision has three)."""
    files = [path]
    if path.suffix.lower() == ".vhdr":
        for suf in (".eeg", ".vmrk"):
            cand = path.with_suffix(suf)
            if cand.is_file():
                files.append(cand)
    return files


def _pkg_version(name: str) -> str | None:
    try:
        return _md.version(name)
    except _md.PackageNotFoundError:
        return None


def environment_info() -> dict[str, Any]:
    pkgs = [
        "mne", "mne-bids", "mne-connectivity", "numpy", "scipy", "matplotlib",
        "pydantic", "scikit-learn", "yasa", "lightgbm", "neurokit2", "edfio",
    ]
    return {
        "skill": SKILL_NAME,
        "skill_version": SKILL_VERSION,
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": {p: v for p in pkgs if (v := _pkg_version(p))},
    }


class Provenance:
    """Collects every step, parameter and decision of a run."""

    def __init__(self, config: dict[str, Any] | None = None):
        self.started = _now()
        self.config = config or {}
        self.inputs: list[dict[str, Any]] = []
        self.steps: list[dict[str, Any]] = []
        self.warnings: list[str] = []
        self.env = environment_info()

    def add_input(self, path: Path) -> None:
        st = path.stat()
        self.inputs.append(
            # no file times: an mtime is often the acquisition date (privacy)
            {"path": str(path), "bytes": st.st_size, "sha256": sha256_file(path)}
        )

    def step(self, name: str, params: dict[str, Any] | None = None, **outcome: Any) -> None:
        self.steps.append({"step": name, "time": _now(), "params": params or {}, "outcome": outcome})

    def warn(self, msg: str) -> None:
        self.warnings.append(msg)

    def verify_inputs_unchanged(self) -> bool:
        ok = True
        for rec in self.inputs:
            if sha256_file(Path(rec["path"])) != rec["sha256"]:
                ok = False
                self.warn(f"INPUT CHANGED DURING RUN: {rec['path']}")
        self.step("verify_inputs_unchanged", inputs_unchanged=ok)
        return ok

    def write_verified(self, out_dir: Path) -> None:
        """Check the input hashes, write provenance.json (so the evidence is kept)
        and raise InputChangedError if any input changed during the run."""
        ok = self.verify_inputs_unchanged()
        self.write(out_dir)
        if not ok:
            raise InputChangedError("an input file changed during the run (see provenance.json warnings); "
                                    "the results are not reproducible and must not be used")

    def to_dict(self) -> dict[str, Any]:
        return {
            "started": self.started, "finished": _now(), "environment": self.env,
            "inputs": self.inputs, "config": self.config, "steps": self.steps,
            "warnings": self.warnings,
        }

    def write(self, out_dir: Path) -> Path:
        p = safe_output_path(out_dir, "provenance.json")
        p.write_text(json.dumps(self.to_dict(), indent=2, default=to_jsonable))
        return p


def _now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")


def to_jsonable(o: Any) -> Any:
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    if isinstance(o, BaseModel):
        return o.model_dump()
    raise TypeError(f"not JSON serialisable: {type(o)}")


def write_json(out_dir: Path, name: str, data: Any, sub: str | None = None) -> Path:
    p = safe_output_path(out_dir, name, sub)
    p.write_text(json.dumps(data, indent=2, default=to_jsonable))
    return p


def save_figure(fig, out_dir: Path, stem: str, cfg: ReportConfig) -> dict[str, str]:
    import matplotlib.pyplot as plt

    paths = {}
    for fmt in dict.fromkeys(["png", *cfg.figure_formats]):
        p = safe_output_path(out_dir, f"{stem}.{fmt}", "figures")
        fig.savefig(p, dpi=cfg.figure_dpi if fmt == "png" else None, bbox_inches="tight")
        paths[fmt] = str(p)
    plt.close(fig)
    return paths


def get_montage(name: str | None):
    """Return a standard montage, coping with MNE's renaming of standard_1020."""
    import warnings

    import mne

    if name is None:
        return None
    available = set(mne.channels.get_builtin_montages())
    if name == "standard_1020" and "colin27_1020" in available:
        name = "colin27_1020"
    if name not in available:
        raise SkillError(f"unknown montage {name!r}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)
        return mne.channels.make_standard_montage(name)


def quiet_mne() -> None:
    import mne

    mne.set_log_level("ERROR")
    import matplotlib

    matplotlib.use("Agg")
