"""Security and integrity guarantees."""
import re
from pathlib import Path

import pytest

from _common import (
    LoadConfig,
    PipelineConfig,
    PreprocessConfig,
    SkillError,
    load_config,
    prepare_output_dir,
    safe_output_path,
    validate_input_path,
)

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"
FORBIDDEN = [r"\bsubprocess\b", r"os\.system", r"os\.popen", r"\beval\(", r"\bexec\(", r"\bpickle\b",
             r"shell\s*=\s*True", r"__import__", r"(?<!re\.)\bcompile\(", r"importlib\.import_module"]


@pytest.mark.parametrize("script", sorted(SCRIPTS.glob("*.py")), ids=lambda p: p.name)
def test_no_shell_or_dynamic_code(script):
    src = script.read_text()
    for pat in FORBIDDEN:
        assert not re.search(pat, src), f"{script.name} contains forbidden pattern {pat}"


def test_output_inside_data_folder_rejected(edf_file):
    with pytest.raises(SkillError, match="inside the source-data folder"):
        prepare_output_dir(edf_file.parent / "results", [edf_file])
    with pytest.raises(SkillError):
        prepare_output_dir(edf_file.parent, [edf_file])


def test_nonempty_output_requires_overwrite(tmp_path, edf_file):
    out = tmp_path / "o"
    out.mkdir()
    (out / "x.txt").write_text("keep me")
    with pytest.raises(SkillError, match="not empty"):
        prepare_output_dir(out, [edf_file])


def test_unsafe_output_names_rejected(tmp_path):
    for bad in ["../evil.txt", "/etc/passwd", "a/b.txt", ".hidden", "x" * 300]:
        with pytest.raises(SkillError):
            safe_output_path(tmp_path, bad)


def test_input_validation(tmp_path):
    with pytest.raises(SkillError, match="not found"):
        validate_input_path(tmp_path / "missing.edf")
    p = tmp_path / "data.csv"
    p.write_text("1,2,3")
    with pytest.raises(SkillError, match="unsupported"):
        validate_input_path(p)
    e = tmp_path / "empty.edf"
    e.write_bytes(b"")
    with pytest.raises(SkillError, match="size"):
        validate_input_path(e)
    with pytest.raises(SkillError, match="must be a file"):
        d = tmp_path / "dir.edf"
        d.mkdir()
        validate_input_path(d)


def test_parameter_bounds_and_unknown_keys(tmp_path):
    with pytest.raises(ValueError):
        PreprocessConfig(l_freq=40, h_freq=30)
    with pytest.raises(ValueError):
        PreprocessConfig(reject_ptp_uv=-5)
    with pytest.raises(ValueError):
        PreprocessConfig(lfreq=1.0)  # typo -> rejected, not silently ignored
    with pytest.raises(ValueError):
        LoadConfig()  # needs a source
    with pytest.raises(ValueError):
        LoadConfig(bids={"root": "/x", "subject": "01; rm -rf /"})
    cfg = tmp_path / "c.json"
    cfg.write_text('{"output_dir": "x", "load": {"input_path": "a.edf"}, "evil": 1}')
    with pytest.raises(SkillError, match="invalid configuration"):
        load_config(cfg)


def test_source_file_unchanged_and_hashed(tmp_path, edf_file):
    import hashlib

    from run_pipeline import run

    before = hashlib.sha256(edf_file.read_bytes()).hexdigest()
    cfg = PipelineConfig(output_dir=str(tmp_path / "out"), load={"input_path": str(edf_file)},
                         preprocess={"ica": {"enabled": False}})
    summary = run(cfg)
    assert summary["inputs_unchanged"] is True
    assert hashlib.sha256(edf_file.read_bytes()).hexdigest() == before
    import json

    prov = json.loads((tmp_path / "out" / "provenance.json").read_text())
    assert prov["inputs"][0]["sha256"] == before
    rec = json.loads((tmp_path / "out" / "recording.json").read_text())
    assert "meas_date" not in rec  # acquisition date withheld from outputs


def test_output_folder_containing_the_data_is_rejected(tmp_path, edf_file):
    """Re-analysing out/derivatives/x.fif into out/ (with overwrite) used to
    replace the file being read."""
    src = tmp_path / "out" / "derivatives" / "cleaned_eeg.fif"
    src.parent.mkdir(parents=True)
    src.write_bytes(b"x")
    with pytest.raises(SkillError, match="contains the source data"):
        prepare_output_dir(tmp_path / "out", [src], overwrite=True)


def test_derivatives_carry_no_identity_or_date(tmp_path, clean_raw):
    """FIF derivatives must not keep the acquisition date or the subject block
    (EDF patient fields are often names or hospital IDs)."""
    import datetime as dt
    import json

    import mne

    from run_pipeline import run

    raw = clean_raw.copy()
    raw.set_meas_date(dt.datetime(2021, 3, 4, 22, 15, tzinfo=dt.timezone.utc))
    with raw.info._unlock():
        raw.info["subject_info"] = {"his_id": "PATIENT_X_123", "first_name": "Jane", "last_name": "Roe"}
    d = tmp_path / "data"
    d.mkdir()
    p = d / "sub-01_raw.fif"
    raw.save(p, verbose="ERROR")
    cfg = PipelineConfig(output_dir=str(tmp_path / "out"), load={"input_path": str(p)},
                         preprocess={"ica": {"enabled": False}})
    run(cfg)
    deriv = tmp_path / "out" / "derivatives"
    for inst in (mne.io.read_raw_fif(deriv / "cleaned_eeg.fif", verbose="ERROR"),
                 mne.read_epochs(deriv / "clean-epo.fif", verbose="ERROR")):
        assert inst.info["meas_date"] is None
        assert not inst.info.get("subject_info")
    for f in tmp_path.joinpath("out").rglob("*.json"):
        text = f.read_text()
        assert "PATIENT_X_123" not in text and "Roe" not in text and "2021-03-04" not in text, f.name
    assert json.loads((tmp_path / "out" / "recording.json").read_text())["meas_date_present"] is True


def test_changed_input_is_an_error(tmp_path, edf_file):
    from _common import InputChangedError, Provenance

    p = tmp_path / "in.edf"
    p.write_bytes(edf_file.read_bytes())
    prov = Provenance()
    prov.add_input(p)
    p.write_bytes(p.read_bytes() + b"\0")
    (tmp_path / "out").mkdir()
    with pytest.raises(InputChangedError):
        prov.write_verified(tmp_path / "out")
    assert (tmp_path / "out" / "provenance.json").is_file()  # the evidence is still written
