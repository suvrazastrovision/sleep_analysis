import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "tests")]

from _common import quiet_mne  # noqa: E402

quiet_mne()


@pytest.fixture(scope="session")
def artifact_raw():
    from synthetic_eeg import make_raw

    return make_raw(line_hz=50, flat="F7", noisy="T8", blinks=True, eog_channel=True, seed=3)


@pytest.fixture(scope="session")
def clean_raw():
    from synthetic_eeg import make_raw

    return make_raw(seed=11, alpha_hz=10.5)


@pytest.fixture(scope="session")
def edf_file(tmp_path_factory, artifact_raw):
    import mne

    d = tmp_path_factory.mktemp("data")
    p = d / "sub-01_rest.edf"
    mne.export.export_raw(p, artifact_raw, overwrite=True, verbose="ERROR")
    return p
