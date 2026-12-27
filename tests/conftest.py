import numpy as np
import pytest

from ratmap.atlas import Atlas, Structure


@pytest.fixture(autouse=True)
def _cache_home(tmp_path, monkeypatch):
    """Keep fetched atlases and mesh caches out of the user's home during tests."""
    monkeypatch.setenv("RATMAP_HOME", str(tmp_path / "ratmap_home"))


@pytest.fixture
def toy_atlas():
    """10 x 8 x 6 voxel atlas at 1 mm, x from -4.5 to 4.5 (midline 0).

    Labels: 1 = 'left blob' (x<0), 2 = 'right blob' (x>0), both under group 100 'Blobs';
    3 = 'Midline strip' (|x|<=0.5), 4 = 'Nerve root' (excluded from the brain); y splits 1/2 into
    front (y>=4) and back."""
    L = np.zeros((10, 8, 6), np.int32)
    L[1:5, 1:7, 1:5] = 1
    L[5:9, 1:7, 1:5] = 2
    L[4:6, 1:7, 5] = 3
    L[0, 0, 0] = 4
    A = np.eye(4)
    A[:3, 3] = [-4.5, 0.0, 0.0]
    st = {
        100: Structure(100, "Blobs", "BL"),
        1: Structure(1, "Left blob", "lb", 100, "#ff0000"),
        2: Structure(2, "Right blob", "rb", 100, "#00ff00"),
        3: Structure(3, "Midline strip", "ms", None, "#0000ff"),
        4: Structure(4, "Nerve root", "nr"),
    }
    meta = {"brain_exclude": [{"labels": [4]}], "aliases": {"Everything": ["Blobs", "Midline strip"]}}
    return Atlas(L, A, st, meta, "toy")
