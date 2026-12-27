import json

import numpy as np
import pytest

from ratmap import load_atlas
from ratmap.regions import list_presets, load_region_set, select


def n(m):
    return int(np.asarray(m).sum())


def test_string_list_and_alias(toy_atlas):
    A = toy_atlas
    assert n(select(A, "Left blob")) == n(A.labels == 1)
    assert n(select(A, ["Left blob", "Right blob"])) == n(A.labels == 1) + n(A.labels == 2)
    assert n(select(A, "Everything")) == n(A.brain)  # alias


def test_labels_match_exclude(toy_atlas):
    A = toy_atlas
    assert n(select(A, {"labels": ["Blobs"], "exclude": ["Right blob"]})) == n(A.labels == 1)
    assert n(select(A, {"match": "blob$"})) == n(A.labels == 1) + n(A.labels == 2)
    assert n(select(A, {"labels": ["Blobs"], "exclude_match": "^right"})) == n(A.labels == 1)


def test_union_subtract(toy_atlas):
    A = toy_atlas
    m = select(A, {"union": ["Left blob", "Midline strip"]})
    assert n(m) == n(A.labels == 1) + n(A.labels == 3)
    m = select(A, {"labels": ["Blobs"], "subtract": ["Left blob"]})
    assert n(m) == n(A.labels == 2)


def test_hemisphere_and_midline(toy_atlas):
    A = toy_atlas
    left = select(A, {"labels": ["Blobs"], "hemisphere": "left"})
    assert n(left) == n(A.labels == 1)
    assert n(select(A, {"labels": ["Blobs"], "hemisphere": "R"})) == n(A.labels == 2)
    # |x| <= 0.5 keeps the two columns of voxels at x = -0.5 and +0.5
    within = select(A, {"labels": ["Blobs"], "midline_within": 0.5})
    assert set(np.unique(np.nonzero(within)[0])) == {4, 5}
    beyond = select(A, {"labels": ["Blobs"], "midline_beyond": 0.5})
    assert n(within) + n(beyond) == n(select(A, "Blobs"))
    with pytest.raises(ValueError):
        select(A, {"labels": [1], "hemisphere": "up"})


def test_axis_bounds_relative(toy_atlas):
    A = toy_atlas
    # blobs span y = 1..6; strip spans y = 1..6 too. y_min = max_of(strip) - 1 -> y >= 5
    m = select(A, {"labels": ["Blobs"], "y_min": {"max_of": "Midline strip", "offset": -1}})
    assert set(np.unique(np.nonzero(m)[1])) == {5, 6}
    m = select(A, {"labels": ["Blobs"], "ap_max": 2})
    assert set(np.unique(np.nonzero(m)[1])) == {1, 2}
    m = select(A, {"labels": ["Blobs"], "z_min": {"mean_of": "Blobs"}})
    assert set(np.unique(np.nonzero(m)[2])) == {3, 4}
    with pytest.raises(ValueError):
        select(A, {"labels": [1], "y_min": "front"})


def test_bad_selectors(toy_atlas):
    with pytest.raises(ValueError, match="unknown selector key"):
        select(toy_atlas, {"lables": [1]})
    with pytest.raises(TypeError):
        select(toy_atlas, 1.5)
    with pytest.raises(KeyError):
        select(toy_atlas, "Nope")


def test_within_none_keeps_non_brain(toy_atlas):
    assert n(select(toy_atlas, "Nerve root", within=None)) == 1
    assert n(select(toy_atlas, "Nerve root")) == 0


def test_region_set_loading(tmp_path):
    assert "sigma-dissection" in list_presets()
    p = tmp_path / "r.json"
    p.write_text(json.dumps({"regions": {"A": "Hippocampal formation"}}), encoding="utf-8")
    assert load_region_set(str(p))["regions"]["A"] == "Hippocampal formation"
    with pytest.raises(FileNotFoundError):
        load_region_set("no-such-preset")
    p.write_text(json.dumps({"stuff": 1}), encoding="utf-8")
    with pytest.raises(ValueError):
        load_region_set(str(p))


EXPECTED = {"Hippocampus": 32295, "Anterior cortex": 82274, "Posterior cortex": 63354, "Postoccipital lobe": 20374,
            "Thalamus": 22419, "Anterior basal ganglia": 31378, "White matter": 31829, "Cerebellum": 48103,
            "Vermis": 24249, "Brainstem": 93613}


def test_sigma_dissection_exact_voxel_counts():
    """The preset must reproduce the original hand-written dissection regions voxel for voxel."""
    A = load_atlas("sigma")
    rs = load_region_set("sigma-dissection")
    got = {k: n(select(A, v)) for k, v in rs["regions"].items()}
    assert got == EXPECTED
    masks = [select(A, v) for v in rs["regions"].values()]
    assert n(np.sum(masks, axis=0) > 1) == 0  # the ten regions do not overlap
