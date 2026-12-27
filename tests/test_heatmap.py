import nibabel as nib
import numpy as np
import pytest

from ratmap import Heatmap, read_values


def table(tmp_path, text):
    p = tmp_path / "v.csv"
    p.write_text(text, encoding="utf-8")
    return p


def test_overlap_smaller_region_wins(tmp_path, toy_atlas):
    p = table(tmp_path, "region,value\nBlobs,1\nLeft blob,2\n")
    with pytest.warns(UserWarning, match="overlaps"):
        hm = Heatmap.from_csv(p, toy_atlas)
    big, small = hm.regions
    assert small.nvox == int((toy_atlas.labels == 1).sum())
    assert big.nvox == int((toy_atlas.labels == 2).sum())
    assert not (big.mask & small.mask).any()


def test_hemisphere_rows_and_alias(tmp_path, toy_atlas):
    p = table(tmp_path, "region,hemisphere,value\nBlobs,left,1\nBlobs,right,2\nMidline strip,,0\n")
    hm = Heatmap.from_csv(p, toy_atlas)
    assert [r.name for r in hm.regions] == ["Blobs (left)", "Blobs (right)", "Midline strip"]
    hm2 = Heatmap.from_csv(table(tmp_path, "region,value\nEverything,1\n"), toy_atlas)
    assert hm2.regions[0].nvox == int(toy_atlas.brain.sum())


def test_region_set_dict_and_errors(tmp_path, toy_atlas):
    rs = {"regions": {"Front": {"labels": ["Blobs"], "y_min": 4}}}
    hm = Heatmap.from_csv(table(tmp_path, "region,value\nfront,1\n"), toy_atlas, rs)  # case-insensitive key
    assert hm.regions[0].nvox > 0
    with pytest.raises(KeyError, match="not a structure name"):
        Heatmap.from_csv(table(tmp_path, "region,value\nNope,1\n"), toy_atlas)
    with pytest.raises(ValueError, match="selects no voxels"):
        Heatmap.from_csv(table(tmp_path, "region,value\nX,1\n"), toy_atlas,
                         {"regions": {"X": {"labels": [1], "x_min": 100}}})
    with pytest.raises(ValueError):
        Heatmap.from_csv(table(tmp_path, "region,value\nBlobs,1\n"), toy_atlas, mode="fancy")
    with pytest.raises(ValueError):
        Heatmap.from_csv(table(tmp_path, "region,value\nBlobs,1\n"), toy_atlas, theme="neon")


def test_colours_follow_scale(tmp_path, toy_atlas):
    hm = Heatmap.from_csv(table(tmp_path, "region,a,b\nLeft blob,1,4\nRight blob,4,1\n"), toy_atlas, groups="a,b")
    up, down = hm.regions
    assert up.color == hm.scale.hex(2.0) and down.color == hm.scale.hex(-2.0) and up.color != down.color


def test_categorical_and_atlas_modes(tmp_path, toy_atlas):
    p = table(tmp_path, "region\nLeft blob\nRight blob\n")
    hm = Heatmap.from_csv(p, toy_atlas, mode="categorical")
    assert hm.scale is None and hm.regions[0].color != hm.regions[1].color
    hm = Heatmap.from_csv(p, toy_atlas, mode="atlas")
    assert [r.color for r in hm.regions] == ["#ff0000", "#00ff00"]


def test_report_and_nifti(tmp_path, toy_atlas):
    hm = Heatmap.from_csv(table(tmp_path, "region,value\nLeft blob,1.5\nRight blob,-1\n"), toy_atlas)
    rep = hm.report()
    assert rep[0]["voxels"] == int((toy_atlas.labels == 1).sum()) and rep[0]["volume_mm3"] == rep[0]["voxels"]
    assert rep[0]["labels"] == "Left blob"
    hm.save_nifti(tmp_path / "idx.nii.gz")
    hm.save_nifti(tmp_path / "val.nii.gz", kind="value")
    idx = np.asarray(nib.load(tmp_path / "idx.nii.gz").dataobj)
    val = nib.load(tmp_path / "val.nii.gz").get_fdata()
    assert set(np.unique(idx)) == {0, 1, 2}
    assert np.nanmax(val) == 1.5 and np.isnan(val[0, 0, 0])
    with pytest.raises(ValueError):
        hm.save_nifti(tmp_path / "x.nii.gz", kind="rgb")


def test_wrong_atlas_region_set_warns(tmp_path, toy_atlas):
    with pytest.warns(UserWarning, match="written for the"):
        Heatmap.from_csv(table(tmp_path, "region,value\nLeft blob,1\n"), toy_atlas,
                         {"atlas": "sigma", "regions": {}})


def test_values_object(tmp_path, toy_atlas):
    v = read_values(table(tmp_path, "region,value\nLeft blob,1\n"))
    hm = Heatmap(toy_atlas, v, cmap="viridis", label="Score")
    assert hm.label == "Score"
