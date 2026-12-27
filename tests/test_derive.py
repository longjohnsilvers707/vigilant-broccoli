import json
import warnings

import numpy as np
import pytest

import ratmap
from ratmap.cli import main
from ratmap.derive import REST_NAME, derive_atlas, save_atlas
from ratmap.regions import load_region_set, select

DISSECTION = {"Hippocampus": 32295, "Anterior cortex": 82274, "Posterior cortex": 63354, "Postoccipital lobe": 20374,
              "Thalamus": 22419, "Anterior basal ganglia": 31378, "White matter": 31829, "Cerebellum": 48103,
              "Vermis": 24249, "Brainstem": 93613}


@pytest.fixture(scope="module")
def sigma():
    return ratmap.load_atlas("sigma")


@pytest.fixture(scope="module")
def dissection(sigma):
    return derive_atlas(sigma, "sigma-dissection", name="dissection")


def test_dissection_parity(sigma, dissection):
    rs = load_region_set("sigma-dissection")
    for k, (name, n) in enumerate(DISSECTION.items(), 1):
        s = dissection.structures[k]
        assert s.name == name
        assert int((dissection.labels == k).sum()) == n
        assert (dissection.labels == k).sum() == select(sigma, rs["regions"][name]).sum()
    rest = [s for s in dissection.structures.values() if s.name == REST_NAME][0]
    assert int((dissection.labels == rest.id).sum()) == int(sigma.brain.sum()) - sum(DISSECTION.values())
    # the derived atlas reproduces the parent's brain mask and midline
    assert (dissection.brain == sigma.brain).all()
    assert dissection.midline == sigma.midline


def test_provenance(sigma, dissection):
    m = dissection.meta
    assert m["derived_from"]["name"] == "sigma"
    assert m["doi"] == sigma.meta["doi"]
    assert "Vermis" in m["region_set"]["regions"]
    assert m["display_ap_min"] == sigma.meta["display_ap_min"]


def test_save_load_roundtrip(tmp_path, dissection):
    out = save_atlas(dissection, tmp_path / "mini")
    for f in ("labels.nii.gz", "structures.csv", "atlas.json"):
        assert (out / f).is_file()
    B = ratmap.load_atlas(str(out))
    assert (B.labels == dissection.labels).all()
    assert {s.name for s in B.structures.values()} == {s.name for s in dissection.structures.values()}
    assert B.midline == dissection.midline
    meta = json.loads((out / "atlas.json").read_text(encoding="utf-8"))
    assert meta["derived_from"]["title"].startswith("SIGMA")


def test_heatmap_on_mini_atlas(tmp_path, dissection):
    out = save_atlas(dissection, tmp_path / "mini")
    csv = tmp_path / "v.csv"
    csv.write_text("region,control,treated\n" + "\n".join(f"{n},1,{1 + i / 10}" for i, n in enumerate(DISSECTION)))
    hm = ratmap.Heatmap.from_csv(csv, str(out), groups=("control", "treated"))
    assert {r["region"]: r["voxels"] for r in hm.report()} == DISSECTION


def test_split_hemispheres_groups_and_no_rest(sigma):
    rs = {"regions": {"Hippocampus": "Hippocampal formation", "Striatum": "Striatum"},
          "groups": {"Subcortical": ["Striatum"]}, "colors": {"Striatum": "#123456"}}
    m = derive_atlas(sigma, rs, name="split", split_hemispheres=True, rest=False)
    names = {s.name for s in m.structures.values()}
    assert {"Hippocampus (left)", "Hippocampus (right)", "Hippocampus", "Subcortical", "Striatum (left)"} <= names
    whole = int(select(sigma, "Hippocampal formation").sum())
    assert int(m.mask(m.lookup("Hippocampus")).sum()) == whole
    left = m.mask(m.lookup("Hippocampus (left)"))
    assert (m.grid(0)[left.nonzero()[0], 0, 0] < sigma.midline).all()
    assert m.mask(m.lookup("Subcortical")).sum() == select(sigma, "Striatum").sum()
    assert m.structures[m.lookup("Striatum (left)").pop()].color == "#123456"
    assert REST_NAME not in names
    assert int(m.brain.sum()) == int((m.labels > 0).sum())


def test_overlap_smaller_wins(sigma):
    rs = {"regions": {"Cortex all": "Cerebral cortex", "Motor": "Motor cortex"}}
    with pytest.warns(UserWarning, match="smaller region"):
        m = derive_atlas(sigma, rs, rest=False)
    assert int((m.labels == 2).sum()) == int(select(sigma, "Motor cortex").sum())
    assert int((m.labels == 1).sum()) == int(select(sigma, "Cerebral cortex").sum()) - int((m.labels == 2).sum())


def test_errors(sigma):
    with pytest.raises(ValueError, match="no regions"):
        derive_atlas(sigma, {"regions": {}})
    with pytest.raises(ValueError, match="selects no brain voxels"):
        derive_atlas(sigma, {"regions": {"Ear": "Cochlea"}})
    with pytest.raises(ValueError, match="not a region"):
        derive_atlas(sigma, {"regions": {"A": "Striatum"}, "groups": {"G": ["B"]}})
    with pytest.raises(ValueError, match="already called"):
        derive_atlas(sigma, {"regions": {"Rest of brain": "Striatum"}})


def test_custom_rest_name(sigma):
    m = derive_atlas(sigma, {"regions": {"Striatum": "Striatum"}}, rest="Other tissue")
    assert "Other tissue" in {s.name for s in m.structures.values()}


def test_cli_make_atlas_then_slices(tmp_path, capsys):
    out = tmp_path / "my_atlas"
    rs = tmp_path / "r.json"
    rs.write_text(json.dumps({"atlas": "sigma", "regions": {"Hippocampus": "Hippocampal formation",
                                                             "Striatum": ["Caudate putamen", "Nucleus accumbens"]}}))
    assert main(["make-atlas", str(rs), "-o", str(out), "--split-hemispheres"]) == 0
    txt = capsys.readouterr().out
    assert "Hippocampus (left)" in txt and "Rest of brain" in txt
    csv = tmp_path / "v.csv"
    csv.write_text("region,value\nHippocampus,1.5\nStriatum (left),-0.5\n")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert main(["slices", str(csv), "--atlas", str(out), "-o", str(tmp_path / "fig"), "--formats", "png"]) == 0
    assert (tmp_path / "fig.png").stat().st_size > 10_000
    assert main(["labels", str(out)]) == 0


def test_cli_make_atlas_preset_no_rest(tmp_path):
    out = tmp_path / "d"
    assert main(["make-atlas", "sigma-dissection", "-o", str(out), "--no-rest"]) == 0
    B = ratmap.load_atlas(str(out))
    assert len(B.present) == 10
    assert np.isin(B.labels, list(B.present)).sum() == sum(DISSECTION.values())
