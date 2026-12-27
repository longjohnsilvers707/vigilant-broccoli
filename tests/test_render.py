import json
import os
import re

import pytest

from ratmap import Heatmap, load_atlas

EX = os.path.join(os.path.dirname(__file__), "..", "src", "ratmap", "data", "examples")


@pytest.fixture(scope="module")
def hm_dissection():
    return Heatmap.from_csv(os.path.join(EX, "dissection_synthetic.csv"), load_atlas("sigma"), "sigma-dissection",
                            groups=("control", "treated"))


def test_slices_png_svg(hm_dissection, tmp_path):
    paths = hm_dissection.slices(tmp_path / "fig", formats=("png", "svg"), dpi=80, title="T", subtitle="S")
    assert [os.path.basename(p) for p in paths] == ["fig.png", "fig.svg"]
    svg = (tmp_path / "fig.svg").read_text(encoding="utf-8")
    assert "Hippocampus" in svg  # text stays editable (svg.fonttype = none)


def test_slices_options(tmp_path):
    hm = Heatmap.from_csv(os.path.join(EX, "hemispheres_synthetic.csv"), "sigma", transform="percent",
                          bins=6, theme="dark")
    hm.slices(tmp_path / "a", formats=("png",), dpi=60, coronal=[1.0, -2.0], sagittal=None, axial=None,
              rank=False, unmapped="none", neurological=False)
    hm.slices(tmp_path / "b", formats=("png",), dpi=60, coronal=0, sagittal=[-2.0], axial="auto")
    with pytest.raises(ValueError):
        hm.slices(tmp_path / "c", coronal=0, sagittal=None, axial=None)
    with pytest.raises(ValueError):
        hm.slices(tmp_path / "d", unmapped="dots")
    assert (tmp_path / "a.png").is_file() and (tmp_path / "b.png").is_file()


def test_html_embeds_data(hm_dissection, tmp_path):
    out = hm_dissection.html(tmp_path / "v.html", title="My </script> title")
    page = open(out, encoding="utf-8").read()
    m = re.search(r'<script id="ratmap-data" type="application/json">(.*?)</script>', page, re.S)
    assert m, "data block missing"
    data = json.loads(m.group(1))
    assert data["title"] == "My </script> title"
    assert len(data["regions"]) == 10 and data["legend"]["ticks"]
    assert any(mm["k"] == -1 for mm in data["meshes"])  # brain shell
    assert {mm["k"] for mm in data["meshes"] if mm["k"] >= 0} == set(range(10))


@pytest.mark.render3d
@pytest.mark.skipif(os.environ.get("RATMAP_TEST_3D") != "1", reason="set RATMAP_TEST_3D=1 to run 3D renders")
def test_views_3d(hm_dissection, tmp_path):
    pytest.importorskip("pyvista")
    from ratmap.render3d import peel_default, render_images

    names = {hm_dissection.regions[k].entry.region for k in peel_default(hm_dissection)}
    assert names == {"Anterior cortex", "Posterior cortex", "Postoccipital lobe", "White matter"}
    paths = hm_dissection.views(tmp_path / "v3d", views=("side", "top"), formats=("png",), dpi=80, size=700, step=2)
    assert os.path.getsize(paths[0]) > 10000
    imgs = render_images(hm_dissection, str(tmp_path / "r"), views=("oblique",), size=(400, 400), step=2)
    assert os.path.isfile(imgs[0])
    with pytest.raises(ValueError):
        hm_dissection.views(tmp_path / "x", views=("sideways",))
    with pytest.raises(KeyError):
        hm_dissection.views(tmp_path / "x", peel=["Nope"], size=300, step=2)


def test_smooth_labels_keeps_every_structure_and_its_area():
    import numpy as np

    from ratmap.slices import smooth_labels

    rng = np.random.default_rng(0)
    cat = np.zeros((40, 50), np.int32)
    cat[5:35, 5:45] = 1  # "tissue"
    cat[10:30, 8:25] = 2  # a big region
    cat[12:28, 30] = 3  # one voxel wide line
    cat[20, 40] = 4  # a single voxel
    cat[25:28, 35:38] = 5  # 3 x 3 block
    cat[6:9, 6:44] += rng.integers(0, 2, (3, 38))  # ragged edge
    f = 6
    hi = smooth_labels(cat, f)
    assert hi.shape == (240, 300)
    for c in range(1, 6):
        a0, a1 = (cat == c).sum() * f * f, (hi == c).sum()
        assert a1 > 0, f"label {c} vanished"
        assert 0.75 < a1 / a0 < 1.35, (c, a1 / a0)
    assert smooth_labels(cat, 1).shape == cat.shape


def test_slices_underlay_and_raw(hm_dissection, tmp_path):
    from ratmap.registry import load_template

    A = hm_dissection.atlas
    t = load_template(A)
    assert t.shape == A.labels.shape and t.dtype.name == "uint8" and t[A.labels > 0].mean() > 20
    assert load_template(A) is t  # cached
    hm_dissection.slices(tmp_path / "u", formats=("png",), dpi=60, underlay="template", underlay_alpha=0.5)
    hm_dissection.slices(tmp_path / "raw", formats=("png",), dpi=60, smooth=1, line_width=0.3, unmapped="solid")
    assert (tmp_path / "u.png").is_file() and (tmp_path / "raw.png").is_file()
    with pytest.raises(ValueError):
        hm_dissection.slices(tmp_path / "x", underlay="photo")


def test_pdf_is_vector_and_small(hm_dissection, tmp_path):
    p = hm_dissection.slices(tmp_path / "v", formats=("pdf",))[0]
    assert os.path.getsize(p) < 3e6


def test_fischer_template_has_tissue_contrast():
    from ratmap.registry import load_template

    A = load_atlas("fischer344")
    t = load_template(A).astype(float)
    wm = A.mask(A.lookup("Fibre tracts")) & A.brain
    gm = A.mask(A.lookup("Cortex")) & A.brain
    assert abs(t[wm].mean() - t[gm].mean()) > 5  # the template is on the label grid (not shifted noise)
