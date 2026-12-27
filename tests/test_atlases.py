"""The bundled atlases load, are RAS-oriented and anatomically sensible."""

import numpy as np
import pytest

from ratmap import list_atlases, load_atlas


def centroid(A, term):
    m = A.mask(A.lookup(term))
    i = np.argwhere(m).mean(0)
    return np.array([np.interp(i[0], np.arange(len(A.xs)), A.xs), np.interp(i[1], np.arange(len(A.ys)), A.ys),
                     np.interp(i[2], np.arange(len(A.zs)), A.zs)])


def test_list_and_load():
    names = {a["name"]: a["status"] for a in list_atlases()}
    assert names["sigma"] == "bundled" and names["fischer344"] == "bundled"
    assert names["whs"].startswith("not downloaded")
    for n in ("sigma", "fischer344"):
        A = load_atlas(n)
        assert A.labels.ndim == 3 and len(A.present) > 100
        assert A.meta.get("citation") and A.meta.get("license")
        assert A.brain.sum() > 0
    with pytest.raises(FileNotFoundError, match="ratmap fetch whs"):
        load_atlas("whs")
    with pytest.raises(FileNotFoundError, match="unknown atlas"):
        load_atlas("nope")


@pytest.mark.parametrize("name,ob,cb,hyp,ctx", [
    ("fischer344", "Olfactory Nuclei", "Cerebellum", "Hypothalamus", "Cortex"),
    ("sigma", "Olfactory bulb", "Cerebellum", "Hypothalamus", "Cerebral cortex"),
])
def test_orientation(name, ob, cb, hyp, ctx):
    A = load_atlas(name)
    assert centroid(A, ob)[1] > centroid(A, cb)[1] + 10  # olfactory bulb rostral of cerebellum
    assert centroid(A, hyp)[2] < centroid(A, ctx)[2]  # hypothalamus ventral of cortex


def test_fischer_orientation():
    """Fischer 344's published header swaps x and z; the left/right label pairs prove the fix."""
    A = load_atlas("fischer344")
    lefts = [s for s in A.structures.values() if s.name.endswith("(left)") and s.id in A.present]
    rights = [s for s in A.structures.values() if s.name.endswith("(right)") and s.id in A.present]
    assert len(lefts) > 20 and len(rights) > 20
    for s in lefts:
        assert centroid(A, s.id)[0] < A.midline, s.name
    for s in rights:
        assert centroid(A, s.id)[0] > A.midline, s.name
    assert _bounds_ok(A)


def _bounds_ok(A):
    m = A.brain
    ext = [np.ptp(np.nonzero(m.any(axis=tuple(j for j in range(3) if j != i)))[0]) * A.vox[i] for i in range(3)]
    return ext[1] > ext[0] > ext[2]  # long axis anterior-posterior, then width, then height


def test_sigma_bounds():
    assert _bounds_ok(load_atlas("sigma"))


@pytest.mark.parametrize("name", ["sigma", "fischer344"])
def test_aliases_resolve(name):
    from ratmap.regions import select

    A = load_atlas(name)
    for alias in A.meta["aliases"]:
        assert select(A, alias).sum() > 0, alias


def test_sigma_cortex_alias_excludes_hippocampus():
    from ratmap.regions import select

    A = load_atlas("sigma")
    assert not (select(A, "Cortex") & select(A, "Hippocampus")).any()
