import math

import matplotlib as mpl
import pytest
from matplotlib.colors import BoundaryNorm, TwoSlopeNorm

from ratmap.colors import get_cmap, list_palettes, make_scale, qualitative_colors


def test_symmetric_for_changes():
    s = make_scale([-0.3, 1.2], "difference")
    assert s.center == 0.0
    assert s.norm.vmin == -s.norm.vmax and s.norm.vmax >= 1.2
    assert s.diverging


def test_fold_limits_given_as_ratios():
    s = make_scale([math.log2(1.5)], "fold", vmin=0.5, vmax=2)
    assert s.norm.vmin == pytest.approx(-1) and s.norm.vmax == pytest.approx(1)
    assert "1×" in s.tick_labels and "2×" in s.tick_labels and "0.5×" in s.tick_labels


def test_fold_minimum_span():
    s = make_scale([0.05, -0.02], "fold")
    assert s.norm.vmax >= 1.0  # at least 0.5x - 2x


def test_minmax_sequential_default():
    s = make_scale([3, 7, 9], "none")
    assert s.center is None and s.norm.vmin <= 3 and s.norm.vmax >= 9
    assert s.cmap.name == "viridis"


def test_bins():
    s = make_scale([-1, 1], "difference", bins=4)
    assert isinstance(s.norm, BoundaryNorm)
    assert len(s.ticks) == 5
    assert s.hex(-0.9) != s.hex(0.9)
    with pytest.raises(ValueError):
        make_scale([1, 2], bins=1)


def test_custom_colours_and_names():
    cm, div = get_cmap("#2166ac,#f7f7f7,#b2182b")
    assert div and cm(0.0)[2] > cm(1.0)[2]
    cm, div = get_cmap("RdBu_r")
    assert div
    cm, div = get_cmap("magma", reverse=True)
    assert not div and cm.name.endswith("_r")
    for bad in ("nosuchmap", "#zzz,#fff"):
        with pytest.raises(ValueError):
            get_cmap(bad)
    with pytest.raises(ValueError):
        get_cmap("#ffffff,")


def test_two_slope_when_asymmetric_limits():
    s = make_scale([-1, 3], "difference", vmin=-1, vmax=4)
    assert isinstance(s.norm, TwoSlopeNorm)
    assert s.frac(-1) == pytest.approx(0) and s.frac(4) == pytest.approx(1)


def test_bad_limits():
    with pytest.raises(ValueError):
        make_scale([1, 2], vmin=3, vmax=2)


def test_nan_colour_and_stops():
    s = make_scale([0, 1], nan_color="#123456")
    assert s.hex(float("nan")) == "#123456"
    assert len(s.stops(7)) == 7


def test_qualitative_colors():
    tab = qualitative_colors(22, "tab20")
    assert tab[0] == mpl.colors.to_hex(mpl.colormaps["tab20"].colors[0])
    assert tab[20] == tab[0] and len(set(tab[:20])) == 20
    vir = qualitative_colors(3, "viridis")
    assert len(set(vir)) == 3


def test_list_palettes():
    assert "ratmap" in list_palettes()
