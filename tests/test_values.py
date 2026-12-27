import math

import pytest

from ratmap.values import p_to_stars, read_values


def write(tmp_path, text, name="v.csv"):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return p


def test_groups_fold(tmp_path):
    v = read_values(write(tmp_path, "region,control,treated,p\nA,2,8,0.001\nB,4,2,0.5\n"), groups="control,treated")
    a, b = v.entries
    assert v.transform == "fold" and v.center == 0.0
    assert a.value == pytest.approx(2.0) and a.display == "4.00×"
    assert b.value == pytest.approx(-1.0) and b.display == "0.50×"
    assert a.sig == "**" and b.sig == "ns"
    assert "control 2 → treated 8" in a.detail and "p = 0.001" in a.detail
    assert "treated / control" in v.label


@pytest.mark.parametrize("t,val,disp", [("percent", 50.0, "+50%"), ("difference", 1.0, "+1"),
                                         ("log2fold", math.log2(1.5), "+0.58")])
def test_group_transforms(tmp_path, t, val, disp):
    v = read_values(write(tmp_path, "region,a_mean,b_mean\nX,2,3\n"), groups=("a", "b"), transform=t)
    assert v.entries[0].value == pytest.approx(val)
    assert v.entries[0].display == disp


def test_single_column_transforms(tmp_path):
    p = write(tmp_path, "region,ratio\nX,2\n")
    v = read_values(p, transform="fold")
    assert v.entries[0].value == pytest.approx(1.0) and v.entries[0].display == "2.00×"
    v = read_values(p, value_column="ratio")
    assert v.transform == "none" and v.center is None and v.label == "ratio"


def test_p_to_stars():
    assert [p_to_stars(p) for p in (0.2, 0.04, 0.009, 0.0009, 0.00001)] == ["ns", "*", "**", "***", "****"]


def test_hemisphere_column_and_sig_text(tmp_path):
    v = read_values(write(tmp_path, "region,hemisphere,value,sig\nH,left,1,†\nH,R,2,\nC,both,3,\n"))
    assert [(e.region, e.hemisphere) for e in v.entries] == [("H", "L"), ("H", "R"), ("C", "")]
    assert v.entries[0].sig == "†" and v.entries[0].key == "H (left)"


def test_tsv_and_comments(tmp_path):
    v = read_values(write(tmp_path, "region\tvalue\n#skip\t1\nA\t−1.5\n", "v.tsv"))
    assert len(v.entries) == 1 and v.entries[0].value == -1.5


def test_auto_value_column(tmp_path):
    v = read_values(write(tmp_path, "region,score,p\nA,1.5,0.01\n"))
    assert v.entries[0].value == 1.5 and v.entries[0].sig == "*"


@pytest.mark.parametrize("text,kw,msg", [
    ("region,value\nA,1\nA,2\n", {}, "appears twice"),
    ("region,value\nA,\n", {}, "missing value"),
    ("name2,value\nA,1\n", {}, "region"),
    ("region,x,y\nA,1,2\n", {}, "several numeric"),
    ("region,a,b\nA,0,2\n", {"groups": "a,b"}, "positive"),
    ("region,a,b\nA,1,2\n", {"groups": "a,c"}, "no column"),
    ("region,a,b\nA,1,2\n", {"groups": "a"}, "exactly two"),
    ("region,value\nA,abc\n", {"value_column": "value"}, "not a number"),
    ("region,hemisphere,value\nA,top,1\n", {}, "hemisphere"),
    ("region,value\nA,1\n", {"transform": "zscore"}, "unknown transform"),
])
def test_errors(tmp_path, text, kw, msg):
    with pytest.raises(ValueError, match=msg):
        read_values(write(tmp_path, text), **kw)


def test_region_only_table(tmp_path):
    p = write(tmp_path, "region\nA\nB\n")
    with pytest.raises(ValueError):
        read_values(p)
    v = read_values(p, allow_missing_values=True)
    assert len(v.entries) == 2 and math.isnan(v.entries[0].value)
