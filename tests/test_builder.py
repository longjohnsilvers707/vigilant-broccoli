import base64
import gzip
import json
import re

import numpy as np

import ratmap
from ratmap.builder import builder_payload, write_builder
from ratmap.cli import main


def _payload(path):
    page = path.read_text(encoding="utf-8")
    m = re.search(r'<script id="ratmap-data" type="application/json">(.*?)</script>', page, re.S)
    assert m, "data block missing"
    return page, json.loads(m.group(1).replace("<\\/", "</"))


def test_payload_encodes_volume_exactly(toy_atlas):
    d = builder_payload(toy_atlas)
    lab = np.frombuffer(gzip.decompress(base64.b64decode(d["labels"])), "<u2").reshape(toy_atlas.labels.shape)
    assert (lab == toy_atlas.labels).all()
    bits = np.unpackbits(np.frombuffer(gzip.decompress(base64.b64decode(d["brain"])), np.uint8))[: lab.size]
    assert (bits.reshape(lab.shape).astype(bool) == toy_atlas.brain).all()
    assert d["atlas"]["midline"] == toy_atlas.midline
    assert d["atlas"]["xs"] == toy_atlas.xs.tolist()
    nerve = [s for s in d["structures"] if s["name"] == "Nerve root"][0]
    assert nerve["n"] == 1 and nerve["nb"] == 0  # present but not brain tissue
    assert d["aliases"] == toy_atlas.meta["aliases"]


def test_write_builder_sigma_with_preset(tmp_path):
    out = write_builder(tmp_path / "b.html", "sigma", "sigma-dissection")
    page, d = _payload(tmp_path / "b.html")
    assert out.endswith("b.html")
    assert "__DATA__" not in page and "__TITLE__" not in page
    assert d["atlas"]["name"] == "sigma" and d["atlas"]["shape"] == [128, 218, 128]
    assert "sigma-dissection" in d["presets"]
    assert list(d["initial"]["regions"])[0] == "Hippocampus"
    assert "https://" not in page.split("<script id=\"ratmap-data\"")[0]  # no CDN: works offline
    assert (tmp_path / "b.html").stat().st_size < 1_500_000


def test_presets_filtered_by_atlas(tmp_path):
    d = builder_payload(ratmap.load_atlas("fischer344"))
    assert "sigma-dissection" not in d["presets"]


def test_cli_builder(tmp_path, capsys):
    assert main(["builder", "-o", str(tmp_path / "x"), "--atlas", "fischer344"]) == 0
    assert (tmp_path / "x.html").is_file()
    assert "make-atlas" in capsys.readouterr().out
    _, d = _payload(tmp_path / "x.html")
    assert d["atlas"]["name"] == "fischer344"
