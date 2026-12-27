"""Interactive mini-atlas builder: one self-contained, offline HTML page.

The page embeds the atlas label volume (gzip + base64), the brain-tissue mask and the structure tree. In the
browser you pick atlas structures for each of your regions, add hemisphere / midline / front-back cuts, see
the result on linked coronal, sagittal and horizontal sections, and export a region-set JSON that
``ratmap make-atlas`` (and every other ratmap command) reads. Selections are evaluated with the same rules
as :func:`ratmap.regions.select`, so the page's voxel counts match Python's.
"""

from __future__ import annotations

import base64
import gzip
import html
import json
from importlib import resources
from pathlib import Path

import numpy as np

from . import __version__
from .atlas import Atlas
from .regions import list_presets, load_region_set

__all__ = ["builder_payload", "write_builder"]


def _b64gz(b: bytes) -> str:
    return base64.b64encode(gzip.compress(b, compresslevel=9, mtime=0)).decode("ascii")


def builder_payload(atlas: Atlas, regions=None) -> dict:
    """Everything the builder page needs, as JSON-able data."""
    A = atlas
    lab = np.asarray(A.labels)
    if lab.min() < 0 or lab.max() > 65535:
        raise ValueError("the builder supports label ids 0-65535")
    labels = np.ascontiguousarray(lab.astype("<u2")).tobytes()
    brain = np.packbits(np.ascontiguousarray(A.brain).ravel()).tobytes()
    ids, counts = np.unique(lab[lab > 0], return_counts=True)
    nvox = dict(zip(ids.tolist(), counts.tolist(), strict=True))
    bids, bcounts = np.unique(lab[A.brain], return_counts=True)
    nbrain = dict(zip(bids.tolist(), bcounts.tolist(), strict=True))
    structures = [{"id": s.id, "name": s.name, "acronym": s.acronym or "",
                   "parent": s.parent if s.parent is not None else None, "color": s.color or "",
                   "n": int(nvox.get(s.id, 0)), "nb": int(nbrain.get(s.id, 0))}
                  for s in sorted(A.structures.values(), key=lambda s: s.id)]
    disp = A.display_mask()
    lo = [int(np.nonzero(disp.any(axis=tuple(j for j in range(3) if j != i)))[0][0]) for i in range(3)]
    hi = [int(np.nonzero(disp.any(axis=tuple(j for j in range(3) if j != i)))[0][-1]) for i in range(3)]
    presets = {}
    for p in list_presets():
        try:
            rs = load_region_set(p)
        except Exception:  # pragma: no cover - broken preset file
            continue
        if rs.get("atlas") in (None, A.name):
            presets[p] = rs
    initial = load_region_set(regions) if regions is not None else None
    return {
        "version": __version__,
        "atlas": {"name": A.name, "title": A.title, "shape": list(lab.shape), "vox": [float(v) for v in A.vox],
                  "xs": A.xs.tolist(), "ys": A.ys.tolist(), "zs": A.zs.tolist(), "midline": float(A.midline),
                  "voxel_volume": A.voxel_volume, "citation": A.meta.get("citation", ""),
                  "doi": A.meta.get("doi", ""), "crop_lo": lo, "crop_hi": hi},
        "labels": _b64gz(labels),
        "brain": _b64gz(brain),
        "structures": structures,
        "aliases": A.meta.get("aliases", {}),
        "presets": presets,
        "initial": initial,
    }


def write_builder(out, atlas: Atlas | str = "sigma", regions=None, title: str | None = None) -> str:
    """Write the builder page for ``atlas`` to ``out`` (an .html path) and return the path. ``regions`` (a
    region-set file, dict or preset name) pre-loads regions to start from."""
    from .registry import load_atlas

    A = load_atlas(atlas) if isinstance(atlas, str) else atlas
    data = builder_payload(A, regions)
    payload = json.dumps(data, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")
    tpl = (resources.files("ratmap") / "data" / "web" / "builder.html").read_text(encoding="utf-8")
    page = (tpl.replace("__TITLE__", html.escape(title or f"ratmap atlas builder: {A.title}"))
               .replace("__VERSION__", __version__)
               .replace("__DATA__", payload))
    Path(out).write_text(page, encoding="utf-8")
    return str(out)
