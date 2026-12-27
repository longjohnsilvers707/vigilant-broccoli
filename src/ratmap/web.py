"""Interactive 3D viewer: one self-contained HTML file (data embedded; three.js from a CDN or a local copy)."""

from __future__ import annotations

import html
import json
import math
from importlib import resources
from pathlib import Path

import numpy as np

from . import __version__
from .mesh import region_meshes

__all__ = ["write_html", "THREE_CDN", "ORBIT_CDN"]

THREE_CDN = "https://cdn.jsdelivr.net/npm/three@0.128.0/build/three.min.js"
ORBIT_CDN = "https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js"


def _three_frame(v: np.ndarray) -> np.ndarray:
    """RAS (x right, y anterior, z superior) -> three.js (x right, y up, z towards the viewer = posterior)."""
    return np.c_[v[:, 0], v[:, 2], -v[:, 1]]


def write_html(hm, out, *, title: str | None = None, subtitle: str | None = None, notes=None, step: int = 2,
               three_js: str | None = None, orbit_js: str | None = None) -> str:
    """Write the viewer to ``out`` (a .html path) and return the path.

    ``three_js``/``orbit_js``: URLs or local file paths for three.js r128 and its OrbitControls; local files
    are inlined so the page works offline."""
    pieces, shell, _ = region_meshes(hm, step=step)
    meshes = []
    for p in pieces:
        meshes.append({"k": int(p["k"]), "side": p["side"],
                       "p": np.round(_three_frame(np.asarray(p["verts"])) * 100).astype(int).ravel().tolist(),
                       "i": np.asarray(p["faces"]).ravel().tolist()})
    meshes.append({"k": -1, "side": "", "p": np.round(_three_frame(np.asarray(shell["verts"])) * 100).astype(int)
                   .ravel().tolist(), "i": np.asarray(shell["faces"]).ravel().tolist()})
    vals = hm.mode == "values"  # categorical / atlas-colour maps show names only
    regions = []
    for r in hm.regions:
        e = r.entry
        regions.append({"name": r.name, "hemisphere": e.hemisphere,
                        "value": e.value if vals and math.isfinite(e.value) else None,
                        "display": e.display if vals else "", "sig": e.sig if vals else "",
                        "detail": e.detail if vals else "", "color": r.color})
    legend = None
    if hm.mode == "values":
        sc = hm.scale
        legend = {"label": hm.label.replace("$_2$", "₂"), "stops": sc.stops(15),
                  "ticks": [{"f": sc.frac(t), "label": lab} for t, lab in zip(sc.ticks, sc.tick_labels, strict=True)]}
    A = hm.atlas
    base_notes = list(notes or [])
    sigs = {r.entry.sig for r in hm.regions if vals and r.entry.sig and r.entry.sig != "ns"}
    if sigs and all(set(s) == {"*"} for s in sigs):
        th = {1: "p<0.05", 2: "p<0.01", 3: "p<0.001", 4: "p<0.0001"}
        base_notes.append("Significance: " + ", ".join(f"{'*' * n} {th[n]}" for n in sorted({len(s) for s in sigs})
                                                       if n in th) + ".")
    base_notes.append(f"Atlas: {A.title}." + (f" {A.meta['citation']}" if A.meta.get("citation") else ""))
    base_notes.append(f"Made with ratmap {__version__}.")
    data = {
        "title": title or "Rat brain heatmap",
        "subtitle": subtitle or "",
        "notes": base_notes,
        "legend": legend,
        "ranked": hm.mode == "values",
        "center": hm.scale.center if hm.scale is not None else None,
        "regions": regions,
        "meshes": meshes,
    }
    payload = json.dumps(data, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")
    tpl = (resources.files("ratmap") / "data" / "web" / "viewer.html").read_text(encoding="utf-8")

    def script_src(given, default):
        if given and Path(given).is_file():
            return None, Path(given).read_text(encoding="utf-8")
        return (given or default), None

    t_url, t_inline = script_src(three_js, THREE_CDN)
    o_url, o_inline = script_src(orbit_js, ORBIT_CDN)
    page = (tpl.replace("__THEME__", hm.theme_name)
               .replace("__VERSION__", __version__)
               .replace("__TITLE__", html.escape(data["title"])))
    for placeholder, url, inline in (("__THREE__", t_url, t_inline), ("__ORBIT__", o_url, o_inline)):
        tag = f'<script src="{placeholder}"></script>'
        if inline is not None:
            page = page.replace(tag, "<script>" + inline.replace("</script", "<\\/script") + "</script>")
        else:
            page = page.replace(placeholder, html.escape(url, quote=True))
    page = page.replace("__DATA__", payload)
    Path(out).write_text(page, encoding="utf-8")
    return str(out)
