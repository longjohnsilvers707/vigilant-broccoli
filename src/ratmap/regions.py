"""Region selectors: how a row in your values table becomes a set of atlas voxels.

A selector is JSON-like:

* ``"Hippocampal formation"`` or ``95``: one structure name, acronym or label id (groups include descendants).
* ``["Caudate putamen", "Nucleus accumbens"]``: the union of several selectors.
* A dict with any of these keys (all optional, combined with AND):

  ``labels``         list of names / acronyms / ids (union)
  ``match``          regular expression (or list) matched against structure names
  ``exclude``        list of names / acronyms / ids removed from the selection
  ``exclude_match``  regular expression(s) removed from the selection
  ``union``          list of selectors added to the selection
  ``subtract``       list of selectors removed from the selection
  ``hemisphere``     ``"left"`` or ``"right"``
  ``midline_within`` keep voxels within this many mm of the midline
  ``midline_beyond`` keep voxels further than this many mm from the midline
  ``x_min`` ``x_max`` ``y_min`` ``y_max`` ``z_min`` ``z_max``  (aliases: ``ap_*`` for y, ``dv_*`` for z, ``ml_*`` for x)

  A bound is a number (atlas mm) or relative to another selector:
  ``{"max_of": <selector>, "offset": 0.5}``, ``{"min_of": ...}``, ``{"mean_of": ...}``
  (the max/min/mean coordinate of that selector along the bound's own axis).

A *region set* file maps region names to selectors::

    {"atlas": "sigma",
     "description": "...",
     "regions": {"Hippocampus": "Hippocampal formation",
                 "Anterior cortex": {"labels": ["Cerebral cortex"],
                                     "y_min": {"max_of": ["Cornu Ammonis", "Dentate gyrus"]}}}}
"""

from __future__ import annotations

import json
from importlib import resources
from pathlib import Path

import numpy as np

from .atlas import Atlas

__all__ = ["select", "load_region_set", "list_presets"]

_AXIS = {"x": 0, "ml": 0, "y": 1, "ap": 1, "z": 2, "dv": 2}
_KEYS = {"labels", "match", "exclude", "exclude_match", "union", "subtract", "hemisphere",
         "midline_within", "midline_beyond", "comment"} | {f"{a}_{m}" for a in _AXIS for m in ("min", "max")}


def _as_list(v):
    return v if isinstance(v, list) else [v]


def _bound(atlas: Atlas, axis: int, b, within) -> float:
    if isinstance(b, (int, float)):
        return float(b)
    if isinstance(b, dict):
        for k, fn in (("max_of", np.max), ("min_of", np.min), ("mean_of", np.mean)):
            if k in b:
                m = select(atlas, b[k], within=within)
                if not m.any():
                    raise ValueError(f"bound {b!r} refers to an empty selection")
                idx = np.nonzero(m.any(axis=tuple(a for a in range(3) if a != axis)))[0] if k != "mean_of" else None
                c = atlas.axis_coords(axis)
                if k == "mean_of":
                    w = m.sum(axis=tuple(a for a in range(3) if a != axis))
                    v = float((c * w).sum() / w.sum())
                else:
                    v = float(fn(c[idx]))
                return v + float(b.get("offset", 0.0))
    raise ValueError(f"cannot read bound {b!r}: use a number or {{'max_of'|'min_of'|'mean_of': selector}}")


def _ids(atlas: Atlas, terms) -> set[int]:
    out = set()
    for t in _as_list(terms):
        try:
            out |= atlas.lookup(t)
        except KeyError:
            a = _alias(atlas, t)
            if a is None:
                raise
            out |= set(np.unique(atlas.labels[_select(atlas, a, None)]).tolist()) - {0}
    return out


def select(atlas: Atlas, sel, within="brain") -> np.ndarray:
    """Boolean voxel mask for a selector. ``within="brain"`` (default) restricts to brain tissue
    (the atlas's ``brain_exclude`` labels such as nerves are dropped); pass ``None`` for raw labels."""
    base = atlas.brain if isinstance(within, str) and within == "brain" else within
    m = _select(atlas, sel, base)
    return m if base is None else (m & base)


def _alias(atlas: Atlas, term):
    if not isinstance(term, str):
        return None
    al = {k.casefold(): v for k, v in atlas.meta.get("aliases", {}).items()}
    return al.get(term.strip().casefold())


def _select(atlas: Atlas, sel, within) -> np.ndarray:
    if isinstance(sel, (str, int, np.integer)):
        try:
            return atlas.mask(atlas.lookup(sel))
        except KeyError:
            a = _alias(atlas, sel)
            if a is None:
                raise
            return _select(atlas, a, within)
    if isinstance(sel, list):
        m = np.zeros(atlas.labels.shape, bool)
        for s in sel:
            m |= _select(atlas, s, within)
        return m
    if not isinstance(sel, dict):
        raise TypeError(f"a selector must be a name, an id, a list or a dict, not {type(sel).__name__}")
    bad = set(sel) - _KEYS
    if bad:
        raise ValueError(f"unknown selector key(s) {sorted(bad)}; allowed: {sorted(_KEYS - {'comment'})}")
    ids: set[int] = set()
    has_ids = False
    if "labels" in sel:
        ids |= _ids(atlas, sel["labels"])
        has_ids = True
    if "match" in sel:
        for p in _as_list(sel["match"]):
            ids |= atlas.match(p)
        has_ids = True
    if "exclude" in sel:
        ids -= _ids(atlas, sel["exclude"])
    if "exclude_match" in sel:
        for p in _as_list(sel["exclude_match"]):
            ids -= atlas.match(p)
    if has_ids:
        m = atlas.mask(ids)
    elif "union" in sel:
        m = np.zeros(atlas.labels.shape, bool)
    else:
        m = atlas.labels > 0
    for s in _as_list(sel.get("union", [])):
        m = m | _select(atlas, s, within)
    for s in _as_list(sel.get("subtract", [])):
        m = m & ~_select(atlas, s, within)
    for key, val in sel.items():
        if "_" not in key or key.split("_")[0] not in _AXIS or key.split("_")[1] not in ("min", "max"):
            continue
        ax = _AXIS[key.split("_")[0]]
        v = _bound(atlas, ax, val, within)
        g = atlas.grid(ax)
        m = m & ((g >= v) if key.endswith("_min") else (g <= v))
    h = sel.get("hemisphere")
    if h is not None:
        h = str(h).strip().lower()
        if h in ("l", "left"):
            m = m & (atlas.grid(0) < atlas.midline)
        elif h in ("r", "right"):
            m = m & (atlas.grid(0) >= atlas.midline)
        elif h not in ("both", "", "bilateral"):
            raise ValueError(f"hemisphere must be left, right or both, not {sel['hemisphere']!r}")
    if "midline_within" in sel:
        m = m & (np.abs(atlas.grid(0) - atlas.midline) <= float(sel["midline_within"]))
    if "midline_beyond" in sel:
        m = m & (np.abs(atlas.grid(0) - atlas.midline) > float(sel["midline_beyond"]))
    return m


# ---------------------------------------------------------------------- region sets
def list_presets() -> dict[str, str]:
    """Built-in region sets: name -> description."""
    out = {}
    d = resources.files("ratmap") / "data" / "presets"
    for f in sorted(d.iterdir(), key=lambda p: p.name):
        if f.name.endswith(".json"):
            out[f.name[:-5]] = json.loads(f.read_text(encoding="utf-8")).get("description", "")
    return out


def load_region_set(spec) -> dict:
    """Load a region set from a JSON file path or a built-in preset name. Returns the parsed dict with
    at least a ``regions`` mapping."""
    if isinstance(spec, dict):
        rs = spec
    else:
        p = Path(spec)
        if p.suffix.lower() == ".json" and p.exists():
            rs = json.loads(p.read_text(encoding="utf-8"))
        else:
            f = resources.files("ratmap") / "data" / "presets" / f"{spec}.json"
            if not f.is_file():
                raise FileNotFoundError(f"no region-set file {spec!r} and no built-in preset of that name "
                                        f"(presets: {', '.join(list_presets())})")
            rs = json.loads(f.read_text(encoding="utf-8"))
    if "regions" not in rs or not isinstance(rs["regions"], dict):
        raise ValueError("a region set needs a 'regions' object mapping region names to selectors")
    return rs
