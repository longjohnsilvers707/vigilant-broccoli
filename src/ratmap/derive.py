"""Custom ("mini") atlases: turn a region set drawn on a parent atlas (for example the way your lab dissects
the brain) into a stand-alone atlas whose labels are exactly your regions.

    >>> import ratmap
    >>> mini = ratmap.derive_atlas("sigma", "my_regions.json", name="my_dissection")
    >>> ratmap.save_atlas(mini, "my_dissection")          # folder usable as --atlas my_dissection
    >>> hm = ratmap.Heatmap.from_csv("values.csv", "my_dissection")

The derived atlas lives on the parent's voxel grid, so every figure type works with it. Brain-tissue rules of
the parent (nerves, inner ear ...) are baked in: non-brain voxels never enter a region, and an optional
"Rest of brain" label keeps the outline of the whole brain for figure context.
"""

from __future__ import annotations

import csv
import json
import shutil
import warnings
from pathlib import Path

import nibabel as nib
import numpy as np

from . import __version__
from .atlas import Atlas, Structure
from .colors import qualitative_colors
from .regions import load_region_set, select

__all__ = ["derive_atlas", "save_atlas", "REST_NAME"]

REST_NAME = "Rest of brain"
GROUP_BASE = 2000  # ids for groups from the region set's "groups" mapping
PARENT_BASE = 1000  # ids for the bilateral parent of hemisphere-split regions
ROOT_ID = 10000


def _parent_meta(parent: Atlas) -> dict:
    keys = ("name", "title", "citation", "doi", "url", "license", "species", "strain", "modality")
    out = {k: parent.meta.get(k) for k in keys if parent.meta.get(k)}
    out["name"] = parent.name
    out.setdefault("title", parent.title)
    return out


def derive_atlas(atlas, region_set, name: str = "custom", *, split_hemispheres: bool = False,
                 rest: bool | str = True, title: str | None = None) -> Atlas:
    """Build a custom atlas from a region set.

    Parameters
    ----------
    atlas : Atlas or str
        Parent atlas (``"sigma"``, ``"fischer344"``, ``"whs"``, a folder, or an :class:`Atlas`).
    region_set : dict, path or preset name
        ``{"regions": {name: selector, ...}}`` (see :mod:`ratmap.regions`). Optional extra keys:
        ``"groups": {group name: [region names]}`` adds parent structures (a values table can then name the
        group), and ``"colors": {region name: "#rrggbb"}`` sets the label colours.
    split_hemispheres : bool
        Give every region separate left and right labels (``"Hippocampus (left)"`` ...); the bilateral name
        still selects both.
    rest : bool or str
        Add one label for all remaining brain tissue (``True`` names it "Rest of brain"; a string sets the
        name; ``False`` leaves it out, so only your regions count as brain).
    """
    from .registry import load_atlas

    parent = load_atlas(atlas) if isinstance(atlas, str) else atlas
    rs = load_region_set(region_set)
    defs = rs["regions"]
    if not defs:
        raise ValueError("the region set has no regions")
    names = list(defs)
    if len({n.casefold() for n in names}) != len(names):
        raise ValueError("region names must be unique (ignoring case)")
    rest_name = REST_NAME if rest is True else (str(rest) if rest else None)
    if rest_name and rest_name.casefold() in {n.casefold() for n in names}:
        raise ValueError(f"a region is already called {rest_name!r}; pass another rest name")

    masks = []
    for n in names:
        m = select(parent, defs[n])
        if not m.any():
            raise ValueError(f"region {n!r} selects no brain voxels in the {parent.name} atlas")
        masks.append(m)
    # overlaps: the smaller (more specific) region keeps shared voxels, as in Heatmap
    sizes = [int(m.sum()) for m in masks]
    idx = np.zeros(parent.labels.shape, np.int16)
    for k in sorted(range(len(names)), key=lambda i: -sizes[i]):
        idx[masks[k]] = k + 1
    for k, n in enumerate(names):
        lost = sizes[k] - int((idx == k + 1).sum())
        if lost:
            won = np.bincount(idx[masks[k] & (idx != k + 1)]).argmax()
            warnings.warn(f"{n!r} overlaps {names[won - 1]!r} by {lost} voxels "
                          f"({lost * parent.voxel_volume:.2f} mm³); they go to the smaller region, "
                          f"{names[won - 1]!r}", stacklevel=2)
    del masks

    colors = {k.casefold(): v for k, v in (rs.get("colors") or {}).items()}
    qcols = qualitative_colors(len(names) + 1)
    st: dict[int, Structure] = {ROOT_ID: Structure(ROOT_ID, "Brain", "", None)}
    groups = rs.get("groups") or {}
    region_parent = {}
    for g_i, (g, members) in enumerate(groups.items()):
        gid = GROUP_BASE + g_i
        if g.casefold() in {n.casefold() for n in names}:
            raise ValueError(f"group {g!r} has the same name as a region")
        st[gid] = Structure(gid, g, "", ROOT_ID)
        for mname in members:
            match = [n for n in names if n.casefold() == str(mname).casefold()]
            if not match:
                raise ValueError(f"group {g!r} lists {mname!r}, which is not a region in the set")
            region_parent[match[0]] = gid
    labels = np.zeros(parent.labels.shape, np.int16)
    mid = parent.grid(0) < parent.midline
    if split_hemispheres and 2 * len(names) + 2 >= PARENT_BASE:
        raise ValueError(f"too many regions to split ({len(names)}); at most {PARENT_BASE // 2 - 2}")
    for k, n in enumerate(names):
        col = colors.get(n.casefold()) or qcols[k]
        par = region_parent.get(n, ROOT_ID)
        m = idx == k + 1
        if split_hemispheres:
            pid = PARENT_BASE + k + 1
            st[pid] = Structure(pid, n, "", par, col)
            lid, rid = 2 * k + 1, 2 * k + 2
            st[lid] = Structure(lid, f"{n} (left)", "", pid, col)
            st[rid] = Structure(rid, f"{n} (right)", "", pid, col)
            labels[m & mid] = lid
            labels[m & ~mid] = rid
        else:
            st[k + 1] = Structure(k + 1, n, "", par, col)
            labels[m] = k + 1
    if rest_name:
        rid = (2 * len(names) + 1) if split_hemispheres else len(names) + 1
        st[rid] = Structure(rid, rest_name, "", ROOT_ID, "#d9d9d9")
        labels[parent.brain & (labels == 0)] = rid

    pm = parent.meta
    meta = {
        "name": name,
        "title": title or f"{name} (custom atlas on {parent.title})",
        "species": pm.get("species", ""),
        "strain": pm.get("strain", ""),
        "derived_from": _parent_meta(parent),
        # figures cite the parent atlas: keep its citation and doi at the top level
        "citation": pm.get("citation", ""),
        "doi": pm.get("doi", ""),
        "license": f"Derived from {parent.title}; that atlas's terms apply. " + (pm.get("license") or ""),
        "brain_exclude": [],
        "midline_mm": float(parent.midline),
        "region_set": rs,
        "options": {"split_hemispheres": bool(split_hemispheres), "rest": rest_name},
        "created_with": f"ratmap {__version__}",
    }
    for k in ("display_ap_min", "display_ap_max"):
        if pm.get(k) is not None:
            meta[k] = pm[k]
    if rest_name:
        meta["context_labels"] = [rid]
    out = Atlas(labels, parent.affine, st, {k: v for k, v in meta.items() if v not in ("", None)}, name)
    out.parent_atlas = parent  # not saved; lets save_atlas find a template image next to the parent
    return out


def _parent_folder(parent: Atlas) -> Path | None:
    try:
        from .registry import _folder_for  # read-only use of the registry's lookup
    except ImportError:  # pragma: no cover
        return None
    try:
        return _folder_for(parent.name)
    except Exception:  # pragma: no cover - registry layout changed
        return None


def save_atlas(atlas: Atlas, folder: str | Path) -> Path:
    """Write ``labels.nii.gz``, ``structures.csv`` and ``atlas.json`` to ``folder`` (created if needed), so
    the atlas loads with ``ratmap.load_atlas(folder)`` or ``--atlas folder`` on the command line. A template
    image next to the parent atlas (``template.nii.gz`` or the parent's ``meta["template"]``) is copied too."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    img = nib.Nifti1Image(np.asarray(atlas.labels).astype(np.int16), atlas.affine)
    img.header.set_xyzt_units("mm")
    img.set_qform(atlas.affine, 1)
    img.set_sform(atlas.affine, 1)
    nib.save(img, folder / "labels.nii.gz")
    with open(folder / "structures.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["id", "name", "acronym", "parent", "color"])
        for i in sorted(atlas.structures):
            s = atlas.structures[i]
            w.writerow([s.id, s.name, s.acronym, "" if s.parent is None else s.parent, s.color or ""])
    # internal keys (e.g. "_folder", a local path) never go into a file people may share
    meta = {k: v for k, v in atlas.meta.items() if not str(k).startswith("_")}
    if isinstance(meta.get("derived_from"), dict):
        meta["derived_from"] = {k: v for k, v in meta["derived_from"].items() if not str(k).startswith("_")}
    meta["shape"] = list(atlas.labels.shape)
    meta["resolution_mm"] = [round(float(v), 6) for v in atlas.vox]
    parent = getattr(atlas, "parent_atlas", None)
    if parent is not None:
        pf = _parent_folder(parent)
        cand = []
        if pf is not None:
            if parent.meta.get("template"):
                cand.append(pf / str(parent.meta["template"]))
            cand.append(pf / "template.nii.gz")
        for c in cand:
            if c.is_file():
                shutil.copyfile(c, folder / c.name)
                meta["template"] = c.name
                break
        else:
            meta.pop("template", None)
    (folder / "atlas.json").write_text(json.dumps(meta, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    try:
        from .registry import _load_folder

        _load_folder.cache_clear()
    except ImportError:  # pragma: no cover
        pass
    return folder
