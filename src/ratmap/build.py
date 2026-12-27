"""Converters that turn published atlas releases into ratmap's atlas folder format.

An atlas folder holds ``labels.nii.gz`` (int16 labels, RAS), ``structures.csv`` (id, name, acronym,
parent, color), ``atlas.json`` (metadata: title, citation, licence, brain_exclude selectors ...) and,
optionally, ``template.nii.gz`` (a greyscale MRI on the label grid, uint8, used as a figure underlay).

Used by ``tools/build_atlases.py`` (bundled atlases) and by ``ratmap fetch`` (atlases downloaded on demand).
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import nibabel as nib
import numpy as np

from .atlas import Structure

__all__ = ["mode_downsample", "mean_downsample", "write_atlas_folder", "write_template", "whs_from_brainglobe"]


def mode_downsample(labels: np.ndarray, f: int, min_fill: float = 0.5) -> np.ndarray:
    """Block-mode downsampling of a label volume by an integer factor.

    A block becomes background unless at least ``min_fill`` of it is labelled; otherwise it takes the most
    common non-zero label (thin structures survive better than with nearest-neighbour sampling).
    Exact for any factor, but memory grows with f**3, so very large volumes are processed in slabs.
    """
    L = np.asarray(labels)
    n = [s // f * f for s in L.shape]
    L = L[: n[0], : n[1], : n[2]]
    out = np.zeros([s // f for s in n], dtype=np.int32)
    slab = max(1, int(2e7 // (L.shape[1] * L.shape[2])) // f * f)
    for i0 in range(0, n[0], slab):
        blk = L[i0:i0 + slab].astype(np.int32)
        b = blk.reshape(blk.shape[0] // f, f, n[1] // f, f, n[2] // f, f).transpose(0, 2, 4, 1, 3, 5)
        b = b.reshape(b.shape[:3] + (f ** 3,))
        filled = (b > 0).mean(-1) >= min_fill
        s = np.sort(np.where(b > 0, b, np.iinfo(np.int32).max), axis=-1)
        best = s[..., 0].copy()
        best_n = np.zeros(best.shape, np.int32)
        for k in range(f ** 3):
            v = s[..., k]
            cnt = (s == v[..., None]).sum(-1)
            upd = (cnt > best_n) & (v != np.iinfo(np.int32).max)
            best = np.where(upd, v, best)
            best_n = np.where(upd, cnt, best_n)
        out[i0 // f:(i0 + slab) // f] = np.where(filled, best, 0)
    return out


def mean_downsample(vol: np.ndarray, f: int) -> np.ndarray:
    """Block-mean downsampling of an intensity volume by an integer factor (float32)."""
    v = np.asarray(vol, dtype=np.float32)
    n = [s // f * f for s in v.shape]
    v = v[: n[0], : n[1], : n[2]]
    return v.reshape(n[0] // f, f, n[1] // f, f, n[2] // f, f).mean(axis=(1, 3, 5))


def write_template(out: str | Path, data: np.ndarray, affine: np.ndarray, mask: np.ndarray | None = None) -> Path:
    """Write a greyscale template as uint8 (0.5th-99.5th percentile inside ``mask`` mapped to 0-255), RAS."""
    out = Path(out)
    d = np.asarray(data, dtype=np.float32)
    sel = d[mask > 0] if mask is not None and np.any(mask) else d[d > 0]
    lo, hi = np.percentile(sel, [0.5, 99.5]) if sel.size else (0.0, 1.0)
    u8 = np.clip((d - lo) / max(hi - lo, 1e-9) * 255, 0, 255).round().astype(np.uint8)
    img = nib.as_closest_canonical(nib.Nifti1Image(u8, affine))
    hdr = nib.Nifti1Image(np.asarray(img.dataobj).astype(np.uint8), img.affine)
    hdr.header.set_xyzt_units("mm")
    hdr.set_qform(img.affine, 1)
    hdr.set_sform(img.affine, 1)
    nib.save(hdr, out)
    return out


def write_atlas_folder(out: str | Path, labels: np.ndarray, affine: np.ndarray, structures: dict[int, Structure],
                       meta: dict, template: np.ndarray | None = None) -> Path:
    """Write labels (int16, RAS), structures.csv (only structures present or with present descendants),
    atlas.json and, if given, ``template`` (greyscale image on the same grid as ``labels``) as template.nii.gz."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    img = nib.as_closest_canonical(nib.Nifti1Image(np.asarray(labels).astype(np.int16), affine))
    data = np.asarray(img.dataobj).astype(np.int16)
    present = {int(v) for v in np.unique(data)} - {0}
    keep = set()
    for i in present:
        j, seen = i, set()
        while j is not None and j in structures and j not in seen:
            keep.add(j)
            seen.add(j)
            j = structures[j].parent
    for i in present - set(structures):
        structures[i] = Structure(i, f"label {i}")
        keep.add(i)
    hdr = nib.Nifti1Image(data, img.affine)
    hdr.header.set_xyzt_units("mm")
    hdr.set_qform(img.affine, 1)
    hdr.set_sform(img.affine, 1)
    nib.save(hdr, out / "labels.nii.gz")
    with open(out / "structures.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["id", "name", "acronym", "parent", "color"])
        for i in sorted(keep):
            s = structures[i]
            w.writerow([s.id, s.name, s.acronym, "" if s.parent is None or s.parent not in keep else s.parent, s.color or ""])
    meta = dict(meta)
    if template is not None:
        if np.shape(template) != np.shape(labels):
            raise ValueError(f"template shape {np.shape(template)} differs from labels {np.shape(labels)}")
        write_template(out / "template.nii.gz", template, affine, np.asarray(labels) > 0)
        meta["template"] = "template.nii.gz"
    meta["shape"] = list(data.shape)
    meta["resolution_mm"] = [round(float(v), 6) for v in np.diag(img.affine)[:3]]
    (out / "atlas.json").write_text(json.dumps(meta, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return out


def read_brainglobe_structures(path: str | Path) -> dict[int, Structure]:
    """BrainGlobe structures.csv (name, acronym, id, structure_id_path, parent_structure_id)."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            par = (r.get("parent_structure_id") or "").strip()
            out[int(r["id"])] = Structure(int(r["id"]), r["name"].strip(), (r.get("acronym") or "").strip(),
                                          int(float(par)) if par not in ("", "nan") else None)
    return out


WHS_ALIASES = {
    "Hippocampus": ["Cornu Ammonis", "Dentate gyrus", "Fasciola cinereum"],
    "Cortex": {"labels": ["Cerebral cortex"], "exclude": ["Hippocampal formation"]},
    "Thalamus": "Dorsal thalamus",
    "Striatum": "Striatum",
    "Hypothalamus": "Hypothalamus",
    "Cerebellum": "Cerebellum",
    "Midbrain": "Mesencephalon",
    "Brainstem": {"labels": ["Mesencephalon", "Rhombencephalon", "White matter of the brainstem"],
                  "exclude": ["Cerebellum"]},
    "White matter": "White matter",
    "Corpus callosum": "corpus callosum and associated subcortical white matter",
    "Ventricles": "Ventricular system",
    "Olfactory bulb": "Olfactory bulb",
    "Septum": "Septal region",
}

WHS_META = {
    "name": "whs",
    "title": "Waxholm Space atlas of the Sprague Dawley rat brain, v4",
    "species": "Rattus norvegicus",
    "strain": "Sprague Dawley",
    "modality": "ex vivo MRI / DTI",
    "citation": "Kleven H, Bjerke IE, Clascá F, et al. Waxholm Space atlas of the rat brain: a 3D atlas "
                "supporting cross-modal integration. Nat Methods 20, 1822-1829 (2023).",
    "doi": "10.1038/s41592-023-02034-3",
    "url": "https://www.nitrc.org/projects/whs-sd-atlas",
    "source": "BrainGlobe whs_sd_rat_39um v1.2 (https://gin.g-node.org/BrainGlobe/atlases)",
    "license": "See the Waxholm Space atlas terms at NITRC/EBRAINS. Downloaded by the user on demand; not "
               "redistributed with ratmap.",
    # not brain tissue: the inner ear group (cochlea, vestibular apparatus, spiral ganglion, cochlear and
    # vestibular nerves), spinal cord and the extracranial cranial nerves. Fibre tracts inside the brainstem
    # (genu / ascending fibres of the facial nerve) stay in.
    "brain_exclude": [{"labels": ["Inner ear", "spinal cord", "optic nerve", "facial nerve, unspecified",
                                  "trigeminal nerve"]}],
    "aliases": WHS_ALIASES,
}


def whs_from_brainglobe(src: str | Path, out: str | Path, factor: int = 3) -> Path:
    """Convert an extracted BrainGlobe ``whs_sd_rat_39um_v1.2`` folder (orientation "asr": axis0 anterior to
    posterior, axis1 superior to inferior, axis2 right to left) to a ratmap atlas folder at 39 um x factor,
    using block-mode downsampling."""
    try:
        import tifffile
    except ImportError as e:  # pragma: no cover - depends on environment
        raise ImportError('converting the Waxholm atlas needs tifffile: pip install "ratmap[whs]"') from e

    src = Path(src)
    meta_bg = json.loads((src / "metadata.json").read_text(encoding="utf-8"))
    if meta_bg.get("orientation") != "asr":
        raise ValueError(f"unexpected BrainGlobe orientation {meta_bg.get('orientation')!r}")
    r = float(meta_bg["resolution"][0]) / 1000.0
    ann = tifffile.memmap(src / "annotation.tiff")
    n = ann.shape
    slab = factor * 16
    parts = []
    for i in range(0, n[0] // factor * factor, slab):
        parts.append(mode_downsample(np.asarray(ann[i:i + slab]), factor))
    lab = np.concatenate(parts, 0)
    rr = r * factor
    M = np.array([[0, 0, -rr], [-rr, 0, 0], [0, -rr, 0]], float)  # x=-axis2, y=-axis0, z=-axis1
    aff = np.eye(4)
    aff[:3, :3] = M
    aff[:3, 3] = -M @ ((np.array(lab.shape) - 1) / 2)
    tmpl = None
    if (src / "reference.tiff").is_file():  # greyscale MRI for figure underlays
        ref = tifffile.memmap(src / "reference.tiff")
        parts = [mean_downsample(np.asarray(ref[i:i + slab]), factor)
                 for i in range(0, n[0] // factor * factor, slab)]
        tmpl = np.concatenate(parts, 0)[: lab.shape[0], : lab.shape[1], : lab.shape[2]]
    st = read_brainglobe_structures(src / "structures.csv")
    meta = dict(WHS_META)
    meta["converted"] = f"block-mode downsampled x{factor} from 39 um"
    return write_atlas_folder(out, lab, aff, st, meta, template=tmpl)
