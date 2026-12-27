"""Atlas model: a label volume on an axis-aligned RAS grid plus a structure table with an optional hierarchy.

World coordinates are millimetres in the atlas's own space: x = right (+) / left (-), y = anterior (+) /
posterior (-), z = superior (+) / inferior (-). Atlas origins differ between atlases (they are not all
bregma-referenced), so positions given in mm are only meaningful for the atlas they were chosen on.
"""

from __future__ import annotations

import csv
import difflib
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import nibabel as nib
import numpy as np

__all__ = ["Structure", "Atlas", "read_structures", "atlas_from_files"]


@dataclass
class Structure:
    id: int
    name: str
    acronym: str = ""
    parent: int | None = None
    color: str | None = None  # "#rrggbb"


def _norm(s: str) -> str:
    return re.sub(r"\s+", " ", str(s)).strip().casefold()


def read_structures(path: str | Path) -> dict[int, Structure]:
    """Read a structure table.

    Accepted formats:
      * CSV or TSV with a header containing ``id`` and ``name`` and optionally ``acronym``, ``parent`` and
        ``color`` (``#rrggbb``). Extra columns are ignored.
      * ITK-SNAP label description files (``IDX R G B A VIS MSH "LABEL"``).
      * Plain text with one ``<id> <name>`` pair per line.
    """
    path = Path(path)
    text = path.read_text(encoding="utf-8-sig")
    lines = [ln for ln in text.splitlines() if ln.strip()]
    out: dict[int, Structure] = {}
    itk = re.compile(r'^\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+[\d.]+\s+\d+\s+\d+\s+"(.*)"\s*$')
    body = [ln for ln in lines if not ln.lstrip().startswith("#")]
    if body and all(itk.match(ln) for ln in body):
        for ln in body:
            m = itk.match(ln)
            i = int(m[1])
            if i == 0:
                continue
            out[i] = Structure(i, m[5].strip(), color="#{:02x}{:02x}{:02x}".format(*map(int, m.group(2, 3, 4))))
        return out
    head = body[0] if body else ""
    if re.search(r"(^|[,\t])\s*id\s*([,\t]|$)", head, re.I) and re.search(r"name", head, re.I):
        dialect = "excel-tab" if "\t" in head else "excel"
        rows = csv.DictReader(body, dialect=dialect)
        for r in rows:
            r = {(k or "").strip().lower(): (v or "").strip() for k, v in r.items()}
            if not r.get("id"):
                continue
            i = int(float(r["id"]))
            if i == 0:
                continue
            par = r.get("parent") or r.get("parent_id") or r.get("parent_structure_id") or ""
            col = r.get("color") or r.get("colour") or ""
            if col and not col.startswith("#"):
                col = "#" + col
            out[i] = Structure(i, r.get("name", f"label {i}"), r.get("acronym", ""),
                               int(float(par)) if par not in ("", "nan", "None") else None, col or None)
        return out
    for ln in body:
        m = re.match(r"^\s*(\d+)[\s,;:]+(.+?)\s*$", ln)
        if m and int(m[1]) != 0:
            out[int(m[1])] = Structure(int(m[1]), m[2].strip().strip('"'))
    if not out:
        raise ValueError(f"could not read any structures from {path}")
    return out


class Atlas:
    """A label atlas. Build one with :func:`ratmap.load_atlas` (built-in or fetched atlases) or
    :func:`atlas_from_files` (your own label NIfTI plus structure table)."""

    def __init__(self, labels: np.ndarray, affine: np.ndarray, structures: dict[int, Structure],
                 meta: dict | None = None, name: str = "custom"):
        labels = np.asarray(labels)
        if labels.ndim != 3:
            raise ValueError(f"atlas label volume must be 3D, got shape {labels.shape}")
        if not np.issubdtype(labels.dtype, np.integer):
            if not np.allclose(labels, np.round(labels)):
                raise ValueError("atlas label volume contains non-integer values; is this an intensity image?")
            labels = np.round(labels)
        self.labels = labels.astype(np.int32, copy=False)
        A = np.asarray(affine, float)
        off = A[:3, :3] - np.diag(np.diag(A[:3, :3]))
        if np.abs(off).max() > 1e-3 * np.abs(np.diag(A[:3, :3])).min():
            raise ValueError("oblique atlas grids are not supported; resample the atlas onto an axis-aligned grid first")
        if (np.diag(A[:3, :3]) <= 0).any():
            raise ValueError("atlas grid must be RAS-ordered with positive voxel steps (use atlas_from_files, "
                             "which reorients automatically)")
        self.affine = A
        self.vox = np.diag(A[:3, :3]).copy()
        n = self.labels.shape
        self.xs = A[0, 3] + self.vox[0] * np.arange(n[0])
        self.ys = A[1, 3] + self.vox[1] * np.arange(n[1])
        self.zs = A[2, 3] + self.vox[2] * np.arange(n[2])
        self.name = name
        self.meta = dict(meta or {})
        self.structures: dict[int, Structure] = dict(structures)
        self.present = {int(v) for v in np.unique(self.labels)} - {0}
        for i in self.present - set(self.structures):
            self.structures[i] = Structure(i, f"label {i}")
        self.children: dict[int, list[int]] = defaultdict(list)
        for s in self.structures.values():
            if s.parent is not None and s.parent in self.structures and s.parent != s.id:
                self.children[s.parent].append(s.id)
        self._brain = None
        self._midline = None

    # ------------------------------------------------------------------ geometry
    @property
    def title(self) -> str:
        return self.meta.get("title", self.name)

    @property
    def voxel_volume(self) -> float:
        """mm^3 per voxel."""
        return float(np.prod(self.vox))

    def axis_coords(self, axis: int) -> np.ndarray:
        return (self.xs, self.ys, self.zs)[axis]

    def grid(self, axis: int) -> np.ndarray:
        """World coordinate along one axis, broadcastable against the label volume."""
        c = self.axis_coords(axis)
        shape = [1, 1, 1]
        shape[axis] = len(c)
        return c.reshape(shape)

    def index_of(self, axis: int, mm: float) -> int:
        c = self.axis_coords(axis)
        return int(np.clip(round((mm - c[0]) / self.vox[axis]), 0, len(c) - 1))

    @property
    def brain(self) -> np.ndarray:
        """Brain tissue mask: every labelled voxel minus the atlas's ``brain_exclude`` selectors
        (nerves, inner ear, spinal cord and similar non-brain labels)."""
        if self._brain is None:
            from .regions import select

            b = self.labels > 0
            for sel in self.meta.get("brain_exclude", []):
                b &= ~select(self, sel, within=None)
            self._brain = b
        return self._brain

    @property
    def midline(self) -> float:
        """x (mm) of the mid-sagittal plane: from atlas metadata, else the centre of the brain mask."""
        if self._midline is None:
            m = self.meta.get("midline_mm")
            if m is None:
                ii = np.nonzero(self.brain.any(axis=(1, 2)))[0]
                w = self.brain.sum(axis=(1, 2))[ii]
                m = float((self.xs[ii] * w).sum() / w.sum())
            self._midline = float(m)
        return self._midline

    def display_mask(self) -> np.ndarray:
        """Brain mask cropped to the atlas's display limits (e.g. without the caudal brainstem)."""
        b = self.brain
        lo = self.meta.get("display_ap_min")
        hi = self.meta.get("display_ap_max")
        if lo is not None:
            b = b & (self.grid(1) >= lo)
        if hi is not None:
            b = b & (self.grid(1) <= hi)
        return b

    # ------------------------------------------------------------------ structure lookup
    def descendants(self, sid: int) -> set[int]:
        out, stack = set(), [int(sid)]
        while stack:
            i = stack.pop()
            if i in out:
                continue
            out.add(i)
            stack.extend(self.children.get(i, ()))
        return out

    def leaves_present(self, ids) -> set[int]:
        s = set()
        for i in ids:
            s |= self.descendants(i)
        return s & self.present

    def lookup(self, term) -> set[int]:
        """Label ids (present in the volume) for an id, an exact structure name or an acronym.
        A group name (e.g. ``Hippocampal formation``) returns all of its descendants."""
        if isinstance(term, (int, np.integer)) or (isinstance(term, str) and term.strip().isdigit()):
            i = int(term)
            if i not in self.structures:
                raise KeyError(f"label id {i} is not in the {self.name} atlas")
            return self.leaves_present([i])
        t = _norm(term)
        hits = [s.id for s in self.structures.values() if _norm(s.name) == t or (s.acronym and _norm(s.acronym) == t)]
        if not hits:
            raise KeyError(self._missing_msg(term))
        return self.leaves_present(hits)

    def match(self, pattern: str) -> set[int]:
        """Label ids whose structure name matches a regular expression (case-insensitive), with descendants."""
        rx = re.compile(pattern, re.I)
        hits = [s.id for s in self.structures.values() if rx.search(s.name) or (s.acronym and rx.fullmatch(s.acronym))]
        return self.leaves_present(hits)

    def resolve_name(self, term: str) -> set[int]:
        """Lenient lookup used for CSV region names: exact name/acronym first, then a unique group or
        structure whose name contains the term as whole words."""
        try:
            return self.lookup(term)
        except KeyError:
            pass
        t = _norm(term)
        rx = re.compile(r"\b" + re.escape(t) + r"\b")
        hits = [s for s in self.structures.values() if rx.search(_norm(s.name))]
        if not hits:
            raise KeyError(self._missing_msg(term))
        # prefer the highest-level matches (drop hits whose ancestor is also a hit)
        ids = {s.id for s in hits}
        top = [s.id for s in hits if not self._has_ancestor_in(s.id, ids)]
        return self.leaves_present(top)

    def _has_ancestor_in(self, sid: int, ids: set[int]) -> bool:
        seen = set()
        p = self.structures[sid].parent
        while p is not None and p in self.structures and p not in seen:
            if p in ids:
                return True
            seen.add(p)
            p = self.structures[p].parent
        return False

    def _missing_msg(self, term) -> str:
        names = [s.name for s in self.structures.values()] + [s.acronym for s in self.structures.values() if s.acronym]
        close = difflib.get_close_matches(str(term), names, n=5, cutoff=0.5)
        hint = f" Did you mean: {', '.join(repr(c) for c in close)}?" if close else ""
        return (f"{term!r} is not a structure name or acronym in the {self.name} atlas.{hint} "
                f"Run `ratmap labels {self.name} --search <text>` to browse names.")

    def search(self, text: str = "") -> list[Structure]:
        t = _norm(text)
        return sorted((s for s in self.structures.values()
                       if not t or t in _norm(s.name) or (s.acronym and t in _norm(s.acronym))), key=lambda s: s.id)

    def mask(self, ids) -> np.ndarray:
        ids = sorted({int(i) for i in ids})
        if not ids:
            return np.zeros(self.labels.shape, bool)
        return np.isin(self.labels, ids)

    def tree(self) -> list[tuple[int, Structure]]:
        """(depth, structure) pairs in hierarchy order, roots first."""
        roots = sorted((s for s in self.structures.values()
                        if s.parent is None or s.parent not in self.structures or s.parent == s.id), key=lambda s: s.id)
        out = []

        def walk(s, d):
            out.append((d, s))
            for c in sorted(self.children.get(s.id, ()), key=lambda i: self.structures[i].name.casefold()):
                walk(self.structures[c], d + 1)

        for r in roots:
            walk(r, 0)
        return out

    def __repr__(self) -> str:
        return (f"Atlas({self.name!r}, shape={self.labels.shape}, voxel={tuple(np.round(self.vox, 4))} mm, "
                f"{len(self.present)} labels)")


def atlas_from_files(labels_path: str | Path, structures_path: str | Path | None = None,
                     meta: dict | None = None, name: str | None = None) -> Atlas:
    """Load any label NIfTI (reoriented to RAS automatically) with an optional structure table."""
    img = nib.as_closest_canonical(nib.load(str(labels_path)))
    data = np.asanyarray(img.dataobj)
    if data.ndim == 4 and data.shape[3] == 1:
        data = data[..., 0]
    structures = read_structures(structures_path) if structures_path else {}
    return Atlas(data, img.affine, structures, meta, name or Path(labels_path).name.split(".")[0])
