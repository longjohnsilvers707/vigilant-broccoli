"""The Heatmap object: atlas + region definitions + values + colour scale, ready to render."""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .atlas import Atlas
from .colors import THEMES, ColorScale, make_scale, qualitative_colors
from .regions import load_region_set, select
from .registry import load_atlas
from .values import Entry, Values, read_values

__all__ = ["Heatmap", "MappedRegion"]


@dataclass
class MappedRegion:
    entry: Entry
    mask: np.ndarray
    color: str  # hex
    selector: object
    label_ids: set

    @property
    def name(self) -> str:
        return self.entry.key

    @property
    def nvox(self) -> int:
        return int(self.mask.sum())


class Heatmap:
    """Map one value per region onto an atlas.

    >>> hm = Heatmap.from_csv("values.csv", atlas="sigma", groups=("control", "treated"))
    >>> hm.slices("figure")          # 2D slice figure (png/pdf/svg)
    >>> hm.views("figure_3d")        # 3D multi-view figure (needs pyvista)
    >>> hm.html("viewer.html")       # interactive 3D page
    """

    def __init__(self, atlas: Atlas | str, values: Values, regions: dict | str | None = None, *,
                 cmap: str | None = None, vmin: float | None = None, vmax: float | None = None,
                 center: float | None = None, scale: str = "auto", bins: int | None = None,
                 reverse: bool = False, mode: str = "values", theme: str = "light",
                 label: str | None = None, qualitative: str = "tab20"):
        self.atlas = load_atlas(atlas) if isinstance(atlas, str) else atlas
        self.values = values
        self.region_set = load_region_set(regions) if regions is not None else {"regions": {}}
        rs_atlas = self.region_set.get("atlas")
        if rs_atlas and rs_atlas != self.atlas.name:
            warnings.warn(f"region set was written for the {rs_atlas!r} atlas but the {self.atlas.name!r} atlas is in "
                          f"use; label names may not resolve", stacklevel=2)
        if mode not in ("values", "categorical", "atlas"):
            raise ValueError("mode must be 'values', 'categorical' or 'atlas'")
        self.mode = mode
        if theme not in THEMES:
            raise ValueError(f"theme must be one of {', '.join(THEMES)}")
        self.theme = THEMES[theme]
        self.theme_name = theme
        self.label = label or (values.label if mode == "values" else "")
        self.scale: ColorScale | None = None
        if mode == "values":
            vals = [e.value for e in values.entries]
            if not any(math.isfinite(v) for v in vals):
                raise ValueError("no numeric values to colour; use mode='categorical' for a region-only table")
            self.scale = make_scale(vals, values.transform, cmap, vmin, vmax, center, scale, bins, reverse,
                                    nan_color=self.theme["nan"])
        self.regions: list[MappedRegion] = []
        self._map(qualitative)

    # ------------------------------------------------------------------ construction
    @classmethod
    def from_csv(cls, path, atlas: Atlas | str = "sigma", regions: dict | str | None = None, *,
                 value_column: str | None = None, groups=None, transform: str | None = None, **kw) -> Heatmap:
        mode = kw.get("mode", "values")
        vals = read_values(path, value_column, groups, transform, allow_missing_values=mode != "values")
        return cls(atlas, vals, regions, **kw)

    def _map(self, qualitative: str):
        A = self.atlas
        defs = self.region_set["regions"]
        # exact (case-insensitive) match of the region-set keys
        lower = {k.casefold(): k for k in defs}
        claimed = np.zeros(A.labels.shape, np.int16)
        qcols = qualitative_colors(len(self.values.entries), qualitative)
        for k, e in enumerate(self.values.entries):
            key = lower.get(e.region.casefold())
            alias = {a.casefold(): v for a, v in A.meta.get("aliases", {}).items()}.get(e.region.casefold())
            if key is not None:
                sel = defs[key]
                mask = select(A, sel)
            elif alias is not None:
                sel = alias
                mask = select(A, sel)
            else:
                sel = e.region
                try:
                    ids = A.resolve_name(e.region)
                except KeyError as err:
                    extra = (" It is not in the region set either." if defs else
                             " Pass a region set (--regions) to define custom regions.")
                    raise KeyError((err.args[0] if err.args else str(err)) + extra) from None
                mask = A.mask(ids) & A.brain
            if e.hemisphere == "L":
                mask = mask & (A.grid(0) < A.midline)
            elif e.hemisphere == "R":
                mask = mask & (A.grid(0) >= A.midline)
            if not mask.any():
                raise ValueError(f"region {e.key!r} selects no voxels in the {A.name} atlas")
            if self.mode == "values":
                col = self.scale.hex(e.value)
            elif self.mode == "atlas":
                ids = sorted(set(np.unique(A.labels[mask]).tolist()) - {0})
                cs = [A.structures[i].color for i in ids if A.structures.get(i) and A.structures[i].color]
                col = cs[0] if cs else qcols[k]
            else:
                col = qcols[k]
            self.regions.append(MappedRegion(e, mask, col, sel, set(np.unique(A.labels[mask]).tolist()) - {0}))
        # Overlaps: paint the largest regions first so the more specific (smaller) region keeps shared voxels.
        sizes = [r.nvox for r in self.regions]
        for k in sorted(range(len(self.regions)), key=lambda i: -sizes[i]):
            claimed[self.regions[k].mask] = k + 1
        for k, r in enumerate(self.regions):
            lost = int(r.mask.sum() - (claimed == k + 1).sum())
            if lost:
                won = np.bincount(claimed[r.mask & (claimed != k + 1)]).argmax()
                warnings.warn(f"{r.name!r} overlaps {self.regions[won - 1].name!r} by {lost} voxels "
                              f"({lost * A.voxel_volume:.2f} mm³); shared voxels are drawn as the smaller region, "
                              f"{self.regions[won - 1].name!r}", stacklevel=3)
        self.index = claimed
        for k, r in enumerate(self.regions):
            r.mask = claimed == k + 1

    # ------------------------------------------------------------------ reporting
    def report(self) -> list[dict]:
        """One row per mapped region: voxels, volume, labels used."""
        A = self.atlas
        out = []
        for r in self.regions:
            names = sorted(A.structures[i].name for i in r.label_ids if i in A.structures)
            out.append({"region": r.name, "value": r.entry.display, "sig": r.entry.sig, "color": r.color,
                        "voxels": r.nvox, "volume_mm3": round(r.nvox * A.voxel_volume, 3),
                        "n_labels": len(r.label_ids), "labels": "; ".join(names)})
        return out

    def label_volume(self) -> np.ndarray:
        """int16 volume: 0 = unmapped, k = k-th region (1-based) in table order."""
        return self.index.copy()

    def save_nifti(self, path: str | Path, kind: str = "index"):
        """Write the painted map as NIfTI on the atlas grid: ``index`` (region numbers) or ``value``."""
        import nibabel as nib

        if kind == "index":
            data = self.index.astype(np.int16)
        elif kind == "value":
            data = np.full(self.index.shape, np.nan, np.float32)
            for k, r in enumerate(self.regions):
                data[self.index == k + 1] = r.entry.value
        else:
            raise ValueError("kind must be 'index' or 'value'")
        nib.save(nib.Nifti1Image(data, self.atlas.affine), str(path))

    # ------------------------------------------------------------------ outputs
    def slices(self, out, **kw):
        from .slices import render_slices

        return render_slices(self, out, **kw)

    def views(self, out, **kw):
        from .render3d import render_views

        return render_views(self, out, **kw)

    def html(self, out, **kw):
        from .web import write_html

        return write_html(self, out, **kw)
