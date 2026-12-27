"""Colour scales: palettes, normalisation, discrete bins, tick labels and themes."""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import matplotlib as mpl
import numpy as np
from matplotlib.colors import BoundaryNorm, Colormap, LinearSegmentedColormap, ListedColormap, Normalize, to_hex

__all__ = ["PALETTES", "ColorScale", "make_scale", "get_cmap", "qualitative_colors", "THEMES", "list_palettes"]

# ratmap's own palettes (any matplotlib colormap name also works, e.g. viridis, magma, cividis, RdBu_r, PuOr)
PALETTES: dict[str, tuple[str, list[str], str]] = {
    "ratmap": ("diverging", ["#0e3d7e", "#338ced", "#efefef", "#ec4647", "#7a1516"], "blue - grey - red (default diverging)"),
    "ratmap-teal": ("diverging", ["#003c4d", "#2b9aa8", "#f1f1ef", "#e8a33d", "#7a3a00"], "teal - grey - amber"),
    "ratmap-purple": ("diverging", ["#3b0f70", "#8c6bb1", "#f2f0f2", "#5cae6f", "#0b4d26"], "purple - grey - green (colour-blind safe)"),
    "heat": ("sequential", ["#fff7ec", "#fdd49e", "#fc8d59", "#d7301f", "#7f0000"], "white - orange - dark red"),
    "ice": ("sequential", ["#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"], "white - blue"),
    "mono": ("sequential", ["#f5f5f5", "#bdbdbd", "#737373", "#252525"], "light grey - black (print)"),
}
_MPL_DIVERGING = {"RdBu", "RdBu_r", "coolwarm", "bwr", "seismic", "PuOr", "PuOr_r", "BrBG", "BrBG_r", "PiYG", "PiYG_r",
                  "PRGn", "PRGn_r", "RdYlBu", "RdYlBu_r", "RdGy", "RdGy_r", "Spectral", "Spectral_r", "vanimo",
                  "berlin", "managua", "RdYlGn", "RdYlGn_r", "coolwarm_r", "bwr_r"}

THEMES = {
    "light": dict(bg="#ffffff", ink="#1f1f1f", ink2="#6b6b6b", tissue="#ededed", hatch="#fbfbfb",
                  edge="#2a2a2a", nan="#d9d9d9", glass="#b4bcc6"),
    "dark": dict(bg="#121417", ink="#eceff2", ink2="#a0a8b3", tissue="#2a2f36", hatch="#22262c",
                 edge="#d8dde3", nan="#555b63", glass="#7d8794"),
}


def list_palettes() -> dict[str, str]:
    return {k: f"{v[0]}: {v[2]}" for k, v in PALETTES.items()}


def get_cmap(spec: str | Colormap | None, reverse: bool = False) -> tuple[Colormap, bool]:
    """Return (colormap, is_diverging). ``spec`` is a ratmap palette, a matplotlib name, or a comma-separated
    list of colours (``"#2166ac,#f7f7f7,#b2182b"``; an odd count with a light middle reads as diverging)."""
    if isinstance(spec, Colormap):
        cm, div = spec, False
    elif spec is None:
        cm, div = None, None
    elif "," in spec:
        cols = [c.strip() for c in spec.split(",") if c.strip()]
        if len(cols) < 2:
            raise ValueError("a custom palette needs at least two colours")
        try:
            cm = LinearSegmentedColormap.from_list("custom", cols)
        except ValueError as e:
            raise ValueError(f"could not read colours {spec!r}: {e}") from None
        div = len(cols) % 2 == 1 and len(cols) >= 3
    elif spec in PALETTES:
        kind, cols, _ = PALETTES[spec]
        cm, div = LinearSegmentedColormap.from_list(spec, cols), kind == "diverging"
    else:
        try:
            cm = mpl.colormaps[spec]
        except KeyError:
            raise ValueError(f"unknown palette {spec!r}; use a ratmap palette ({', '.join(PALETTES)}), any "
                             f"matplotlib colormap name, or a comma-separated list of colours") from None
        div = spec in _MPL_DIVERGING
    if cm is not None and reverse:
        cm = cm.reversed()
    return cm, div


def qualitative_colors(n: int, name: str = "tab20") -> list[str]:
    """``n`` distinct colours: cycles a qualitative (listed) palette, or samples a continuous one evenly."""
    cm = mpl.colormaps[name]
    if isinstance(cm, ListedColormap):
        cols = list(cm.colors)
        return [to_hex(cols[i % len(cols)]) for i in range(n)]
    return [to_hex(cm(i / max(n - 1, 1))) for i in range(n)]


def _nice_ceil(x: float) -> float:
    if x <= 0 or not math.isfinite(x):
        return 1.0
    e = 10 ** math.floor(math.log10(x))
    for m in (1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10):
        if m * e >= x - 1e-12:
            return m * e
    return 10 * e


@dataclass
class ColorScale:
    cmap: Colormap
    norm: Normalize
    transform: str = "none"
    center: float | None = None
    nan_color: str = "#d9d9d9"
    ticks: list[float] = field(default_factory=list)
    tick_labels: list[str] = field(default_factory=list)
    diverging: bool = False

    def rgba(self, v: float):
        if v is None or not math.isfinite(v):
            return mpl.colors.to_rgba(self.nan_color)
        return self.cmap(self.norm(v))

    def hex(self, v: float) -> str:
        return to_hex(self.rgba(v), keep_alpha=False)

    def stops(self, n: int = 11) -> list[str]:
        """Evenly spaced colours across the scale, for legends outside matplotlib."""
        lo, hi = self.norm.vmin, self.norm.vmax
        return [self.hex(lo + (hi - lo) * i / (n - 1)) for i in range(n)]

    def frac(self, v: float) -> float:
        lo, hi = self.norm.vmin, self.norm.vmax
        return (v - lo) / (hi - lo) if hi > lo else 0.5


def _ticks(transform: str, lo: float, hi: float, bins_edges=None) -> tuple[list[float], list[str]]:
    if bins_edges is not None:
        pos = list(bins_edges)
    elif transform == "fold":
        cands = [2.0 ** k for k in range(-6, 7)]
        pos = [math.log2(c) for c in cands if lo - 1e-9 <= math.log2(c) <= hi + 1e-9]
        if len(pos) > 7:
            pos = pos[:: math.ceil(len(pos) / 7)]
        if len(pos) < 3:
            pos = list(np.linspace(lo, hi, 5))
    else:
        pos = list(mpl.ticker.MaxNLocator(nbins=5).tick_values(lo, hi))
        pos = [p for p in pos if lo - 1e-9 <= p <= hi + 1e-9]
    labs = []
    for p in pos:
        if transform == "fold":
            f = 2.0 ** p
            labs.append(f"{f:.3g}×" if f >= 1 else f"{f:.2g}×")
        elif transform == "percent":
            labs.append(f"{p:+.0f}%" if abs(p) > 1e-9 else "0%")
        elif transform in ("log2fold", "difference"):
            labs.append(f"{p:+.3g}" if abs(p) > 1e-12 else "0")
        else:
            labs.append(f"{p:.3g}")
    return pos, labs


def make_scale(values, transform: str = "none", cmap: str | None = None, vmin: float | None = None,
               vmax: float | None = None, center: float | None = None, scale: str = "auto",
               bins: int | None = None, reverse: bool = False, nan_color: str = "#d9d9d9") -> ColorScale:
    """Build a colour scale for a set of values.

    ``scale``: ``auto`` (symmetric about the centre for diverging data, else min to max), ``symmetric``,
    ``minmax`` or ``robust`` (2nd to 98th percentile). ``vmin``/``vmax`` override the limits. ``bins`` makes a
    stepped (classed) scale with that many colours. For fold changes the scale is in log2 units."""
    v = np.array([x for x in values if x is not None and math.isfinite(x)], float)
    if transform == "fold":
        # user-facing limits for fold are given as ratios (e.g. 0.5 and 2)
        vmin = math.log2(vmin) if vmin is not None else None
        vmax = math.log2(vmax) if vmax is not None else None
    cm, div = get_cmap(cmap, reverse)
    if center is None and transform in ("fold", "log2fold", "percent", "difference"):
        center = 0.0
    if cm is None:
        cm, div = get_cmap("ratmap" if center is not None else "viridis", reverse)
    if div and center is None:
        center = 0.0 if (v.size and v.min() < 0 < v.max()) else None
    sym = scale == "symmetric" or (scale == "auto" and center is not None)
    if v.size == 0:
        lo, hi = (vmin if vmin is not None else 0.0), (vmax if vmax is not None else 1.0)
    elif sym:
        c = center or 0.0
        dev = float(np.max(np.abs(v - c))) or 1.0
        lim = math.ceil(dev * 4) / 4 if transform in ("fold", "log2fold") else _nice_ceil(dev)
        if transform == "fold":
            lim = max(lim, 1.0)  # never stretch less than 0.5x - 2x across the scale
            if bins:
                lim = float(math.ceil(lim))  # whole doublings, so class edges are tidy ratios
        lo, hi = c - lim, c + lim
    else:
        if scale == "robust" and v.size >= 5:
            a, b = np.percentile(v, [2, 98])
        else:
            a, b = float(v.min()), float(v.max())
        if a == b:
            a, b = a - 0.5, b + 0.5
        loc = mpl.ticker.MaxNLocator(nbins=5)
        tv = loc.tick_values(a, b)
        lo, hi = float(tv[0]), float(tv[-1])
    if vmin is not None:
        lo = float(vmin)
    if vmax is not None:
        hi = float(vmax)
    if not hi > lo:
        raise ValueError(f"colour limits must satisfy vmin < vmax (got {lo:g}, {hi:g})")
    edges = None
    if bins:
        if bins < 2:
            raise ValueError("bins must be at least 2")
        edges = np.linspace(lo, hi, bins + 1)
        cm = ListedColormap([cm((i + 0.5) / bins) for i in range(bins)], name=getattr(cm, "name", "binned"))
        norm = BoundaryNorm(edges, bins, extend="neither")
        norm.vmin, norm.vmax = lo, hi
    elif center is not None and not (lo < center < hi):
        norm = Normalize(lo, hi)
    elif center is not None and abs((center - lo) - (hi - center)) > 1e-9 * (hi - lo):
        norm = mpl.colors.TwoSlopeNorm(center, lo, hi)
    else:
        norm = Normalize(lo, hi)
    ticks, labs = _ticks(transform, lo, hi, edges if bins and bins <= 8 else None)
    return ColorScale(cm, norm, transform, center, nan_color, ticks, labs, bool(div))
