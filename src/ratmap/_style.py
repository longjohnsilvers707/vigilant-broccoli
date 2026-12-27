"""Shared matplotlib styling for figures."""

from __future__ import annotations

import os
from pathlib import Path

import matplotlib

matplotlib.use(os.environ.get("MPLBACKEND", "Agg"))
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager as fm  # noqa: E402

MM = 1 / 25.4
_FONT_DIRS = [Path("/mnt/c/Windows/Fonts"), Path("C:/Windows/Fonts"), Path("/usr/share/fonts/truetype/msttcorefonts"),
              Path("/Library/Fonts"), Path("/System/Library/Fonts/Supplemental")]


def _have(font: str) -> bool:
    return any(font.casefold() == f.name.casefold() for f in fm.fontManager.ttflist)


def setup_style(font: str | None = None, base_size: float = 7.0) -> str:
    """Pick a font (default: Arial if installed, else Helvetica, else DejaVu Sans), embed fonts as text in
    PDF/SVG so journals can edit labels, and return the font name in use."""
    if not _have("Arial"):
        for d in _FONT_DIRS:
            for f in ("arial.ttf", "Arial.ttf", "arialbd.ttf", "Arial Bold.ttf"):
                p = d / f
                if p.is_file():
                    try:
                        fm.fontManager.addfont(str(p))
                    except Exception:  # pragma: no cover - unreadable font file
                        pass
    choice = font
    if choice is None:
        choice = next((f for f in ("Arial", "Helvetica", "Liberation Sans") if _have(f)), "DejaVu Sans")
    elif not _have(choice):
        raise ValueError(f"font {choice!r} is not installed (matplotlib cannot find it)")
    plt.rcParams.update({"font.family": choice, "font.size": base_size, "axes.linewidth": 0.5,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
                         "savefig.bbox": None})
    return choice


def save(fig, out, formats, dpi, facecolor) -> list[str]:
    out = str(out)
    paths = []
    for ext in formats:
        ext = ext.lower().lstrip(".")
        p = f"{out}.{ext}"
        kw = {"facecolor": facecolor}
        if ext in ("png", "tif", "tiff", "jpg", "jpeg"):
            kw["dpi"] = dpi
        if ext in ("tif", "tiff"):
            kw["pil_kwargs"] = {"compression": "tiff_lzw"}
        if ext == "pdf":
            kw["dpi"] = max(dpi, 300)
        fig.savefig(p, **kw)
        paths.append(p)
    return paths
