"""2D slice figure: sagittal / horizontal / coronal sections painted by region value, with outlines,
significance stars, a ranked value panel and a colour bar. All panels share one millimetre scale."""

from __future__ import annotations

import textwrap

import matplotlib.patheffects as pe
import numpy as np
from matplotlib.colors import to_rgba
from scipy import ndimage as ndi

from ._style import MM, plt, save, setup_style

__all__ = ["render_slices", "auto_planes"]


def _quantile_positions(coords: np.ndarray, weights: np.ndarray, n: int) -> list[float]:
    cw = np.cumsum(weights)
    cw = cw / cw[-1]
    return [float(np.interp((i + 0.5) / n, cw, coords)) for i in range(n)]


def auto_planes(hm, coronal=4, sagittal="auto", axial="auto") -> dict:
    """Plane positions (atlas mm) that cut through the mapped regions."""
    A = hm.atlas
    mapped = (hm.index > 0) & A.display_mask()
    if not mapped.any():
        mapped = A.display_mask()
    out = {}
    if isinstance(coronal, int):
        w = mapped.sum(axis=(0, 2)).astype(float)
        out["coronal"] = _quantile_positions(A.ys, w + 1e-9, coronal) if coronal > 0 else []
    else:
        out["coronal"] = [float(c) for c in (coronal or [])]
    out["coronal"] = sorted(out["coronal"], reverse=True)  # rostral to caudal, left to right
    if sagittal == "auto":
        bx = np.nonzero(A.display_mask().any(axis=(1, 2)))[0]
        half = (A.xs[bx[-1]] - A.xs[bx[0]]) / 2
        out["sagittal"] = [A.midline - 0.25 * half]
    else:
        out["sagittal"] = [float(s) for s in (sagittal or [])]
    if axial == "auto":
        w = mapped.sum(axis=(0, 1)).astype(float)
        out["axial"] = _quantile_positions(A.zs, w + 1e-9, 1)
    else:
        out["axial"] = [float(a) for a in (axial or [])]
    return out


def _crop(A):
    m = A.display_mask()
    lo = [int(np.nonzero(m.any(axis=tuple(j for j in range(3) if j != i)))[0][0]) for i in range(3)]
    hi = [int(np.nonzero(m.any(axis=tuple(j for j in range(3) if j != i)))[0][-1]) + 1 for i in range(3)]
    return lo, hi


def _panel(hm, kind, mm, lo, hi, neurological=True):
    """Return (index slice, brain slice, extent [x0, x1, y0, y1] in display mm, (start, end) edge labels)."""
    A = hm.atlas
    idxv, B = hm.index, A.display_mask()
    if kind == "coronal":
        j = A.index_of(1, mm)
        idx, br = idxv[lo[0]:hi[0], j, lo[2]:hi[2]].T, B[lo[0]:hi[0], j, lo[2]:hi[2]].T
        x0, x1 = A.xs[lo[0]], A.xs[hi[0] - 1]
        if not neurological:
            idx, br = idx[:, ::-1], br[:, ::-1]
        ext = [0, x1 - x0, 0, A.zs[hi[2] - 1] - A.zs[lo[2]]]
        side = ("L", "R") if neurological else ("R", "L")
        return idx, br, ext, side
    if kind == "sagittal":
        i = A.index_of(0, mm)
        idx, br = idxv[i, lo[1]:hi[1], lo[2]:hi[2]].T[:, ::-1], B[i, lo[1]:hi[1], lo[2]:hi[2]].T[:, ::-1]
        ext = [0, A.ys[hi[1] - 1] - A.ys[lo[1]], 0, A.zs[hi[2] - 1] - A.zs[lo[2]]]
        return idx, br, ext, ("rostral", "caudal")
    if kind == "axial":
        k = A.index_of(2, mm)
        idx, br = idxv[lo[0]:hi[0], lo[1]:hi[1], k][:, ::-1], B[lo[0]:hi[0], lo[1]:hi[1], k][:, ::-1]
        ext = [0, A.ys[hi[1] - 1] - A.ys[lo[1]], 0, A.xs[hi[0] - 1] - A.xs[lo[0]]]
        return idx, br, ext, ("rostral", "caudal")
    raise ValueError(kind)


def _draw(ax, hm, idx, br, ext, lut, th, stars, outlines, unmapped, outline_color):
    ny, nx = idx.shape
    rgba = np.zeros((ny, nx, 4))
    if unmapped != "none":
        rgba[br] = to_rgba(th["tissue"])
        if unmapped == "hatch":
            hatch = (np.add.outer(np.arange(ny), np.arange(nx)) // 3) % 2 == 0
            rgba[br & (idx == 0) & hatch] = to_rgba(th["hatch"])
    has = idx > 0
    rgba[has] = lut[idx[has]]
    ax.imshow(rgba, origin="lower", extent=ext, interpolation="nearest")
    if outlines:
        reg_edge = (idx != ndi.grey_erosion(idx, size=3)) & (idx > 0)
        brain_edge = br & ~ndi.binary_erosion(br, iterations=1)
        ov = np.zeros((ny, nx, 4))
        c = to_rgba(outline_color or th["edge"], 0.85)
        ov[reg_edge | brain_edge] = c
        ax.imshow(ov, origin="lower", extent=ext, interpolation="nearest")
    if stars:
        for k, r in enumerate(hm.regions, 1):
            s = r.entry.sig
            if not s or s.lower() in ("ns", "n.s.", "n.s"):
                continue
            lab, n = ndi.label(idx == k)
            if n == 0:
                continue
            sizes = ndi.sum(np.ones_like(lab), lab, range(1, n + 1))
            if sizes.max() < 40:
                continue
            for q in np.argsort(sizes)[::-1][:2]:
                if sizes[q] < 0.4 * sizes.max():
                    continue
                dt = ndi.distance_transform_edt(lab == q + 1)
                cy, cx = np.unravel_index(np.argmax(dt), dt.shape)  # most interior point
                px = ext[0] + (cx + 0.5) / nx * (ext[1] - ext[0])
                py = ext[2] + (cy + 0.5) / ny * (ext[3] - ext[2])
                ax.text(px, py, s, ha="center", va="center", fontsize=7, fontweight="bold", color="white",
                        zorder=5, path_effects=[pe.withStroke(linewidth=1.6, foreground="#1f1f1f")])
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_aspect("equal")
    ax.set_axis_off()


def render_slices(hm, out, *, coronal=4, sagittal="auto", axial="auto", rank: bool | None = None,
                  title: str | None = None, subtitle: str | None = None, footnote: str | None = None,
                  formats=("png", "pdf", "svg"), dpi: int = 300, stars: bool = True, outlines: bool = True,
                  unmapped: str = "hatch", outline_color: str | None = None, neurological: bool = True,
                  width_mm: float | None = None, font: str | None = None, cite_atlas: bool = True,
                  per_row: int = 4) -> list[str]:
    """Write the slice figure to ``out.<format>`` and return the paths.

    ``coronal`` is a number of evenly spread sections or a list of y positions (atlas mm); ``sagittal`` and
    ``axial`` are ``"auto"``, a list of positions, or ``None``/``[]`` to leave them out."""
    if unmapped not in ("hatch", "solid", "none"):
        raise ValueError("unmapped must be hatch, solid or none")
    setup_style(font)
    th = hm.theme
    A = hm.atlas
    planes = auto_planes(hm, coronal, sagittal, axial)
    lo, hi = _crop(A)
    lut = np.zeros((len(hm.regions) + 1, 4))
    for k, r in enumerate(hm.regions, 1):
        lut[k] = to_rgba(r.color)
    values_mode = hm.mode == "values"
    if rank is None:
        rank = len(hm.regions) <= 30
    # ------------------------------------------------------------ panels and layout (millimetres)
    top = [("sagittal", p) for p in planes["sagittal"]] + [("axial", p) for p in planes["axial"]]
    bottom = [("coronal", p) for p in planes["coronal"]]
    rows = [top] if top else []
    for i in range(0, len(bottom), per_row):
        rows.append(bottom[i:i + per_row])
    if not rows:
        raise ValueError("no sections to draw: give at least one coronal, sagittal or axial position")
    panels = {}
    for row in rows:
        for kind, p in row:
            panels[kind, p] = _panel(hm, kind, p, lo, hi, neurological)
    regs = hm.regions
    W = width_mm or 183
    fs_rank = 6.5 if len(regs) <= 15 else 5.5 if len(regs) <= 25 else 4.5
    name_w = min(48.0, 0.27 * fs_rank * max(len(r.name) for r in regs) + 2)  # mm for region names
    side_w = name_w + 30 if (rank and values_mode) else (name_w + 8 if not values_mode else 0)
    gap, pad_l = 3.0, 3.0
    avail = W - side_w - pad_l - 2
    row_w_mm = [sum(panels[k][2][1] for k in row) for row in rows]
    k_scale = min((avail - gap * (len(row) - 1)) / rw for row, rw in zip(rows, row_w_mm, strict=True))
    row_h = [max(panels[k][2][3] for k in row) * k_scale for row in rows]
    head = 4 + (6 if title else 0) + (5 if subtitle else 0)
    notes = []
    if values_mode:
        if unmapped == "hatch":
            notes.append("Hatched: brain tissue outside the mapped regions.")
        sigs = {r.entry.sig for r in regs if r.entry.sig and r.entry.sig != "ns"}
        if sigs and stars and all(set(s) == {"*"} for s in sigs):
            th_map = {1: "p<0.05", 2: "p<0.01", 3: "p<0.001", 4: "p<0.0001"}
            notes.append("  ".join(f"{'*' * n} {th_map[n]}" for n in sorted({len(s) for s in sigs}) if n in th_map))
    if footnote:
        notes.append(footnote)
    if cite_atlas:
        notes.append(f"Atlas: {A.title}" + (f", doi:{A.meta['doi']}" if A.meta.get("doi") else "") +
                     ". Made with ratmap.")
    cb_w = min(70, avail * 0.5)
    beside = values_mode and W - (pad_l + 2 + cb_w + 6) >= 70  # notes next to the colour bar, or under it
    nx0 = pad_l + 2 + cb_w + 6 if beside else pad_l + 2
    ny0 = 4.0 if (beside or not values_mode) else 17.0
    wrap = max(20, int((W - nx0 - 3) / 1.05))  # ~1.05 mm per character at 5.5 pt
    notes = [ln for n in notes for ln in textwrap.wrap(n, wrap)]
    foot = max(22 if values_mode else 8, ny0 + 3.2 * len(notes) + 3)
    title_gap = 4.5
    heading = [4.0 if row and row[0][0] == "coronal" and (i == 0 or rows[i - 1][0][0] != "coronal") else 0.0
               for i, row in enumerate(rows)]
    H = head + sum(row_h) + title_gap * len(rows) + sum(heading) + 3.5 * (len(rows) - 1) + foot
    fig = plt.figure(figsize=(W * MM, H * MM), facecolor=th["bg"])

    def axmm(x, y_top, w, h):
        return fig.add_axes([x / W, 1 - (y_top + h) / H, w / W, h / H])

    plt.rcParams["text.color"] = th["ink"]
    y = head
    first_coronal = None
    L = 2.0 if k_scale * 2.0 > 6 else 5.0  # scale-bar length, mm
    for i_row, (row, rh) in enumerate(zip(rows, row_h, strict=True)):
        x = pad_l
        if heading[i_row]:
            y += heading[i_row]
            row_mm = row_w_mm[i_row] * k_scale + gap * (len(row) - 1)
            head_txt = ("Coronal sections, rostral to caudal (y = atlas mm)" if row_mm - L * k_scale > 75
                        else "Coronal (y, mm)")
            fig.text(pad_l / W, 1 - (y - 0.6) / H, head_txt,
                     fontsize=6.5, color=th["ink2"], va="bottom")
            xr = pad_l + row_w_mm[i_row] * k_scale + gap * (len(row) - 1)
            sb = axmm(xr - L * k_scale, y - 2.6, L * k_scale, 2.2)
            sb.set_xlim(0, L)
            sb.set_ylim(0, 1)
            sb.set_axis_off()
            sb.plot([0, L], [0.15, 0.15], color=th["ink"], lw=1.2, solid_capstyle="butt", clip_on=False)
            sb.text(-0.12 * L, 0.15, f"{L:g} mm", ha="right", va="center", fontsize=6, color=th["ink"])
        y += title_gap
        for kind, p in row:
            idx, br, ext, ends = panels[kind, p]
            w, h = ext[1] * k_scale, ext[3] * k_scale
            ax = axmm(x, y + (rh - h) / 2, w, h)
            _draw(ax, hm, idx, br, ext, lut, th, stars and values_mode, outlines, unmapped, outline_color)
            if kind == "coronal":
                t = f"y = {p:+.1f} mm"
                if first_coronal is None:
                    first_coronal = ax
                    ax.text(0.0, -0.03, ends[0], transform=ax.transAxes, fontsize=6.5, color=th["ink2"],
                            va="top", ha="left", fontweight="bold")
                    ax.text(1.0, -0.03, ends[1], transform=ax.transAxes, fontsize=6.5, color=th["ink2"],
                            va="top", ha="right", fontweight="bold")
            elif kind == "sagittal":
                d = p - A.midline
                t = f"Sagittal, {abs(d):.1f} mm {'left' if d < 0 else 'right'} of midline"
            else:
                t = f"Horizontal, z = {p:+.1f} mm (from above)"
            if kind != "coronal":
                ax.text(0.0, -0.02, ends[0], transform=ax.transAxes, fontsize=6, color=th["ink2"], va="top")
                ax.text(1.0, -0.02, ends[1], transform=ax.transAxes, fontsize=6, color=th["ink2"], va="top", ha="right")
            ax.set_title(t, fontsize=7, color=th["ink"], pad=2.5)
            x += w + gap
        y += rh + 3.5
    if first_coronal is None:  # no coronal row: scale bar at the bottom left of the figure
        sb = axmm(pad_l + 12, H - 5.0, L * k_scale, 2.2)
        sb.set_xlim(0, L)
        sb.set_ylim(0, 1)
        sb.set_axis_off()
        sb.plot([0, L], [0.15, 0.15], color=th["ink"], lw=1.2, solid_capstyle="butt", clip_on=False)
        sb.text(-0.12 * L, 0.15, f"{L:g} mm", ha="right", va="center", fontsize=6, color=th["ink"])

    # ------------------------------------------------------------ titles
    if title:
        fig.text(pad_l / W, 1 - 3 / H, title, fontsize=10, fontweight="bold", color=th["ink"], va="top")
    if subtitle:
        fig.text(pad_l / W, 1 - (3 + (6 if title else 0)) / H, subtitle, fontsize=7, color=th["ink2"], va="top")

    # ------------------------------------------------------------ ranked values
    if rank and values_mode:
        order = sorted(range(len(regs)), key=lambda i: regs[i].entry.value)
        top_y = head + title_gap
        rh_tot = H - top_y - foot - 2
        rax = axmm(W - side_w + name_w + 1, top_y, side_w - name_w - 3, rh_tot)
        c = hm.scale.center if hm.scale.center is not None else 0.0
        vals = [regs[i].entry.value for i in order]
        lo_v, hi_v = min(vals + [c]), max(vals + [c])
        span = (hi_v - lo_v) or 1.0
        rax.axvline(c, color=th["ink2"], lw=0.6, zorder=0, alpha=0.6)
        fs = fs_rank
        for yy, i in enumerate(order):
            v = regs[i].entry.value
            rax.plot([c, v], [yy, yy], color=th["ink2"], lw=1.4, alpha=0.45, solid_capstyle="round", zorder=1)
            rax.scatter(v, yy, s=26, color=regs[i].color, edgecolor=th["ink"], lw=0.5, zorder=2)
            lab = regs[i].entry.display + ("" if regs[i].entry.sig in ("", "ns") else f" {regs[i].entry.sig}")
            rax.text(hi_v + span * 0.14, yy, lab, va="center", fontsize=fs, color=th["ink"])
        rax.set_yticks(range(len(order)), [regs[i].name for i in order], fontsize=fs, color=th["ink"])
        rax.set_xlim(lo_v - span * 0.05, hi_v + span * 0.85)
        rax.set_ylim(-0.7, len(order) - 0.3)
        rax.tick_params(axis="y", length=0, pad=2)
        rax.set_xticks([])
        for s in ("top", "right", "left", "bottom"):
            rax.spines[s].set_visible(False)
        rax.set_facecolor(th["bg"])
        rax.set_title("Ranked", fontsize=7, color=th["ink"], pad=2.5, loc="left")
    elif not values_mode:
        top_y = head + title_gap
        lx = W - side_w + 2
        for k, r in enumerate(regs):
            yy = top_y + k * 4.2
            sw = axmm(lx, yy, 3.0, 2.6)
            sw.set_axis_off()
            sw.add_patch(plt.Rectangle((0, 0), 1, 1, transform=sw.transAxes, color=r.color, ec=th["ink2"], lw=0.3))
            fig.text((lx + 4.5) / W, 1 - (yy + 1.3) / H, r.name, fontsize=6.5, va="center", color=th["ink"])

    # ------------------------------------------------------------ colour bar and notes
    if values_mode:
        cax = axmm(pad_l + 2, H - foot + 4.5, cb_w, 2.2)
        sm = plt.cm.ScalarMappable(norm=hm.scale.norm, cmap=hm.scale.cmap)
        cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
        ticks, labs = list(hm.scale.ticks), list(hm.scale.tick_labels)
        step = 1
        while len(ticks[::step]) > 2 and cb_w / len(ticks[::step]) < 1.6 * max(len(t) for t in labs[::step]):
            step += 1
        cb.set_ticks(ticks[::step])
        cb.set_ticklabels(labs[::step])
        cb.outline.set_linewidth(0.4)
        cb.outline.set_edgecolor(th["ink2"])
        cb.ax.tick_params(labelsize=6, length=2, width=0.4, colors=th["ink"], pad=1.5)
        cb.set_label(hm.label, fontsize=7, color=th["ink"], labelpad=2)
    for i, n in enumerate(notes):
        fig.text(nx0 / W, 1 - (H - foot + ny0 + i * 3.2) / H, n, fontsize=5.5, color=th["ink2"], va="top")
    paths = save(fig, out, formats, dpi, th["bg"])
    plt.close(fig)
    return paths

