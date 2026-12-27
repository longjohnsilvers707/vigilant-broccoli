"""3D figures: off-screen PyVista renders of the mapped regions, laid out as a multi-view publication figure
with numbered markers, a key and a colour bar. Needs ``pip install "ratmap[3d]"``."""

from __future__ import annotations

import re

import numpy as np
from matplotlib.colors import to_rgb
from scipy import ndimage as ndi

from ._style import MM, plt, save, setup_style
from .mesh import region_meshes

__all__ = ["Scene", "render_views", "render_images", "VIEWS"]

# named camera views: (direction from the brain to the camera, screen-up vector)
VIEWS = {
    "oblique": ((-0.82, 0.34, 0.50), (0, 0, 1)),
    "side": ((-1, 0, 0), (0, 0, 1)),  # left lateral, rostral to the left
    "right": ((1, 0, 0), (0, 0, 1)),  # right lateral, rostral to the right
    "top": ((0, 0, 1), (1, 0, 0)),  # dorsal, rostral to the left, right hemisphere up
    "bottom": ((0, 0, -1), (-1, 0, 0)),  # ventral
    "front": ((0, 1, 0), (0, 0, 1)),  # rostral view, animal's left on the viewer's right
    "back": ((0, -1, 0), (0, 0, 1)),  # caudal view
}
VIEW_TITLES = {"oblique": "Oblique", "side": "Side (left lateral)", "right": "Side (right lateral)",
               "top": "Top (dorsal)", "bottom": "Bottom (ventral)", "front": "Front (rostral)", "back": "Back (caudal)"}
VIEW_ARROWS = {"side": ("Rostral", "Dorsal"), "right": ("Rostral", "Dorsal"), "top": ("Rostral", "Right"),
               "bottom": ("Rostral", "Right"), "front": ("Right", "Dorsal"), "back": ("Right", "Dorsal"),
               "oblique": ("Rostral", "Dorsal")}
PEEL_RX = re.compile(r"\b(cortex|cortical|neocortex|isocortex|white matter|fibre tracts?|fiber tracts?|corpus callosum|"
                     r"external capsule|cingulum|corona radiata)\b", re.I)
KEEP_RX = re.compile(r"hippocamp|dentate|cornu ammonis|subiculum|fasciola|amygdal|piriform|claustrum", re.I)


def _pv():
    try:
        import pyvista as pv
    except ImportError as e:  # pragma: no cover - depends on environment
        raise ImportError('3D rendering needs PyVista: pip install "ratmap[3d]"') from e
    return pv


def peel_default(hm) -> set[int]:
    """Region indices that hide deep structures (cortex and white matter), judged from the names of the
    region and of the atlas labels (and their ancestors) it covers."""
    A = hm.atlas
    out = set()
    for k, r in enumerate(hm.regions):
        if KEEP_RX.search(r.entry.region):
            continue
        if PEEL_RX.search(r.entry.region):
            out.add(k)
            continue
        labs, cnt = np.unique(A.labels[r.mask], return_counts=True)
        peel_vox = 0
        for lab, c in zip(labs, cnt, strict=True):
            names, s, seen = [], A.structures.get(int(lab)), set()
            while s is not None and s.id not in seen:
                names.append(s.name)
                seen.add(s.id)
                s = A.structures.get(s.parent) if s.parent is not None else None
            txt = " | ".join(names)
            if PEEL_RX.search(txt) and not KEEP_RX.search(txt):
                peel_vox += c
        if peel_vox > 0.5 * cnt.sum():
            out.add(k)
    return out


class Scene:
    """Meshes plus colours for one Heatmap."""

    def __init__(self, hm, step=1, smooth_it=12, use_cache=True):
        pv = _pv()
        self.pv = pv
        self.hm = hm
        pieces, shell, _ = region_meshes(hm, step=step, smooth_it=smooth_it, use_cache=use_cache)
        self.colour = {k: to_rgb(r.color) for k, r in enumerate(hm.regions)}
        self.shell = self._poly(shell).compute_normals(auto_orient_normals=True, split_vertices=False)
        self.shell.points = self.shell.points + 0.18 * self.shell.point_data["Normals"]  # avoid z-fighting
        self.polys = [(m, self._poly(m)) for m in pieces]
        b = np.array(self.shell.bounds).reshape(3, 2)
        self.half_extent = float((b[:, 1] - b[:, 0]).max() / 2)

    def _poly(self, m):
        f = np.asarray(m["faces"])
        return self.pv.PolyData(np.asarray(m["verts"], float), np.c_[np.full(len(f), 3), f])

    def _camera(self, p, view, scale=None):
        d, up = VIEWS[view] if isinstance(view, str) else view
        d = np.asarray(d, float)
        d /= np.linalg.norm(d)
        p.enable_parallel_projection()
        p.camera.focal_point = (0, 0, 0)
        p.camera.position = tuple(d * 300)
        p.camera.up = tuple(up)
        p.reset_camera(bounds=self.shell.bounds)
        if scale:
            p.camera.parallel_scale = scale
        else:
            p.camera.zoom(1.05)

    def _anchors(self, shown, view, size, scale, min_px):
        """Flat-colour ID pass: for each piece, the most interior pixel of its visible area."""
        pv = self.pv
        p = pv.Plotter(off_screen=True, window_size=size, lighting="none")
        p.set_background("black")
        for i, (_m, pd) in enumerate(shown, 1):
            # ids spaced 4 apart per channel so small colour rounding cannot change them
            p.add_mesh(pd, color=((i % 60) * 4 / 255, (i // 60) * 4 / 255, 0), lighting=False)
        p.add_mesh(self.shell, opacity=0.0)
        self._camera(p, view, scale)
        img = p.screenshot(return_img=True).astype(float)
        ids = np.rint(img[..., 0] / 4).astype(int) + 60 * np.rint(img[..., 1] / 4).astype(int)
        p.close()
        out = {}
        for i, (m, _) in enumerate(shown, 1):
            mask = ids == i
            if mask.sum() < min_px:
                continue
            dt = ndi.distance_transform_edt(mask)
            y, x = np.unravel_index(np.argmax(dt), dt.shape)
            out[(m["k"], m["side"])] = (np.array([x, y], float), int(mask.sum()), float(dt.max()))
        return out

    def render(self, show=lambda m: True, view="oblique", glass=0.0, size=(1800, 1400), scale=None, min_px=400,
               background="white", transparent=True):
        """Render pieces where show(piece) is true. Returns (rgba image, anchors, compass vectors)."""
        pv = self.pv
        p = pv.Plotter(off_screen=True, window_size=size, lighting="none")
        p.set_background(background)
        for pos, inten in (((-1, 1.2, 1.5), 0.72), ((1.2, 0.4, 0.9), 0.38), ((0, -1, -0.6), 0.22)):
            p.add_light(pv.Light(position=pos, focal_point=(0, 0, 0), intensity=inten, light_type="camera light"))
        shown = [(m, pd) for m, pd in self.polys if show(m)]
        for m, pd in shown:
            p.add_mesh(pd, color=self.colour[m["k"]], smooth_shading=True, ambient=0.30, diffuse=0.72,
                       specular=0.15, specular_power=25)
        if glass:
            p.add_mesh(self.shell, color=self.hm.theme["glass"], opacity=glass, smooth_shading=True, ambient=0.45,
                       diffuse=0.6, specular=0)
            p.enable_depth_peeling(number_of_peels=10)
        else:
            p.add_mesh(self.shell, opacity=0.0)  # keeps every render framed identically
        self._camera(p, view, scale)
        p.enable_anti_aliasing("ssaa")
        img = p.screenshot(transparent_background=transparent, return_img=True)
        h = img.shape[0]
        import vtk

        co = vtk.vtkCoordinate()
        co.SetCoordinateSystemToWorld()

        def to_px(w):
            co.SetValue(*map(float, w))
            x, y = co.GetComputedDoubleDisplayValue(p.renderer)
            return np.array([x, h - y])

        o = to_px((0, 0, 0))
        compass = {k: to_px(np.array(a) * 3.0) - o
                   for k, a in (("Rostral", (0, 1, 0)), ("Dorsal", (0, 0, 1)), ("Right", (1, 0, 0)))}
        p.close()
        return img, self._anchors(shown, view, size, scale, min_px), compass


def _crop_box(imgs, pad=10):
    a = np.any([im[..., 3] > 0 for im in imgs], axis=0)
    ys, xs = np.where(a)
    return max(ys.min() - pad, 0), ys.max() + pad, max(xs.min() - pad, 0), xs.max() + pad


def render_images(hm, out_prefix, views=("oblique", "side", "top", "front"), size=(1600, 1400), glass=0.0,
                  deep=False, peel=None, step=1) -> list[str]:
    """Write one transparent PNG per view (for your own figure layouts)."""
    from PIL import Image

    S = Scene(hm, step=step)
    pe = peel_default(hm) if peel is None else set(peel)
    show = (lambda m: m["k"] not in pe) if deep else (lambda m: True)
    paths = []
    for v in views:
        img, _, _ = S.render(show, view=v, glass=glass or (0.12 if deep else 0.0), size=size, min_px=10 ** 9)
        p = f"{out_prefix}_{v}.png"
        Image.fromarray(img).save(p)
        paths.append(p)
    return paths


def _glyph(gax, vecs, names, ink, L=0.42):
    gax.set_xlim(0, 1)
    gax.set_ylim(0, 1)
    gax.set_aspect("equal")
    gax.set_axis_off()
    us = [np.array([vecs[n][0], -vecs[n][1]]) / (np.linalg.norm(vecs[n]) or 1) for n in names]
    o = np.array([0.5, 0.5]) - 0.5 * L * sum(us)
    for n, u in zip(names, us, strict=True):
        tip = o + L * u
        gax.annotate("", xy=tip, xytext=o, arrowprops=dict(arrowstyle="-|>,head_length=0.28,head_width=0.13",
                                                           lw=0.55, color=ink, shrinkA=0, shrinkB=0))
        horiz = abs(u[0]) > abs(u[1])
        gax.annotate(n, xy=tip, xytext=((3 if u[0] > 0 else -3) if horiz else 0, 0 if horiz else (3 if u[1] > 0 else -3)),
                     textcoords="offset points", fontsize=6, color=ink, annotation_clip=False,
                     ha=("left" if u[0] > 0 else "right") if horiz else "center",
                     va="center" if horiz else ("bottom" if u[1] > 0 else "top"))


def render_views(hm, out, *, views=("side", "top", "front"), deep: bool = True, peel=None, title: str | None = None,
                 formats=("png", "pdf"), dpi: int = 300, font: str | None = None, width_mm: float = 180,
                 size: int = 2000, step: int = 1, numbered: bool = True) -> list[str]:
    """Multi-view 3D figure: one column per view; rows = brain surface and (``deep=True``) the structures
    under the cortex and white matter inside a glass outline. ``peel`` overrides which regions are removed
    for the deep row (region names or 0-based indices)."""
    for v in views:
        if v not in VIEWS:
            raise ValueError(f"unknown view {v!r}; choose from {', '.join(VIEWS)}")
    setup_style(font)
    th = hm.theme
    S = Scene(hm, step=step)
    regs = hm.regions
    if peel is None:
        pe = peel_default(hm)
    else:
        names = {r.entry.region.casefold(): k for k, r in enumerate(regs)} | {r.name.casefold(): k for k, r in enumerate(regs)}
        pe = set()
        for p in peel:
            if isinstance(p, int):
                pe.add(p)
            elif p.casefold() in names:
                pe.add(names[p.casefold()])
            else:
                raise KeyError(f"--peel: {p!r} is not one of the regions in the table")
    rows = [("Surface", lambda m: True, 0.0)]
    if deep and pe and len(pe) < len(regs):
        rows.append(("Deep structures", lambda m: m["k"] not in pe, 0.12))
    if hm.mode == "values":
        order = sorted(range(len(regs)), key=lambda k: -regs[k].entry.value)
    else:
        order = list(range(len(regs)))
    num = {k: i + 1 for i, k in enumerate(order)}

    SIZE = (size, size)
    SCALE = S.half_extent * 1.04
    renders = {}
    for v in views:
        for r, (_, show, glass) in enumerate(rows):
            renders[v, r] = S.render(show, view=v, glass=glass, size=SIZE, scale=SCALE, min_px=300)

    W = width_mm
    KEY_W = 54
    LEFT = 7
    GAP = 3
    boxes = {v: _crop_box([renders[v, r][0] for r in range(len(rows))], pad=8) for v in views}
    wpx = {v: b[3] - b[2] for v, b in boxes.items()}
    hpx = {v: b[1] - b[0] for v, b in boxes.items()}
    avail = W - KEY_W - LEFT - GAP * (len(views) - 1) - 2
    k = avail / sum(wpx.values())  # figure mm per pixel
    row_h = max(hpx.values()) * k
    TITLE = 7 if title else 3
    key_h = 9 + len(order) * 4.6 + (14 if hm.mode == "values" else 0)
    H = max(4 + TITLE + len(rows) * (row_h + 4) + 12, key_h + 6)
    fig = plt.figure(figsize=(W * MM, H * MM), facecolor=th["bg"])

    def axmm(x, y_top, w, h):
        return fig.add_axes([x / W, 1 - (y_top + h) / H, w / W, h / H])

    R_MARK = 1.25
    x = LEFT
    for v in views:
        w_mm = wpx[v] * k
        for r in range(len(rows)):
            h_mm = hpx[v] * k
            y_top = 4 + TITLE + r * (row_h + 4) + (row_h - h_mm) / 2
            ax = axmm(x, y_top, w_mm, h_mm)
            img, anchors, comp = renders[v, r]
            y0, y1, x0, x1 = boxes[v]
            im = img[y0:y1, x0:x1]
            ax.imshow(im, interpolation="lanczos", extent=(0, im.shape[1], im.shape[0], 0))
            ax.set_xlim(0, im.shape[1])
            ax.set_ylim(im.shape[0], 0)
            ax.set_aspect("equal")
            ax.set_axis_off()
            if numbered:
                best = {}
                for (kk, _side), (xy, area, rad) in anchors.items():
                    if kk not in best or area > best[kk][1]:
                        best[kk] = (xy - np.array([x0, y0], float), area, rad)
                for kk, (xy, _area, rad) in best.items():
                    if rad * k < 0.55:
                        continue
                    ax.plot(*xy, "o", ms=R_MARK * 2 / 0.3528, mfc="white", mec="#222222", mew=0.5, zorder=5)
                    ax.text(*xy, str(num[kk]), ha="center", va="center", fontsize=6, fontweight="bold",
                            color="#111111", zorder=6)
            if r == 0:
                ax.set_title(VIEW_TITLES[v], fontsize=7, pad=4, color=th["ink"])
                _glyph(axmm(x + w_mm / 2 - 4, 4 + TITLE + len(rows) * (row_h + 4) + 1, 8, 8), comp,
                       VIEW_ARROWS[v], th["ink2"])
        x += w_mm + GAP
    if len(rows) > 1:
        for r, (rname, _, _) in enumerate(rows):
            y_mid = 4 + TITLE + r * (row_h + 4) + row_h / 2
            fig.text(2.5 / W, 1 - y_mid / H, rname, rotation=90, ha="center", va="center", fontsize=7,
                     fontweight="bold", color=th["ink"])
    if title:
        fig.text(2 / W, 1 - 2.5 / H, title, fontsize=9, fontweight="bold", va="top", color=th["ink"])

    # key
    kx = W - KEY_W + 2
    fig.text(kx / W, 1 - 4 / H, "Key", fontsize=7, fontweight="bold", va="top", color=th["ink"])
    line = 4.6
    for i, kk in enumerate(order):
        y = 10 + i * line
        e = regs[kk].entry
        if numbered:
            kax = axmm(kx, y - 1.4, 2.8, 2.8)
            kax.set_axis_off()
            kax.set_xlim(-1, 1)
            kax.set_ylim(-1, 1)
            kax.plot(0, 0, "o", ms=R_MARK * 2 / 0.3528, mfc="white", mec="#222222", mew=0.5)
            kax.text(0, 0, str(num[kk]), ha="center", va="center", fontsize=6, fontweight="bold", color="#111111")
        sw = axmm(kx + 3.6, y - 1.0, 2.6, 2.0)
        sw.set_axis_off()
        sw.add_patch(plt.Rectangle((0, 0), 1, 1, transform=sw.transAxes, color=regs[kk].color, ec="#555555", lw=0.3))
        fig.text((kx + 7.2) / W, 1 - y / H, regs[kk].name, fontsize=6.5, va="center", color=th["ink"])
        if hm.mode == "values":
            fig.text((kx + KEY_W - 8) / W, 1 - y / H, e.display, fontsize=6.5, va="center", ha="right", color=th["ink"])
            sig = "" if e.sig in ("", "ns") else e.sig
            fig.text((kx + KEY_W - 7.4) / W, 1 - y / H, sig, fontsize=6.5, va="center", ha="left", color=th["ink"])
    if hm.mode == "values":
        cb_y = 10 + len(order) * line + 3
        cax = axmm(kx + 2, cb_y + 3.5, KEY_W - 10, 2.0)
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=hm.scale.norm, cmap=hm.scale.cmap), cax=cax,
                          orientation="horizontal")
        cb.set_ticks(hm.scale.ticks)
        cb.set_ticklabels(hm.scale.tick_labels)
        cb.outline.set_linewidth(0.4)
        cb.ax.tick_params(length=2, width=0.4, labelsize=5.5, pad=1.5, colors=th["ink"])
        cb.ax.set_title(hm.label, fontsize=6.5, pad=2.5, color=th["ink"])
    paths = save(fig, out, formats, dpi, th["bg"])
    plt.close(fig)
    return paths
