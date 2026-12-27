"""Render the README gallery into docs/images/ from the bundled synthetic example data.

Usage:  python examples/make_gallery.py [--no-3d]

All values are made up (synthetic); they only show what the figures look like.
"""

import sys
import warnings
from importlib import resources
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from PIL import Image  # noqa: E402

import ratmap  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "images"
OUT.mkdir(parents=True, exist_ok=True)
EX = resources.files("ratmap") / "data" / "examples"
DPI = 150
warnings.simplefilter("ignore")


def ex(name):
    return str(EX / name)


def shrink(path, width=1600):
    """Keep gallery PNGs small."""
    im = Image.open(path)
    if im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    im.save(path, optimize=True)


def palette_strip(path, y_mm=-4.0):
    """One coronal section of the dissection example under five colour options, each with its colour bar."""
    import numpy as np
    from matplotlib.colors import to_rgba

    choices = [("--cmap ratmap (default)", dict(cmap="ratmap")), ("--cmap ratmap-teal", dict(cmap="ratmap-teal")),
               ("--cmap ratmap-purple", dict(cmap="ratmap-purple")), ("--cmap viridis", dict(cmap="viridis")),
               ("--bins 6", dict(cmap="ratmap", bins=6))]
    fig, axes = plt.subplots(2, len(choices), figsize=(11, 2.15), dpi=DPI,
                             gridspec_kw=dict(height_ratios=[1, 0.07], hspace=0.12, wspace=0.08))
    for c, (label, kw) in enumerate(choices):
        hm = ratmap.Heatmap.from_csv(ex("dissection_synthetic.csv"), "sigma", "sigma-dissection",
                                     groups=("control", "treated"), **kw)
        A = hm.atlas
        disp = A.display_mask()
        xs = np.nonzero(disp.any(axis=(1, 2)))[0]
        zs = np.nonzero(disp.any(axis=(0, 1)))[0]
        j = A.index_of(1, y_mm)
        idx = hm.index[xs[0]:xs[-1] + 1, j, zs[0]:zs[-1] + 1].T
        br = disp[xs[0]:xs[-1] + 1, j, zs[0]:zs[-1] + 1].T
        rgba = np.zeros(idx.shape + (4,))
        rgba[br] = to_rgba("#ededed")
        for k, r in enumerate(hm.regions, 1):
            rgba[idx == k] = to_rgba(r.color)
        ax = axes[0, c]
        ax.imshow(rgba, origin="lower", interpolation="nearest")
        ax.set_title(label, fontsize=9, family="monospace")
        ax.set_axis_off()
        sm = plt.cm.ScalarMappable(norm=hm.scale.norm, cmap=hm.scale.cmap)
        cb = fig.colorbar(sm, cax=axes[1, c], orientation="horizontal")
        ticks = list(hm.scale.ticks)
        labs = list(hm.scale.tick_labels)
        if len(ticks) > 5:  # binned: label every other edge, keeping the middle (1x)
            mid = len(ticks) // 2
            keep = sorted({0, mid, len(ticks) - 1} | set(range(mid % 2, len(ticks), 2)))
            ticks, labs = [ticks[i] for i in keep], [labs[i] for i in keep]
        cb.set_ticks(ticks)
        cb.set_ticklabels(labs)
        cb.ax.tick_params(labelsize=7, length=2)
        cb.outline.set_linewidth(0.4)
    fig.suptitle("Same data, five colour options (fold change, coronal section)", fontsize=10, x=0.01,
                 ha="left", y=0.99)
    fig.savefig(path, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    return str(path)


def main(do_3d=True):
    made = []

    # 1. dissection, fold change, SIGMA
    hm = ratmap.Heatmap.from_csv(ex("dissection_synthetic.csv"), "sigma", "sigma-dissection",
                                 groups=("control", "treated"))
    made += hm.slices(OUT / "dissection_2d", title="Regional change after treatment (synthetic data)",
                      subtitle="Ten dissected regions on the SIGMA atlas; colour = fold change of group means",
                      formats=("png",), dpi=DPI)
    if do_3d:
        made += hm.views(OUT / "dissection_3d", title="Same data in 3D", formats=("png",), dpi=DPI)

    # 1b. same data over the SIGMA T2 template
    made += hm.slices(OUT / "underlay_sigma", title="With the atlas MRI underneath (--underlay template)",
                      formats=("png",), dpi=DPI, underlay="template")

    # 1c. a mini atlas built from the dissection preset, drawn as its own atlas
    mini = ratmap.derive_atlas("sigma", "sigma-dissection", name="my_dissection")
    hm2 = ratmap.Heatmap.from_csv(ex("dissection_synthetic.csv"), mini, groups=("control", "treated"),
                                  mode="categorical")
    made += hm2.slices(OUT / "mini_atlas", title="A mini atlas: your own dissection regions (ratmap make-atlas)",
                       formats=("png",), dpi=DPI, coronal=4)

    # 2. one CSV, two atlases
    for atlas in ("sigma", "fischer344"):
        hm = ratmap.Heatmap.from_csv(ex("major_regions_synthetic.csv"), atlas, cmap="ratmap-purple",
                                     label="Effect size (Cohen's d)")
        made += hm.slices(OUT / f"major_{atlas}", title=f"Same table on the {hm.atlas.title.split(',')[0]}",
                          formats=("png",), dpi=DPI, coronal=3)

    # 3. palette strip: same data and section, five colour choices
    made.append(palette_strip(OUT / "palettes.png"))

    # 4. dark theme, per-hemisphere values, percent change
    hm = ratmap.Heatmap.from_csv(ex("hemispheres_synthetic.csv"), "sigma", transform="percent", cmap="RdBu_r",
                                 theme="dark")
    made += hm.slices(OUT / "hemispheres_dark", title="Per-hemisphere values, % change, dark theme",
                      formats=("png",), dpi=DPI, coronal=3)

    # 5. categorical: show which atlas voxels each region uses
    hm = ratmap.Heatmap.from_csv(ex("custom_regions_synthetic.csv"), "sigma", ex("custom_regions.json"),
                                 mode="categorical")
    made += hm.slices(OUT / "categorical_custom", title="Custom region set (categorical colours)",
                      formats=("png",), dpi=DPI, coronal=4)

    for p in made:
        if str(p).endswith(".png"):
            shrink(p)
        print("wrote", p)
    plt.close("all")


if __name__ == "__main__":
    main(do_3d="--no-3d" not in sys.argv)
