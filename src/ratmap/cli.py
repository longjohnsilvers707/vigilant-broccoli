"""Command-line interface: ``ratmap <command> ...`` (run ``ratmap -h``)."""

from __future__ import annotations

import argparse
import csv
import shutil
import sys
import warnings
from importlib import resources
from pathlib import Path

from . import __version__

EXAMPLES = """examples:
  ratmap check values.csv --regions sigma-dissection --groups control,treated
  ratmap slices values.csv -o fig --regions sigma-dissection --groups control,treated --title "Protein X"
  ratmap views values.csv -o fig3d --atlas fischer344 --cmap ratmap-purple
  ratmap html values.csv -o viewer.html --cmap viridis
  ratmap all values.csv -o out/fig --atlas sigma --vmin 0.5 --vmax 2 --groups control,treated
  ratmap labels sigma --search hippo
  ratmap fetch whs
  ratmap builder -o builder.html                     (pick regions in the browser)
  ratmap make-atlas my_regions.json -o my_atlas      (then use --atlas my_atlas)
"""


def _add_map_args(p, out_required=True):
    p.add_argument("values", help="CSV/TSV with a 'region' column and values (see docs/input-format.md)")
    if out_required:
        p.add_argument("-o", "--out", required=True, help="output path prefix (or .html file for 'html')")
    g = p.add_argument_group("atlas and regions")
    g.add_argument("-a", "--atlas", default="sigma",
                   help="atlas name (sigma, fischer344, whs), atlas folder, or label NIfTI path (default: sigma)")
    g.add_argument("--structures", help="structure table for a label NIfTI given with --atlas")
    g.add_argument("-r", "--regions", help="region-set JSON file or built-in preset (see `ratmap presets`)")
    g = p.add_argument_group("values")
    g.add_argument("--value-column", help="column to colour by (default: 'value' or the only numeric column)")
    g.add_argument("--groups", help="two group columns, reference first: e.g. control,treated")
    g.add_argument("--transform", choices=["none", "fold", "log2fold", "percent", "difference"],
                   help="how values become colours (default: fold for --groups, else none)")
    g.add_argument("--mode", choices=["values", "categorical", "atlas"], default="values",
                   help="values = colour scale; categorical = one distinct colour per region; atlas = atlas colours")
    g = p.add_argument_group("colours")
    g.add_argument("--cmap", help="palette: ratmap, ratmap-teal, ratmap-purple, heat, ice, mono, any matplotlib "
                                  "name (viridis, magma, RdBu_r ...), or comma-separated colours")
    g.add_argument("--reverse", action="store_true", help="reverse the palette")
    g.add_argument("--vmin", type=float, help="lower colour limit (ratio for --transform fold, e.g. 0.5)")
    g.add_argument("--vmax", type=float, help="upper colour limit (ratio for --transform fold, e.g. 2)")
    g.add_argument("--center", type=float, help="value at the palette's midpoint (default 0 for changes)")
    g.add_argument("--scale", choices=["auto", "symmetric", "minmax", "robust"], default="auto")
    g.add_argument("--bins", type=int, help="stepped scale with this many colour classes")
    g.add_argument("--theme", choices=["light", "dark"], default="light")
    g.add_argument("--label", help="colour-bar label")
    g.add_argument("--title", help="figure title")
    g.add_argument("--subtitle", help="figure subtitle")


def _heatmap(a):
    from .heatmap import Heatmap
    from .registry import load_atlas

    atlas = load_atlas(a.atlas, a.structures)
    return Heatmap.from_csv(a.values, atlas, a.regions, value_column=a.value_column, groups=a.groups,
                            transform=a.transform, cmap=a.cmap, vmin=a.vmin, vmax=a.vmax, center=a.center,
                            scale=a.scale, bins=a.bins, reverse=a.reverse, mode=a.mode, theme=a.theme, label=a.label)


def _floats(s):
    if s is None:
        return None
    if s.strip().lower() in ("none", "off", ""):
        return []
    if s.strip().lower() == "auto":
        return "auto"
    return [float(x) for x in s.split(",") if x.strip()]


def _slices_kw(a):
    cor = a.coronal
    cor = int(cor) if cor.strip().isdigit() else _floats(cor)
    return dict(coronal=cor, sagittal=_floats(a.sagittal), axial=_floats(a.axial),
                rank=None if a.rank == "auto" else a.rank == "on", title=a.title, subtitle=a.subtitle,
                footnote=a.footnote, formats=a.formats.split(","), dpi=a.dpi, stars=not a.no_stars,
                outlines=not a.no_outlines, unmapped=a.unmapped, neurological=not a.radiological,
                width_mm=a.width, font=a.font,
                underlay=None if a.underlay == "none" else a.underlay, underlay_alpha=a.underlay_alpha,
                smooth=a.smooth, line_width=a.line_width)


def _add_slice_args(p):
    g = p.add_argument_group("2D figure")
    g.add_argument("--coronal", default="4", help="number of coronal sections, or positions in mm: -2.4,0.5")
    g.add_argument("--sagittal", default="auto", help="'auto', positions in mm, or 'none'")
    g.add_argument("--underlay", choices=["none", "template"], default="none",
                   help="draw the atlas's greyscale template MRI under the regions")
    g.add_argument("--underlay-alpha", type=float, default=0.6, help="region opacity over the underlay (default 0.6)")
    g.add_argument("--smooth", type=int, help="boundary smoothing factor (default automatic; 1 = raw voxels)")
    g.add_argument("--line-width", type=float, default=0.4, help="region outline width in points (default 0.4)")
    g.add_argument("--axial", default="auto", help="'auto', positions in mm, or 'none'")
    g.add_argument("--rank", choices=["auto", "on", "off"], default="auto", help="ranked value panel")
    g.add_argument("--no-stars", action="store_true", help="do not print significance stars on the sections")
    g.add_argument("--no-outlines", action="store_true")
    g.add_argument("--unmapped", choices=["hatch", "solid", "none"], default="hatch",
                   help="how brain tissue outside the mapped regions is drawn")
    g.add_argument("--radiological", action="store_true", help="coronal sections in radiological convention")
    g.add_argument("--footnote", help="extra line under the figure")
    _add_out_args(p)


def _add_out_args(p):
    g = p.add_argument_group("output")
    g.add_argument("--formats", default="png,pdf,svg", help="comma-separated: png, pdf, svg, tiff, jpg")
    g.add_argument("--dpi", type=int, default=300)
    g.add_argument("--width", type=float, help="figure width in mm (default 183 = double column)")
    g.add_argument("--font", help="font family (default Arial if installed)")


def _add_view_args(p):
    g = p.add_argument_group("3D figure")
    g.add_argument("--views", default="side,top,front",
                   help="comma-separated: oblique, side, right, top, bottom, front, back")
    g.add_argument("--no-deep", action="store_true", help="only the surface row")
    g.add_argument("--peel", help="regions removed in the 'deep structures' row (comma-separated names); "
                                  "default: cortex and white matter")
    g.add_argument("--no-numbers", action="store_true", help="no numbered markers")


def _views_kw(a):
    return dict(views=tuple(v.strip() for v in a.views.split(",")), deep=not a.no_deep,
                peel=[x.strip() for x in a.peel.split(",")] if a.peel else None, title=a.title,
                formats=a.formats.split(","), dpi=a.dpi, font=a.font, width_mm=a.width or 180,
                numbered=not a.no_numbers)


def _print_table(rows, cols):
    w = {c: max(len(c), *(len(str(r.get(c, ""))) for r in rows)) for c in cols}
    print("  ".join(c.ljust(w[c]) for c in cols))
    for r in rows:
        print("  ".join(str(r.get(c, "")).ljust(w[c]) for c in cols))


def cmd_check(a):
    hm = _heatmap(a)
    rows = hm.report()
    _print_table(rows, ["region", "value", "sig", "color", "voxels", "volume_mm3", "n_labels"])
    if a.verbose:
        print()
        for r in rows:
            print(f"{r['region']}: {r['labels']}")
    if a.save_nifti:
        hm.save_nifti(a.save_nifti, "index")
        print("wrote", a.save_nifti)
    print(f"\n{len(rows)} regions mapped on {hm.atlas.title}. Colour scale: "
          + (f"{hm.scale.norm.vmin:g} to {hm.scale.norm.vmax:g}" if hm.scale else hm.mode))


def cmd_slices(a):
    for p in _heatmap(a).slices(a.out, **_slices_kw(a)):
        print("wrote", p)


def cmd_views(a):
    for p in _heatmap(a).views(a.out, **_views_kw(a)):
        print("wrote", p)


def cmd_renders(a):
    from .render3d import render_images

    paths = render_images(_heatmap(a), a.out, views=tuple(v.strip() for v in a.views.split(",")),
                          deep=a.deep, size=(a.size, a.size))
    for p in paths:
        print("wrote", p)


def cmd_html(a):
    out = a.out if a.out.lower().endswith(".html") else a.out + ".html"
    print("wrote", _heatmap(a).html(out, title=a.title, subtitle=a.subtitle, three_js=a.three_js,
                                    orbit_js=a.orbit_js))


def cmd_all(a):
    hm = _heatmap(a)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    for p in hm.slices(a.out + "_slices", **_slices_kw(a)):
        print("wrote", p)
    try:
        for p in hm.views(a.out + "_3d", **_views_kw(a)):
            print("wrote", p)
    except ImportError as e:
        print(f"skipped 3D figure: {e}", file=sys.stderr)
    print("wrote", hm.html(a.out + "_viewer.html", title=a.title, subtitle=a.subtitle))
    with open(a.out + "_regions.csv", "w", newline="", encoding="utf-8") as fh:
        rows = hm.report()
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote", a.out + "_regions.csv")


def cmd_atlases(a):
    from .registry import list_atlases

    _print_table(list_atlases(), ["name", "status", "strain", "resolution_mm", "title"])


def cmd_labels(a):
    from .registry import load_atlas

    A = load_atlas(a.atlas, a.structures)
    if a.tree:
        for d, s in A.tree():
            if a.search and a.search.lower() not in s.name.lower() and a.search.lower() != s.acronym.lower():
                continue
            n = len(A.leaves_present([s.id]))
            print("  " * d + f"{s.name}" + (f" [{s.acronym}]" if s.acronym else "") + f"  (id {s.id}, {n} labels)")
        return
    rows = []
    for s in A.search(a.search or ""):
        n = int((A.labels == s.id).sum()) if s.id in A.present else 0
        parent = A.structures[s.parent].name if s.parent in A.structures else ""
        rows.append({"id": s.id, "name": s.name, "acronym": s.acronym, "parent": parent,
                     "mm3": round(n * A.voxel_volume, 2) if n else ("group" if A.children.get(s.id) else "")})
    _print_table(rows, ["id", "name", "acronym", "parent", "mm3"])
    al = A.meta.get("aliases", {})
    if al and not a.search:
        print("\nAliases (work as region names on this atlas):", ", ".join(al))


def cmd_presets(a):
    from .regions import list_presets

    for k, v in list_presets().items():
        print(f"{k}\n    {v}")


def cmd_palettes(a):
    from .colors import list_palettes

    for k, v in list_palettes().items():
        print(f"{k:16s} {v}")
    print("\nAlso: any matplotlib colormap name (viridis, magma, cividis, RdBu_r, PuOr, coolwarm ...) or a "
          "comma-separated list of colours such as '#2166ac,#f7f7f7,#b2182b'.")


def cmd_fetch(a):
    from .registry import fetch_atlas

    print("ready:", fetch_atlas(a.name, a.source, a.factor))


def cmd_make_atlas(a):
    from .derive import derive_atlas, save_atlas
    from .registry import load_atlas

    parent = load_atlas(a.atlas, a.structures)
    rest = False if a.no_rest else (a.rest or True)
    mini = derive_atlas(parent, a.regions_file, name=a.name or Path(a.out).name, split_hemispheres=a.split_hemispheres,
                        rest=rest)
    out = save_atlas(mini, a.out)
    rows = []
    for d, s in mini.tree():
        n = int((mini.labels == s.id).sum()) if s.id in mini.present else len(mini.leaves_present([s.id]))
        if s.id in mini.present:
            rows.append({"id": s.id, "region": "  " * max(d - 1, 0) + s.name, "voxels": n,
                         "volume_mm3": round(n * mini.voxel_volume, 3)})
        elif d > 0:
            rows.append({"id": s.id, "region": "  " * (d - 1) + s.name + " (group)", "voxels": "", "volume_mm3": ""})
    _print_table(rows, ["id", "region", "voxels", "volume_mm3"])
    print()
    print(f"wrote {out} ({len(mini.present)} labels on the {parent.name} grid). Use it with --atlas {out}")


def cmd_builder(a):
    from .builder import write_builder
    from .registry import load_atlas

    out = a.out if a.out.lower().endswith(".html") else a.out + ".html"
    print("wrote", write_builder(out, load_atlas(a.atlas, a.structures), a.regions, a.title))
    print("Open it in a browser, build your regions, export the JSON, then run "
          f"`ratmap make-atlas my_regions.json -o my_atlas --atlas {a.atlas}`.")


def cmd_example(a):
    d = Path(a.dir)
    d.mkdir(parents=True, exist_ok=True)
    src = resources.files("ratmap") / "data" / "examples"
    for f in src.iterdir():
        if f.name.endswith((".csv", ".json")):
            shutil.copyfile(str(f), d / f.name)
            print("wrote", d / f.name)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="ratmap", description="Regional heatmaps on rat brain atlases.",
                                 epilog=EXAMPLES, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"ratmap {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True, metavar="command")

    p = sub.add_parser("check", help="resolve regions and print voxel counts and volumes (no figure)")
    _add_map_args(p, out_required=False)
    p.add_argument("-v", "--verbose", action="store_true", help="list the atlas labels in each region")
    p.add_argument("--save-nifti", help="also write the region map as a NIfTI label file")
    p.set_defaults(fn=cmd_check)

    p = sub.add_parser("slices", help="2D slice figure")
    _add_map_args(p)
    _add_slice_args(p)
    p.set_defaults(fn=cmd_slices)

    p = sub.add_parser("views", help="3D multi-view figure (needs pyvista)")
    _add_map_args(p)
    _add_view_args(p)
    _add_out_args(p)
    p.set_defaults(fn=cmd_views, formats="png,pdf")

    p = sub.add_parser("renders", help="one transparent 3D PNG per view (needs pyvista)")
    _add_map_args(p)
    p.add_argument("--views", default="oblique,side,top,front")
    p.add_argument("--deep", action="store_true", help="hide cortex and white matter")
    p.add_argument("--size", type=int, default=1600)
    p.set_defaults(fn=cmd_renders)

    p = sub.add_parser("html", help="interactive 3D viewer (one HTML file)")
    _add_map_args(p)
    p.add_argument("--three-js", help="local three.min.js (r128) to inline, for offline use")
    p.add_argument("--orbit-js", help="local OrbitControls.js (r128) to inline, for offline use")
    p.set_defaults(fn=cmd_html)

    p = sub.add_parser("all", help="2D figure, 3D figure, interactive viewer and region table")
    _add_map_args(p)
    _add_slice_args(p)
    _add_view_args(p)
    p.set_defaults(fn=cmd_all)

    p = sub.add_parser("atlases", help="list atlases")
    p.set_defaults(fn=cmd_atlases)

    p = sub.add_parser("labels", help="browse an atlas's structure names")
    p.add_argument("atlas", nargs="?", default="sigma")
    p.add_argument("--structures", help="structure table for a label NIfTI path")
    p.add_argument("-s", "--search", help="only names or acronyms containing this text")
    p.add_argument("--tree", action="store_true", help="show the hierarchy")
    p.set_defaults(fn=cmd_labels)

    p = sub.add_parser("presets", help="list built-in region sets")
    p.set_defaults(fn=cmd_presets)

    p = sub.add_parser("palettes", help="list colour palettes")
    p.set_defaults(fn=cmd_palettes)

    p = sub.add_parser("fetch", help="download an atlas that is not bundled (whs)")
    p.add_argument("name", choices=["whs"])
    p.add_argument("--source", help="use an already-downloaded BrainGlobe .tar.gz or extracted folder")
    p.add_argument("--factor", type=int, default=3, help="downsampling factor from 39 um (default 3 = 0.117 mm)")
    p.set_defaults(fn=cmd_fetch)

    p = sub.add_parser("make-atlas", help="turn a region set into your own atlas folder (mini atlas)")
    p.add_argument("regions_file", help="region-set JSON (from the builder, or written by hand) or a preset name")
    p.add_argument("-o", "--out", required=True, help="output folder; use it later with --atlas <folder>")
    p.add_argument("-a", "--atlas", default="sigma", help="parent atlas the regions are drawn on (default: sigma)")
    p.add_argument("--structures", help="structure table for a label NIfTI given with --atlas")
    p.add_argument("--name", help="atlas name (default: the folder name)")
    p.add_argument("--split-hemispheres", action="store_true",
                   help="separate left and right labels for every region (the plain name still selects both)")
    p.add_argument("--rest", metavar="NAME", help="name of the label for the remaining brain tissue "
                                                  "(default: 'Rest of brain')")
    p.add_argument("--no-rest", action="store_true", help="leave out the remaining brain tissue")
    p.set_defaults(fn=cmd_make_atlas)

    p = sub.add_parser("builder", help="write the interactive mini-atlas builder (one offline HTML page)")
    p.add_argument("-o", "--out", default="ratmap_builder.html", help="output .html file")
    p.add_argument("-a", "--atlas", default="sigma", help="atlas to build on (default: sigma)")
    p.add_argument("--structures", help="structure table for a label NIfTI given with --atlas")
    p.add_argument("-r", "--regions", help="region-set JSON or preset to start from")
    p.add_argument("--title", help="page title")
    p.set_defaults(fn=cmd_builder)

    p = sub.add_parser("example", help="write example input files to a folder")
    p.add_argument("dir", nargs="?", default="ratmap_examples")
    p.set_defaults(fn=cmd_example)

    a = ap.parse_args(argv)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        warnings.simplefilter("always", UserWarning)
        warnings.formatwarning = lambda msg, cat, *_: f"warning: {msg}\n"
        try:
            a.fn(a)
        except (KeyError, ValueError, FileNotFoundError, ImportError, OSError) as e:
            msg = e.args[0] if isinstance(e, KeyError) and e.args else str(e)
            print(f"ratmap: error: {msg}", file=sys.stderr)
            return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
