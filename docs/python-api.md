# Python API

```python
import ratmap
```

## Heatmap

```python
hm = ratmap.Heatmap.from_csv(
    "values.csv",
    atlas="sigma",                 # "sigma", "fischer344", "whs", a folder, or an Atlas object
    regions="sigma-dissection",    # region-set file, preset name, dict, or None
    groups=("control", "treated"), # or value_column="volume"
    transform=None,                # "none", "fold", "log2fold", "percent", "difference"
    cmap="ratmap", vmin=None, vmax=None, center=None, scale="auto", bins=None, reverse=False,
    mode="values",                 # or "categorical", "atlas"
    theme="light", label=None,
)
```

| Method | Returns | What it does |
|---|---|---|
| `hm.slices(out, coronal=4, sagittal="auto", axial="auto", rank=None, title=None, subtitle=None, footnote=None, formats=("png","pdf","svg"), dpi=300, stars=True, outlines=True, unmapped="hatch", neurological=True, width_mm=None, font=None)` | list of paths | 2D figure |
| `hm.views(out, views=("side","top","front"), deep=True, peel=None, title=None, formats=("png","pdf"), dpi=300, width_mm=180, numbered=True)` | list of paths | 3D figure (needs PyVista) |
| `hm.html(out, title=None, subtitle=None, notes=None, three_js=None, orbit_js=None)` | path | interactive page |
| `hm.report()` | list of dicts | region, value, sig, colour, voxels, volume_mm3, labels |
| `hm.save_nifti(path, kind="index")` | | region map (`"index"`: 1..N in table order, or `"value"`) |
| `hm.label_volume()` | int array | the region map as an array |

Attributes: `hm.atlas`, `hm.regions` (each has `.name`, `.entry`, `.mask`, `.color`, `.label_ids`),
`hm.scale` (`.cmap`, `.norm`, `.ticks`, `.tick_labels`, `.hex(value)`).

You can also build one from values you already have in Python:

```python
vals = ratmap.read_values("values.csv", groups=("control", "treated"))
hm = ratmap.Heatmap("fischer344", vals, cmap="ratmap-teal")
```

## Atlases

```python
A = ratmap.load_atlas("sigma")
A.lookup("Hippocampal formation")     # set of label ids (with descendants)
A.search("thalam")                    # structures whose name contains "thalam"
A.mask(A.lookup("Dentate gyrus"))     # boolean voxel mask
A.brain, A.midline, A.xs, A.ys, A.zs, A.voxel_volume
ratmap.list_atlases()
ratmap.fetch_atlas("whs")             # download and convert Waxholm v4 once
ratmap.atlas_from_files("labels.nii.gz", "structures.csv", meta={...})
```

## Selectors

```python
m = ratmap.select(A, {"labels": ["Cerebellum"], "midline_within": 1.5})
rs = ratmap.load_region_set("sigma-dissection")
```

See [regions.md](regions.md) for selector keys.

## Lower level

* `ratmap.make_scale(values, transform, cmap=..., ...)` returns a `ColorScale` for your own plots.
* `ratmap.render3d.render_images(hm, prefix, views=(...))` writes transparent PNG renders.
* `ratmap.mesh.region_meshes(hm)` returns the surface meshes (cached in `~/.cache/ratmap/meshes`).
