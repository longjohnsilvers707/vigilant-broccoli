# Your own mini atlas

Atlas regions rarely match the way a lab cuts the brain. You may dissect "anterior" and "posterior" cortex at
the front of the hippocampus, take the cerebellar vermis as a strip along the midline, or pool the striatum
with the nucleus accumbens. ratmap lets you define those regions once, on SIGMA (or another atlas), and save
them as **your own atlas**. From then on every figure uses your regions by name.

You do not need to write code. The steps are:

1. **Pick your regions** in the builder page.
2. **Save them as an atlas** with one command.
3. **Make figures** on that atlas, the same way as on any other.

## 1. Pick your regions in the builder

```bash
ratmap builder -o builder.html
```

Open `builder.html` in Chrome, Edge, Firefox or Safari. It works offline, so you can email it to a
colleague. To build on another atlas, add `--atlas fischer344` (or `--atlas whs` after `ratmap fetch whs`). To
start from regions you already have, add `--regions my_regions.json`.

![Mini-atlas builder](images/builder.png)

- **Your regions** (left): click **+ Add region**, then click a region to make it active. Use the colour
  square to change its colour. Under **Region settings** you can rename it or give it a **group** (for example
  put "Anterior cortex" and "Posterior cortex" in a group called "Cortex"; a values table can then use either
  name).
- **Atlas structures** (right): tick structures to add them to the active region. Ticking a group (for
  example "Hippocampal formation") ticks everything inside it. Use the search box to find names. Structures
  marked *not brain tissue* (nerves, inner ear) never count towards a region.
- **Cuts** (left, under the settings):
  - *Hemisphere*: left only, right only or both.
  - *Midline*: keep voxels **within** a distance of the midline (a vermis-like strip) or **beyond** it
    (lateral parts).
  - *Front / back cut*: keep voxels in front of (y min) or behind (y max) a position. Click **Pick min** or
    **Pick max**, then click the sagittal or horizontal section where the cut should be. The cut is drawn
    as a dashed line.
  - *More cuts* adds left-right (x) and up-down (z) limits.
- **Preview** (middle): coronal, sagittal and horizontal sections update as you work. Click a section to move
  the other two there, scroll to zoom, drag to pan and double-click to reset. Moving the pointer over a
  section shows the atlas structure and region under it.
- **Summary** (bottom): voxels and mm³ per region, plus warnings. If two regions share voxels, the smaller
  region keeps them (the same rule ratmap uses everywhere), and the summary says which.

Click **Export JSON** to download `my_regions.json`. Your work is also saved in the browser, so closing the
page does not lose it. **Import JSON** opens a file to keep editing, and **Start from a preset** loads a
built-in set such as `sigma-dissection`.

Regions written by hand with advanced rules (see [regions.md](regions.md)), such as "cortex in front of the
hippocampus" using `max_of`, still load. They are shown as JSON you can edit instead of as ticked boxes.

## 2. Save them as an atlas

```bash
ratmap make-atlas my_regions.json -o my_atlas
```

This writes a folder `my_atlas/` with `labels.nii.gz` (your regions on the SIGMA grid), `structures.csv` (their
names) and `atlas.json` (where they came from). It prints each region's volume.

| Option | What it does |
|---|---|
| `--atlas fischer344` | the atlas your regions were drawn on (default `sigma`) |
| `--split-hemispheres` | separate "Hippocampus (left)" and "Hippocampus (right)" labels; "Hippocampus" still means both |
| `--rest NAME` | name of the label for all other brain tissue (default "Rest of brain") |
| `--no-rest` | leave the other tissue out, so only your regions count as brain |
| `--name NAME` | the atlas's name (default: the folder name) |

Keep the "Rest of brain" label (the default): figures then show the whole brain outline, with tissue outside
your regions hatched.

## 3. Make figures on it

Use the folder as the atlas:

```bash
ratmap check   values.csv --atlas my_atlas
ratmap slices  values.csv --atlas my_atlas -o figure --groups control,treated
ratmap all     values.csv --atlas my_atlas -o figures/run1
```

The `region` column of `values.csv` uses your region names (or group names). Everything else (colours,
transforms, 3D views, the interactive viewer) works as usual.

Figures still cite the parent atlas. Cite it in your paper too, and describe your regions in the methods.
The exported JSON is a precise record you can put in your supplementary material.

## Without the command line

```python
import ratmap

mini = ratmap.derive_atlas("sigma", "my_regions.json", name="my_dissection",
                           split_hemispheres=False, rest=True)
ratmap.save_atlas(mini, "my_dissection")

hm = ratmap.Heatmap.from_csv("values.csv", "my_dissection", groups=("control", "treated"))
hm.slices("figure")

ratmap.write_builder("builder.html", atlas="sigma", regions="sigma-dissection")
```

## Region-set file format

The builder writes the same format described in [regions.md](regions.md), with two optional extras that
`make-atlas` uses:

```json
{
  "atlas": "sigma",
  "regions": {
    "Anterior cortex": {"labels": ["Cerebral cortex"], "exclude": ["Hippocampal formation"], "y_min": -2.5},
    "Posterior cortex": {"labels": ["Cerebral cortex"], "exclude": ["Hippocampal formation"], "y_max": -2.65},
    "Vermis": {"labels": ["Cerebellum"], "midline_within": 1.5}
  },
  "groups": {"Cortex": ["Anterior cortex", "Posterior cortex"]},
  "colors": {"Vermis": "#7fb800"}
}
```

You can pass this file straight to any command with `--regions my_regions.json` without making an atlas.
Making the atlas is worth it when you reuse the regions often, want left/right labels, or want to share one
folder with colleagues.
