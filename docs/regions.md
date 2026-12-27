# Regions and region sets

Most tables only need atlas names (`Hippocampus`, `Dentate gyrus`, `Motor cortex`). When your regions are
not atlas structures (a dissection, a custom split, one hemisphere), describe them in a **region set**: a
small JSON file that maps each region name in your CSV to a *selector*.

```bash
ratmap slices values.csv -o fig --regions my_regions.json
```

## A region set

```json
{
  "atlas": "sigma",
  "description": "My dissection",
  "regions": {
    "Hippocampus": "Hippocampal formation",
    "Striatum": ["Caudate putamen", "Nucleus accumbens"],
    "Anterior cortex": {"labels": ["Cerebral cortex"], "exclude": ["Hippocampal formation"],
                        "y_min": {"max_of": "Hippocampal formation"}},
    "Vermis": {"labels": ["Cerebellum"], "midline_within": 1.5}
  }
}
```

`atlas` is optional: ratmap warns if you draw the set on a different atlas. Region names are matched to the
CSV without regard to case.

## Selectors

A selector is one of:

| Form | Example | Meaning |
|---|---|---|
| a name, acronym or label id | `"Hippocampal formation"`, `"CPu"`, `95` | that structure; a group includes everything under it |
| a list | `["Caudate putamen", "Nucleus accumbens"]` | the union |
| an object | `{"labels": [...], "hemisphere": "left"}` | all keys combined with AND |

Keys of an object (all optional):

| Key | Example | Meaning |
|---|---|---|
| `labels` | `["Cerebral cortex", 77]` | names, acronyms or ids (union) |
| `match` | `"entorhinal"` or a list | regular expression matched against structure names |
| `exclude` | `["Hippocampal formation"]` | names, acronyms or ids removed |
| `exclude_match` | `"layer 1"` | regular expression(s) removed |
| `union` | `[selector, ...]` | selectors added |
| `subtract` | `[selector, ...]` | selectors removed |
| `hemisphere` | `"left"` / `"right"` | one side of the midline |
| `midline_within` | `1.5` | keep voxels within 1.5 mm of the midline |
| `midline_beyond` | `1.5` | keep voxels more than 1.5 mm from the midline |
| `x_min`, `x_max` (`ml_*`) | `-2.0` | left (−) to right (+), atlas mm |
| `y_min`, `y_max` (`ap_*`) | `-3.5` | posterior (−) to anterior (+), atlas mm |
| `z_min`, `z_max` (`dv_*`) | `2.0` | inferior (−) to superior (+), atlas mm |
| `comment` | `"..."` | ignored; for notes |

### Bounds relative to another structure

Instead of a number, a bound can follow another structure, so the same file works without looking up
coordinates:

```json
{"y_min": {"max_of": "Hippocampal formation"}}               rostral to the front edge of the hippocampus
{"y_max": {"min_of": "Cerebellum"}}                           in front of the cerebellum
{"z_min": {"mean_of": "Hippocampal formation"}}               the dorsal half of the hippocampus
{"y_min": {"max_of": [95, 96, 97, 98], "offset": 0.075}}      half a voxel further forward
```

`max_of`, `min_of` and `mean_of` take the largest, smallest or mean coordinate of that selector along the
bound's own axis. `offset` (mm) shifts it.

## Brain tissue only

Selections are always restricted to brain tissue. Each atlas lists non-brain labels (nerves, inner ear,
spinal cord) that are left out.

## Built-in region sets

```bash
ratmap presets
```

* `sigma-dissection`: ten regions of a typical western-blot dissection on SIGMA: hippocampus; anterior and
  posterior cortex split at the rostral edge of the dorsal hippocampus; postoccipital (visual) cortex;
  thalamus; anterior basal ganglia; white matter; cerebellar hemispheres; vermis (cerebellum within 1.5 mm
  of the midline); brainstem.

`ratmap example DIR` writes `custom_regions.json`, a worked example of most selector features (dorsal and
ventral hippocampus, medial and lateral cerebellum, and others).

## Checking a region set

```bash
ratmap check values.csv --regions my_regions.json -v
ratmap slices values.csv --regions my_regions.json --mode categorical -o regions_preview
```

`--mode categorical` gives each region its own colour, which makes it easy to see the boundaries.
`ratmap check --save-nifti regions.nii.gz` writes the region map so you can inspect it in ITK-SNAP, FSLeyes
or 3D Slicer on top of the atlas.
