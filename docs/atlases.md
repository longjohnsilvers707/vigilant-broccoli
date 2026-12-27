# Atlases

```bash
ratmap atlases                         # what is available
ratmap labels fischer344 --tree        # hierarchy
ratmap labels sigma --search thalam    # search names
```

All atlases are stored on an axis-aligned RAS grid: x = left (−) to right (+), y = posterior (−) to
anterior (+), z = inferior (−) to superior (+), in millimetres. **Origins differ between atlases** (they are
not all bregma-referenced), so a position in mm only means something for the atlas it was chosen on.

## SIGMA (`sigma`, default)

* **Source:** SIGMA in vivo anatomical atlas (Barrière et al., Nat Commun 2019,
  doi:10.1038/s41467-019-13575-7). The in vivo T2-weighted template space, Wistar rats.
* **Grid:** 0.15 mm isotropic, 128 × 218 × 128, 222 labels.
* **Licence:** redistributed with the permission of the SIGMA authors. Please cite the paper.
* **Hierarchy:** SIGMA's anatomical labels reuse the Waxholm Space v4 label ids and names, so ratmap gives
  SIGMA the Waxholm group structure (Hippocampal formation, Dorsal thalamus, Striatum, ...), taken from the
  structure table that BrainGlobe distributes. Label 76 (spinal trigeminal tract) is not in Waxholm v4 and is
  placed under "White matter of the brainstem".
* **Not counted as brain:** optic, facial, cochlear and vestibular nerves, spinal cord, inner ear, and the
  rostral part of label 76, which in SIGMA runs forward along the trigeminal nerve outside the brain.
* **Midline:** the centroid of the cerebellum (x = 0.039 mm).
* **Display:** sections and 3D models stop at y = −15.5 mm (caudal brainstem).

## Fischer 344 (`fischer344`)

* **Source:** Goerzen et al., Sci Rep 2020 (doi:10.1038/s41598-020-63965-x); data on Zenodo
  (doi:10.5281/zenodo.3700210), v3 NIfTI release. An average of 41 Fischer 344 rats.
* **Licence:** Creative Commons Attribution 4.0 (CC BY 4.0).
* **Changes made by ratmap** (CC BY requires that changes are listed):
  1. Downsampled from 60 µm to 120 µm by block mode (each 2×2×2 block takes its most common label), so the
     package stays small.
  2. **Header correction.** The v3 NIfTI header has its x and z rows swapped: it reports axis 0 as superior
     and axis 2 as right. Axis 0 spans 17.2 mm (the brain's width) and axis 2 spans 12.7 mm (its height), and
     the published left/right label pairs only land in the correct hemispheres with the rows swapped back.
     ratmap swaps them, then reorients to RAS. (Checked: olfactory bulb rostral, cerebellum caudal,
     hypothalamus ventral to cortex, "left" labels at negative x.)
  3. Hierarchy rebuilt from the published label sheet. Left and right labels sit under one structure (for
     example "Cortex" contains "Cortex (left)" and "Cortex (right)"), and structures sit under the sheet's
     region groups. Substantia nigra was moved from "Hippocampal" to "Midbrain" and fimbria to "Fibre Tract".
     Group names were reworded, for example "Cerebellar" to "Cerebellum" and "Midbrain" to "Diencephalon and
     midbrain".
* **Grid:** 0.12 mm isotropic, 143 × 238 × 105, 116 labels.

## Waxholm Space v4 (`whs`, download on demand)

* **Source:** Kleven et al., Nat Methods 2023 (doi:10.1038/s41592-023-02034-3), Sprague Dawley rats,
  ex vivo MRI/DTI. Downloaded from the BrainGlobe atlas mirror (`whs_sd_rat_39um` v1.2).
* **Licence:** not redistributed with ratmap. `ratmap fetch whs` downloads the BrainGlobe archive (~222 MB,
  checked against a SHA-256 checksum) and converts it on your computer. Follow the Waxholm Space terms of use
  at NITRC/EBRAINS and cite the paper.
* **Conversion:** block-mode downsampled from 39 µm by a factor of 3 (0.117 mm) by default
  (`--factor 2` gives 0.078 mm but uses more memory). The converted atlas is stored in `~/.cache/ratmap`
  (or `$RATMAP_HOME`).
* Already downloaded it? `ratmap fetch whs --source whs_sd_rat_39um_v1.2.tar.gz` skips the download.

## Names that work on every atlas

Each atlas defines the same common names, so one CSV can be drawn on any of them: Hippocampus, Cortex,
Thalamus, Striatum, Hypothalamus, Cerebellum, Midbrain, Brainstem, White matter, Corpus callosum, Ventricles,
Olfactory bulb, Septum. `ratmap labels <atlas>` lists them at the end. Their exact definitions are in each
atlas's `atlas.json` (`aliases`). Atlases delineate structures differently, so expect volumes to differ
between atlases.

## Your own atlas

Any label NIfTI works. It is reoriented to RAS automatically, and oblique grids must be resampled first.

```bash
ratmap check values.csv --atlas my_labels.nii.gz --structures my_labels.csv
```

The structure table can be:

* a CSV/TSV with `id,name` and optionally `acronym,parent,color` (`parent` builds the hierarchy; `color` is
  `#rrggbb`);
* an ITK-SNAP label description file;
* a plain text file with `<id> <name>` per line.

For a reusable atlas, make a folder and pass the folder to `--atlas`:

```
my_atlas/
  labels.nii.gz      integer labels
  structures.csv     id,name,acronym,parent,color
  atlas.json         metadata (all keys optional)
```

```json
{
  "title": "My rat atlas",
  "citation": "...",
  "doi": "...",
  "license": "...",
  "brain_exclude": [{"match": ["nerve"]}],
  "midline_mm": 0.0,
  "display_ap_min": -15.0,
  "aliases": {"Hippocampus": ["CA1", "CA2", "CA3", "Dentate gyrus"]}
}
```

`brain_exclude` holds selectors (see [regions.md](regions.md)) for labels that are not brain tissue.
`midline_mm` defaults to the centre of the brain mask. `display_ap_min` / `display_ap_max` crop the figures.

From Python:

```python
from ratmap import atlas_from_files, Heatmap
A = atlas_from_files("my_labels.nii.gz", "my_labels.csv", meta={"title": "My atlas"})
hm = Heatmap.from_csv("values.csv", A)
```

## Rebuilding the bundled atlases

`tools/build_atlases.py` rebuilds `src/ratmap/data/atlases/` from the published releases (see its docstring
for the source files it expects).
