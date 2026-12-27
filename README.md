# ratmap

**Regional heatmaps on rat brain atlases, from a spreadsheet.**

You have one number per brain region: a western-blot fold change, a regional volume, an MRI metric, a
cell count. ratmap paints those numbers onto a rat brain atlas and gives you:

- a **2D figure**: sagittal, horizontal and coronal sections with a ranked value panel and colour bar;
- a **3D figure**: side, top and front views, with a "deep structures" row and a numbered key;
- an **interactive 3D page**: one HTML file you can email, which you rotate, explode and hover;
- a **region table and NIfTI map** of exactly which atlas voxels each region used.

There is no image registration or coding needed: write a CSV, run one command.

![2D slice figure](docs/images/dissection_2d.png)
![3D figure](docs/images/dissection_3d.png)

*All values in these images are synthetic.*

---

## Install

You need Python 3.10 or newer.

```bash
pip install "ratmap[3d] @ git+https://github.com/longjohnsilvers707/vigilant-broccoli.git"
```

Drop `[3d]` if you only want 2D figures and the interactive page (the 3D figure needs PyVista).

## Quick start (60 seconds)

**1. Write a CSV.** One row per region; the region names can be plain anatomy words:

```csv
region,control,treated,p
Hippocampus,2.0,6.1,0.00008
Cortex,1.0,1.9,0.004
Striatum,2.0,3.1,0.03
Thalamus,5.0,6.6,0.08
Cerebellum,6.0,6.9,0.4
```

**2. Check that every region maps to the atlas** (voxel counts and volumes, no figure):

```bash
ratmap check values.csv --groups control,treated
```

**3. Make everything** (2D figure, 3D figure, interactive page and region table):

```bash
ratmap all values.csv -o figures/myfig --groups control,treated --title "Protein X after treatment"
```

This writes `figures/myfig_slices.png/.pdf/.svg`, `myfig_3d.png/.pdf/.svg`, `myfig_viewer.html` and
`myfig_regions.csv`. The PDF and SVG files keep the text editable for journals.

Want example files to start from? Run `ratmap example my_examples`.

Sections are drawn with smooth boundaries and vector outlines (crisp at any zoom in PDF/SVG). Add `--underlay template` to show the atlas's MRI underneath the colours:

![Slice figure with MRI underlay](docs/images/underlay_sigma.png)

### From Python

```python
import ratmap

hm = ratmap.Heatmap.from_csv("values.csv", atlas="sigma", groups=("control", "treated"),
                             cmap="ratmap-purple")
hm.slices("fig")                # 2D figure
hm.views("fig_3d")              # 3D figure
hm.html("viewer.html")          # interactive page
hm.save_nifti("regions.nii.gz") # region map on the atlas grid
```

## Your values

| Column | Required | Meaning |
|---|---|---|
| `region` | yes | a region name (see below) |
| `value` | one of these | the number to colour by |
| two group columns (for example `control`, `treated`) | one of these | ratmap computes the change for you (`--groups control,treated`) |
| `hemisphere` | no | `left` / `right` / `both`, for separate left and right values |
| `p` | no | turned into stars: \* p<0.05, \*\* p<0.01, \*\*\* p<0.001, \*\*\*\* p<0.0001 |
| `sig` | no | your own stars or text instead of `p` |
| `note` | no | shown when you hover the region in the interactive page |

How values become colours (`--transform`): `fold` (default with `--groups`: B/A, on a log scale, labelled 2.0×),
`log2fold`, `percent`, `difference`, or `none` (the value itself). See [docs/input-format.md](docs/input-format.md).

## Regions

ratmap matches the `region` column in this order:

1. **A region set**, if you pass one with `--regions`: a JSON file that defines your own regions, for example
   "Anterior cortex = cortex rostral to the hippocampus". Built-in: `sigma-dissection`, the ten regions of a
   typical western-blot dissection.
2. **Common names that work on every atlas**: Hippocampus, Cortex, Thalamus, Striatum, Hypothalamus,
   Cerebellum, Midbrain, Brainstem, White matter, Corpus callosum, Ventricles, Olfactory bulb, Septum.
3. **Any structure or group name in the atlas**, for example "Dentate gyrus", "Motor cortex" or
   "Hippocampal formation". A group includes everything under it.

```bash
ratmap labels sigma --search hippo      # find names
ratmap labels sigma --tree              # browse the hierarchy
ratmap presets                          # built-in region sets
```

Custom regions can cut by hemisphere, by distance from the midline, or at the edge of another structure.
See [docs/regions.md](docs/regions.md).

![Custom region set](docs/images/categorical_custom.png)

## Your own mini atlas

Did your lab dissect the brain its own way (for example "anterior cortex", "posterior cortex", "vermis")? Build
those regions once from SIGMA (or any atlas) and save them as **your own atlas**. After that every figure,
3D render and viewer uses your regions directly, and colleagues can reuse the same definitions.

```bash
ratmap builder -o builder.html                       # 1. pick regions in your browser (works offline)
ratmap make-atlas my_regions.json -o my_atlas        # 2. save them as an atlas folder
ratmap slices values.csv --atlas my_atlas -o figure  # 3. draw your data on it
```

The builder page lets you tick atlas structures for each region, split by hemisphere, cut by distance from the
midline or at a front/back position (click on the section), and see the result on linked coronal, sagittal and
horizontal sections with voxel counts. Its voxel counts match ratmap's exactly.

![Mini-atlas builder](docs/images/builder.png)

Step-by-step guide: [docs/custom-atlas.md](docs/custom-atlas.md).

## Atlases

| Name | Atlas | Strain | Voxel | How you get it |
|---|---|---|---|---|
| `sigma` (default) | SIGMA in vivo anatomical atlas (Barrière et al. 2019) | Wistar | 0.15 mm | bundled, with the permission of the SIGMA authors |
| `fischer344` | Fischer 344 MRI atlas v3 (Goerzen et al. 2020) | Fischer 344 | 0.12 mm | bundled under CC BY 4.0, downsampled from 60 µm (changes listed in [docs/atlases.md](docs/atlases.md)) |
| `whs` | Waxholm Space atlas v4 (Kleven et al. 2023) | Sprague Dawley | 0.117 mm | `ratmap fetch whs` downloads it from BrainGlobe (~222 MB, once); not redistributed |

The same CSV works on every atlas:

![Same table on SIGMA](docs/images/major_sigma.png)
![Same table on Fischer 344](docs/images/major_fischer344.png)

You can also use your own atlas: `--atlas my_labels.nii.gz --structures my_labels.csv`. See
[docs/atlases.md](docs/atlases.md).

## Colours

![Palettes](docs/images/palettes.png)

| Option | What it does |
|---|---|
| `--cmap NAME` | `ratmap` (blue–grey–red, default for changes), `ratmap-teal`, `ratmap-purple` (colour-blind safe), `heat`, `ice`, `mono`, any matplotlib name (`viridis`, `magma`, `cividis`, `RdBu_r` ...), or your own colours: `--cmap "#2166ac,#f7f7f7,#b2182b"` |
| `--vmin`, `--vmax` | fix the colour limits, for example the same scale across figures (for fold changes give ratios: `--vmin 0.5 --vmax 2`) |
| `--center` | the value at the palette's middle colour (default 0 for changes) |
| `--scale` | `auto`, `symmetric`, `minmax` or `robust` |
| `--bins N` | a stepped scale with N colour classes |
| `--reverse` | flip the palette |
| `--theme dark` | dark background |
| `--mode categorical` | one distinct colour per region (no values needed); `--mode atlas` uses the atlas's own colours |

`ratmap palettes` lists them. More in [docs/colours.md](docs/colours.md).

![Dark theme, per-hemisphere values](docs/images/hemispheres_dark.png)

## Commands

| Command | Output |
|---|---|
| `ratmap check` | region table: voxels, mm³, labels used (`--save-nifti map.nii.gz` writes the region map) |
| `ratmap slices` | 2D figure (`--coronal 4` or `--coronal 2.5,-1.0,-4.5`, `--sagittal`, `--axial`, `--rank on/off`, `--radiological`) |
| `ratmap views` | 3D figure (`--views side,top,front,oblique,back,bottom,right`, `--no-deep`, `--peel`) |
| `ratmap renders` | one transparent 3D PNG per view, for your own layouts |
| `ratmap html` | interactive page (needs internet for three.js, or `--three-js` with a local copy) |
| `ratmap all` | all of the above plus the region table |
| `ratmap builder` | interactive mini-atlas builder (one offline HTML page) |
| `ratmap make-atlas` | turn a region set into your own atlas folder (`--split-hemispheres`, `--rest NAME`, `--no-rest`) |
| `ratmap atlases`, `labels`, `presets`, `palettes`, `fetch`, `example` | browsing and setup |

Every command has `-h` for its options. The Python API is in [docs/python-api.md](docs/python-api.md).

## Things to know

- **Colour shows one number per region,** not the spread between animals. Report the statistics separately.
- **Atlas regions approximate dissected tissue.** If your dissection differs from the atlas, define it in a
  region set and say so in the figure legend.
- **Positions are atlas millimetres.** They are not bregma coordinates, and they differ between atlases.
- **The 3D models are smoothed surfaces of the atlas labels,** for display only. Use `ratmap check` for volumes.

## Citing

If you use ratmap in a publication, please cite the atlas you drew on:

- **SIGMA:** Barrière DA et al. *The SIGMA rat brain templates and atlases for multimodal MRI data analysis
  and visualization.* Nat Commun 10, 5699 (2019). doi:10.1038/s41467-019-13575-7
- **Fischer 344:** Goerzen D et al. *An MRI-derived neuroanatomical atlas of the Fischer 344 rat brain.*
  Sci Rep 10, 6952 (2020). doi:10.1038/s41598-020-63965-x
- **Waxholm Space v4:** Kleven H et al. *Waxholm Space atlas of the rat brain: a 3D atlas supporting
  cross-modal integration.* Nat Methods 20, 1822–1829 (2023). doi:10.1038/s41592-023-02034-3

You can also cite ratmap itself; see [CITATION.cff](CITATION.cff).

## License

The ratmap code is MIT licensed ([LICENSE](LICENSE)). The bundled atlases keep their own terms; see
[ATLASES.md](ATLASES.md).
