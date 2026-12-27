# Examples

The example inputs ship inside the package. Copy them anywhere with:

```bash
ratmap example my_examples
```

| File | What it shows |
|---|---|
| `dissection_synthetic.csv` | two groups (`control`, `treated`) for the ten `sigma-dissection` regions |
| `major_regions_synthetic.csv` | one value per region using common names that work on every atlas |
| `hemispheres_synthetic.csv` | separate left and right values |
| `custom_regions.json` + `custom_regions_synthetic.csv` | a custom region set (dorsal/ventral hippocampus, medial/lateral cerebellum ...) |

All numbers are made up.

Try:

```bash
cd my_examples
ratmap all dissection_synthetic.csv -o out/dissection --regions sigma-dissection --groups control,treated
ratmap slices major_regions_synthetic.csv -o out/major_f344 --atlas fischer344 --cmap ratmap-purple
ratmap slices hemispheres_synthetic.csv -o out/hemi --transform percent --theme dark
ratmap slices custom_regions_synthetic.csv -o out/custom --regions custom_regions.json --mode categorical
```

`make_gallery.py` regenerates the images in `docs/images/` used by the main README
(`python examples/make_gallery.py`; add `--no-3d` to skip the 3D figure).
