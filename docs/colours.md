# Colours

![Palettes](images/palettes.png)

## Palettes (`--cmap`)

| Name | Type | Look |
|---|---|---|
| `ratmap` | diverging | blue – grey – red (default for changes) |
| `ratmap-teal` | diverging | teal – grey – amber |
| `ratmap-purple` | diverging | purple – grey – green (colour-blind safe) |
| `heat` | sequential | white – orange – dark red |
| `ice` | sequential | white – blue |
| `mono` | sequential | light grey – black (print) |

Any [matplotlib colormap](https://matplotlib.org/stable/users/explain/colors/colormaps.html) also works:
`viridis` (default for plain values), `magma`, `cividis`, `RdBu_r`, `PuOr`, `coolwarm`, ...

To use your own colours, give a comma-separated list (any number of colours, as hex or names):

```bash
ratmap slices t.csv -o fig --cmap "#2166ac,#f7f7f7,#b2182b"
ratmap slices t.csv -o fig --cmap "white,gold,darkred"
```

`--reverse` flips any palette.

## Limits and centre

* **Changes** (fold, percent, difference) use a scale that is symmetric around 0 (1× for fold), so the
  middle colour means "no change".
* **Plain values** run from the minimum to the maximum, rounded to tidy numbers.

| Option | Example | Effect |
|---|---|---|
| `--vmin`, `--vmax` | `--vmin 0.5 --vmax 2` | fixed limits; use the same limits on figures you compare. For fold changes give ratios. |
| `--center` | `--center 100` | the value at the middle colour (for example 100% of control) |
| `--scale symmetric` | | symmetric around the centre |
| `--scale minmax` | | data minimum to maximum |
| `--scale robust` | | 2nd to 98th percentile (with 5 or more regions) |

## Stepped scale (`--bins`)

`--bins 5` gives five colour classes instead of a smooth gradient, which is easier to read off and
reproduces well in print.

## Themes

`--theme dark` gives a dark background for slides. The default is `light`.

## Not using values

* `--mode categorical`: a distinct colour per region (no value column needed). Useful to show region
  definitions.
* `--mode atlas`: each region takes the atlas's own label colour where it has one.

## Other display options (2D)

| Option | Effect |
|---|---|
| `--unmapped hatch/solid/none` | how brain tissue outside your regions is drawn |
| `--no-outlines` | no region borders |
| `--no-stars` | no significance stars on the sections (they stay in the ranked panel) |
| `--rank on/off` | ranked value panel (default on for up to 30 regions) |
| `--font "Helvetica"` | font (default Arial if installed) |
| `--formats png,pdf,svg,tiff` and `--dpi 600` | output files |
