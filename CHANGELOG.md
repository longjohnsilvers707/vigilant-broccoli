# Changelog

## 0.1.0 (2026-12-26)

First release.

- 2D slice figures (sagittal, horizontal, coronal) with a ranked value panel, significance stars, colour bar,
  scale bar and atlas citation; PNG, PDF, SVG and TIFF output with editable text.
- 3D multi-view figures (surface and deep-structure rows, numbered key) and transparent per-view renders.
- Self-contained interactive 3D HTML viewer: rotate, explode, hover values, hide regions, save PNG.
- Atlases: SIGMA (bundled), Fischer 344 (bundled, CC BY 4.0), Waxholm Space v4 (`ratmap fetch whs`), or
  any label NIfTI with a structure table.
- Region names, hierarchy groups and common names that work on every atlas; JSON region sets with
  hemisphere, midline and relative-bound selectors; built-in `sigma-dissection` preset.
- Values: single column or two groups, with fold, log2 fold, percent and difference transforms,
  per-hemisphere rows, and p values turned into stars.
- Colours: ratmap palettes, any matplotlib colormap or custom colour lists; fixed limits, centre,
  symmetric/min–max/robust scaling, stepped bins, reversed palettes, light and dark themes, categorical and
  atlas-colour modes.
- `ratmap check` region report and NIfTI export of the region map.
